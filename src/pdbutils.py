#
import os
import shutil
import re
import gzip
import uuid
import json
import time
import ssl
import http.client
import numpy as np
from urllib.request import urlopen, Request
from urllib.error import URLError, HTTPError, ContentTooShortError
from contextlib import closing, suppress
from Bio.PDB.MMCIFParser import FastMMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
#
# OCT2026: files come from the wwPDB beta archive, which uses the extended PDB IDs (pdb_00001aw1)
# and will replace the current archive on July 21, 2027 (https://www.wwpdb.org/ftp/pdb-beta-ftp-sites)
ARCHIVE_URL='https://files-beta.wwpdb.org/pub/wwpdb/pdb/'
DOWNLOAD_URL='https://files-beta.wwpdb.org/download/'
# OCT2026: computed structure models (CSMs) are found with the RCSB Search API. RCSB serves their
# coordinates only as BinaryCIF, so the mmCIF file is downloaded from the database that made the model.
# Only AlphaFold DB models are supported for now: ModelArchive models (MA_...) are skipped
RCSB_SEARCH_URL='https://search.rcsb.org/rcsbsearch/v2/query'
RCSB_ENTRY_URL='https://data.rcsb.org/rest/v1/core/entry/'
AFDB_API_URL='https://alphafold.ebi.ac.uk/api/prediction/'
CSM_WARNING = """WARNING: computed structure models (CSMs) from AlphaFold DB contain ONE PROTEIN CHAIN ONLY.
They have no nucleic acids, ligands, waters or other copies of the protein. For example, a Cas9 model has
no guide RNA or target DNA, and a triosephosphate isomerase model is a monomer, while the experimental
structures are dimers. Models cover the full UniProt sequence (signal peptides included), and the
B-factor column holds the model confidence (pLDDT), not a B-factor."""
# NOV2026: servers sometimes drop a connection during long runs (e.g. SSL UNEXPECTED_EOF_WHILE_READING from
# files-beta.wwpdb.org), so every request waits at most DOWNLOAD_TIMEOUT seconds and a failed one is retried
# up to DOWNLOAD_ATTEMPTS times in all, waiting DOWNLOAD_WAIT seconds, then twice as long after each failure
DOWNLOAD_TIMEOUT=60
DOWNLOAD_ATTEMPTS=5
DOWNLOAD_WAIT=5
#
def extended_pdbid(pdbid):
    """
    Returns a PDB ID in the extended format of the wwPDB beta archive: lower case, 'pdb_' followed by
    eight characters. A legacy four-character ID is padded with zeros ('1AW1' -> 'pdb_00001aw1').

    Parameters:
    -----------
    pdbid : str
        A legacy (e.g. '1aw1') or extended (e.g. 'PDB_00001AW1') PDB ID.

    Returns:
    --------
    pdbid : str
        The extended PDB ID, e.g. 'pdb_00001aw1'.

    Raises:
    -------
    ValueError
        If pdbid is neither a legacy nor an extended PDB ID.
    """
    pdbid = pdbid.strip().lower()
    if re.fullmatch(r'[0-9a-z]{4}', pdbid):
        return 'pdb_0000' + pdbid
    if re.fullmatch(r'pdb_[0-9a-z]{8}', pdbid):
        return pdbid
    raise ValueError('not a PDB ID: {0!r}'.format(pdbid))

def entry_url(pdbid):
    """
    Returns the URL of the directory holding all the files of a PDB entry in the wwPDB beta archive.
    Entries are grouped by the two characters before the last one (pdb_00001aw1 -> entries/aw/pdb_00001aw1/).

    Parameters:
    -----------
    pdbid : str
        A legacy or extended PDB ID.

    Returns:
    --------
    url : str
        The URL of the entry directory, ending with '/'.
    """
    pdbid = extended_pdbid(pdbid)
    return ARCHIVE_URL+'data/entries/'+pdbid[-3:-1]+'/'+pdbid+'/'
#
def download_pdb_from_metadata(metadata, projdir=None, redownload=False):
    """
    Downloads all the biological assemblies of the PDB entries found in the metadata, in this case
    the description lines of the fasta files, and saves them in the specified project directory.
    Each assembly is saved as its own file: PDBID+NN.cif, where PDBID is the extended PDB ID
    (pdb_00001aw1) and NN is the two-digit assembly number

    Parameters:
    -----------
    metadata : list of str
        A list of metadata strings, from which PDB IDs will be extracted.
    projdir : str, optional
        The path to the project directory where the PDB files will be saved. If None, a message will display.
    redownload : bool, optional
        NOV2026: if False (default), assembly files that are already complete in raw_bank are kept, so a run
        that was interrupted picks up where it stopped (see is_complete_cif). If True, all are downloaded again.

    Returns:
    --------
    None
    """
    if projdir is None:
        print("Please provide a project directory ...")
    else:
        download_dir=projdir+'/raw_bank'
        if not os.path.exists(download_dir):
            os.mkdir(download_dir)
        idset = get_idset_from_metadata(metadata)
        for pdbid in idset:
            download_assemblies_from_id(pdbid, download_dir=download_dir, redownload=redownload)

def download_pdb_from_id(pdbid, pdbformat='.cif', download_dir=None):
    """
    Downloads a specific PDB file using its ID from the wwPDB beta archive, and saves it, decompressed,
    in the specified directory as PDBID.cif, where PDBID is the extended PDB ID (pdb_00001aw1.cif).

    Parameters:
    -----------
    pdbid : str
        The PDB ID (legacy or extended) of the file that will be downloaded.
    pdbformat : str, optional
        The format of the PDB file to be downloaded ('.cif' or '.pdb'). Default is '.cif'.
     download_dir : str, optional
        The directory where the downloaded file will be saved. If None, a message will display.

    Returns:
    --------
    None
    """
    if download_dir is None:
        print("Please provide a directory where to store downloaded files...")
    else:
        pdbid = extended_pdbid(pdbid)
        target = download_dir+'/'+pdbid+pdbformat
        source = DOWNLOAD_URL+pdbid+pdbformat+'.gz'
        download_from_url(source, target, gunzip=True)

def list_assemblies_from_id(pdbid):
    """
    Lists the biological assembly files available in the wwPDB beta archive for a specific PDB ID,
    read from the 'assemblies' directory of the entry.

    Parameters:
    -----------
    pdbid : str
        The PDB ID (legacy or extended) of the entry.

    Returns:
    --------
    filenames : list of str
        The assembly file names (e.g. 'pdb_00001aw1-assembly1.cif.gz'), sorted by assembly number.
        Empty if the entry has no assemblies directory.
    """
    pdbid = extended_pdbid(pdbid)
    url = entry_url(pdbid)+'assemblies/'
    try:
        listing = with_retries(lambda: read_url(url), url).decode('utf-8', errors='replace')
    except HTTPError as e:
        if e.code == 404:
            return []
        raise
    found = re.findall(r'href="(' + pdbid + r'-assembly(\d+)\.cif\.gz)"', listing)
    return [name for name, num in sorted(set(found), key=lambda x: int(x[1]))]

def download_assemblies_from_id(pdbid, download_dir=None, redownload=False):
    """
    Downloads all the biological assemblies of a specific PDB ID from the wwPDB beta archive,
    decompresses them and saves them in the specified directory as PDBID+NN.cif, where PDBID is the
    extended PDB ID and NN is the assembly number written with two digits
    (pdb_00001aw1-assembly3.cif.gz -> pdb_00001aw1+03.cif)

    Parameters:
    -----------
    pdbid : str
        The PDB ID (legacy or extended) of the entry whose assemblies will be downloaded.
    download_dir : str, optional
        The directory where the downloaded files will be saved. If None, a message will display.
    redownload : bool, optional
        NOV2026: if False (default), an assembly file that is already complete is kept (see is_complete_cif).
        If True, it is downloaded again.

    Returns:
    --------
    None
    """
    if download_dir is None:
        print("Please provide a directory where to store downloaded files...")
    else:
        pdbid = extended_pdbid(pdbid)
        filenames = list_assemblies_from_id(pdbid)
        if not filenames:
            print('WARNING: no assemblies found for {0}'.format(pdbid))
        for name in filenames:
            number = int(re.search(r'-assembly(\d+)\.cif\.gz$', name).group(1))
            target = download_dir+'/{0}+{1:02d}.cif'.format(pdbid, number)
            if not redownload and keep_existing(target):
                continue
            download_from_url(entry_url(pdbid)+'assemblies/'+name, target, gunzip=True)

def read_json_from_url(url, query=None):
    """
    OCT2026: Reads a JSON document from a URL. If a query is given, it is sent as JSON with a POST request.

    Parameters:
    -----------
    url : str
        The URL to read.
    query : dict, optional
        The JSON query to send. Default is None (GET request).

    Returns:
    --------
    document : dict or list
        The JSON document. None if the server answers 204 (No Content), as the RCSB Search API
        does when nothing is found.
    """
    if query is None:
        request = url
    else:
        request = Request(url, data=json.dumps(query).encode('utf-8'), headers={'Content-Type': 'application/json'})
    def read():
        with closing(urlopen(request, timeout=DOWNLOAD_TIMEOUT)) as r:
            if getattr(r, 'status', 200) == 204:
                return None
            return r.read()
    document = with_retries(read, url)
    if document is None:
        return None
    return json.loads(document.decode('utf-8'))

def read_url(url):
    """
    NOV2026: Reads the whole content of a URL, waiting at most DOWNLOAD_TIMEOUT seconds for the server.

    Parameters:
    -----------
    url : str
        The URL to read.

    Returns:
    --------
    content : bytes
        The content of the URL.
    """
    with closing(urlopen(url, timeout=DOWNLOAD_TIMEOUT)) as r:
        return r.read()

def is_transient_error(error):
    """
    NOV2026: Tells whether a network error may go away if the request is repeated: a dropped or refused
    connection, a timeout, an SSL error, a truncated response, or an HTTP 429 or 5xx answer.
    Other HTTP errors (404 Not Found, ...) and local errors (permissions, disk full, ...) are not transient.

    Parameters:
    -----------
    error : Exception
        The error raised by the request.

    Returns:
    --------
    transient : bool
        True if the request is worth repeating.
    """
    if isinstance(error, HTTPError):
        return error.code == 429 or error.code >= 500
    # gzip raises EOFError when a compressed file without Content-Length arrives truncated
    return isinstance(error, (URLError, ConnectionError, TimeoutError, ssl.SSLError,
                              http.client.HTTPException, EOFError))

def with_retries(request, url):
    """
    NOV2026: Calls request() and returns its result. If it fails with a transient error (see is_transient_error),
    a warning is printed and the call is repeated, up to DOWNLOAD_ATTEMPTS times in all, waiting DOWNLOAD_WAIT
    seconds before the first repetition and twice as long before each next one. The last error is raised.

    Parameters:
    -----------
    request : callable
        A function without arguments that does the request.
    url : str
        The URL requested, shown in the warnings.

    Returns:
    --------
    result : object
        Whatever request() returns.
    """
    wait = DOWNLOAD_WAIT
    for attempt in range(1, DOWNLOAD_ATTEMPTS+1):
        try:
            return request()
        except Exception as e:
            if attempt == DOWNLOAD_ATTEMPTS or not is_transient_error(e):
                raise
            print('WARNING: attempt {0}/{1} to read {2} failed ({3}), retrying in {4} s'.format(
                attempt, DOWNLOAD_ATTEMPTS, url, e, wait))
            time.sleep(wait)
            wait *= 2

def search_csm_from_keyword(keyword, max_models=None):
    """
    OCT2026: Finds computed structure models (CSMs) in RCSB PDB with a full text search, the same search
    that the RCSB PDB web site does. It is not the search of retrieve_sequence_from_PDB, so the keyword
    can match a different set of proteins.

    Parameters:
    -----------
    keyword : str
        The text to search for, e.g. 'triosephosphate isomerase'.
    max_models : int, optional
        The largest number of CSMs to return, best matches first. Default is None (all of them).

    Returns:
    --------
    csmids : list of str
        The RCSB IDs of the CSMs, e.g. 'AF_AFP60174F1' (AlphaFold DB) or 'MA_MABAKCEPC' (ModelArchive).
    """
    query = {'query': {'type': 'terminal', 'service': 'full_text', 'parameters': {'value': keyword}},
             'return_type': 'entry',
             'request_options': {'results_content_type': ['computational']}}
    if max_models is None:
        query['request_options']['return_all_hits'] = True
    else:
        query['request_options']['paginate'] = {'start': 0, 'rows': int(max_models)}
    result = read_json_from_url(RCSB_SEARCH_URL, query)
    if result is None:
        return []
    return [hit['identifier'] for hit in result.get('result_set', [])]

def csm_cif_url(csmid):
    """
    OCT2026: Returns the URL of the mmCIF file of a computed structure model (CSM), read from the database
    that made it. RCSB PDB says where each CSM comes from (rcsb_comp_model_provenance); for AlphaFold DB
    models, the AlphaFold DB API gives the URL of the latest model version.

    Parameters:
    -----------
    csmid : str
        The RCSB ID of the CSM, e.g. 'AF_AFP60174F1'.

    Returns:
    --------
    url : str
        The URL of the mmCIF file, e.g. 'https://alphafold.ebi.ac.uk/files/AF-P60174-F1-model_v6.cif'.
        None if the model does not come from AlphaFold DB, or AlphaFold DB does not have it.
    """
    provenance = read_json_from_url(RCSB_ENTRY_URL+csmid).get('rcsb_comp_model_provenance', {})
    if provenance.get('source_db') != 'AlphaFoldDB':
        return None
    entry_id = provenance['entry_id']  # e.g. 'AF-P60174-F1'
    try:
        models = read_json_from_url(AFDB_API_URL+entry_id.split('-')[1])
    except HTTPError as e:
        if e.code == 404:
            return None
        raise
    for model in models:
        if model.get('entryId') == entry_id:
            return model['cifUrl']
    return None

def csm_file_id(url):
    """
    NOV2026: Returns the AlphaFold DB ID of a model from the URL of its mmCIF file, without the
    "-model_vN.cif" ending. It names the file in raw_bank, and it is also the _entry.id of the model.

    Parameters:
    -----------
    url : str
        The URL of the mmCIF file, e.g. 'https://alphafold.ebi.ac.uk/files/AF-P60174-F1-model_v6.cif'.

    Returns:
    --------
    afid : str
        The AlphaFold DB ID, e.g. 'AF-P60174-F1'.
    """
    return re.sub(r'-model_v\d+\.cif$', '', url.rsplit('/', 1)[-1])

def download_csm_from_keyword(keyword, projdir=None, max_models=None, redownload=False):
    """
    OCT2026: Optional step. Finds computed structure models (CSMs) in RCSB PDB with a full text search
    (search_csm_from_keyword) and downloads their mmCIF files to the raw_bank of the project directory,
    next to the experimental structures. NOV2026: each model is saved as AFID+01.cif, where AFID is the
    AlphaFold DB ID of the model, read from its URL (AF-P60174-F1+01.cif from AF-P60174-F1-model_v6.cif),
    like the first biological assembly of an experimental structure. The RCSB ID (AF_AFP60174F1) is not used.
    Only AlphaFold DB models are downloaded; other models are skipped with a message.
    CSMs contain one protein chain only (see CSM_WARNING), which is printed first.

    Parameters:
    -----------
    keyword : str
        The text to search for, e.g. 'triosephosphate isomerase'.
    projdir : str, optional
        The path to the project directory where the files will be saved. If None, a message will display.
    max_models : int, optional
        The largest number of CSMs to download, best matches first. Default is None (all of them).
    redownload : bool, optional
        NOV2026: if False (default), a model file that is already complete in raw_bank is kept, so a run
        that was interrupted picks up where it stopped (see is_complete_cif). If True, all are downloaded again.

    Returns:
    --------
    afids : list of str
        NOV2026: the AlphaFold DB IDs of the models that were downloaded, or kept because they were
        already complete, e.g. 'AF-P60174-F1'.
    """
    if projdir is None:
        print("Please provide a project directory ...")
        return []
    print(CSM_WARNING)
    download_dir=projdir+'/raw_bank'
    if not os.path.exists(download_dir):
        os.mkdir(download_dir)
    csmids = search_csm_from_keyword(keyword, max_models=max_models)
    print('{0} computed structure models were found for {1!r}'.format(len(csmids), keyword))
    downloaded = []
    for csmid in csmids:
        url = csm_cif_url(csmid)
        if url is None:
            print('Skipping {0}: no mmCIF file from AlphaFold DB'.format(csmid))
            continue
        afid = csm_file_id(url) #NOV2026
        # The file name comes from the URL, so the URL is looked up even when the file is kept
        target = download_dir+'/{0}+01.cif'.format(afid)
        if redownload or not keep_existing(target):
            download_from_url(url, target)
        downloaded.append(afid)
    print('{0} computed structure models are in {1}'.format(len(downloaded), download_dir))
    return downloaded

def get_idset_from_metadata(metadata):
    """
    Extracts and returns a set of unique PDB IDs from the provided metadata.

    Parameters:
    -----------
    metadata : list of str
        A list of metadata strings (fasta description lines), each starting with PDBID_CHAIN,
        e.g. '>pdb_00001aw1_A mol:protein ...'. Legacy IDs ('>1aw1_A ...') are also accepted.

    Returns:
    --------
    idlist : list of str
        A sorted list of unique extended PDB IDs extracted from the metadata.
    """
    idlist = []
    for elt in metadata:
        idlist.append(extended_pdbid(elt.lstrip('>').split()[0].rsplit('_', 1)[0]))
    return sorted(set(idlist))

#
def is_csm_header(line):
    """DEC2026: True for the description line of a computed structure model in the sequence file (>AF-...)."""
    return line.startswith('>') and line[1:4].upper() == 'AF-'
#
def retrieve_sequence_from_PDB(keyword, mode='sequence', update=True, seqfile=None, regex=False):
    """
    Retrieves sequences or metadata from a PDB sequence file based on the keyword match.

    Parameters:
    ---------
    keyword : str
        The keyword to search for in the sequence or metadata, ignoring case. By default it is matched as
        plain text: characters such as ( ) + . are not special, e.g. 'NAD(P)H' finds 'NAD(P)H DEHYDROGENASE'.
    mode : str, optional
        Specifies whether to match the keyword in the 'sequence' or 'metadata'. Default is 'sequence'.
    update : bool, optional
        If True, the sequence file will be downloaded or updated before searching. Default is True.
    seqfile : str, optional
        The path to the sequence file. If None, the file will be downloaded if update is True.
    regex : bool, optional
        If True, the keyword is a Python regular expression instead, e.g. 'triose[- ]?phosphate isomerase'
        or 'hemoglobin|haemoglobin'. Default is False.

    DEC2026: in mode 'metadata', the computed structure models that append_csm_sequences_to_seqres added to
    the sequence file (>AF-...) are not searched: their names would otherwise add their sequences to the
    reference sequences of a later search, which then downloads the PDB entries that match them, so the
    result of a keyword would depend on the models that earlier runs downloaded.

    Returns:
    --------
    sequence : numpy.ndarray
        A list of sequences that match the keyword.
    metadata : numpy.ndarray
        A list of metadata associated with the matching sequences (fasta files description line).
    """
    if update:
        # NOV2026: the existing seqfile is not removed first. download_from_url replaces it only once
        # the new file is complete, so a failed download keeps the old one.
        seqfile = retrieve_seqfile(seqfile=seqfile)
    # NOV2026: unless regex=True, the keyword is escaped, so molecule names with parentheses etc.
    # are not read as regexes.
    pattern = re.compile(keyword if regex else re.escape(keyword), flags=re.I)
    metadata = []
    sequence = []
    with open(seqfile) as f:
        nextline=False
        prevline='#'
        for line in f:
            if nextline:
                sequence.append(line)
                nextline=False
            else:
                hit = pattern.search(line)
                if hit and not (mode == 'metadata' and is_csm_header(line)):
                    if(mode=='sequence'):
                        metadata.append(prevline)
                        sequence.append(line)
                    elif(mode=='metadata'):
                        metadata.append(line)
                        nextline = True
            prevline=line
    return np.atleast_1d(sequence), np.atleast_1d(metadata)
#
def retrieve_sequences_matching_from_PDB(ref_sequences, seqfile):
    """
    OCT2026: Retrieves the sequences of the PDB sequence file that match any of the reference sequences,
    reading the file only once. It finds the same chains as calling
    retrieve_sequence_from_PDB(seq, mode='sequence', update=False) for every reference sequence: a chain
    matches when its sequence ends with a reference sequence, ignoring case. That reads the whole file once
    per reference sequence, which takes more than an hour for triosephosphate isomerase (642 reference
    sequences). Each matching chain is listed once, in the order of the file.

    Parameters:
    -----------
    ref_sequences : list of str
        The reference sequences, e.g. those returned by retrieve_sequence_from_PDB(keyword, mode='metadata').
    seqfile : str
        The path to the sequence file.

    Returns:
    --------
    sequence : numpy.ndarray
        The sequences that match a reference sequence.
    metadata : numpy.ndarray
        The metadata of the matching sequences (fasta files description line).
    """
    # Reference sequences grouped by length, so the end of each chain is looked up once per length
    refs_by_length = {}
    for seq in ref_sequences:
        seq = seq.strip().upper()
        if seq:
            refs_by_length.setdefault(len(seq), set()).add(seq)
    metadata = []
    sequence = []
    with open(seqfile) as f:
        prevline='#'
        for line in f:
            if not line.startswith('>'):
                seq = line.rstrip('\n').upper()
                for length, refs in refs_by_length.items():
                    if len(seq) >= length and seq[len(seq)-length:] in refs:
                        metadata.append(prevline)
                        sequence.append(line)
                        break
            prevline=line
    return np.atleast_1d(sequence), np.atleast_1d(metadata)
#
def retrieve_seqfile(seqfile=None):
    """
    Downloads the PDB sequence file (pdb_seqres.fasta.gz) from the wwPDB beta archive and decompresses it.

    Parameters:
    -----------
    seqfile : str, optional
        The path where the sequence file will be saved. If None, the file will be saved as 'seqfile.txt'.

    Returns:
    --------
    seqfile : str
        The path to the downloaded sequence file.
    """
    #sequrl='ftp://ftp.wwpdb.org/pub/pdb/derived_data/pdb_seqres.txt' FAPA CHANGED ADDRESS FEB 2025
    #sequrl='https://files.wwpdb.org/pub/pdb/derived_data/pdb_seqres.txt' OCT2026: beta archive, extended PDB IDs
    sequrl=ARCHIVE_URL+'derived_data/pdb_seqres.fasta.gz'
    if seqfile is None:
        seqfile='seqfile.txt'
    download_from_url(sequrl, seqfile, gunzip=True)
    return seqfile
#
def is_complete_cif(path):
    """
    NOV2026: Tells whether a downloaded mmCIF file looks complete: it starts with 'data_' and its last
    non-empty line is '#', as every mmCIF file of the wwPDB archive and of AlphaFold DB does.
    download_from_url only creates the file once all of it has arrived, so a file that fails this check
    was not written by it (e.g. it was copied, or written by an older CIFcurator version).

    Parameters:
    -----------
    path : str
        The path of the file.

    Returns:
    --------
    complete : bool
        False if the file does not exist, is empty, or looks truncated.
    """
    try:
        with open(path, 'rb') as f:
            if f.read(5) != b'data_':
                return False
            f.seek(0, os.SEEK_END)
            f.seek(max(0, f.tell()-1024))
            tail = f.read().rstrip()
    except OSError:
        return False
    return tail.rsplit(b'\n', 1)[-1].strip() == b'#'

def keep_existing(target):
    """
    NOV2026: Tells whether a file that is about to be downloaded can be kept as it is, because it is already
    complete (see is_complete_cif). Prints what is done with it.

    Parameters:
    -----------
    target : str
        The path where the file would be downloaded.

    Returns:
    --------
    keep : bool
        True if the file is complete and does not need to be downloaded again.
    """
    if is_complete_cif(target):
        print('kept {0}, already downloaded'.format(target))
        return True
    if os.path.exists(target):
        print('WARNING: {0} is incomplete, downloading it again'.format(target))
    return False

def download_from_url(source, target, gunzip=False):
    """
    Downloads a file from a given URL and saves it to a specified target location.

    Parameters:
    -----------
    source : str
        The URL of the file to be downloaded.
    target : str
        The path where the downloaded file will be saved.
    gunzip : bool, optional
        If True, the downloaded file is gzip-compressed and is decompressed while saving. Default is False.

    Returns:
    --------
    None

    Raises:
    -------
    ContentTooShortError
        If fewer bytes arrive than the server's Content-Length, on every attempt. NOV2026: a failed download
        is repeated after a transient error, up to DOWNLOAD_ATTEMPTS times in all (see with_retries).
        The data is written to
        a staging file unique to this call, next to target, and renamed only once complete,
        so target is never left truncated, even when several calls download the same target.
    """
    with_retries(lambda: download_from_url_once(source, target, gunzip=gunzip), source)
    print('wrote {0} from {1}'.format(target, source))

def download_from_url_once(source, target, gunzip=False):
    """
    NOV2026: One attempt of download_from_url, which repeats it after a transient error. Same parameters.
    """
    # Unique name, opened with 'x' so it is never shared; unlike tempfile.mkstemp this keeps
    # the usual umask permissions, which the downloaded file inherits.
    partial = '{0}.{1}.part'.format(target, uuid.uuid4().hex)
    # Content-Length counts the compressed bytes, so a gzip file is checked before it is decompressed.
    unzipped = partial + '.gunzip'
    try:
        with closing(urlopen(source, timeout=DOWNLOAD_TIMEOUT)) as r:
            expected = r.info().get('Content-Length')
            with open(partial, 'xb') as f:
                shutil.copyfileobj(r,f)
                received = f.tell()
        if expected is not None and received < int(expected):
            raise ContentTooShortError('retrieval incomplete: got only {0} out of {1} bytes from {2}'.format(
                received, expected, source), None)
        if gunzip:
            with gzip.open(partial, 'rb') as g, open(unzipped, 'xb') as f:
                shutil.copyfileobj(g,f)
            os.replace(unzipped, target)
        else:
            os.replace(partial, target)
    finally:
        for staging in (partial, unzipped):
            with suppress(FileNotFoundError):
                os.remove(staging)

def append_csm_sequences_to_seqres(csm_files, seqfile):
    from CIFcurator.alignmentutils import ResnConvert
    """
    Appends FASTA-formatted entries for computed structure models (e.g., AlphaFold CIFs)
    to `seqfile` (`seqres.txt`), skipping any header already present in `seqfile`.
    """

    def _as_list(val):
        if val is None:
            return []
        return [val] if isinstance(val, str) else val

    if not csm_files:
        return

    existing_headers = set()
    if os.path.exists(seqfile):
        with open(seqfile, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith(">"):
                    existing_headers.add(line.strip().split()[0])

    new_entries = []
    for cif_path in csm_files:
        parser = FastMMCIFParser(auth_residues=False, QUIET=1)
        struct = parser.get_structure(str(cif_path), cif_path)
        mmcif_dict = MMCIF2Dict(cif_path)

        # Prefer _entry.id (e.g. AF-P60174-F1) if present, else struct.get_id()
        entry_ids = _as_list(mmcif_dict.get("_entry.id"))
        struct_id = entry_ids[0] if entry_ids and entry_ids[0] not in ("?", ".") else str(struct.get_id())

        descs = _as_list(mmcif_dict.get("_entity.pdbx_description"))
        desc = " ".join(d for d in descs if d and d not in ("?", ".")).strip() or "Computed structure model"

        poly_types = [t.lower() for t in _as_list(mmcif_dict.get("_entity_poly.type"))]
        if any("ribonucleotide" in t and "deoxy" not in t for t in poly_types):
            mol_type = "rna"
        elif any("deoxyribonucleotide" in t for t in poly_types):
            mol_type = "dna"
        else:
            mol_type = "protein"

        for chain in struct[0]:
            seq = "".join(ResnConvert(res.get_resname()) for res in chain)
            header_id = f">{struct_id}_{chain.get_id()}"
            if header_id in existing_headers:
                continue
            existing_headers.add(header_id)
            header = f"{header_id} mol:{mol_type} length:{len(seq)}  {desc}"
            new_entries.append(f"{header}\n{seq}\n")

    if new_entries:
        # DEC2026: the modification time of seqfile stays that of the PDB download, so that it still shows
        # when the PDB sequences were downloaded (the server downloads them again after a weekly PDB release)
        times = os.stat(seqfile) if os.path.exists(seqfile) else None
        with open(seqfile, "a", encoding="utf-8") as out_f:
            out_f.writelines(new_entries)
        if times is not None:
            os.utime(seqfile, ns=(times.st_atime_ns, times.st_mtime_ns))

