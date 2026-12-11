from __future__ import print_function
from __future__ import division
import os
import glob
import hashlib
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

# NOV2026: helpers of CIFcurator_analysis.py (common mode) -- one point per residue from the CIF files of a
# residue-standardized bank (resid_bank), and the position sets used by the rigid-core analysis and the PCA.
#
# Residues are matched across structures ONLY through the CIFcurator residue renumbering: a position is
# (kind, chain, bank residue number, insertion code), read from auth_seq_id and pdbx_PDB_ins_code. No alignment
# is done here.

POINTS_FORMAT = 'v1'   # change when read_points changes, so points saved by earlier versions are not reused
SOURCE_COLORS = {'AlphaFold': '#2a78d6', 'PDB': '#eb6834', 'Other': '#8a8984'}


def structure_source(file_name):
    """
    Returns where a structure comes from, read from its CIFcurator file name.

    Parameters
    ----------
    file_name : str
        Name of the CIF file (or its stem), e.g. 'pdb_00001aw1+01.cif' or 'AF-P60174-F1+01.cif'.

    Returns
    -------
    str
        'PDB' for PDB entries (pdb_..., or legacy four-character IDs), 'AlphaFold' for AlphaFold DB models (AF-...),
        'Other' for anything else.
    """
    name = os.path.basename(file_name)
    if name.upper().startswith('AF-'):
        return 'AlphaFold'
    # DEC2026: a legacy ID is the whole name without the extension and the assembly suffix (1aw1+01.cif -> 1aw1), so
    # a custom file such as 2026_model.cif is 'Other'
    entry = name
    for ext in ('.gz', '.cif'):
        if entry.lower().endswith(ext):
            entry = entry[:-len(ext)]
    entry = entry.split('+')[0]
    if name.lower().startswith('pdb_') or (len(entry) == 4 and entry.isalnum() and entry[0].isdigit()):
        return 'PDB'
    return 'Other'


def _as_list(mmcif_dict, key, n, default='?'):
    """Returns the column of an mmCIF loop as a list, or a list of `default` if the item is missing."""
    value = mmcif_dict.get(key)
    if value is None:
        return [default] * n
    if isinstance(value, str):
        return [value]
    return value


def read_points(cif_file, chains):
    """
    Reads one point per residue from a CIF file: CA for amino acids, C1' for nucleotides.

    Only polymer entities (listed in _entity_poly) and the requested chains (auth_asym_id) of the first model are
    read, so ligands (e.g. a calcium ion, whose atom is also called CA, or a free ATP with a C1' atom) are never
    taken. Residues written as HETATM inside a polymer (MSE, CS1, SNC, ...) are kept. When an atom has alternative
    locations, the one with the highest occupancy is kept (the first one on ties).

    Parameters
    ----------
    cif_file : str
        Path to the CIF file.
    chains : list of str
        Chain IDs to read, e.g. ['A'] or ['A', 'R'].

    Returns
    -------
    dict
        (kind, chain, residue number, insertion code) -> numpy array with the x, y, z coordinates.
        kind is 'protein' or 'nucleic'; the insertion code is '?' when there is none.
    """
    mmcif_dict = MMCIF2Dict(cif_file)
    atoms = _as_list(mmcif_dict, '_atom_site.label_atom_id', 0)
    n = len(atoms)
    if n == 0:
        return {}
    auth_atoms = _as_list(mmcif_dict, '_atom_site.auth_atom_id', n, None)
    entity = _as_list(mmcif_dict, '_atom_site.label_entity_id', n)
    chain = _as_list(mmcif_dict, '_atom_site.auth_asym_id', n)
    seq = _as_list(mmcif_dict, '_atom_site.auth_seq_id', n)
    label_seq = _as_list(mmcif_dict, '_atom_site.label_seq_id', n, '1')
    ins = _as_list(mmcif_dict, '_atom_site.pdbx_PDB_ins_code', n)
    occ = _as_list(mmcif_dict, '_atom_site.occupancy', n, '1.0')
    model = _as_list(mmcif_dict, '_atom_site.pdbx_PDB_model_num', n, '1')
    x = _as_list(mmcif_dict, '_atom_site.Cartn_x', n)
    y = _as_list(mmcif_dict, '_atom_site.Cartn_y', n)
    z = _as_list(mmcif_dict, '_atom_site.Cartn_z', n)

    poly_entities = _as_list(mmcif_dict, '_entity_poly.entity_id', 0)
    poly_types = _as_list(mmcif_dict, '_entity_poly.type', len(poly_entities), '')
    entity_kind = {}
    for ent, etype in zip(poly_entities, poly_types):
        etype = etype.lower()
        entity_kind[ent] = 'nucleic' if ('nucleotide' in etype or 'nucleic' in etype) else 'protein'

    first_model = model[0]
    wanted = set(chains)
    atom_names = [a if a is not None else b for a, b in zip(auth_atoms, atoms)]

    # Banks written before _entity_poly was kept (e.g. 2025 banks): a residue is an amino acid if it has the backbone
    # atoms N, CA and C, and a nucleotide if it has C1', O4' and a phosphate or O3'. A calcium ion (atom CA alone) is
    # skipped through the backbone test. DEC2026: a free nucleotide ligand (ATP, GTP, ...) has C1', O4' and P and
    # often the auth_asym_id of the protein it binds, so non-polymer atoms (label_seq_id '.', which old Step 5 never
    # renumbered) are skipped as well.
    residue_kind = {}
    if not entity_kind:
        res_atoms = {}
        for i in range(n):
            if model[i] == first_model and chain[i] in wanted and label_seq[i] not in ('.', '?'):
                res_atoms.setdefault((chain[i], seq[i], ins[i]), set()).add(atom_names[i])
        for res, names in res_atoms.items():
            if {'N', 'CA', 'C'} <= names:
                residue_kind[res] = 'protein'
            elif "C1'" in names and "O4'" in names and ('P' in names or "O3'" in names):
                residue_kind[res] = 'nucleic'

    points, best_occ = {}, {}
    for i in range(n):
        if model[i] != first_model or chain[i] not in wanted:
            continue
        if entity_kind:
            if entity[i] not in entity_kind:
                continue
            kind = entity_kind[entity[i]]
        else:
            # DEC2026: non-polymer atoms are skipped here too: a calcium ion (atom CA) with the same author chain and
            # residue number as a protein residue would otherwise replace its CA
            if label_seq[i] in ('.', '?'):
                continue
            kind = residue_kind.get((chain[i], seq[i], ins[i]))
            if kind is None:
                continue
        atom = atom_names[i]
        if (kind == 'protein' and atom != 'CA') or (kind == 'nucleic' and atom != "C1'"):
            continue
        try:
            key = (kind, chain[i], int(seq[i]), ins[i] if ins[i] not in ('.', '') else '?')
            o = float(occ[i]) if occ[i] not in ('.', '?') else 1.0
        except ValueError:
            continue
        if key in best_occ and o <= best_occ[key]:
            continue
        best_occ[key] = o
        points[key] = np.array([float(x[i]), float(y[i]), float(z[i])])
    return points


def points_bank_tag(bank_dir):
    """
    DEC2026: the part of the names of the cached points (points_dir of load_bank_points) that comes from the bank:
    16 hex digits of the SHA-256 of its real path. The CIFcurator server uses it to reuse the points of an earlier
    analysis of the same structures in another folder.
    """
    return hashlib.sha256(os.path.realpath(bank_dir).encode('utf-8')).hexdigest()[:16]


def load_bank_points(bank_dir, chains, exclude=(), points_dir=None, verbose=True):
    """
    Reads the points of every CIF file of a bank into one array.

    Parameters
    ----------
    bank_dir : str
        Directory with the CIF files (a CIFcurator resid_bank).
    chains : list of str
        Chain IDs to read.
    exclude : collection of str, optional
        Structures to leave out, as file stems ('pdb_00008h4u+01') or IDs before the '+' ('pdb_00008h4u', '8h4u').
    points_dir : str, optional
        If given, the points of each structure are saved there (and read back on later runs with the same chains).
    verbose : bool, optional
        If True, prints progress.

    Returns
    -------
    names : list of str
        File stems of the structures read, sorted.
    keys : list of tuple
        Every position seen in at least one structure, sorted: (kind, chain, residue number, insertion code).
    X : numpy.ndarray
        Coordinates, shape (structures, positions, 3), NaN where a structure has no point at a position.
    """
    files = sorted(glob.glob(os.path.join(bank_dir, '*.cif')))
    if not files:
        raise FileNotFoundError('No CIF files found in {0}'.format(bank_dir))
    excl = set(e.lower() for e in exclude)

    def excluded(stem):
        s = stem.lower()
        pdbid = s.split('+')[0]
        return s in excl or pdbid in excl or pdbid[-4:] in excl

    # DEC2026: the bank path is part of the cache name, so a rerun on another bank with the same file names (same
    # output directory, --overwrite) never reads the points of the previous bank
    bank_tag = points_bank_tag(bank_dir)
    # DEC2026: the chains are hashed too: '_'.join gave the same name for --chains A,B and a chain 'A_B', and file names
    # differing only in case (chains 'AB' and 'Ab') are the same file on macOS and Windows
    chain_tag = hashlib.sha256('\0'.join(chains).encode('utf-8')).hexdigest()[:16]
    data = {}
    for k, path in enumerate(files):
        stem = os.path.basename(path)[:-4]
        if excluded(stem):
            continue
        cached = (os.path.join(points_dir, '{0}.{1}.{2}.{3}.points.tsv'.format(stem, bank_tag, chain_tag,
                                                                               POINTS_FORMAT)) if points_dir else None)
        if cached and os.path.exists(cached) and os.path.getmtime(cached) >= os.path.getmtime(path):
            data[stem] = _read_points_tsv(cached)
        else:
            data[stem] = read_points(path, chains)
            if cached:
                _write_points_tsv(cached, data[stem])
        if verbose and (k + 1) % 100 == 0:
            print('  read {0} of {1} files'.format(k + 1, len(files)))

    names = sorted(data)
    keys = sorted(set().union(*[set(d) for d in data.values()]), key=lambda q: (q[0] != 'protein', q[1], q[2], q[3]))
    kidx = {key: j for j, key in enumerate(keys)}
    X = np.full((len(names), len(keys), 3), np.nan)
    for i, name in enumerate(names):
        for key, xyz in data[name].items():
            X[i, kidx[key]] = xyz
    if verbose:
        print('{0} structures, {1} positions ({2} skipped by --exclude)'.format(len(names), len(keys),
                                                                               len(files) - len(names)))
    return names, keys, X


def _write_points_tsv(path, points):
    # DEC2026: written to a temporary file and renamed, so that a run stopped while writing (cancelled, out of
    # time) never leaves a cut-short cache file that a later run would read as complete
    tmp = '{0}.{1}.tmp'.format(path, os.getpid())
    try:
        with open(tmp, 'w') as f:
            f.write('# kind\tchain\tseq\tins\tx\ty\tz\n')
            for (kind, ch, num, ins), xyz in sorted(points.items()):
                f.write('{0}\t{1}\t{2}\t{3}\t{4:.3f}\t{5:.3f}\t{6:.3f}\n'.format(kind, ch, num, ins, *xyz))
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def _read_points_tsv(path):
    points = {}
    with open(path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            t = line.rstrip('\n').split('\t')
            points[(t[0], t[1], int(t[2]), t[3])] = np.array([float(t[4]), float(t[5]), float(t[6])])
    return points


def position_sets(keys, X, occ_protein=0.80, occ_nucleic=0.50):
    """
    Defines the two position sets of the analysis.

    Parameters
    ----------
    keys : list of tuple
        Positions, as returned by load_bank_points.
    X : numpy.ndarray
        Coordinates, shape (structures, positions, 3).
    occ_protein, occ_nucleic : float, optional
        Fraction of structures a protein / nucleic position must be present in to enter the occupancy set.

    Returns
    -------
    occupancy : numpy.ndarray
        Number of structures with a point at each position.
    in_occupancy_set : numpy.ndarray of bool
        Positions used by the rigid-core analysis, which tolerates missing points.
    in_common_set : numpy.ndarray of bool
        Positions present in every structure, used by the PCA, which needs a complete matrix.
    """
    have = ~np.isnan(X[:, :, 0])
    ns = X.shape[0]
    occupancy = have.sum(0)
    threshold = np.array([occ_protein if k[0] == 'protein' else occ_nucleic for k in keys]) * ns
    return occupancy, occupancy >= threshold, occupancy == ns


def common_set_diagnostic(names, X):
    """
    For every structure, the number of positions that would join the common set if it were removed.

    A position joins when this structure is the only one without a point there. The structures at the top of the
    list are the ones that shrink the common set most (e.g. a mislabelled protein, or a very short construct).

    Returns
    -------
    list of tuple
        (structure, positions gained, positions it has), sorted by positions gained, largest first.
    """
    have = ~np.isnan(X[:, :, 0])
    missing = (~have).sum(0)
    only_missing_here = (~have) & (missing == 1)[None, :]
    gained = only_missing_here.sum(1)
    rows = [(names[i], int(gained[i]), int(have[i].sum())) for i in range(len(names))]
    return sorted(rows, key=lambda r: (-r[1], r[0]))


def common_set_outliers(names, X, frequent=0.90, flag_missing=0.50, steps=10, max_steps=200):
    """
    Structures that lack many of the positions nearly every other structure has, one after another.

    A position is 'shared' when at least `frequent` of the remaining structures have it. At each step the structure
    missing most shared positions is set aside, and the common set (positions present in every remaining structure)
    is recomputed. This finds short fragments, mislabelled proteins and empty files, also when several of them miss
    the same positions (so that leaving out any one of them alone would not grow the common set).

    Parameters
    ----------
    names : list of str
        Structures.
    X : numpy.ndarray
        Coordinates, shape (structures, positions, 3).
    frequent : float or numpy.ndarray, optional
        Fraction of the structures a position must be in to count as shared (one value, or one per position, e.g.
        the occupancy thresholds of position_sets).
    flag_missing : float, optional
        A structure missing at least this fraction of the shared positions is flagged: it is likely a fragment, an
        empty file or a different protein. Structures missing fewer (e.g. disordered loops of cryo-EM structures,
        or a domain that moved out of the model) are listed for information only.
    steps : int, optional
        Every flagged structure is listed (up to max_steps); after them, at most this many unflagged structures.
    max_steps : int, optional
        At most this many structures are listed in all.

    Returns
    -------
    list of tuple
        (step, structure, positions it has, shared positions it misses, common set after setting it aside, flagged).
        The flagged structures come first.
    """
    have = ~np.isnan(X[:, :, 0])
    alive = np.ones(len(names), bool)
    out = []
    unflagged = 0
    for step in range(1, max_steps + 1):
        if unflagged >= steps:
            break
        idx = np.flatnonzero(alive)
        if len(idx) < 3:
            break
        shared = have[idx].mean(0) >= frequent
        miss = ((~have[idx]) & shared[None, :]).sum(1)
        j = int(np.argmax(miss))
        if miss[j] == 0:
            break
        k = idx[j]
        alive[k] = False
        flagged = bool(miss[j] >= flag_missing * shared.sum())
        unflagged += not flagged
        out.append((step, names[k], int(have[k].sum()), int(miss[j]), int(have[alive].all(0).sum()), flagged))
    return out


def position_label(key):
    """Short label of a position for tables, with its bank number and insertion code: 'A 511' or 'A 511B'."""
    return '{0} {1}{2}'.format(key[1], key[2], '' if key[3] == '?' else key[3])


def segments(numbers, gap=3):
    """Compresses a list of residue numbers into ranges: [1, 2, 3, 7, 9, 10] -> '1-3, 7, 9-10'."""
    runs, cur = [], []
    for v in sorted(set(v for v in numbers if v is not None)):
        if cur and v - cur[-1] <= gap:
            cur.append(v)
        else:
            if cur:
                runs.append(cur)
            cur = [v]
    if cur:
        runs.append(cur)
    return ', '.join('{0}-{1}'.format(r[0], r[-1]) if len(r) > 1 else str(r[0]) for r in runs)
