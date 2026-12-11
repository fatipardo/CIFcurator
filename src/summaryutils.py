from __future__ import print_function
from __future__ import division
import os
import glob
import json
import asyncio
import inspect
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from CIFcurator.analysiscommonutils import structure_source

# NOV2026: dataset summary of CIFcurator_analysis.py (summary mode). Same information and plots as
# Notebooks/Analysis.SummaryPDBDataset_RCSBAPI.ipynb (organism, resolution, year and method from the RCSB PDB Data
# API), plus the evolutionary domain of each structure and computed structure models (AlphaFold DB).

NOT_IN_TABLE = 'Not in table'
DOMAIN_TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'organism_domains.json')
SOURCE_COLORS = {'PDB': '#eb6834', 'CSM': '#2a78d6', 'Other': '#8a8984'}   # DEC2026: Other = neither PDB nor AlphaFold DB


def pdbid_from_filename(cif_name):
    """
    Returns the PDB ID from a CIF file name.

    Assembly files are named PDBID+NN.cif (pdb_00001aw1+01.cif), full entries PDBID.cif (pdb_00001aw1.cif).
    Legacy names (1aw1+01.cif) and AlphaFold DB models (AF-P60174-F1+01.cif) are also accepted.

    Parameters
    ----------
    cif_name : str
        The name of the CIF file.

    Returns
    -------
    str
        The PDB ID, e.g. 'pdb_00001aw1' or 'AF-P60174-F1'.
    """
    pdb_id = os.path.basename(cif_name.strip())
    if pdb_id.endswith('.cif'):
        pdb_id = pdb_id[:-4]
    return pdb_id.split('+')[0]


def legacy_pdbid(pdb_id):
    """
    Returns the ID used by the RCSB PDB Data API: the four-character PDB ID in upper case ('pdb_00001aw1' -> '1AW1').

    Extended IDs that do not start with 'pdb_0000' have no legacy form and are returned in upper case.
    AlphaFold DB models (AF-P60174-F1) are known to the RCSB API as AF_AFP60174F1.
    """
    if pdb_id.upper().startswith('AF-'):
        return 'AF_' + pdb_id.upper().replace('-', '')
    if pdb_id.lower().startswith('pdb_0000'):
        return pdb_id[-4:].upper()
    return pdb_id.upper()


def get_method(pdb_id, entry):
    """
    Returns the method used to determine a structure.

    AlphaFold models have no experimental method in the RCSB API, so they are labeled 'CSM'
    (computed structure model).
    """
    if pdb_id.upper().startswith('AF-'):
        return 'CSM'
    exptl = (entry or {}).get('exptl') or []
    return exptl[0]['method'] if exptl else ''


def query_rcsb(pdb_ids, cache_file=None, offline=False, batch_size=100):
    """
    Retrieves the summary information of a list of entries from the RCSB PDB Data API.

    Answers are kept in `cache_file` (JSON), so a second run only asks for the entries it has not seen, and works
    without an internet connection when every entry is cached.

    Parameters
    ----------
    pdb_ids : list of str
        IDs in the form used by the API (see legacy_pdbid).
    cache_file : str, optional
        JSON file with the answers of earlier runs; it is updated.
    offline : bool, optional
        If True, the API is not queried; entries missing from the cache are returned as missing.
    batch_size : int, optional
        Number of entries requested per query.

    Returns
    -------
    dict
        The data returned for each entry, keyed by the upper case ID. Entries the API does not know are absent.
    """
    cache = {}
    if cache_file and os.path.exists(cache_file):
        with open(cache_file) as f:
            cache = json.load(f)
    todo = [p for p in pdb_ids if p not in cache]
    if todo and offline:
        print('WARNING: {0} entries are not in the cache and --offline is set; they will have no metadata'.format(
            len(todo)))
        todo = []
    if todo:
        from rcsbapi.data import DataQuery
        print('Querying the RCSB PDB Data API for {0} entries ({1} already cached) ...'.format(
            len(todo), len(pdb_ids) - len(todo)))
        for start in range(0, len(todo), batch_size):
            batch = todo[start:start + batch_size]
            query = DataQuery(input_type='entries', input_ids=batch,
                              return_data_list=['exptl.method',
                                                'rcsb_entry_info.resolution_combined',
                                                'rcsb_accession_info.deposit_date',
                                                'rcsb_primary_citation.year',
                                                'polymer_entities.rcsb_entity_source_organism.scientific_name'])
            result = query.exec()
            if inspect.iscoroutine(result):     # newer rcsb-api versions may run the query asynchronously
                result = asyncio.run(result)
            found = set()
            for entry in (result.get('data') or {}).get('entries') or []:
                if entry is not None:
                    cache[entry['rcsb_id'].upper()] = entry
                    found.add(entry['rcsb_id'].upper())
            # DEC2026: a failed answer (errors, or no data) does not mean the entries are unknown: they are not cached
            # as None, so the next run asks for them again
            if result.get('errors') or result.get('data') is None:
                missing = [p for p in batch if p not in found]
                print('WARNING: the RCSB PDB Data API returned an error for a batch of {0} entries ({1}); {2} of them '
                      'have no metadata in this run and will be asked again next time'.format(
                          len(batch), str(result.get('errors') or 'no data')[:200], len(missing)))
                continue
            for p in batch:                       # remember entries the API does not know, so they are not re-asked
                if p not in found:
                    cache[p] = None
        if cache_file:
            with open(cache_file, 'w') as f:
                json.dump(cache, f)
    return {p: cache[p] for p in pdb_ids if cache.get(p) is not None}


def format_organisms(entry, organism_name='short'):
    """
    Returns the organisms of the polymer entities of an entry, in upper case and separated by '; '.

    With organism_name='short' only the first two words of each name are kept.
    """
    organisms = set()
    for entity in entry.get('polymer_entities') or []:
        for source in entity.get('rcsb_entity_source_organism') or []:
            name = source.get('scientific_name')
            if not name:
                continue
            if organism_name == 'short':
                name = ' '.join(name.split()[:2])
            organisms.add(name.upper())
    return '; '.join(sorted(organisms))


def csm_organism_from_cif(cif_file, organism_name='short'):
    """
    Reads the organism of a computed structure model from its CIF file (_ma_target_ref_db_details), for models the
    RCSB API does not return. Returns an empty string if it is not there (e.g. after cleaning).
    """
    try:
        d = MMCIF2Dict(cif_file)
    except Exception:
        return ''
    names = d.get('_ma_target_ref_db_details.organism_scientific') or []
    names = [names] if isinstance(names, str) else names
    out = set()
    for name in names:
        if name in ('?', '.'):
            continue
        if organism_name == 'short':
            name = ' '.join(name.split()[:2])
        out.add(name.upper())
    return '; '.join(sorted(out))


def make_metadata_df(bank_dir, organism_name='short', cache_file=None, offline=False, verbose=True):
    """
    Creates a DataFrame with the organism, resolution, year and method of every CIF file of a bank.

    There is one row per CIF file, so an entry with several assemblies appears once per assembly.

    Parameters
    ----------
    bank_dir : str
        Directory with the CIF files (any CIFcurator bank: raw_bank, clean_bank, ..., resid_bank).
    organism_name : str, optional
        'short' for the first two words of the organism names, 'full' for the full names.
    cache_file : str, optional
        Cache of the API answers (see query_rcsb).
    offline : bool, optional
        Use only the cache.

    Returns
    -------
    pandas.DataFrame
        Columns 'FileName', 'PDBid', 'Organism', 'Resolution (Å)' (0 if not found, e.g. NMR or CSM), 'Year'
        (deposition, or primary citation, year), 'Method' ('CSM' for AlphaFold models), 'Source' ('PDB', 'CSM', or 'Other' for files
        whose name is neither a PDB ID nor an AlphaFold DB ID).
    """
    files = sorted(glob.glob(os.path.join(bank_dir, '*.cif')))
    if not files:
        raise FileNotFoundError('No CIF files found in {0}'.format(bank_dir))
    pdb_ids = [pdbid_from_filename(f) for f in files]
    entries = query_rcsb(sorted(set(legacy_pdbid(p) for p in pdb_ids)), cache_file=cache_file, offline=offline)

    rows = []
    for path, pdb_id in zip(files, pdb_ids):
        entry = entries.get(legacy_pdbid(pdb_id))
        method = get_method(pdb_id, entry)
        if entry is None:
            organism = csm_organism_from_cif(path, organism_name) if method == 'CSM' else ''
            if not organism:
                print('WARNING: {0} was not found in the RCSB PDB'.format(pdb_id))
            rows.append([os.path.basename(path), pdb_id, organism, 0.0, None, method])
            continue
        organism = format_organisms(entry, organism_name)
        if not organism and method == 'CSM':
            organism = csm_organism_from_cif(path, organism_name)
        resolution = (entry.get('rcsb_entry_info') or {}).get('resolution_combined')
        resolution = float(resolution[0]) if resolution else 0.0
        deposit_date = (entry.get('rcsb_accession_info') or {}).get('deposit_date')
        citation_year = (entry.get('rcsb_primary_citation') or {}).get('year')
        if deposit_date:
            year = int(deposit_date[0:4])
        elif citation_year:
            year = int(citation_year)
        else:
            year = None
        rows.append([os.path.basename(path), pdb_id, organism, resolution, year, method])

    df = pd.DataFrame(rows, columns=['FileName', 'PDBid', 'Organism', 'Resolution (Å)', 'Year', 'Method'])
    df['Year'] = df['Year'].astype('Int64')
    # DEC2026: files named neither as PDB entries nor as AlphaFold DB models (e.g. a model added by hand) are 'Other'
    df['Source'] = ['CSM' if m == 'CSM' else ('PDB' if structure_source(f) == 'PDB' else 'Other')
                    for f, m in zip(df['FileName'], df['Method'])]
    if verbose:
        n_other = int((df['Source'] == 'Other').sum())
        print('{0} structures: {1} PDB, {2} CSM{3}'.format(len(df), int((df['Source'] == 'PDB').sum()),
                                                          int((df['Source'] == 'CSM').sum()),
                                                          ', {0} other'.format(n_other) if n_other else ''))
    return df


def load_domain_table(extra_file=None):
    """
    Reads the organism -> evolutionary domain table shipped with CIFcurator (data/organism_domains.json), and merges
    the user's own table on top of it.

    Both files map a domain to a list of organism names ('short' names, upper case), e.g.
    {"Prokaryote": ["ESCHERICHIA COLI"], "Virus": ["ESCHERICHIA PHAGE"]}. Keys starting with '_' are comments.
    A name in the user's table replaces its domain in the built-in one.

    Returns
    -------
    dict
        Organism name -> domain.
    """
    table = {}
    for path in [DOMAIN_TABLE] + ([extra_file] if extra_file else []):
        with open(path) as f:
            groups = json.load(f)
        for domain, names in groups.items():
            if domain.startswith('_'):
                continue
            for name in names:
                table[name.strip().upper()] = domain
    return table


def get_domain(organism, table):
    """
    Returns the evolutionary domain of the 'Organism' value of a row.

    A row with several organisms ('A; B') returns their shared domain, or 'Mixed' if they belong to different
    domains. If any organism is missing from the table, the row is 'Not in table' (never 'Mixed' or a guess), so an
    incomplete table cannot pass for a real classification.
    """
    names = [n.strip() for n in organism.split(';') if n.strip()]
    if not names:
        return NOT_IN_TABLE
    domains = set()
    for name in names:
        if name not in table:
            return NOT_IN_TABLE
        domains.add(table[name])
    return domains.pop() if len(domains) == 1 else 'Mixed'


def classify_domains(df, table):
    """
    Adds a 'Domain' column to the metadata DataFrame and lists the organisms missing from the table.

    Returns
    -------
    df : pandas.DataFrame
        The DataFrame with the 'Domain' column.
    unclassified : pandas.DataFrame
        One row per organism name missing from the table: 'Organism', 'Entries', 'Examples' (up to five IDs).
    """
    df = df.copy()
    df['Domain'] = df['Organism'].apply(lambda o: get_domain(o, table))
    missing = {}
    for pdb_id, organism in zip(df['PDBid'], df['Organism']):
        names = [n.strip() for n in organism.split(';') if n.strip()] or ['(no organism)']
        for name in names:
            if name not in table:
                missing.setdefault(name, []).append(pdb_id)
    rows = [(name, len(set(ids)), ', '.join(sorted(set(ids))[:5])) for name, ids in missing.items()]
    unclassified = pd.DataFrame(sorted(rows, key=lambda r: (-r[1], r[0])), columns=['Organism', 'Entries', 'Examples'])
    return df, unclassified


def summary_plots_pdbs(df, f=None, gs=None, fs=40):
    """
     Generates the summary plots (resolution, year, method and evolutionary domain) of a DataFrame made by
     make_metadata_df and classify_domains (Analysis.SummaryPDB_CSMDataset_RCSBAPI.ipynb).

     NEW: returns the figure instead of saving it, so the script can add it to the report PDF. The plots can be
     drawn in a 2 x 2 gridspec of an existing figure (f, gs, with a smaller fs), e.g. an A4 page of the report.
     Each plot has a title, and rotated tick labels are anchored under their ticks.

     Parameters
     ----------
     df : (pandas.DataFrame)
         Dataframe containing summarized information on the PDB dataset
     f, gs : matplotlib Figure and GridSpec (2 x 2), optional
         Where to draw the plots; by default a new 32 x 48 inch figure.
     fs : float, optional
         Font size of the tick labels and axis labels (titles: fs + 4).

     Returns
     ----------
     matplotlib.figure.Figure
    """
    if f is None:
        f = plt.figure(figsize = (32, 48))
        gs = f.add_gridspec(2, 2)
    plt.figure(f.number)  # NEW: the plt.* calls below act on this figure
    pad = fs * 0.6        # NEW: space between tick labels and axis labels

    # Structures are split into PDB (experimental) and CSM in the year and domain plots, with PDB at the bottom
    # DEC2026: the Source column of make_metadata_df ('Other' too, when present)
    if 'Source' not in df.columns:
        df = df.assign(Source = df['Method'].eq('CSM').map({True: 'CSM', False: 'PDB'}))
    source_colors = {s: c for s, c in SOURCE_COLORS.items() if s in ('PDB', 'CSM') or (df['Source'] == s).any()}

    #PLOT RESOLUTION
    ax = f.add_subplot(gs[0, 0])
    #sns.boxplot(df['Resolution']).set(title="Resolution (Å)")
    #sns.boxplot(df[df['Resolution'].str.match('N/A')==False]['Resolution'])#.set(title="Resolution (Å)")
    # DEC2026: structures without a resolution (stored as 0: NMR, computed models, not found) are left out of this plot
    res = pd.to_numeric(df['Resolution (Å)'], errors = 'coerce')
    res = res[res > 0]
    n_without = len(df) - len(res)
    if len(res):
        sns.histplot(res, ax = ax) #.set(title="Resolution (Å)")
    else:
        ax.text(0.5, 0.5, 'No resolution information', ha = 'center', va = 'center', fontsize = fs, transform = ax.transAxes)
        ax.set_xticks([])
        ax.set_yticks([])
    if n_without:
        ax.text(0.98, 0.97, '{0} without resolution\n(NMR, computed models) not shown'.format(n_without), ha = 'right',
                va = 'top', fontsize = fs * 0.6, transform = ax.transAxes)
    plt.yticks(fontsize = fs)
    plt.xticks(fontsize = fs)
    #plt.title('Resolution (Å)', fontsize=fs)
    ax.xaxis.label.set_size(fs)
    ax.yaxis.label.set_size(fs)
    ax.set_title('Resolution (Å)', loc='left', fontsize=fs + 4, pad=fs)  # NEW


    #PLOT YEAR
    ax = f.add_subplot(gs[0, 1])
    sort_df = df.dropna(subset = ['Year']).sort_values(by = "Year", ascending = True)
    if sort_df.empty:
        # DEC2026: no structure has a year (e.g. --offline without a cache, or none found in the RCSB PDB);
        # seaborn cannot draw an empty stacked histogram
        ax.text(0.5, 0.5, 'No year information\n(no metadata found)', ha = 'center', va = 'center',
                fontsize = fs, transform = ax.transAxes)
        ax.set_xticks([])
        ax.set_yticks([])
    else:
        plot = sns.histplot(data = sort_df, x = 'Year', hue = 'Source', hue_order = list(source_colors), palette = source_colors,
                            multiple = 'stack', edgecolor = 'white', alpha = 1, ax = ax)#.set(title="Year of Publication")
        sns.move_legend(ax, 'upper left', fontsize = fs * 0.75, title = None)
        xtick_labels = plot.get_xticklabels()
        plt.setp(xtick_labels, rotation = 30, ha = "right", rotation_mode = "anchor")#, fontsize = 'x-small')
    plt.yticks(fontsize = fs)
    plt.xticks(fontsize = fs)
    ax.xaxis.label.set_size(fs)
    ax.yaxis.label.set_size(fs)
    ax.set_title('Year of deposition', loc='left', fontsize=fs + 4, pad=fs)  # NEW
    
    #PLOT METHOD
    ax = f.add_subplot(gs[1, 0])
    df = df.assign(Method = df['Method'].replace('', 'Not found'))  # NEW: label structures with no method
    method_counts = df['Method'].value_counts()

    # Only one unique method
    if len(method_counts) == 1:
        
        plot = sns.barplot(x = method_counts.index, y = method_counts.values, ax=ax)
        plt.xticks(rotation = 0, ha = 'center')
        # Font size customize
        plt.yticks(fontsize = fs)
        plt.xticks(fontsize = fs * 0.75)  # Adjusted font size for x-axis ticks
        ax.xaxis.label.set_size(fs)
        ax.yaxis.label.set_size(fs)
   
    # Multiple methods
    else:
        plot = sns.histplot(df['Method'])
        xtick_loc = plot.get_xticks()
        xtick_labels = plot.get_xticklabels()
        plt.setp(xtick_labels, rotation=30, ha="right", rotation_mode="anchor")
        # Font size customize
        plt.yticks(fontsize = fs)
        plt.xticks(fontsize = fs * 0.75)
        ax.xaxis.label.set_size(fs)
        ax.yaxis.label.set_size(fs)
    ax.set_title('Method', loc='left', fontsize=fs + 4, pad=fs)  # NEW

    #PLOT EVOLUTIONARY DOMAIN
    ax = f.add_subplot(gs[1, 1])
    # Stacked bars: structures from the PDB (experimental) at the bottom, CSMs on top
    counts = pd.crosstab(df['Domain'], df['Source']).reindex(columns = list(source_colors), fill_value = 0)
    bottom = None
    for s, col in source_colors.items():   # DEC2026: one stack per source (PDB, CSM, and Other if present)
        ax.bar(counts.index, counts[s], bottom = bottom, color = col, edgecolor = 'white', linewidth = 2, label = s)
        bottom = counts[s] if bottom is None else bottom + counts[s]
    ax.set_xlabel('Evolutionary Domain')
    ax.set_ylabel('Count')
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[::-1], labels[::-1], fontsize = fs * 0.75, loc = 'upper left') # same order as the stacks
    plot = ax

        # Get x-axis tick locations and labels

    xtick_loc = plot.get_xticks()
    xtick_labels = plot.get_xticklabels()

        # Set the x-axis ticks

    plt.setp(xtick_labels, rotation = 30, ha = "right", rotation_mode = "anchor", fontsize = fs * 0.75)


    plt.subplots_adjust(bottom = 0.4)
    plt.yticks(fontsize = fs)
    ax.xaxis.label.set_size(fs)
    ax.yaxis.label.set_size(fs)
    ax.set_title('Evolutionary domain', loc='left', fontsize=fs + 4, pad=fs)  # NEW

    # NEW: axis labels at the same distance from every plot, and lined up across the plots of a row or column
    for a in f.axes[-4:]:
        a.xaxis.labelpad = pad
        a.yaxis.labelpad = pad
    f.align_labels(f.axes[-4:])


    #print("x-axis tick locations: " + str(xtick_loc))


    return f


def organism_figure(df, top=30, ax=None):
    """
    Bar plot of the most frequent organisms (each organism of a multi-organism entry counted once).
    Drawn in `ax` if given (e.g. on a page of the report), else in a new figure. Returns the figure.
    """
    names = df['Organism'].str.split('; ').explode().replace('', '(no organism)')
    counts = names.value_counts().head(top)
    if ax is None:
        fig, ax = plt.subplots(figsize=(14, 7))
    fig = ax.figure
    ax.bar(counts.index, counts.values, color='#52514e', edgecolor='white')
    ax.set_title('Most frequent organisms (top {0} of {1})'.format(len(counts), names.nunique()), loc='left',
                 fontsize=11, pad=10)
    ax.set_ylabel('Structures', fontsize=9, labelpad=8)
    ax.tick_params(axis='y', labelsize=8)
    plt.setp(ax.get_xticklabels(), rotation=60, ha='right', rotation_mode='anchor', fontsize=7.5)
    ax.grid(axis='y', alpha=0.3)
    ax.set_axisbelow(True)
    return fig
