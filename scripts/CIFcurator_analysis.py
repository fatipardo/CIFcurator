#!/usr/bin/env python
# coding: utf-8
#

r"""Analysis of a CIFcurator bank: dataset summary, rigid cores and PCA of the structural ensemble.

It runs without asking for input, and writes a PDF report and CSV tables to the output directory.

summary: overview of any bank (raw_bank, clean_bank, ..., resid_bank)
  - Takes the PDB or AlphaFold ID of every CIF file from its name, and gets the organism, resolution, year of
    deposition and method from the RCSB PDB Data API (an internet connection is needed the first time; the answers
    are cached in {outdir}/api_cache.json).
  - Assigns each structure to an evolutionary domain with the table shipped with CIFcurator
    (data/organism_domains.json). Add your own names with --domains my_domains.json. Organisms missing from the
    table are listed in unclassified_organisms.csv and their structures are labelled 'Not in table'.
  - Writes {name}_summary_report.pdf, {name}_metadata.csv and {name}_domains.csv.

common: structural analysis of a residue-standardized bank (the resid_bank of Step 4)
  - One point per residue (CA for protein, C1' for nucleic acids) of the chosen chains. Residues are matched
    across structures only through the CIFcurator residue renumbering (auth_seq_id + insertion code).
  - Rigid-core analysis: the common rigid core by iterative superposition, the standard deviation of
    every interatomic distance, and the rigid bodies (cliques of distances that hold in every structure).
  - PCA of the structures, either after superposition (--pca superpose; Cartesian coordinates, as for TIM) or of
    all pairwise distances (--pca distance; no superposition, better for proteins with several rigid bodies,
    as for Cas9). Clusters are found with DBSCAN on the first PCs.
  - Plots coloured by cluster and by origin (PDB or AlphaFold), and optionally by a column of your own table.
  - Writes report.pdf and CSV tables (positions, rigid core, PCA scores).

Examples:
  CIFcurator_analysis.py summary ./TIM/raw_bank ./TIM/SUMMARY
  CIFcurator_analysis.py common ./TIM/resid_bank ./TIM/ANALYSIS --pca superpose
  CIFcurator_analysis.py common ./CAS9/resid_bank ./CAS9/ANALYSIS --pca distance --exclude pdb_00008h4u
  CIFcurator_analysis.py common ./CAS9/resid_bank ./CAS9/ANALYSIS --pca distance \
      --labels ./CAS9/SUMMARY/CAS9_domains.csv --color-by Domain

Use 'CIFcurator_analysis.py summary -h' or 'CIFcurator_analysis.py common -h' for the options of each mode.
"""

import argparse, os, sys, datetime, re, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from CIFcurator import cifcurator_io, summaryutils, analysiscommonutils, rigidcoreutils, pcautils
from CIFcurator.analysisreportutils import Report


class Tee(object):
    """Writes everything printed to the screen also to a log file."""

    def __init__(self, path):
        self.file = open(path, 'w')
        self.stdout = sys.stdout

    def write(self, s):
        self.stdout.write(s)
        self.file.write(s)

    def flush(self):
        self.stdout.flush()
        self.file.flush()


def cifcurator_version():
    try:
        from importlib.metadata import version
        return version('CIFcurator')
    except Exception:
        return 'unknown'


KEEP_ON_OVERWRITE = ('info.txt', 'api_cache.json', 'points')   # caches reused by later runs (points are re-read if
                                                                 # their CIF file is newer)


EPS_ANGSTROM = 1.0        # DEC2026: default DBSCAN eps with --dbscan-scale angstrom (A)
EPS_STANDARDIZED = 1.2    # default eps of the PCA notebooks (--dbscan-scale standardized)
DBSCAN_SCALE_TEXT = {
    'superpose': 'Distances are in Angstrom: the RMSD between two structures along these PCs, so each PC counts as '
                 'much as the motion it describes.',
    'distance': 'Distances are in Angstrom: the root-mean-square change of the interatomic distances between two '
                'structures along these PCs, so each PC counts as much as the motion it describes.',
    'standardized': 'Every PC was scaled to unit variance first (--dbscan-scale standardized, as in the PCA '
                    'notebooks), so a PC with little variance counts as much as PC1, and eps has no unit.'}


def clique_size(scan_row):
    """DEC2026: largest clique of a cutoff_scan row; '>=' when the search stopped (a lower bound)."""
    return str(scan_row[3]) if scan_row[4] else '>={0}'.format(scan_row[3])


def eps_unit(args):
    """DEC2026: label of the DBSCAN distance (k-distance plot axis)."""
    if args.dbscan_scale == 'standardized':
        return 'standardized PCs'
    return 'RMSD along the PCs, A' if args.pca == 'superpose' else 'rms distance change along the PCs, A'


def eps_text(args):
    return '{0} A'.format(args.eps) if args.dbscan_scale == 'angstrom' else '{0} (standardized)'.format(args.eps)


def entries_in_outdir(path, outdir):
    """
    DEC2026: the top-level entries of outdir through which path is reached ('.' when path is outdir itself); empty when
    path is outside outdir. Both the path as given and its target are checked, so an input that is a symlink inside
    outdir (pointing elsewhere) and an input reached through a symlink to outdir are both found.
    """
    found = set()
    for p, o in ((os.path.abspath(path), os.path.abspath(outdir)), (os.path.realpath(path), os.path.realpath(outdir))):
        try:
            rel = os.path.relpath(p, o)
        except ValueError:          # another drive (Windows)
            continue
        first = rel.split(os.sep)[0]
        if first != os.pardir:
            found.add(first)
    return found


def check_bank_outside_outdir(bank, outdir):
    """
    DEC2026: stops when the input bank is the output directory or inside it, before anything is written or deleted.
    --overwrite empties the output directory, which would delete the bank (or the link to it) before it is read.
    """
    found = entries_in_outdir(bank, outdir)
    if found:
        sys.exit('ERROR: the bank {0} is {1} the output directory {2}; --overwrite would delete it. Choose an output '
                 'directory outside the bank (e.g. a sibling folder such as ANALYSIS).'.format(
                     bank, 'the same folder as' if os.curdir in found else 'inside', outdir))


def prepare_outdir(outdir, overwrite, keep=()):
    """
    Creates the output directory; refuses to write into one with results unless --overwrite is given.

    DEC2026: with --overwrite the results of the previous run are deleted first (except KEEP_ON_OVERWRITE), so no file
    of an earlier run (e.g. a plot or table that this run does not write) is left behind. Only a directory written by
    an earlier run of this script (it has run.log) is emptied, so a wrong output path cannot delete other files.
    keep: DEC2026: files to keep, e.g. the --cache, --labels, --domains or --exclude files when they are inside
    outdir (their top folder is kept if they are in one). None entries are ignored.
    """
    extra = ()
    for path in keep:
        if path:
            extra += tuple(sorted(entries_in_outdir(path, outdir) - {os.curdir} - set(extra)))
    if os.path.isdir(outdir):
        content = [f for f in os.listdir(outdir) if f not in KEEP_ON_OVERWRITE + extra + ('.DS_Store',)]
        if content and not overwrite:
            sys.exit('ERROR: {0} already has results ({1} ...). Use --overwrite to replace them, or choose another '
                     'output directory.'.format(outdir, ', '.join(sorted(content)[:3])))
        if content:
            if 'run.log' not in content:
                sys.exit('ERROR: {0} has files ({1} ...) but was not written by CIFcurator_analysis.py (no run.log), '
                         'so --overwrite will not delete them. Choose another output directory.'.format(
                             outdir, ', '.join(sorted(content)[:3])))
            for f in content:
                path = os.path.join(outdir, f)
                if os.path.isdir(path) and not os.path.islink(path):
                    shutil.rmtree(path)
                else:
                    os.remove(path)
            print('--overwrite: removed {0} files/folders of the previous run from {1}'.format(len(content), outdir))
    if not os.path.isdir(outdir):
        cifcurator_io.check_project(projdir=outdir)


def run_header(mode, input_dir):
    return ['Command: ' + ' '.join(sys.argv),
            'CIFcurator version: {0}'.format(cifcurator_version()),
            'Date: {0}'.format(datetime.datetime.now().strftime('%Y-%m-%d %H:%M')),
            # DEC2026: the paths as given, not absolute: on the CIFcurator server the absolute path holds the job
            # number, and the report may be shared
            'Input: {0}'.format(input_dir), '']


#################
# SUMMARY MODE  #
#################

def run_summary(args):
    check_bank_outside_outdir(args.bank_dir, args.outdir)
    prepare_outdir(args.outdir, args.overwrite, keep=(args.cache, args.domains))
    sys.stdout = Tee(os.path.join(args.outdir, 'run.log'))
    name = args.name or os.path.basename(os.path.normpath(os.path.dirname(os.path.abspath(args.bank_dir)))) or 'bank'
    cache = args.cache or os.path.join(args.outdir, 'api_cache.json')

    df = summaryutils.make_metadata_df(args.bank_dir, organism_name=args.organism_name, cache_file=cache,
                                       offline=args.offline)
    table = summaryutils.load_domain_table(args.domains)
    df, unclassified = summaryutils.classify_domains(df, table)

    df.to_csv(os.path.join(args.outdir, name + '_metadata.csv'), index=False)
    df[['FileName', 'PDBid', 'Organism', 'Domain', 'Source']].to_csv(
        os.path.join(args.outdir, name + '_domains.csv'), index=False)
    warnings = []
    if len(unclassified):
        unclassified.to_csv(os.path.join(args.outdir, 'unclassified_organisms.csv'), index=False)
        n_rows = int((df['Domain'] == summaryutils.NOT_IN_TABLE).sum())
        warnings.append('{0} organisms are not in the domain table; {1} structures are labelled \'{2}\'. They are '
                        'listed in unclassified_organisms.csv: add them to a table of your own and rerun with '
                        '--domains.'.format(len(unclassified), n_rows, summaryutils.NOT_IN_TABLE))
    missing = int((df['Organism'] == '').sum())
    if missing:
        warnings.append('{0} structures have no metadata (not found in the RCSB PDB, or not cached with '
                        '--offline).'.format(missing))
    for w in warnings:
        print('WARNING: ' + w)

    cross = pd.crosstab(df['Domain'], df['Source'], margins=True, margins_name='Total')
    print(cross)
    rep = Report(os.path.join(args.outdir, name + '_summary_report.pdf'), 'CIFcurator analysis: summary of ' + name)
    lines = run_header('summary', args.bank_dir) + [
        '## Dataset',
        '{0} structures: {1} from the PDB, {2} computed structure models (CSM, AlphaFold DB){3}.'.format(
            len(df), int((df['Source'] == 'PDB').sum()), int((df['Source'] == 'CSM').sum()),
            ', {0} other (named neither as a PDB entry nor as an AlphaFold DB model)'.format(
                int((df['Source'] == 'Other').sum())) if (df['Source'] == 'Other').any() else ''),
        '{0} PDB entries; {1} distinct organisms.'.format(df.loc[df['Source'] == 'PDB', 'PDBid'].nunique(),
                                                          df['Organism'].str.split('; ').explode().nunique()),
        'Metadata from the RCSB PDB Data API (cached in {0}).'.format(cache),
        'Domains from the table shipped with CIFcurator' + (' and {0}.'.format(args.domains) if args.domains else '.'),
        '', '## Files',
        name + '_metadata.csv : one row per structure (organism, resolution, year, method, domain)',
        name + '_domains.csv  : file name -> domain and source (can be used with common --labels)']
    if len(unclassified):
        lines.append('unclassified_organisms.csv : organisms missing from the domain table')
    rep.text_page('Run', lines, warnings=warnings)
    n_res = int((df['Resolution (Å)'] > 0).sum())
    fig, top = rep.section_page('Dataset summary', [
        'Resolution: resolution of the experimental structures with a resolution in the PDB ({0} of {1}); NMR '
        'structures, computed structure models (CSM) and structures not found in the PDB have none and are left '
        'out of this plot.'.format(n_res, len(df)),
        'Year: year of deposition in the PDB (or of the primary citation), PDB structures and CSMs stacked.',
        'Method: experimental method of each structure; AlphaFold DB models are CSM.',
        'Evolutionary domain: domain of the organisms of each structure (\'Mixed\': organisms from different '
        'domains; \'{0}\': an organism is missing from the domain table).'.format(summaryutils.NOT_IN_TABLE)])
    gs = fig.add_gridspec(2, 2, left=0.1, right=0.96, top=top - 0.035, bottom=0.09, hspace=0.42, wspace=0.3)
    summaryutils.summary_plots_pdbs(df, f=fig, gs=gs, fs=9)
    rep.save(fig)
    fig, top = rep.section_page('Organisms', [
        'Number of structures of the most frequent organisms. An entry with several organisms counts once for '
        'each of them; the full list is in {0}_metadata.csv.'.format(name)])
    summaryutils.organism_figure(df, ax=fig.add_axes([0.1, 0.5, 0.86, top - 0.04 - 0.5]))
    rep.save(fig)
    rep.table_page('Structures by evolutionary domain', ['Domain'] + list(cross.columns),
                   [[i] + list(r) for i, r in zip(cross.index, cross.values.tolist())],
                   note='\'Mixed\': the organisms of an entry belong to different domains. \'{0}\': at least one '
                        'organism of the entry is missing from the domain table.'.format(summaryutils.NOT_IN_TABLE))
    if len(unclassified):
        rep.table_page('Organisms missing from the domain table', list(unclassified.columns),
                       unclassified.values.tolist(), col_widths=[0.4, 0.1, 0.5])
    rep.close()


################
# COMMON MODE  #
################

def parse_fit(value):
    if value in ('core', 'all'):
        return value
    m = re.fullmatch(r'body:(\d+)', value)
    if m and int(m.group(1)) >= 1:
        return value
    raise argparse.ArgumentTypeError("expected core, all or body:N (e.g. body:1), got {0!r}".format(value))


def read_exclude(values):
    out = []
    for v in values or []:
        if os.path.isfile(v):
            with open(v) as f:
                out += [line.split()[0] for line in f if line.strip() and not line.startswith('#')]
        else:
            out += [x for x in v.split(',') if x]
    return [os.path.basename(x)[:-4] if x.endswith('.cif') else x for x in out]


def match_labels(names, path, column):
    """Reads --labels and returns the value of --color-by for each structure ('missing' if not found)."""
    tab = pd.read_csv(path)
    if column not in tab.columns:
        sys.exit('ERROR: column {0!r} is not in {1} (columns: {2})'.format(column, path, ', '.join(tab.columns)))
    key_col = 'FileName' if 'FileName' in tab.columns else tab.columns[0]

    def stem(x):
        return os.path.basename(str(x)).removesuffix('.cif')

    by_file = {stem(k): v for k, v in zip(tab[key_col], tab[column])}
    by_id = {}
    for k, v in zip(tab[key_col], tab[column]):
        by_id.setdefault(stem(k).split('+')[0], v)
    out = []
    for n in names:
        v = by_file.get(n, by_id.get(n.split('+')[0]))
        out.append('missing' if v is None or (isinstance(v, float) and np.isnan(v)) else str(v))
    return out


def table_rows(df, fmt='{0:.3g}'):
    return [[fmt.format(v) if isinstance(v, float) else str(v) for v in r] for r in df.itertuples(index=False)]


def chain_phrase(chains):
    """'chain A', or 'at least one of chains A, R, T'."""
    return 'chain ' + chains[0] if len(chains) == 1 else 'at least one of chains ' + ', '.join(chains)


def select_structures_with_chains(args, names, keys, X, chains):
    """
    Keeps only the structures that contain at least one chain of --chains (at least one residue in it), writes
    structures_used.csv (every structure read, used or not, with its residues per chain) and prints a summary.
    Returns names, keys, X restricted to those structures (positions seen only in the others are dropped) and the
    number of structures read.
    """
    have = ~np.isnan(X[:, :, 0])
    chain_of = np.array([k[1] for k in keys])
    per_chain = np.array([[int(have[i, chain_of == c].sum()) for c in chains] for i in range(len(names))]).reshape(
        len(names), len(chains))
    use = (per_chain > 0).any(1)
    table = pd.DataFrame({'structure': names, 'source': [analysiscommonutils.structure_source(n) for n in names],
                          'used': use.astype(int)})
    for c, col in zip(chains, per_chain.T):
        table['residues_chain_' + c] = col
    reason = 'no chain ' + chains[0] if len(chains) == 1 else 'none of chains ' + ', '.join(chains)
    table['reason_left_out'] = ['' if u else reason for u in use]
    table.to_csv(os.path.join(args.outdir, 'structures_used.csv'), index=False)
    n_read = len(names)
    print('{0} of {1} structures contain {2} and are used; {3} are left out (see structures_used.csv)'
          .format(int(use.sum()), n_read, chain_phrase(chains), int((~use).sum())))
    if use.sum() < 3:
        sys.exit('ERROR: only {0} structures contain {1}; at least 3 are needed. Check the chain IDs '
                 '(auth_asym_id) of the bank, and choose them with --chains.'.format(int(use.sum()),
                                                                                    chain_phrase(chains)))
    names = [n for n, u in zip(names, use) if u]
    X = X[use]
    keep = (~np.isnan(X[:, :, 0])).any(0)
    keys = [k for k, q in zip(keys, keep) if q]
    return names, keys, X[:, keep], n_read


def run_common(args):
    check_bank_outside_outdir(args.resid_bank, args.outdir)
    # DEC2026: input files inside outdir are not deleted by --overwrite (--exclude values that are files)
    prepare_outdir(args.outdir, args.overwrite,
                   keep=[args.labels] + [v for v in (args.exclude or []) if os.path.isfile(v)])
    sys.stdout = Tee(os.path.join(args.outdir, 'run.log'))
    chains = [c for c in args.chains.split(',') if c]
    warnings = []
    for sub in ('points', 'rigid_core', 'pca'):
        os.makedirs(os.path.join(args.outdir, sub), exist_ok=True)

    # --- Stage A: points
    print('--- Reading one point per residue (chains {0}) from {1}'.format(','.join(chains), args.resid_bank))
    names, keys, X = analysiscommonutils.load_bank_points(args.resid_bank, chains, exclude=read_exclude(args.exclude),
                                                          points_dir=os.path.join(args.outdir, 'points'))
    if len(names) < 3:
        sys.exit('ERROR: {0} structures read; at least 3 are needed'.format(len(names)))
    names, keys, X, n_read = select_structures_with_chains(args, names, keys, X, chains)
    kinds = [k[0] for k in keys]
    source = np.array([analysiscommonutils.structure_source(n) for n in names])
    numbers = [k[2] for k in keys]
    labels_pos = [analysiscommonutils.position_label(k) for k in keys]

    # --- Stage B: position sets and diagnostic
    occupancy, occ_set, common = analysiscommonutils.position_sets(keys, X, args.occ_protein, args.occ_nucleic)
    diag = analysiscommonutils.common_set_diagnostic(names, X)
    # a position is 'shared' when it is in the occupancy set (the same thresholds as the residue numbering of Step 4)
    greedy = analysiscommonutils.common_set_outliers(
        names, X, frequent=np.array([args.occ_protein if k[0] == 'protein' else args.occ_nucleic for k in keys]))
    print('positions: {0} in total, {1} in the occupancy set, {2} in the common set (present in every structure)'
          .format(len(keys), int(occ_set.sum()), int(common.sum())))
    pd.DataFrame(diag, columns=['structure', 'common_positions_gained_if_removed', 'positions_present']).to_csv(
        os.path.join(args.outdir, 'common_set_diagnostic.csv'), index=False)
    pd.DataFrame(greedy, columns=['step', 'structure', 'positions_present', 'shared_positions_missing',
                                  'common_set_after', 'flagged']).to_csv(os.path.join(args.outdir, 'common_set_outliers.csv'),
                                                              index=False)
    if len(names) < n_read:
        warnings.append('only {0} of the {1} structures read contain {2}; the analysis uses those {0} '
                        '(listed in structures_used.csv). Check that the chain IDs of the bank are the ones you '
                        'meant.'.format(len(names), n_read, chain_phrase(chains)))
    if diag and diag[0][1] >= max(5, 0.1 * common.sum()):
        warnings.append('leaving out {0} alone would grow the common set from {1} to {2} positions. Check that it '
                        'belongs in the bank (e.g. a different protein forced into the alignment); leave it out with '
                        '--exclude if not.'.format(diag[0][0], int(common.sum()), int(common.sum()) + diag[0][1]))
    flagged = [g for g in greedy if g[5]]
    if flagged:
        after = flagged[-1][4]
        if after > common.sum():
            effect = 'Setting them aside would grow the common set from {0} to {1} positions.'.format(
                int(common.sum()), after)
        else:
            effect = ('Setting them aside does not by itself grow the common set (still {0} positions): other '
                      'structures also miss some positions.'.format(int(common.sum())))
        warnings.append('{0} structures lack at least half of the positions of the occupancy set ({1}); '
                        'they may be fragments, empty files or a different protein. {2} Check them (table "Structures '
                        'that shrink the common set", common_set_outliers.csv) and leave them out with --exclude if '
                        'they do not belong in the bank.'.format(
                            len(flagged), ', '.join(g[1] for g in flagged[:4]) + (', ...' if len(flagged) > 4 else ''),
                            effect))

    # --- Stage C: rigid-core analysis
    # DEC2026: two independent parts. C1, the superposition core (seeded with protein positions, or nucleic-acid
    # positions for banks without enough protein), and C2, the distance statistics and rigid bodies, which need no
    # superposition: C2 runs even when C1 fails (e.g. an RNA-only bank), and is skipped for banks of fewer than
    # rigidcoreutils.MIN_PAIR_STRUCTURES structures, too few for a meaningful standard deviation.
    core_res, bodies, scan, separation = None, [], [], []
    bodies_stopped = False
    sd = None
    fitted_all = None
    occ_idx = np.flatnonzero(occ_set)
    Xo = X[:, occ_idx]
    if not args.skip_rigid and len(occ_idx) < rigidcoreutils.MIN_FIT:
        warnings.append('only {0} positions are in the occupancy set (present in at least {1:.0%} of the structures '
                        'for protein, {2:.0%} for nucleic acids), so the rigid-core analysis is skipped. Lower '
                        '--occ-protein / --occ-nucleic, or check that the chains carry the same residue numbering in '
                        'every structure.'.format(len(occ_idx), args.occ_protein, args.occ_nucleic))
    elif not args.skip_rigid:
        print()
        print('--- Rigid core by iterative superposition ({0} positions in the occupancy set)'.format(len(occ_idx)))
        try:
            core_res = rigidcoreutils.superposition_core(Xo, [kinds[j] for j in occ_idx],
                                                         np.ones(len(occ_idx), bool))
        except ValueError as err:
            warnings.append('superposition core skipped: {0}. The distance statistics and rigid bodies do not need '
                            'it.'.format(err))
        if core_res is not None:
            if core_res['final_cutoff'] is None:
                warnings.append('the superposition-core search stopped before its first cutoff ({0:g} A): a smaller '
                                'core would have fewer than {1} positions, so the seed core is kept.'.format(
                                    rigidcoreutils.LADDER[0], max(rigidcoreutils.MIN_CORE, rigidcoreutils.MIN_FIT)))
            fitted_all = np.full_like(X, np.nan)
            fitted_all[:, occ_idx] = core_res['fitted']
            np.save(os.path.join(args.outdir, 'rigid_core', 'fitted_coords.npy'), fitted_all)
            pd.DataFrame({'structure': names, 'source': source, 'core_points': core_res['n_core_points'],
                          'superposed': core_res['was_fitted'], 'core_rmsd_A': np.round(core_res['rmsd'], 3)}).to_csv(
                os.path.join(args.outdir, 'rigid_core', 'core_rmsd_by_structure.csv'), index=False)
            not_fit = int((~core_res['was_fitted']).sum())
            if not_fit:
                warnings.append('{0} structures have fewer than {1} core positions and could not be superposed in the '
                                'rigid-core analysis.'.format(not_fit, rigidcoreutils.MIN_FIT))

        if len(names) < rigidcoreutils.MIN_PAIR_STRUCTURES:
            warnings.append('only {0} structures: the rigid bodies come from the standard deviation of every '
                            'interatomic distance, which needs at least {1} structures, so the distance statistics '
                            'and the rigid-body search are skipped (this is not a finding of no rigid bodies). The '
                            'superposition core and the PCA are not affected.'.format(
                                len(names), rigidcoreutils.MIN_PAIR_STRUCTURES))
        else:
            print()
            print('--- Standard deviation of every interatomic distance')
            cnt, mean, sd = rigidcoreutils.pair_distance_stats(Xo)
            np.save(os.path.join(args.outdir, 'rigid_core', 'pair_sd.npy'), sd.astype(np.float32))
            print('--- Largest rigid clique at each cutoff')
            scan = rigidcoreutils.cutoff_scan(sd, cap=args.clique_cap)
            for row in scan:
                print('  stdev < {0:.2f} A: {1} rigid pairs, largest clique {2}'.format(row[0], row[1],
                                                                                        clique_size(row)))
            if not all(row[4] for row in scan):
                # DEC2026: the search for a clique larger than the greedy one reached --clique-cap at some cutoffs
                warnings.append('at some cutoffs of the rigid-clique scan the search reached its limit (--clique-cap '
                                '{0}), so the largest clique shown there (>=) is the largest found, not proven to be '
                                'the largest. The rigid bodies are not affected.'.format(args.clique_cap))
            print('--- Rigid bodies (stdev < {0:.1f} A)'.format(args.rigid_cutoff))
            # DEC2026: a very large or noisy bank can make the clique search too long; the run then goes on without
            # rigid bodies (the rigid core and the PCA are still reported)
            try:
                bodies = rigidcoreutils.rigid_bodies(sd, cutoff=args.rigid_cutoff, cap=args.clique_cap)
            except rigidcoreutils.CliqueSearchTooLarge as err:
                bodies, bodies_stopped = [], True
                warnings.append('the search for rigid bodies was stopped: {0} (--clique-cap). The rigid core and the '
                                'PCA are not affected. Rerun with a smaller --rigid-cutoff (e.g. {1:g}; for a Cas9-size '
                                'bank 0.6 was needed), which leaves fewer rigid pairs, or a larger --clique-cap '
                                '(slower). The page "Largest rigid clique at each cutoff" helps to choose.'.format(
                                    err, args.rigid_cutoff / 2))
            separation = rigidcoreutils.body_separation(sd, bodies)
            if len(bodies) >= 2:
                shared = sorted(set(bodies[0]['largest']) & set(bodies[1]['largest']))
                print('the largest cliques of bodies 1 and 2 share {0} positions: {1}'.format(
                    len(shared), analysiscommonutils.segments([numbers[occ_idx[i]] for i in shared]) or 'none'))
            pd.DataFrame(scan, columns=['sd_cutoff_A', 'rigid_pairs', 'density', 'largest_clique', 'exact']).to_csv(
                os.path.join(args.outdir, 'rigid_core', 'cutoff_scan.csv'), index=False)
            brows = []
            for b, body in enumerate(bodies):
                for i in body['members']:
                    j = occ_idx[i]
                    brows.append((b + 1, keys[j][1], keys[j][2], keys[j][3],
                                  body['clique_count'][i], body['n_cliques'], int(i in body['largest'])))
            pd.DataFrame(brows, columns=['body', 'chain', 'bank_resnum', 'ins', 'n_cliques_containing',
                                         'n_cliques_in_body', 'in_largest_clique']).to_csv(
                os.path.join(args.outdir, 'rigid_core', 'bodies.csv'), index=False)

    # positions table
    spread = np.full(len(keys), np.nan)
    in_core = np.zeros(len(keys), bool)
    body_col = [''] * len(keys)
    if core_res is not None:
        spread[occ_idx] = core_res['spread']
        in_core[occ_idx] = core_res['core']
    for b, body in enumerate(bodies):
        for i in body['members']:
            tag = '{0}{1}'.format(b + 1, '*' if i in body['largest'] else '')
            body_col[occ_idx[i]] = (body_col[occ_idx[i]] + ',' if body_col[occ_idx[i]] else '') + tag
    pd.DataFrame({'kind': kinds, 'chain': [k[1] for k in keys], 'bank_resnum': [k[2] for k in keys],
                  'ins': [k[3] for k in keys],
                  'occupancy': occupancy, 'in_occupancy_set': occ_set.astype(int), 'in_common_set': common.astype(int),
                  'spread_A': np.round(spread, 3), 'in_rigid_core': in_core.astype(int),
                  'rigid_bodies': body_col}).to_csv(os.path.join(args.outdir, 'positions.csv'), index=False)

    # --- Stage D: PCA
    print()
    print('--- PCA ({0}) on the {1} common positions'.format(args.pca, int(common.sum())))
    pca = None
    if common.sum() < 3:
        enough = [g for g in greedy if g[4] >= 3]
        hint = (' Leaving out the first {0} structures of that table (common_set_outliers.csv) would give {1} common '
                'positions.'.format(enough[0][0], enough[0][4]) if enough else '')
        warnings.append('only {0} positions are present in every structure, so the PCA is skipped. Check the chains, '
                        'or leave out the structures listed in "Structures that shrink the common set" with '
                        '--exclude.{1}'.format(int(common.sum()), hint))
    else:
        pca = compute_pca(args, names, X, common, source, labels_pos, core_res, bodies, occ_idx, fitted_all, warnings)
    write_common_report(args, chains, names, keys, kinds, source, numbers, occupancy, occ_set, common, occ_idx, diag,
                        greedy, core_res, sd, scan, bodies, separation, pca, warnings, n_read, bodies_stopped)


NOISE_WARN = 0.10      # warn when DBSCAN leaves at least this fraction of the structures as noise


def compute_pca(args, names, X, common, source, labels_pos, core_res, bodies, occ_idx, fitted_all, warnings):
    """PCA of the common positions (Stage D); writes the pca/ tables and returns what the report needs."""
    use = np.ones(len(names), bool)
    fit = args.fit
    if args.pca == 'superpose':
        if fit == 'core' and core_res is None:
            print('the rigid-core frame is not available (--skip-rigid, or the rigid-core analysis was skipped), '
                  '--fit all is used')
            fit = 'all'
        if fit == 'core':
            C, use = pcautils.frame_from_core(X, fitted_all, common)
            if (~use).any():
                warnings.append('{0} structures could not be placed in the rigid-core frame and are left out of the '
                                'PCA.'.format(int((~use).sum())))
        elif fit == 'all':
            C = pcautils.iterative_fit(X[:, common], np.ones(int(common.sum()), bool))
        else:
            b = int(fit.split(':')[1])
            if b > len(bodies):
                sys.exit('ERROR: --fit {0}, but only {1} rigid bodies were found'.format(fit, len(bodies)))
            body_pos = set(occ_idx[i] for i in bodies[b - 1]['largest'])
            mask = np.array([j in body_pos for j in np.flatnonzero(common)])
            if mask.sum() < 3:
                sys.exit('ERROR: rigid body {0} has only {1} common positions, too few to superpose on'.format(
                    b, int(mask.sum())))
            if mask.sum() < 10:
                warnings.append('the fit on rigid body {0} uses only {1} common positions.'.format(b, int(mask.sum())))
            C = pcautils.iterative_fit(X[:, common], mask)
        if len(bodies) >= 2 and not fit.startswith('body'):
            warnings.append('the rigid-core analysis found {0} rigid bodies. A Cartesian PCA then depends on the '
                            'superposition frame; consider --fit body:1 or --pca distance.'.format(len(bodies)))
        C = C[use]
        feats = C.reshape(len(C), -1)
        feature_names = ['{0}_{1}'.format(labels_pos[j].replace(' ', ''), ax) for j in np.flatnonzero(common)
                         for ax in 'xyz']
    else:
        C = X[:, common]
        feats, (pi, pj) = pcautils.distance_features(C, max_pairs=args.max_pairs)
        cidx = np.flatnonzero(common)
        feature_names = ['{0}-{1}'.format(labels_pos[cidx[a]].replace(' ', ''), labels_pos[cidx[b]].replace(' ', ''))
                         for a, b in zip(pi, pj)]
    # DEC2026: at least 3 structures and 2 features are needed for 2 PCs (the report plots PC1 against PC2)
    if feats.shape[0] < 3 or feats.shape[1] < 2:
        warnings.append('PCA skipped: {0} structures and {1} features are left ({2}); at least 3 structures and 2 '
                        'features are needed.'.format(feats.shape[0], feats.shape[1],
                                                      'core-frame filtering' if feats.shape[0] < 3 else '--max-pairs'))
        return None
    scores, explained, loadings = pcautils.pca_svd(feats)
    npc = min(args.n_pcs, scores.shape[1])
    # DEC2026: DBSCAN on the PCs in Angstrom (see pcautils.dbscan_clusters): the scores divided by sqrt(positions)
    # (superpose: RMSD) or by sqrt(pairs) (distance: rms change of the interatomic distances)
    norm = np.sqrt(feats.shape[1] / 3.0) if args.pca == 'superpose' else np.sqrt(feats.shape[1])
    clusters, X_scaled = pcautils.dbscan_clusters(scores[:, :npc], eps=args.eps, min_samples=args.min_samples,
                                                  scale=args.dbscan_scale, norm=norm)
    kdist = os.path.join(args.outdir, 'pca', 'k_distance.png')
    fig = pcautils.plot_k_distance(X_scaled, min(len(X_scaled) - 1, max(1, args.min_samples - 1)), args.eps,
                                   unit=eps_unit(args))
    fig.savefig(kdist, dpi=150)
    plt.close(fig)
    n_noise = int((clusters == -1).sum())
    if n_noise >= NOISE_WARN * len(clusters):
        warnings.append('DBSCAN left {0} of {1} structures ({2:.0%}) as noise (cluster -1). eps {3} may be too small '
                        'for this bank: check the k-distance plot {4} (a good eps sits near the elbow of the curve) '
                        'and rerun with another --eps.'.format(n_noise, len(clusters), n_noise / len(clusters),
                                                                eps_text(args), kdist))
    used_names = [n for n, u in zip(names, use) if u]
    used_source = source[use]
    print('explained variance: ' + ', '.join('PC{0} {1:.1f}%'.format(k + 1, 100 * e) for k, e in
                                              enumerate(explained[:5])))
    print('DBSCAN: {0} clusters, {1} noise structures'.format(len(set(clusters) - {-1}), int((clusters == -1).sum())))

    extra = None
    if args.labels:
        if not args.color_by:
            sys.exit('ERROR: --labels needs --color-by COLUMN')
        extra = np.array(match_labels(used_names, args.labels, args.color_by))
        nmiss = int((extra == 'missing').sum())
        if nmiss:
            warnings.append('{0} structures are not in {1}; they are labelled \'missing\'.'.format(nmiss, args.labels))

    sc = pd.DataFrame({'structure': used_names, 'source': used_source, 'cluster': clusters})
    if extra is not None:
        # DEC2026: a --color-by column named like a column of this table (e.g. 'cluster') gets a prefix instead of
        # replacing it
        col = args.color_by
        if col in sc.columns or col in ['PC{0}'.format(k + 1) for k in range(min(10, scores.shape[1]))]:
            col = 'labels_' + col
        sc[col] = extra
    for k in range(min(10, scores.shape[1])):
        sc['PC{0}'.format(k + 1)] = np.round(scores[:, k], 4)
    sc.to_csv(os.path.join(args.outdir, 'pca', 'pca_scores.csv'), index=False)
    pd.DataFrame({'PC': np.arange(1, len(explained) + 1), 'explained_variance': explained}).head(20).to_csv(
        os.path.join(args.outdir, 'pca', 'explained_variance.csv'), index=False)
    ld = pd.DataFrame(loadings[:npc].T, columns=['PC{0}'.format(k + 1) for k in range(npc)])
    ld.insert(0, 'feature', feature_names)
    ld.to_csv(os.path.join(args.outdir, 'pca', 'loadings.csv'), index=False)
    return {'fit': fit, 'scores': scores, 'explained': explained, 'npc': npc, 'clusters': clusters,
            'n_used': len(used_names), 'source': used_source, 'extra': extra, 'n_features': feats.shape[1]}


def write_common_report(args, chains, names, keys, kinds, source, numbers, occupancy, occ_set, common, occ_idx, diag,
                        greedy, core_res, sd, scan, bodies, separation, pca, warnings, n_read, bodies_stopped=False):
    """PDF report of common mode."""
    for w in warnings:
        print('WARNING: ' + w)
    rep = Report(os.path.join(args.outdir, 'report.pdf'), 'CIFcurator analysis: common')
    n_af, n_pdb, n_other = [int((source == s).sum()) for s in ('AlphaFold', 'PDB', 'Other')]
    lines = run_header('common', args.resid_bank) + [
        '## Structures and positions',
        '{0} structures analysed: {1} PDB, {2} AlphaFold{3}.'.format(
            len(names), n_pdb, n_af, ', {0} other (named neither as a PDB entry nor as an AlphaFold DB model)'.format(
                n_other) if n_other else ''),
        'Chains: {0}. One point per residue: CA (protein), C1\' (nucleic acid).'.format(', '.join(chains)),
        'Only structures with at least one chain of --chains are analysed: {0} of the {1} structures read ({2} left '
        'out). '
        'All structures read, used or not (with the reason), are listed in {3}.'.format(
            len(names), n_read, n_read - len(names), os.path.join(args.outdir, 'structures_used.csv')),
        'Positions: {0} in total; {1} in the occupancy set (protein >= {2:.0%}, nucleic >= {3:.0%} of the '
        'structures); {4} in the common set (present in every structure).'.format(
            len(keys), int(occ_set.sum()), args.occ_protein, args.occ_nucleic, int(common.sum())),
        '',
        '## Residue correspondence',
        'Residues are matched across structures only through the CIFcurator residue renumbering (Step 4): a position '
        'is defined by a chain name, a bank residue number, and an insertion code. No alignment is done here. '
        'Residue numbers in tables and figures are bank numbers (auth_seq_id of the resid_bank files).',
        '']
    lines += ['## Files',
              'structures_used.csv, positions.csv, common_set_diagnostic.csv, common_set_outliers.csv, rigid_core/ '
              '(core_rmsd_by_structure.csv, bodies.csv, cutoff_scan.csv, pair_sd.npy, fitted_coords.npy), pca/ '
              '(pca_scores.csv, explained_variance.csv, loadings.csv, k_distance.png), points/, run.log']
    rep.text_page('Run', lines, warnings=warnings)
    rep.table_page('Structures that shrink the common set', ['step', 'structure', 'occupancy-set positions missing',
                                                             'common set after', 'flagged'],
                   [[r[0], r[1], r[3], r[4], 'yes' if r[5] else ''] for r in greedy] or
                   [['-', 'none found', '-', int(common.sum()), '']],
                   note='The common set (positions present in every structure, used by the PCA) has {0} positions. '
                        'Each row sets aside one more structure: the one missing most positions of the occupancy set '
                        '(protein positions in at least {1:.0%} of the structures, nucleic in {2:.0%}; the same '
                        'thresholds as the residue numbering). Common set after: its size once this structure and '
                        'those above it are set aside. Flagged: missing at least half of the occupancy set (a '
                        'fragment, an empty file or a different protein?); the others usually just have disordered '
                        'or unmodelled regions. Nothing is removed automatically: use --exclude.'.format(
                            int(common.sum()), args.occ_protein, args.occ_nucleic),
                   col_widths=[0.07, 0.38, 0.25, 0.18, 0.1])

    # --- Rigid core section: title, summary and results above the spread profile
    # DEC2026: the superposition core (core_res) and the distance statistics / rigid bodies (sd) are independent;
    # the section shows whichever was computed
    if core_res is not None or sd is not None:
        sec = ['What it shows: the residues whose positions are the same in every structure, and the parts of the '
               'molecule that move as one piece. All structures are superposed onto their mean using only the core '
               '(seeded with the protein positions, or the nucleic-acid positions when there are fewer than {3} '
               'protein positions); residues that spread more than a cutoff are dropped, and the cutoff is lowered '
               'step by step from {0:g} A to {1:g} A, so the core shrinks onto what holds still. Then, without any '
               'superposition, the standard deviation of every interatomic distance over the structures shows which '
               'residues keep their distances: groups of residues whose distances all vary by less than {2:.1f} A '
               'are rigid bodies.'.format(rigidcoreutils.LADDER[0], rigidcoreutils.LADDER[-1], args.rigid_cutoff,
                                          rigidcoreutils.MIN_FIT),
               '',
               '## Results']
        if core_res is not None:
            cut = core_res['final_cutoff']
            sec.append('Superposition core: {0} {1}-seeded positions; {2} of {3} structures superposed; core RMSD '
                       'median {4:.2f} A (range {5:.2f}-{6:.2f} A).'.format(
                           int(core_res['core'].sum()), core_res['seed_kind'], int(core_res['was_fitted'].sum()),
                           len(names), np.nanmedian(core_res['rmsd']), np.nanmin(core_res['rmsd']),
                           np.nanmax(core_res['rmsd'])))
            if core_res['stopped_early']:
                sec.append('The core search stopped {0}: a smaller cutoff would have left fewer than {1} positions, so '
                           'the core may hold residues spreading more than {2:g} A.'.format(
                               'at {0:g} A'.format(cut) if cut is not None else
                               'before its first cutoff ({0:g} A)'.format(rigidcoreutils.LADDER[0]),
                               max(rigidcoreutils.MIN_CORE, rigidcoreutils.MIN_FIT), rigidcoreutils.LADDER[-1]))
        else:
            sec.append('Superposition core: not computed (see the warnings on the first page).')
        if sd is None:
            sec.append('Rigid bodies: not computed (see the warnings on the first page).')
        elif bodies_stopped:
            sec.append('Rigid bodies at stdev < {0:.1f} A: search stopped (see the warnings on the first page).'.format(
                args.rigid_cutoff))
        else:
            sec.append('Rigid bodies at stdev < {0:.1f} A: {1}.'.format(args.rigid_cutoff, len(bodies)))
        for b, body in enumerate(bodies):
            sec.append('  body {0}: largest clique {1} positions ({2}); {3} positions in any of its {4} cliques'.format(
                b + 1, len(body['largest']),
                analysiscommonutils.segments([numbers[occ_idx[i]] for i in body['largest']]),
                len(body['members']), body['n_cliques']))
        if len(bodies) >= 2:
            shared = sorted(set(bodies[0]['largest']) & set(bodies[1]['largest']))
            sec.append('  bodies 1 and 2 share {0} positions: {1}'.format(
                len(shared), analysiscommonutils.segments([numbers[occ_idx[i]] for i in shared]) or 'none'))
        for lab, med, p90 in separation:
            if np.isnan(med):        # DEC2026: no structure has both positions of any pair
                sec.append('  stdev of distances {0}: not available (no pair observed)'.format(lab))
            else:
                sec.append('  stdev of distances {0}: median {1:.2f} A, 90th percentile {2:.2f} A'.format(
                    lab, med, p90))
        if core_res is not None:
            cut = core_res['final_cutoff']
            sec += ['', 'Below: the spread of each residue about the mean after the superposition. Orange points are '
                        'the residues of the rigid core' +
                        ('; the dashed line is the {0:g} A cutoff, the last step reached by the core search, so core '
                         'residues lie below it.'.format(cut) if cut is not None else '.')]
        fig, top = rep.section_page('Rigid core', sec)
        if core_res is not None:
            chain_of = [keys[j][1] for j in occ_idx]
            nch = len(dict.fromkeys(chain_of))
            gs = fig.add_gridspec(nch, 1, left=0.1, right=0.95, top=top - 0.03,
                                  bottom=max(0.08, top - 0.03 - 0.3 * nch), hspace=0.7)
            rigidcoreutils.plot_spread_profile([numbers[j] for j in occ_idx], core_res['spread'], core_res['core'],
                                               chain_of, axes=[fig.add_subplot(gs[k, 0]) for k in range(nch)],
                                               cutoff=core_res['final_cutoff'])
        rep.save(fig)
        if sd is not None:
            rep.table_page('Largest rigid clique at each cutoff', ['stdev cutoff (A)', 'rigid pairs', 'density',
                                                                   'largest clique'],
                           [['{0:.2f}'.format(r[0]), r[1], '{0:.3f}'.format(r[2]), clique_size(r)] for r in scan])
            nprot = sum(1 for j in occ_idx if kinds[j] == 'protein')
            rep.figure(rigidcoreutils.plot_pair_sd_matrix(sd, list(range(len(occ_idx))), bodies, protein_count=nprot))

    # --- PCA section: title, summary and results above the plots by cluster and by origin
    if pca is None:
        rep.close()
        return
    nc = int(common.sum())
    if args.pca == 'superpose':
        what = 'x, y, z of the {0} common positions'.format(nc)
        how = ('the x, y, z coordinates of its {0} common positions (present in every structure), after '
               'superposition ({1})'.format(nc, {'core': 'onto the rigid core', 'all': 'onto all common positions'}
                                            .get(pca['fit'], 'onto the largest clique of rigid ' +
                                                 pca['fit'].replace(':', ' '))))
    else:
        how = 'the distances between every pair of its {0} common positions (present in every structure); no ' \
              'superposition is needed'.format(nc)
        if pca['n_features'] < nc * (nc - 1) // 2:
            what = 'a random subset of the {0} pairwise distances between the {1} common positions, ' \
                   '--max-pairs'.format(nc * (nc - 1) // 2, nc)
        else:
            what = 'pairwise distances between the {0} common positions'.format(nc)
    scores, explained, npc, clusters = pca['scores'], pca['explained'], pca['npc'], pca['clusters']
    used_source, extra = pca['source'], pca['extra']
    sec = ['What it shows: the main ways in which the structures differ. Each structure is described by ' + how +
           '. The PCA finds the directions of largest variation (PC1, PC2, ...), and DBSCAN groups the structures '
           'that lie close together on PC1-{0} (eps {1}, min_samples {2}); cluster -1 is noise. '.format(
               npc, eps_text(args), args.min_samples) + DBSCAN_SCALE_TEXT[args.pca if args.dbscan_scale == 'angstrom'
                                                                         else 'standardized'],
           '',
           '## Results',
           '--pca {0}{1}; {2} structures; {3} features ({4}).'.format(
               args.pca, ' (--fit {0})'.format(pca['fit']) if args.pca == 'superpose' else '', pca['n_used'],
               pca['n_features'], what),
           'Explained variance: ' + ', '.join('PC{0} {1:.1f}%'.format(k + 1, 100 * e)
                                              for k, e in enumerate(explained[:5])) + '.',
           'DBSCAN: {0} clusters, {1} noise.'.format(len(set(clusters) - {-1}), int((clusters == -1).sum())),
           '',
           'Below: the structures on each pair of PCs, coloured by DBSCAN cluster (top) and by origin (bottom).']
    fig, top = rep.section_page('PCA', sec)
    npairs = npc * (npc - 1) // 2
    gs = fig.add_gridspec(2, npairs, left=0.08, right=0.8, top=top - 0.03, bottom=max(0.06, top - 0.5),
                          hspace=0.45, wspace=0.45)
    style = dict(n_pcs=npc, s=14, label_size=7.5, title_size=9, legend_ax=-1)
    pcautils.plot_pca_pairwise_projections_by_cluster(scores, clusters, explained,
                                                      axes=[fig.add_subplot(gs[0, k]) for k in range(npairs)],
                                                      **style)
    pcautils.plot_pca_pairwise_projections_by_source(scores, used_source, explained,
                                                     axes=[fig.add_subplot(gs[1, k]) for k in range(npairs)], **style)
    for ax in fig.axes:
        ax.tick_params(labelsize=6.5)
        leg = ax.get_legend()
        if leg is not None:
            plt.setp(leg.get_texts(), fontsize=7)
            plt.setp(leg.get_title(), fontsize=7.5)
    rep.save(fig)
    if extra is not None:
        plot = (pcautils.plot_pca_pairwise_projections_by_domain if 'domain' in args.color_by.lower() else
                pcautils.plot_pca_pairwise_projections_by_cluster)
        fig = plot(scores, extra, explained, n_pcs=npc, legend_ax=-1, legend_title=args.color_by,
                   figsize=(5 * npairs + 3, 4.5))
        fig.suptitle('PCA ({0}), coloured by {1}'.format(args.pca, args.color_by), fontsize=16, x=0.01, ha='left')
        fig.tight_layout()
        rep.figure(fig)
    ct = pd.crosstab(pd.Series(clusters, name='cluster'), pd.Series(used_source, name='source'), margins=True)
    rep.table_page('Clusters by origin', ['cluster'] + [str(c) for c in ct.columns],
                   [[i] + list(r) for i, r in zip(ct.index, ct.values.tolist())], note='Cluster -1 is noise.')
    if extra is not None:
        ct = pd.crosstab(pd.Series(clusters, name='cluster'), pd.Series(extra, name=args.color_by), margins=True)
        rep.table_page('Clusters by ' + args.color_by, ['cluster'] + [str(c) for c in ct.columns],
                       [[i] + list(r) for i, r in zip(ct.index, ct.values.tolist())])
    rep.close()


########################
# READ INPUT ARGUMENTS #
########################
parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                 epilog=__doc__.split('\n\n', 1)[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
sub = parser.add_subparsers(dest='mode', metavar='{summary,common}')
sub.required = True

p_sum = sub.add_parser('summary', help='Overview of a bank: organisms, domains, resolution, year, method',
                       description='Overview of a bank: organism, evolutionary domain, resolution, year of deposition '
                                   'and method of every structure, from the RCSB PDB Data API.',
                       formatter_class=argparse.ArgumentDefaultsHelpFormatter)
p_sum.add_argument('bank_dir', help='Directory with the CIF files (any CIFcurator bank)')
p_sum.add_argument('outdir', help='Output directory for the report and tables')
p_sum.add_argument('--domains', metavar='FILE', default=None,
                   help='Your own organism -> domain table (JSON, same format as data/organism_domains.json), '
                        'merged on top of the built-in one')
p_sum.add_argument('--cache', metavar='FILE', default=None,
                   help='Cache of the RCSB API answers (default: {outdir}/api_cache.json)')
p_sum.add_argument('--offline', action='store_true', help='Do not query the RCSB API; use only the cache')
p_sum.add_argument('--organism-name', choices=['short', 'full'], default='short',
                   help="'short': first two words of the organism names (needed for the domain table)")
p_sum.add_argument('--name', default=None, help='Prefix of the output files (default: the project directory name)')
p_sum.add_argument('--overwrite', action='store_true', help='Replace the results already in the output directory')

class _HelpFormatter(argparse.RawDescriptionHelpFormatter, argparse.ArgumentDefaultsHelpFormatter):
    """DEC2026: shows the defaults and keeps the line breaks of the epilog."""


# DEC2026: guidance on --rigid-cutoff and --clique-cap, shown at the end of 'common -h'
RIGID_HELP = r"""Rigid bodies (--rigid-cutoff, --clique-cap):
  A pair of residues is 'rigid' when the standard deviation of its distance over all structures is below
  --rigid-cutoff (A). A rigid body is a group of residues whose pairs are all rigid (a clique). Finding the
  cliques takes longer the more rigid pairs there are, and the number of rigid pairs grows quickly with the
  cutoff and with the size of the protein. The search stops after --clique-cap steps; the run then goes on
  without rigid bodies (the rigid core, the cutoff scan and the PCA are not affected) and the report shows a
  warning.

  Choosing the cutoff:
    - 2.0 A (default) works for small and medium proteins (TIM, ~250 residues: a few seconds).
    - Large proteins with many structures (Cas9, ~1100 residues) can reach the limit at 2.0 A. Rerun with a
      smaller cutoff. A smaller cutoff gives smaller, stricter rigid bodies. For a real Cas9 bank (121
      structures) every cutoff from 0.75 to 2.0 A still reached the limit; 0.6 A gave 3 rigid bodies and
      0.5 A gave 1 (under 10 s each).
    - The page 'Largest rigid clique at each cutoff' of the report (cutoff_scan.csv) shows how the largest
      rigid group grows with the cutoff; a cutoff just past the jump in that curve is a good choice.
    - --clique-cap N lets the search run longer (time grows roughly in proportion to N); use it when you want
      to keep a larger cutoff.
    - --skip-rigid skips the rigid-body analysis and runs only the PCA.
    - Banks of fewer than 10 structures get the superposition core but no rigid bodies (too few structures
      for the standard deviation of a distance).

  Example (large protein):
    CIFcurator_analysis.py common ./CAS9/resid_bank ./CAS9/ANALYSIS --pca distance --rigid-cutoff 0.6
"""

p_com = sub.add_parser('common', help='Rigid cores and PCA of a residue-standardized bank (resid_bank)',
                       description="Rigid-core analysis and PCA of a residue-standardized bank, with one "
                                   "point per residue (CA, C1'). Residues are matched through the CIFcurator "
                                   "renumbering only.",
                       epilog=RIGID_HELP, formatter_class=_HelpFormatter)
p_com.add_argument('resid_bank', help='The resid_bank of Step 4 (CIFcurator_ResidueStandardization.py)')
p_com.add_argument('outdir', help='Output directory for the report and tables')
p_com.add_argument('--pca', choices=['superpose', 'distance'], required=True,
                   help='superpose: Cartesian PCA after superposition; distance: PCA of all pairwise distances '
                        '(no superposition)')
p_com.add_argument('--fit', type=parse_fit, default='core', metavar='{core,all,body:N}',
                   help='Superposition for --pca superpose: rigid core (core), all common positions (all), or the '
                        'largest clique of rigid body N (body:N)')
p_com.add_argument('--chains', default='A',
                   help='Chains to analyse, comma-separated (e.g. A or A,R,T). Structures with at least one of them '
                        'are analysed')
p_com.add_argument('--exclude', nargs='+', metavar='ID|FILE', default=None,
                   help='Structures to leave out: file stems or IDs (pdb_00008h4u, 8h4u), comma-separated or in a '
                        'text file (one per line)')
p_com.add_argument('--occ-protein', type=float, default=0.80, metavar='F',
                   help='Fraction of structures a protein position must be in to enter the rigid-core analysis')
p_com.add_argument('--occ-nucleic', type=float, default=0.50, metavar='F',
                   help='Fraction of structures a nucleic position must be in to enter the rigid-core analysis')
p_com.add_argument('--rigid-cutoff', type=float, default=2.0, metavar='A',
                   help='A residue pair is rigid when the standard deviation of its distance is below this (A). '
                        'For large proteins (e.g. Cas9) the rigid-body search may stop; a much smaller cutoff '
                        '(0.6 for Cas9) is then needed, see "Rigid bodies" below')
p_com.add_argument('--skip-rigid', action='store_true', help='Run only the PCA')
p_com.add_argument('--clique-cap', type=int, default=rigidcoreutils.CLIQUE_CAP, metavar='N',
                   help='Steps of the rigid-body search before it stops (the run then goes on without rigid bodies). '
                        'Larger = slower; see "Rigid bodies" below')
p_com.add_argument('--eps', type=float, default=None,
                   help='DBSCAN eps: the distance within which two structures are neighbours. In Angstrom (default '
                        '{0}) with --dbscan-scale angstrom; default {1} with --dbscan-scale standardized'.format(
                            EPS_ANGSTROM, EPS_STANDARDIZED))
p_com.add_argument('--dbscan-scale', choices=['angstrom', 'standardized'], default='angstrom',
                   help='angstrom: cluster on the PCs in Angstrom, each PC weighted by its variance (RMSD with '
                        '--pca superpose, rms change of the interatomic distances with --pca distance). '
                        'standardized: every PC scaled to unit variance first, as in the PCA notebooks')
p_com.add_argument('--min-samples', type=int, default=2, help='DBSCAN min_samples')
p_com.add_argument('--n-pcs', type=int, default=3, metavar='N', help='PCs used for clustering and plotted')
p_com.add_argument('--labels', metavar='CSV', default=None,
                   help='Table with extra labels, e.g. the {name}_domains.csv of summary mode; rows are matched by '
                        'the FileName column (or the first column)')
p_com.add_argument('--color-by', metavar='COLUMN', default=None, help='Column of --labels used to colour the PCA')
p_com.add_argument('--max-pairs', type=int, default=300000, metavar='N',
                   help='--pca distance: at most N pairwise distances (a random subset beyond that)')
p_com.add_argument('--overwrite', action='store_true', help='Replace the results already in the output directory')

args = parser.parse_args()
if args.mode == 'common':
    if args.pca == 'distance' and args.fit != 'core':
        print('--fit is ignored with --pca distance (no superposition is needed)')
    if not 0 < args.occ_protein <= 1 or not 0 < args.occ_nucleic <= 1:
        parser.error('--occ-protein and --occ-nucleic must be between 0 and 1')
    if args.n_pcs < 2:
        parser.error('--n-pcs must be at least 2')
    if args.eps is None:
        args.eps = EPS_ANGSTROM if args.dbscan_scale == 'angstrom' else EPS_STANDARDIZED
    if args.eps <= 0:
        parser.error('--eps must be positive')
    if args.color_by and not args.labels:
        parser.error('--color-by needs --labels')
    for path in [args.resid_bank] + ([args.labels] if args.labels else []):
        if not os.path.exists(path):
            parser.error('{0} does not exist'.format(path))
    run_common(args)
else:
    if not os.path.isdir(args.bank_dir):
        parser.error('{0} is not a directory'.format(args.bank_dir))
    if args.domains and not os.path.exists(args.domains):
        parser.error('{0} does not exist'.format(args.domains))
    run_summary(args)
