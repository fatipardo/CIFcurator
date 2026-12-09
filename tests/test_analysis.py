"""
Unit tests for CIFcurator_analysis.py and its modules (NOV2026). Offline, fast, no MUSCLE needed.

The structures are synthetic: a two-domain protein whose second domain swings about a hinge, written as small
CIFcurator-style mmCIF files.

Run from the repository root:
    python -m unittest tests.test_analysis -v
"""
import contextlib
import importlib.util
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _support  # noqa: E402  (makes CIFcurator importable from src/)

from CIFcurator import analysiscommonutils, pcautils, rigidcoreutils, summaryutils  # noqa: E402

HAVE_NETWORKX = importlib.util.find_spec('networkx') is not None


def setUpModule():
    _support.quiet_known_warnings()


def quiet():
    """Silence the library's progress printing."""
    return contextlib.redirect_stdout(io.StringIO())


ATOM_COLUMNS = ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id',
                'label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy',
                'B_iso_or_equiv', 'auth_seq_id', 'auth_comp_id', 'auth_asym_id', 'auth_atom_id',
                'pdbx_PDB_model_num']


def make_cif(name, atoms, entity_poly=(('1', 'polypeptide(L)'),)):
    """
    A minimal CIFcurator-style mmCIF file.

    atoms: list of (group, atom, altloc, comp, entity, chain, seq, ins, x, y, z, occupancy).
    entity_poly: (entity id, type) of the polymer entities; None leaves _entity_poly out (as in 2025 banks).
    """
    lines = ['data_{0}'.format(name), '#']
    if entity_poly:
        lines += ['loop_', '_entity_poly.entity_id', '_entity_poly.type']
        lines += ['{0} {1}'.format(e, t) for e, t in entity_poly] + ['#']
    lines += ['loop_'] + ['_atom_site.' + c for c in ATOM_COLUMNS]
    for k, (group, atom, alt, comp, ent, ch, seq, ins, x, y, z, occ) in enumerate(atoms):
        quoted = '"{0}"'.format(atom)
        lines.append('{0} {1} C {2} {3} {4} {5} {6} {7} {8} {9:.3f} {10:.3f} {11:.3f} {12:.2f} 20.00 {7} {4} {5} {2} 1'
                     .format(group, k + 1, quoted, alt, comp, ch, ent, seq, ins, x, y, z, occ))
    return '\n'.join(lines + ['#', ''])


def rotation(axis, angle):
    axis = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


def two_domain_coords(n_struct=30, n_res=120, hinge=60, seed=0):
    """
    CA coordinates of a two-domain protein: residues 1..hinge form domain 1, the rest domain 2, which is rotated by
    0 or 50 degrees about the hinge (two states). Every structure gets a random overall rotation and translation.
    """
    rng = np.random.default_rng(seed)
    t = np.arange(n_res)
    base = np.stack([8 * np.cos(t / 6.0), 8 * np.sin(t / 6.0), 1.5 * t], 1)
    out = []
    for i in range(n_struct):
        x = base.copy()
        angle = np.radians(50.0) if i % 2 else 0.0
        R = rotation([1, 0.3, 0], angle)
        pivot = x[hinge - 1]
        x[hinge:] = (x[hinge:] - pivot) @ R.T + pivot
        x += rng.normal(0, 0.15, x.shape)
        G = rotation(rng.normal(size=3), rng.uniform(0, np.pi))
        out.append(x @ G.T + rng.normal(0, 20, 3))
    return np.array(out)


def write_bank(directory, coords, names=None, drop=None, chain_of=None):
    """Writes one CIF per structure (chain A, CA atoms); drop maps a structure index to residue numbers to leave out;
    chain_of maps a structure index to another chain ID."""
    os.makedirs(directory, exist_ok=True)
    names = names or ['pdb_0000{0:04d}+01'.format(i) for i in range(len(coords))]
    drop = drop or {}
    chain_of = chain_of or {}
    for i, (name, x) in enumerate(zip(names, coords)):
        atoms = [('ATOM', 'CA', '.', 'ALA', '1', chain_of.get(i, 'A'), r + 1, '?', *x[r], 1.0)
                 for r in range(len(x)) if r + 1 not in drop.get(i, ())]
        with open(os.path.join(directory, name + '.cif'), 'w') as f:
            f.write(make_cif(name, atoms))
    return names


class TempDirTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='cifc_analysis_')
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def write(self, relpath, text):
        path = os.path.join(self.tmp, relpath)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'w') as f:
            f.write(text)
        return path


class TestReadPoints(TempDirTestCase):
    def test_polymer_atoms_altlocs_and_modified_residues(self):
        atoms = [
            ('ATOM', 'N', '.', 'GLY', '1', 'A', 1, '?', 0, 0, 0, 1.0),
            ('ATOM', 'CA', '.', 'GLY', '1', 'A', 1, '?', 1, 0, 0, 1.0),
            ('ATOM', 'CA', 'A', 'SER', '1', 'A', 2, '?', 2, 0, 0, 0.40),     # lower occupancy
            ('ATOM', 'CA', 'B', 'SER', '1', 'A', 2, '?', 2, 5, 0, 0.60),     # kept
            ('HETATM', 'CA', '.', 'MSE', '1', 'A', 3, '?', 3, 0, 0, 1.0),   # modified residue in the polymer: kept
            ('ATOM', 'CA', '.', 'LYS', '1', 'A', 3, 'A', 4, 0, 0, 1.0),     # insertion code
            ('HETATM', 'CA', '.', 'CA', '3', 'A', 101, '?', 9, 9, 9, 1.0),  # calcium ion: not a polymer, skipped
            ('ATOM', "C1'", '.', 'G', '2', 'R', 1, '?', 5, 0, 0, 1.0),
            ('ATOM', 'CA', '.', 'ALA', '1', 'B', 1, '?', 6, 0, 0, 1.0),     # chain not asked for
        ]
        path = self.write('x.cif', make_cif('x', atoms, entity_poly=(('1', 'polypeptide(L)'),
                                                                     ('2', 'polyribonucleotide'))))
        p = analysiscommonutils.read_points(path, ['A', 'R'])
        self.assertEqual(sorted(p), [('nucleic', 'R', 1, '?'), ('protein', 'A', 1, '?'), ('protein', 'A', 2, '?'),
                                     ('protein', 'A', 3, '?'), ('protein', 'A', 3, 'A')])
        np.testing.assert_allclose(p[('protein', 'A', 2, '?')], [2, 5, 0])

    def test_banks_without_entity_poly_use_the_backbone(self):
        atoms = [('ATOM', a, '.', 'GLY', '1', 'A', 1, '?', i, 0, 0, 1.0) for i, a in enumerate(['N', 'CA', 'C'])]
        atoms += [('HETATM', 'CA', '.', 'CA', '3', 'A', 101, '?', 9, 9, 9, 1.0)]       # calcium: no backbone
        path = self.write('old.cif', make_cif('old', atoms, entity_poly=None))
        self.assertEqual(list(analysiscommonutils.read_points(path, ['A'])), [('protein', 'A', 1, '?')])

    def test_structure_source(self):
        self.assertEqual(analysiscommonutils.structure_source('AF-P60174-F1+01.cif'), 'AlphaFold')
        self.assertEqual(analysiscommonutils.structure_source('pdb_00001aw1+01'), 'PDB')
        self.assertEqual(analysiscommonutils.structure_source('1aw1+00.cif'), 'PDB')
        self.assertEqual(analysiscommonutils.structure_source('my_model.cif'), 'Other')


class TestPositionSets(TempDirTestCase):
    def setUp(self):
        super().setUp()
        coords = two_domain_coords(n_struct=12)
        # structure 3 is a fragment (residues 1-10 only); structure 5 lacks residues 100-109
        self.names = write_bank(os.path.join(self.tmp, 'bank'), coords,
                                drop={3: range(11, 121), 5: range(100, 110)})
        with quiet():
            self.names, self.keys, self.X = analysiscommonutils.load_bank_points(os.path.join(self.tmp, 'bank'), ['A'])

    def test_sets(self):
        occ, occ_set, common = analysiscommonutils.position_sets(self.keys, self.X)
        self.assertEqual(int(common.sum()), 10)                  # the fragment limits the common set
        self.assertEqual(int(occ_set.sum()), 120)                # 11/12 structures have every residue

    def test_outliers_flag_the_fragment(self):
        out = analysiscommonutils.common_set_outliers(self.names, self.X)
        self.assertEqual(out[0][1], self.names[3])
        self.assertTrue(out[0][5])                               # flagged
        self.assertEqual(out[0][4], 110)                         # common set without it: 120 - residues 100-109
        self.assertFalse(any(r[5] for r in out[1:]))             # the structure with a gap is not flagged

    def test_every_fragment_is_listed(self):
        # 14 fragments (more than the 10 unflagged rows) and 30 structures with a different one-residue gap each:
        # every fragment is listed, and setting them aside alone leaves the common set empty
        X = np.ones((200, 100, 3))
        X[:14, 10:] = np.nan
        for i in range(30):
            X[14 + i, i] = np.nan
        names = ['s{0:03d}'.format(i) for i in range(200)]
        out = analysiscommonutils.common_set_outliers(names, X)
        flagged = [r for r in out if r[5]]
        self.assertEqual(sorted(r[1] for r in flagged), names[:14])
        self.assertEqual(flagged[-1][4], 70)
        self.assertEqual(len(out) - len(flagged), 10)
        X[14:44, 50] = np.nan            # now the gappy structures share a gap at 50 too: still listed after
        out = analysiscommonutils.common_set_outliers(names, X)
        self.assertEqual(sorted(r[1] for r in out if r[5]), names[:14])

    def test_single_removal_diagnostic(self):
        diag = analysiscommonutils.common_set_diagnostic(self.names, self.X)
        self.assertEqual(diag[0][:2], (self.names[3], 100))      # residues 11-99 and 110-120

    def test_points_are_cached(self):
        pdir = os.path.join(self.tmp, 'points')
        os.makedirs(pdir)
        with quiet():
            a = analysiscommonutils.load_bank_points(os.path.join(self.tmp, 'bank'), ['A'], points_dir=pdir)
            b = analysiscommonutils.load_bank_points(os.path.join(self.tmp, 'bank'), ['A'], points_dir=pdir)
        self.assertEqual(len(os.listdir(pdir)), 12)
        np.testing.assert_allclose(a[2], b[2], atol=1e-3, equal_nan=True)

    def test_exclude(self):
        with quiet():
            names, _, _ = analysiscommonutils.load_bank_points(os.path.join(self.tmp, 'bank'), ['A'],
                                                               exclude=[self.names[3].split('+')[0][-4:]])
        self.assertEqual(len(names), 11)

    def test_native_numbering(self):
        self.write('bank/OldResID_NewResID_Map.csv', 'OldResID:NewResId:File\nA_501 :1 :{0}.cif\nA_502 :2 A:{0}.cif\n'
                   .format(self.names[0]))
        keys = [('protein', 'A', 1, '?'), ('protein', 'A', 2, 'A'), ('protein', 'A', 3, '?')]
        self.assertEqual(analysiscommonutils.native_numbering(os.path.join(self.tmp, 'bank'), self.names[0] + '.cif',
                                                              keys), [501, 502, None])

    def test_segments(self):
        self.assertEqual(analysiscommonutils.segments([1, 2, 3, 9, 10, 20]), '1-3, 9-10, 20')


@unittest.skipUnless(HAVE_NETWORKX, 'networkx is not installed')
class TestRigidCore(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.X = two_domain_coords(n_struct=30)
        kinds = ['protein'] * cls.X.shape[1]
        with quiet():
            cls.core = rigidcoreutils.superposition_core(cls.X, kinds, np.ones(cls.X.shape[1], bool))
            cls.sd = rigidcoreutils.pair_distance_stats(cls.X)[2]
            cls.bodies = rigidcoreutils.rigid_bodies(cls.sd, cutoff=2.0)

    def test_core_holds_still(self):
        # with the two states equally populated, what holds still is the region around the hinge (as for Cas9)
        core = np.flatnonzero(self.core['core'])
        self.assertGreaterEqual(len(core), rigidcoreutils.MIN_CORE)
        self.assertTrue(self.core['was_fitted'].all())
        last_cutoff = self.core['history'][-1][0]
        self.assertLess(np.nanmax(self.core['spread'][core]), last_cutoff)
        self.assertGreaterEqual(len(core), rigidcoreutils.MIN_FIT)
        self.assertLess(np.nanmedian(self.core['rmsd']), last_cutoff)

    def test_two_bodies_meet_at_the_hinge(self):
        self.assertEqual(len(self.bodies), 2)
        a, b = set(self.bodies[0]['largest']), set(self.bodies[1]['largest'])
        self.assertTrue(all(i <= 65 for i in a) or all(i <= 65 for i in b))
        shared = a & b
        self.assertTrue(shared and all(40 <= i <= 70 for i in shared), sorted(shared))
        sep = dict((lab, med) for lab, med, _ in rigidcoreutils.body_separation(self.sd, self.bodies))
        self.assertGreater(sep['between bodies 1 and 2'], 4 * sep['within body 1'])

    def test_maximum_clique_is_exact(self):
        adj = np.zeros((8, 8), bool)
        for i, j in [(0, 1), (0, 2), (1, 2), (2, 3), (3, 4), (4, 5), (3, 5), (5, 6), (4, 6), (3, 6)]:
            adj[i, j] = adj[j, i] = True
        self.assertEqual(rigidcoreutils.maximum_clique(adj), [3, 4, 5, 6])


class TestPCA(unittest.TestCase):
    def test_dbscan_on_standardized_pcs(self):
        # two tight groups and one far point; StandardScaler first, then scikit-learn DBSCAN (as in the notebooks)
        pts = np.array([[0, 0, 0], [0.1, 0, 0], [0, 0.1, 0], [10, 10, 10], [10.1, 10, 10], [40, -30, 20]], float)
        labels, X_scaled = pcautils.dbscan_clusters(pts, eps=0.5, min_samples=2)
        self.assertEqual([int(v) for v in labels], [0, 0, 0, 1, 1, -1])
        np.testing.assert_allclose(X_scaled.mean(0), 0, atol=1e-12)
        np.testing.assert_allclose(X_scaled.std(0), 1)

    def test_distance_pca_separates_the_two_states(self):
        X = two_domain_coords(n_struct=20)
        feats, _ = pcautils.distance_features(X)
        scores, explained, _ = pcautils.pca_svd(feats)
        labels, _ = pcautils.dbscan_clusters(scores[:, :1], eps=1.2, min_samples=2)   # PC2+ are noise here
        state = np.arange(20) % 2
        self.assertGreater(explained[0], 0.9)
        self.assertEqual(len(set(labels[state == 0])), 1)
        self.assertEqual(len(set(labels[state == 1])), 1)
        self.assertNotEqual(labels[0], labels[1])

    def test_iterative_fit_removes_rigid_motion(self):
        X = two_domain_coords(n_struct=10)
        mask = np.zeros(X.shape[1], bool)
        mask[:60] = True
        C = pcautils.iterative_fit(X, mask)
        spread = np.sqrt(((C - C.mean(0)) ** 2).sum(-1).mean(0))
        self.assertLess(spread[:60].max(), 0.6)        # the fitted domain holds still
        self.assertGreater(spread[100:].min(), 3.0)    # the other one swings


class TestDomains(TempDirTestCase):
    def test_classification(self):
        table = {'ESCHERICHIA COLI': 'Prokaryote', 'HOMO SAPIENS': 'Eukaryote'}
        self.assertEqual(summaryutils.get_domain('ESCHERICHIA COLI', table), 'Prokaryote')
        self.assertEqual(summaryutils.get_domain('ESCHERICHIA COLI; HOMO SAPIENS', table), 'Mixed')
        self.assertEqual(summaryutils.get_domain('ESCHERICHIA COLI; ESCHERICHIA PHAGE', table),
                         summaryutils.NOT_IN_TABLE)
        self.assertEqual(summaryutils.get_domain('', table), summaryutils.NOT_IN_TABLE)

    def test_built_in_table_and_user_table(self):
        table = summaryutils.load_domain_table()
        self.assertEqual(table['STREPTOCOCCUS PYOGENES'], 'Prokaryote')
        self.assertEqual(table['METAGENOME'], 'Unclassified')
        user = self.write('mine.json', json.dumps({'_comment': 'x', 'Virus': ['MY PHAGE'],
                                                   'Eukaryote': ['STREPTOCOCCUS PYOGENES']}))
        table = summaryutils.load_domain_table(user)
        self.assertEqual(table['MY PHAGE'], 'Virus')
        self.assertEqual(table['STREPTOCOCCUS PYOGENES'], 'Eukaryote')     # the user's table wins

    def test_ids(self):
        self.assertEqual(summaryutils.pdbid_from_filename('pdb_00001aw1+01.cif'), 'pdb_00001aw1')
        self.assertEqual(summaryutils.legacy_pdbid('pdb_00001aw1'), '1AW1')
        self.assertEqual(summaryutils.legacy_pdbid('AF-P60174-F1'), 'AF_AFP60174F1')


class TestAnalysisScript(TempDirTestCase):
    """CIFcurator_analysis.py run as users run it, on a synthetic bank (and a cached API answer for summary)."""

    def run_script(self, args):
        cmd, env = _support.script_command('CIFcurator_analysis.py', args)
        env['MPLBACKEND'] = 'Agg'
        return subprocess.run(cmd, cwd=self.tmp, env=env, capture_output=True, text=True, timeout=600)

    def test_help(self):
        for args in (['-h'], ['summary', '-h'], ['common', '-h']):
            proc = self.run_script(args)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn('usage', proc.stdout)

    def test_common_needs_pca(self):
        proc = self.run_script(['common', self.tmp, os.path.join(self.tmp, 'out')])
        self.assertEqual(proc.returncode, 2)
        self.assertIn('--pca', proc.stderr)

    @unittest.skipUnless(HAVE_NETWORKX, 'networkx is not installed')
    def test_common_distance_and_superpose(self):
        bank = os.path.join(self.tmp, 'resid_bank')
        names = write_bank(bank, two_domain_coords(n_struct=16))
        os.rename(os.path.join(bank, names[0] + '.cif'), os.path.join(bank, 'AF-P00001-F1+01.cif'))
        for mode in ('distance', 'superpose'):
            out = os.path.join(self.tmp, 'out_' + mode)
            proc = self.run_script(['common', bank, out, '--pca', mode])
            self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
            for f in ('report.pdf', 'positions.csv', 'common_set_diagnostic.csv', 'common_set_outliers.csv',
                      'pca/pca_scores.csv', 'pca/k_distance.png', 'rigid_core/bodies.csv', 'run.log'):
                self.assertTrue(os.path.exists(os.path.join(out, f)), f)
            with open(os.path.join(out, 'pca', 'pca_scores.csv')) as f:
                rows = [line.split(',') for line in f.read().split('\n')[1:] if line]
            state = {n: i % 2 for i, n in enumerate(['AF-P00001-F1+01'] + names[1:])}
            clusters = {}
            for r in rows:
                clusters.setdefault(r[2], set()).add(state[r[0]])
            self.assertGreaterEqual(len(clusters), 2)
            self.assertTrue(all(len(v) == 1 for c, v in clusters.items() if c != '-1'), clusters)   # never mixed
            self.assertIn('AlphaFold', {r[1] for r in rows})
        self.assertIn('2 rigid bodies', proc.stdout)
        self.assertIn('depends on the superposition frame', proc.stdout)     # warned for --pca superpose
        # results are not overwritten without --overwrite
        proc = self.run_script(['common', bank, out, '--pca', 'superpose'])
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn('--overwrite', proc.stderr)

    @unittest.skipUnless(HAVE_NETWORKX, 'networkx is not installed')
    def test_common_uses_only_structures_with_the_chain(self):
        # 12 structures with chain A, 30 with the same protein as chain G (as in a bank whose MolID step gave the
        # same protein several IDs): positions of chain A are then in < 80% of all structures.
        bank = os.path.join(self.tmp, 'resid_bank')
        names = write_bank(bank, two_domain_coords(n_struct=42), chain_of={i: 'G' for i in range(12, 42)})
        out = os.path.join(self.tmp, 'out_chain')
        proc = self.run_script(['common', bank, out, '--pca', 'superpose'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertIn('12 of 42 structures contain chain A and are used; 30 are left out', proc.stdout)
        self.assertIn('--- Rigid core by iterative superposition', proc.stdout)
        with open(os.path.join(out, 'structures_used.csv')) as f:
            rows = [line.split(',') for line in f.read().split('\n')[1:] if line]
        self.assertEqual(sorted(r[0] for r in rows if r[2] == '1'), sorted(names[:12]))
        self.assertTrue(all(r[-1] == 'no chain A' for r in rows if r[2] == '0'))
        with open(os.path.join(out, 'pca', 'pca_scores.csv')) as f:
            self.assertEqual(len([line for line in f.read().split('\n')[1:] if line]), 12)
        # chain G alone is fine too; a chain that no structure has is a clear error, not a traceback
        proc = self.run_script(['common', bank, os.path.join(self.tmp, 'out_g'), '--pca', 'distance', '--chains', 'G'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertIn('30 of 42 structures contain chain G', proc.stdout)
        # several chains: a structure with at least one of them is used
        proc = self.run_script(['common', bank, os.path.join(self.tmp, 'out_ag'), '--pca', 'distance',
                                '--chains', 'A,G,Z', '--skip-rigid'])
        self.assertIn('42 of 42 structures contain at least one of chains A, G, Z and are used', proc.stdout)
        proc = self.run_script(['common', bank, os.path.join(self.tmp, 'out_z'), '--pca', 'distance', '--chains', 'Z'])
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn('only 0 structures contain chain Z', proc.stderr)
        self.assertNotIn('Traceback', proc.stderr)

    def test_summary_offline_with_cache(self):
        bank = os.path.join(self.tmp, 'TIM', 'raw_bank')
        write_bank(bank, two_domain_coords(n_struct=2), names=['pdb_00001ag1+01', 'pdb_00009zzz+01'])
        cache = self.write('cache.json', json.dumps({
            '1AG1': {'rcsb_id': '1AG1', 'exptl': [{'method': 'X-RAY DIFFRACTION'}],
                     'rcsb_entry_info': {'resolution_combined': [2.2]},
                     'rcsb_accession_info': {'deposit_date': '1997-04-30'},
                     'polymer_entities': [{'rcsb_entity_source_organism': [{'scientific_name': 'Trypanosoma brucei'}]}]},
            '9ZZZ': {'rcsb_id': '9ZZZ', 'exptl': [{'method': 'ELECTRON MICROSCOPY'}],
                     'rcsb_entry_info': {'resolution_combined': [3.1]},
                     'rcsb_accession_info': {'deposit_date': '2026-01-02'},
                     'polymer_entities': [{'rcsb_entity_source_organism': [{'scientific_name': 'Imaginary organism x'}]}]},
        }))
        out = os.path.join(self.tmp, 'TIM', 'SUMMARY')
        proc = self.run_script(['summary', bank, out, '--offline', '--cache', cache])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        for f in ('TIM_summary_report.pdf', 'TIM_metadata.csv', 'TIM_domains.csv', 'unclassified_organisms.csv'):
            self.assertTrue(os.path.exists(os.path.join(out, f)), f)
        with open(os.path.join(out, 'unclassified_organisms.csv')) as f:
            self.assertIn('IMAGINARY ORGANISM', f.read())
        with open(os.path.join(out, 'TIM_domains.csv')) as f:
            text = f.read()
        self.assertIn('Not in table', text)
        self.assertIn('TRYPANOSOMA BRUCEI', text)


if __name__ == '__main__':
    unittest.main()
