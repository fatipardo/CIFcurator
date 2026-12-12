"""
Unit tests for CIFcurator_analysis.py and its modules (NOV2026). Offline, fast, no MUSCLE needed.

The structures are synthetic: a two-domain protein whose second domain swings about a hinge, written as small
CIFcurator-style mmCIF files.

Run from the repository root:
    python -m unittest tests.test_analysis -v
"""
import contextlib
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

    atoms: list of (group, atom, altloc, comp, entity, chain, seq, ins, x, y, z, occupancy[, label_seq_id]); seq is
    also the label_seq_id unless a 13th item is given (e.g. '.' for a non-polymer).
    entity_poly: (entity id, type) of the polymer entities; None leaves _entity_poly out (as in 2025 banks).
    """
    lines = ['data_{0}'.format(name), '#']
    if entity_poly:
        lines += ['loop_', '_entity_poly.entity_id', '_entity_poly.type']
        lines += ['{0} {1}'.format(e, t) for e, t in entity_poly] + ['#']
    lines += ['loop_'] + ['_atom_site.' + c for c in ATOM_COLUMNS]
    for k, a in enumerate(atoms):
        group, atom, alt, comp, ent, ch, seq, ins, x, y, z, occ = a[:12]
        label_seq = a[12] if len(a) > 12 else seq
        quoted = '"{0}"'.format(atom)
        lines.append('{0} {1} C {2} {3} {4} {5} {6} {13} {8} {9:.3f} {10:.3f} {11:.3f} {12:.2f} 20.00 {7} {4} {5} {2} 1'
                     .format(group, k + 1, quoted, alt, comp, ch, ent, seq, ins, x, y, z, occ, label_seq))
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


def write_bank(directory, coords, names=None, drop=None, chain_of=None, rna=False):
    """Writes one CIF per structure (chain A, CA atoms); drop maps a structure index to residue numbers to leave out;
    chain_of maps a structure index to another chain ID; rna=True writes an RNA chain (C1' atoms) instead."""
    os.makedirs(directory, exist_ok=True)
    names = names or ['pdb_0000{0:04d}+01'.format(i) for i in range(len(coords))]
    drop = drop or {}
    chain_of = chain_of or {}
    for i, (name, x) in enumerate(zip(names, coords)):
        atom, comp = ("C1'", 'G') if rna else ('CA', 'ALA')
        atoms = [('ATOM', atom, '.', comp, '1', chain_of.get(i, 'A'), r + 1, '?', *x[r], 1.0)
                 for r in range(len(x)) if r + 1 not in drop.get(i, ())]
        with open(os.path.join(directory, name + '.cif'), 'w') as f:
            f.write(make_cif(name, atoms, entity_poly=(('1', 'polyribonucleotide' if rna else 'polypeptide(L)'),)))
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

    def test_banks_without_entity_poly_skip_nucleotide_ligands(self):
        # DEC2026 (PR #243 review): a free ATP bound to chain A has C1', O4' and P and auth_asym_id A, but it is not a
        # polymer residue (label_seq_id '.'); an RNA nucleotide in the same chain is still read
        atoms = [('ATOM', a, '.', 'GLY', '1', 'A', 1, '?', i, 0, 0, 1.0) for i, a in enumerate(['N', 'CA', 'C'])]
        atoms += [('ATOM', a, '.', 'G', '1', 'A', 2, '?', 5 + i, 0, 0, 1.0) for i, a in enumerate(["C1'", "O4'", 'P'])]
        atoms += [('HETATM', a, '.', 'ATP', '3', 'A', 501, '?', 9 + i, 9, 9, 1.0, '.')
                  for i, a in enumerate(["C1'", "O4'", 'PA'])]
        atoms += [('HETATM', a, '.', 'ATP', '3', 'A', 502, '?', 12 + i, 9, 9, 1.0, '.')
                  for i, a in enumerate(["C1'", "O4'", 'P'])]
        path = self.write('old_atp.cif', make_cif('old_atp', atoms, entity_poly=None))
        self.assertEqual(sorted(analysiscommonutils.read_points(path, ['A'])),
                         [('nucleic', 'A', 2, '?'), ('protein', 'A', 1, '?')])

    def test_banks_without_entity_poly_skip_calcium_named_ca(self):
        # DEC2026 (PR #243 review 5): a calcium ion (atom CA, label_seq_id '.') with the auth chain and number of a
        # protein residue and a higher occupancy does not replace that residue's CA
        atoms = [('ATOM', a, '.', 'GLY', '1', 'A', 1, '?', i, 0, 0, 0.6) for i, a in enumerate(['N', 'CA', 'C'])]
        atoms += [('HETATM', 'CA', '.', 'CA', '2', 'A', 1, '?', 50, 50, 50, 1.0, '.')]
        path = self.write('old_calcium.cif', make_cif('old_calcium', atoms, entity_poly=None))
        points = analysiscommonutils.read_points(path, ['A'])
        self.assertEqual(sorted(points), [('protein', 'A', 1, '?')])
        np.testing.assert_allclose(points[('protein', 'A', 1, '?')], [1, 0, 0])

    def test_structure_source(self):
        self.assertEqual(analysiscommonutils.structure_source('AF-P60174-F1+01.cif'), 'AlphaFold')
        self.assertEqual(analysiscommonutils.structure_source('pdb_00001aw1+01'), 'PDB')
        self.assertEqual(analysiscommonutils.structure_source('1aw1+00.cif'), 'PDB')
        self.assertEqual(analysiscommonutils.structure_source('my_model.cif'), 'Other')
        # DEC2026 (PR #243 review 2): the whole legacy ID must be four characters
        self.assertEqual(analysiscommonutils.structure_source('2026_model.cif'), 'Other')
        self.assertEqual(analysiscommonutils.structure_source('1abcd+01.cif'), 'Other')
        self.assertEqual(analysiscommonutils.structure_source('1AW1.cif'), 'PDB')
        self.assertEqual(analysiscommonutils.structure_source('1aw1'), 'PDB')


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

    def test_points_cache_belongs_to_its_bank(self):
        # DEC2026 (PR #243 review): another bank with the same file names, older than the cache, is read from its own
        # files, not from the points cached for the first bank
        pdir = os.path.join(self.tmp, 'points')
        os.makedirs(pdir)
        other = os.path.join(self.tmp, 'other_bank')
        write_bank(other, two_domain_coords(n_struct=12, seed=5) + 100.0, names=self.names)
        for f in os.listdir(other):
            os.utime(os.path.join(other, f), (1e9, 1e9))     # older than any cache file
        with quiet():
            a = analysiscommonutils.load_bank_points(os.path.join(self.tmp, 'bank'), ['A'], points_dir=pdir)
            b = analysiscommonutils.load_bank_points(other, ['A'], points_dir=pdir)
        self.assertEqual(len(os.listdir(pdir)), 24)
        self.assertGreater(np.nanmin(np.abs(a[2][:, :10] - b[2][:, :10])), 1.0)

    def test_points_cache_names_use_the_bank_tag(self):
        # DEC2026: the CIFcurator server renames the cached points of an earlier analysis with points_bank_tag
        # (server/pipeline.py AnalysisRun.link_points): it must be the tag of the file names, and SHA-256 of the real path
        import hashlib
        bank = os.path.join(self.tmp, 'bank')
        tag = analysiscommonutils.points_bank_tag(bank)
        self.assertEqual(tag, hashlib.sha256(os.path.realpath(bank).encode('utf-8')).hexdigest()[:16])
        pdir = os.path.join(self.tmp, 'points')
        os.makedirs(pdir)
        with quiet():
            analysiscommonutils.load_bank_points(bank, ['A'], points_dir=pdir)
        names = os.listdir(pdir)
        self.assertEqual(len(names), 12)
        self.assertTrue(all(n.rsplit('.', 5)[1] == tag and n.endswith('.points.tsv') for n in names), names[:2])

    def test_points_cache_is_never_left_cut_short(self):
        # DEC2026 (PR #244 review 2): a run stopped while writing a cache file must not leave a partial file that a
        # later run (a server rerun with --reuse-points, or --cache) would read as complete
        path = os.path.join(self.tmp, 'x.points.tsv')
        points = {('P', 'A', i, ''): np.array([1.0, 2.0, 3.0]) for i in range(1, 50)}
        points[('P', 'A', 99, '')] = np.array(['stop', 2.0, 3.0], dtype=object)  # fails after 49 lines are written
        with self.assertRaises(ValueError):
            analysiscommonutils._write_points_tsv(path, points)
        self.assertEqual(os.listdir(self.tmp), [d for d in os.listdir(self.tmp) if not d.startswith('x.')])
        del points[('P', 'A', 99, '')]
        analysiscommonutils._write_points_tsv(path, points)
        self.assertEqual(len(analysiscommonutils._read_points_tsv(path)), 49)
        self.assertEqual([d for d in os.listdir(self.tmp) if d.startswith('x.')], ['x.points.tsv'])

    def test_points_cache_belongs_to_its_chains(self):
        # DEC2026 (PR #243 review 4): the cache names of different chain lists differ even ignoring case (chains 'AB'
        # and 'Ab' are one file on macOS) and are not confused by '_' (--chains A,B and a chain 'A_B')
        pdir = os.path.join(self.tmp, 'points')
        os.makedirs(pdir)
        with quiet():
            for chains in (['AB'], ['Ab'], ['A', 'B'], ['A_B']):
                analysiscommonutils.load_bank_points(os.path.join(self.tmp, 'bank'), chains, points_dir=pdir)
        self.assertEqual(len({f.lower() for f in os.listdir(pdir)}), 4 * 12)

    def test_exclude(self):
        with quiet():
            names, _, _ = analysiscommonutils.load_bank_points(os.path.join(self.tmp, 'bank'), ['A'],
                                                               exclude=[self.names[3].split('+')[0][-4:]])
        self.assertEqual(len(names), 11)

    def test_segments(self):
        self.assertEqual(analysiscommonutils.segments([1, 2, 3, 9, 10, 20]), '1-3, 9-10, 20')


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

    def test_core_reports_its_last_cutoff(self):
        # DEC2026 (PR #243 review): final_cutoff is the last cutoff reached; stopped_early when it is not 2 A
        self.assertEqual(self.core['final_cutoff'], self.core['history'][-1][0])
        self.assertEqual(self.core['stopped_early'], self.core['final_cutoff'] != rigidcoreutils.LADDER[-1])
        self.assertEqual(self.core['seed_kind'], 'protein')
        X = two_domain_coords(n_struct=12, n_res=45, hinge=45)  # one domain, 45 positions: trimming soon leaves fewer than 40
        X[:, 30:] += np.random.default_rng(1).normal(0, 4, (12, 15, 3))
        with quiet():
            res = rigidcoreutils.superposition_core(X, ['protein'] * 45, np.ones(45, bool))
        self.assertTrue(res['stopped_early'])
        self.assertNotEqual(res['final_cutoff'], rigidcoreutils.LADDER[-1])

    def test_nucleic_only_core(self):
        # DEC2026: a bank without protein positions (RNA only) is seeded with its nucleic-acid positions
        with quiet():
            res = rigidcoreutils.superposition_core(self.X, ['nucleic'] * self.X.shape[1],
                                                    np.ones(self.X.shape[1], bool))
        self.assertEqual(res['seed_kind'], 'nucleic')
        self.assertTrue(res['was_fitted'].all())
        np.testing.assert_array_equal(res['core'], self.core['core'])

    def test_core_keeps_the_last_usable_core(self):
        # DEC2026 (PR #243 review 5): 42 rigid positions, each structure missing a different 3 of them (39 left), and
        # 30 floppy positions present everywhere. Trimming the floppy ones leaves 42 >= 40 positions in total but no
        # structure with 40 of them; the search stops at the last core that could be used instead of failing.
        rng = np.random.default_rng(3)
        ns, nr, nf = 42, 42, 30
        base = rng.normal(0, 10, (nr + nf, 3))
        X = np.repeat(base[None], ns, 0) + rng.normal(0, 0.05, (ns, nr + nf, 3))
        X[:, nr:] += rng.normal(0, 3, (ns, nf, 3))
        for i in range(ns):
            X[i, [i % nr, (i + 1) % nr, (i + 2) % nr]] = np.nan
        with quiet():
            res = rigidcoreutils.superposition_core(X, ['protein'] * (nr + nf), np.ones(nr + nf, bool))
        self.assertTrue(res['was_fitted'].all())
        self.assertTrue(res['stopped_early'])
        self.assertGreater(int(res['core'][nr:].sum()), 0)       # some floppy positions are still needed

    def test_no_structure_fitted_is_an_error(self):
        # DEC2026 (PR #243 review): 12 structures, each missing a different 2 of 41 positions, so every position is
        # in 90% of the structures but no structure has 40 of them
        X = two_domain_coords(n_struct=12, n_res=41, hinge=41)
        for i in range(12):
            X[i, [2 * i % 41, (2 * i + 1) % 41]] = np.nan
        with quiet(), self.assertRaises(ValueError):
            rigidcoreutils.superposition_core(X, ['protein'] * 41, np.ones(41, bool))

    def test_two_bodies_meet_at_the_hinge(self):
        self.assertEqual(len(self.bodies), 2)
        a, b = set(self.bodies[0]['largest']), set(self.bodies[1]['largest'])
        self.assertTrue(all(i <= 65 for i in a) or all(i <= 65 for i in b))
        shared = a & b
        self.assertTrue(shared and all(40 <= i <= 70 for i in shared), sorted(shared))
        sep = dict((lab, med) for lab, med, _ in rigidcoreutils.body_separation(self.sd, self.bodies))
        self.assertGreater(sep['between bodies 1 and 2'], 4 * sep['within body 1'])

    def test_body_separation_without_observed_cross_pairs(self):
        # DEC2026 (PR #243 review 2): bodies never observed together give NaN statistics instead of crashing
        sd = np.full((6, 6), np.nan)
        sd[:3, :3] = 0.2
        sd[3:, 3:] = 0.3
        sep = rigidcoreutils.body_separation(sd, [{'largest': [0, 1, 2]}, {'largest': [3, 4, 5]}])
        self.assertAlmostEqual(sep[0][1], 0.2)
        self.assertTrue(np.isnan(sep[2][1]) and np.isnan(sep[2][2]))

    def test_clique_search_limit(self):
        # DEC2026: the search stops with CliqueSearchTooLarge (not a bare RuntimeError) when it reaches its limit
        adj = np.ones((60, 60), bool)
        np.fill_diagonal(adj, False)
        adj[0, 1] = adj[1, 0] = False
        with self.assertRaises(rigidcoreutils.CliqueSearchTooLarge):
            rigidcoreutils.enumerate_maximal_cliques(adj, 10, cap=1)
        self.assertEqual(len(rigidcoreutils.enumerate_maximal_cliques(adj, 10)), 2)

    def test_maximum_clique_is_exact(self):
        adj = np.zeros((8, 8), bool)
        for i, j in [(0, 1), (0, 2), (1, 2), (2, 3), (3, 4), (4, 5), (3, 5), (5, 6), (4, 6), (3, 6)]:
            adj[i, j] = adj[j, i] = True
        self.assertEqual(rigidcoreutils.maximum_clique(adj), [3, 4, 5, 6])

    def test_maximum_clique_matches_brute_force(self):
        # DEC2026: the size-bounded search that replaced networkx finds the largest clique on random graphs, and on a
        # graph where the greedy start is a trap (a hub joined to everything, inside a clique of 6 only, while the
        # largest clique, 8 vertices, avoids the hub's best neighbours)
        rng = np.random.default_rng(7)
        graphs = []
        for n, p in [(25, 0.5), (30, 0.7), (40, 0.6), (35, 0.85)]:
            a = np.triu(rng.random((n, n)) < p, 1)
            graphs.append(a | a.T)
        trap = np.zeros((40, 40), bool)
        trap[0, 1:] = trap[1:, 0] = True                 # hub
        for grp in (range(1, 6), range(10, 18)):         # clique of 6 with the hub, clique of 8 without it
            for i in grp:
                for j in grp:
                    trap[i, j] = i != j
        for i in range(10, 18):
            trap[0, i] = trap[i, 0] = False
        graphs.append(trap)
        for adj in graphs:
            largest = max(len(c) for c in rigidcoreutils.enumerate_maximal_cliques(adj, 1))
            clique, exact = rigidcoreutils.maximum_clique(adj, return_exact=True)
            self.assertTrue(exact)
            self.assertEqual(len(clique), largest)
            sub = adj[np.ix_(clique, clique)]
            self.assertTrue(sub[~np.eye(len(clique), dtype=bool)].all())   # it is a clique

    def test_maximum_clique_stops_at_the_limit(self):
        # DEC2026: when the search reaches its limit, the greedy clique is returned and flagged as not exact
        rng = np.random.default_rng(1)
        a = np.triu(rng.random((60, 60)) < 0.9, 1)
        adj = a | a.T
        clique, exact = rigidcoreutils.maximum_clique(adj, cap=1, return_exact=True)
        self.assertFalse(exact)
        self.assertTrue(adj[np.ix_(clique, clique)][~np.eye(len(clique), dtype=bool)].all())
        rows = rigidcoreutils.cutoff_scan(np.where(adj, 0.1, 5.0), cutoffs=(1.0,), cap=1)
        self.assertEqual(len(rows[0]), 5)
        self.assertFalse(rows[0][4])

    def test_greedy_counts_match_a_full_recount(self):
        # DEC2026: the greedy search keeps neighbour counts up to date instead of recounting; same cliques as before
        def old_greedy(adj, start, rng, jitter=0.0):
            clique = [start]
            P = adj[start].copy()
            P[start] = False
            while P.any():
                idx = np.flatnonzero(P)
                score = adj[np.ix_(idx, idx)].sum(1).astype(float)
                if jitter:
                    score += rng.random(len(idx)) * jitter
                v = idx[int(np.argmax(score))]
                clique.append(int(v))
                P &= adj[v]
                P[v] = False
            return sorted(clique)
        rng0 = np.random.default_rng(5)
        a = np.triu(rng0.random((80, 80)) < 0.6, 1)
        adj = a | a.T
        for start in range(0, 80, 7):
            for jitter in (0.0, 2.0):
                self.assertEqual(rigidcoreutils._dyn_greedy(adj, start, np.random.default_rng(start), jitter),
                                 old_greedy(adj, start, np.random.default_rng(start), jitter))


class TestPCA(unittest.TestCase):
    def test_dbscan_on_standardized_pcs(self):
        # two tight groups and one far point; StandardScaler first, then scikit-learn DBSCAN (as in the notebooks)
        pts = np.array([[0, 0, 0], [0.1, 0, 0], [0, 0.1, 0], [10, 10, 10], [10.1, 10, 10], [40, -30, 20]], float)
        labels, X_scaled = pcautils.dbscan_clusters(pts, eps=0.5, min_samples=2, scale='standardized')
        self.assertEqual([int(v) for v in labels], [0, 0, 0, 1, 1, -1])
        np.testing.assert_allclose(X_scaled.mean(0), 0, atol=1e-12)
        np.testing.assert_allclose(X_scaled.std(0), 1)

    def test_dbscan_in_angstrom(self):
        # DEC2026: with scale 'angstrom' and norm sqrt(positions), the distance between two structures on all PCs is
        # their RMSD (coordinates already superposed)
        rng = np.random.default_rng(3)
        n = 50
        C = np.repeat(rng.normal(0, 10, (1, n, 3)), 12, axis=0)
        C[6:, :25, 0] += 3.0                                     # two states: half the residues move 3 A along x
        C += rng.normal(0, 0.05, C.shape)                        # small noise
        feats = C.reshape(len(C), -1)
        scores, explained, _ = pcautils.pca_svd(feats)
        labels, X = pcautils.dbscan_clusters(scores, eps=1.0, min_samples=2, norm=np.sqrt(n))
        rmsd = np.sqrt(((C[0] - C[7]) ** 2).sum(1).mean())
        self.assertAlmostEqual(np.linalg.norm(X[0] - X[7]), rmsd, places=6)
        self.assertEqual([int(v) for v in labels], [0] * 6 + [1] * 6)
        # PC1-3 only, as in the script: PC2-3 (noise) keep little weight, the same two clusters
        labels_a, _ = pcautils.dbscan_clusters(scores[:, :3], eps=1.0, min_samples=2, norm=np.sqrt(n))
        self.assertEqual([int(v) for v in labels_a], [0] * 6 + [1] * 6)

    def test_distance_pca_separates_the_two_states(self):
        X = two_domain_coords(n_struct=20)
        feats, _ = pcautils.distance_features(X)
        scores, explained, _ = pcautils.pca_svd(feats)
        labels, _ = pcautils.dbscan_clusters(scores[:, :1], eps=1.2, min_samples=2,   # PC2+ are noise here
                                         scale='standardized')
        state = np.arange(20) % 2
        self.assertGreater(explained[0], 0.9)
        self.assertEqual(len(set(labels[state == 0])), 1)
        self.assertEqual(len(set(labels[state == 1])), 1)
        self.assertNotEqual(labels[0], labels[1])

    def test_distance_features_match_the_full_matrix(self):
        # DEC2026: only the sampled pairs are computed; same values as the full distance matrix
        X = two_domain_coords(n_struct=4, n_res=30, hinge=15)
        feats, (pi, pj) = pcautils.distance_features(X, max_pairs=100)
        self.assertEqual(feats.shape, (4, 100))
        for k in range(4):
            v, _ = pcautils.coords_to_distvec(X[k], tri_idx=(pi, pj))
            np.testing.assert_allclose(feats[k], v)

    def test_pair_from_ordinal_matches_triu_indices(self):
        # DEC2026 (PR #243 review 2): the sampled pairs are decoded without building the full upper triangle
        for n in (2, 3, 7, 50, 301):
            ti, tj = np.triu_indices(n, k=1)
            i, j = pcautils.pair_from_ordinal(np.arange(len(ti)), n)
            np.testing.assert_array_equal(i, ti)
            np.testing.assert_array_equal(j, tj)
        # same pairs as the earlier triu_indices + choice sampling
        X = two_domain_coords(n_struct=3, n_res=80, hinge=40)
        with quiet():
            _, (pi, pj) = pcautils.distance_features(X, max_pairs=500, seed=0)
        ti, tj = np.triu_indices(80, k=1)
        pick = np.sort(np.random.default_rng(0).choice(len(ti), 500, replace=False))
        np.testing.assert_array_equal(pi, ti[pick])
        np.testing.assert_array_equal(pj, tj[pick])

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


class TestQueryRCSB(TempDirTestCase):
    """DEC2026 (PR #243 review 2): a failed API answer is not cached as 'unknown entry'."""

    def fake_api(self, answer):
        class FakeQuery(object):
            def __init__(self, input_type, input_ids, return_data_list):
                self.ids = input_ids

            def exec(self):
                return answer(self.ids)
        mod = type(sys)('rcsbapi.data')
        mod.DataQuery = FakeQuery
        pkg = type(sys)('rcsbapi')
        pkg.data = mod
        return {'rcsbapi': pkg, 'rcsbapi.data': mod}

    def query(self, answer, cache):
        saved = {k: sys.modules.get(k) for k in ('rcsbapi', 'rcsbapi.data')}
        sys.modules.update(self.fake_api(answer))
        try:
            with quiet():
                return summaryutils.query_rcsb(['1AG1', '9ZZZ'], cache_file=cache)
        finally:
            for k, v in saved.items():
                if v is None:
                    sys.modules.pop(k, None)
                else:
                    sys.modules[k] = v

    def test_error_answer_is_not_cached(self):
        cache = os.path.join(self.tmp, 'cache.json')
        got = self.query(lambda ids: {'errors': [{'message': 'backend down'}], 'data': None}, cache)
        self.assertEqual(got, {})
        with open(cache) as f:
            self.assertEqual(json.load(f), {})
        # the next run asks again; an unknown entry (null) is then cached as None
        got = self.query(lambda ids: {'data': {'entries': [{'rcsb_id': '1AG1'}, None]}}, cache)
        self.assertEqual(list(got), ['1AG1'])
        with open(cache) as f:
            self.assertEqual(json.load(f), {'1AG1': {'rcsb_id': '1AG1'}, '9ZZZ': None})


class TestReport(TempDirTestCase):
    def test_wide_figure_kept_at_300_dpi(self):
        # DEC2026: a figure that is not A4 (e.g. PCA coloured by Domain) is drawn on the page as a 300 dpi image;
        # imshow must not resample it to the page dpi (~100), which made those pages blurry
        import re
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from CIFcurator import analysisreportutils
        path = os.path.join(self.tmp, 'report.pdf')
        rep = analysisreportutils.Report(path, 'test')
        fig = plt.figure(figsize=(18, 4.5))
        fig.add_subplot(111).plot([0, 1], [0, 1])
        rep.figure(fig)
        rep.close()
        with open(path, 'rb') as fh:
            widths = [int(w) for w in re.findall(rb'/Width (\d+)', fh.read())]
        scale = min(0.86 * analysisreportutils.PAGE[0] / 18, 0.89 * analysisreportutils.PAGE[1] / 4.5)
        self.assertEqual(len(widths), 1)
        self.assertGreaterEqual(widths[0], int(18 * scale * 300) - 2)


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
        # DEC2026: guidance on choosing --rigid-cutoff for large proteins
        self.assertIn('Rigid bodies (--rigid-cutoff, --clique-cap)', self.run_script(['common', '-h']).stdout)

    def test_common_needs_pca(self):
        proc = self.run_script(['common', self.tmp, os.path.join(self.tmp, 'out')])
        self.assertEqual(proc.returncode, 2)
        self.assertIn('--pca', proc.stderr)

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
        # DEC2026: with --overwrite the files of the previous run are removed first; the points cache is kept
        stale = os.path.join(out, 'rigid_core', 'old_plot.png')
        open(stale, 'w').close()
        n_points = len(os.listdir(os.path.join(out, 'points')))
        proc = self.run_script(['common', bank, out, '--pca', 'superpose', '--overwrite'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertFalse(os.path.exists(stale))
        self.assertEqual(len(os.listdir(os.path.join(out, 'points'))), n_points)
        self.assertTrue(os.path.exists(os.path.join(out, 'report.pdf')))
        # a folder not written by the script is never emptied, even with --overwrite
        other = os.path.join(self.tmp, 'not_an_output')
        os.makedirs(other)
        keep = self.write(os.path.join('not_an_output', 'my_notes.txt'), 'keep me')
        proc = self.run_script(['common', bank, other, '--pca', 'superpose', '--overwrite'])
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn('no run.log', proc.stderr)
        self.assertTrue(os.path.exists(keep))

    def test_bank_inside_the_output_directory_is_refused(self):
        # DEC2026: --overwrite empties the output directory, so a bank inside it (or equal to it) would be deleted
        # before it is read; both modes stop before writing or deleting anything.
        out = os.path.join(self.tmp, 'out_nested')
        bank = os.path.join(out, 'resid_bank')
        write_bank(bank, two_domain_coords(n_struct=12))
        open(os.path.join(out, 'run.log'), 'w').close()          # as if an earlier run had written here
        n_files = len(os.listdir(bank))
        cache = self.write('cache_nested.json', json.dumps({}))
        for args in (['common', bank, out, '--pca', 'distance', '--overwrite'],
                     ['common', bank, bank, '--pca', 'distance', '--overwrite'],
                     ['summary', bank, out, '--offline', '--cache', cache, '--overwrite'],
                     ['summary', bank, bank + os.sep, '--offline', '--cache', cache, '--overwrite']):
            proc = self.run_script(args)
            self.assertNotEqual(proc.returncode, 0, args)
            self.assertIn('would delete it', proc.stderr, args)
            self.assertEqual(len(os.listdir(bank)), n_files, args)
        self.assertEqual(sorted(os.listdir(out)), ['resid_bank', 'run.log'])
        # a sibling output directory (the usual layout) is fine
        proc = self.run_script(['common', bank, os.path.join(self.tmp, 'ANALYSIS'), '--pca', 'distance'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])

    def test_common_and_summary_accept_other_files(self):
        # DEC2026: a file named neither as a PDB entry nor as an AlphaFold DB model (e.g. a model added by hand) is
        # 'Other': grey in the plots and counted in the reports, instead of a KeyError in the plot by origin.
        bank = os.path.join(self.tmp, 'resid_bank')
        names = write_bank(bank, two_domain_coords(n_struct=12))
        os.rename(os.path.join(bank, names[0] + '.cif'), os.path.join(bank, 'mymodel.cif'))
        out = os.path.join(self.tmp, 'out_other')
        proc = self.run_script(['common', bank, out, '--pca', 'distance'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        with open(os.path.join(out, 'pca', 'pca_scores.csv')) as f:
            rows = [line.split(',') for line in f.read().split('\n')[1:] if line]
        self.assertEqual({r[1] for r in rows if r[0] == 'mymodel'}, {'Other'})
        out = os.path.join(self.tmp, 'out_other_summary')
        cache = self.write('cache_other.json', json.dumps({}))
        proc = self.run_script(['summary', bank, out, '--offline', '--cache', cache, '--name', 'X'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertIn('1 other', proc.stdout)
        with open(os.path.join(out, 'X_domains.csv')) as f:
            self.assertIn('mymodel.cif,mymodel,,Not in table,Other', f.read())

    def test_common_goes_on_when_the_clique_search_stops(self):
        # DEC2026: with a tiny --clique-cap the rigid-body search stops; the report is still written, with a warning
        bank = os.path.join(self.tmp, 'resid_bank')
        write_bank(bank, two_domain_coords(n_struct=16))
        out = os.path.join(self.tmp, 'out_cap')
        proc = self.run_script(['common', bank, out, '--pca', 'superpose', '--clique-cap', '1'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertIn('search for rigid bodies was stopped', proc.stdout)
        self.assertNotIn('Traceback', proc.stderr)
        for f in ('report.pdf', 'positions.csv', 'pca/pca_scores.csv', 'rigid_core/core_rmsd_by_structure.csv'):
            self.assertTrue(os.path.exists(os.path.join(out, f)), f)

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

    def test_common_rna_only_bank(self):
        # DEC2026 (PR #243 review): an RNA-only bank gets a superposition core (nucleic seed) and rigid bodies
        bank = os.path.join(self.tmp, 'resid_bank')
        write_bank(bank, two_domain_coords(n_struct=16), rna=True)
        out = os.path.join(self.tmp, 'out_rna')
        proc = self.run_script(['common', bank, out, '--pca', 'superpose'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertIn('seed core: 120 nucleic positions', proc.stdout)
        self.assertIn('2 rigid bodies', proc.stdout)
        for f in ('rigid_core/bodies.csv', 'rigid_core/core_rmsd_by_structure.csv', 'pca/pca_scores.csv'):
            self.assertTrue(os.path.exists(os.path.join(out, f)), f)

    def test_common_rigid_bodies_without_superposition_core(self):
        # DEC2026 (PR #243 review): the rigid bodies do not depend on the superposition core. Each structure misses a
        # different stretch, so no position is in 90% of the structures (the seed of the superposition core).
        bank = os.path.join(self.tmp, 'resid_bank')
        # 40 structures, each missing one of 6 blocks of 20 residues: every position is in ~85% of the structures
        coords = two_domain_coords(n_struct=40)
        write_bank(bank, coords, drop={i: range(20 * (i % 6) + 1, 20 * (i % 6) + 21) for i in range(40)})
        out = os.path.join(self.tmp, 'out_nocore')
        proc = self.run_script(['common', bank, out, '--pca', 'distance', '--occ-protein', '0.5'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertIn('superposition core skipped', proc.stdout)
        self.assertIn('--- Rigid bodies', proc.stdout)
        self.assertTrue(os.path.exists(os.path.join(out, 'rigid_core', 'bodies.csv')))
        self.assertTrue(os.path.exists(os.path.join(out, 'report.pdf')))

    def test_common_small_bank_skips_rigid_bodies(self):
        # DEC2026 (PR #243 review): below 10 structures the rigid bodies are skipped with a warning
        bank = os.path.join(self.tmp, 'resid_bank')
        write_bank(bank, two_domain_coords(n_struct=8))
        out = os.path.join(self.tmp, 'out_small')
        proc = self.run_script(['common', bank, out, '--pca', 'distance'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertIn('only 8 structures', proc.stdout)
        self.assertIn('this is not a finding of no rigid bodies', proc.stdout)
        self.assertNotIn('--- Rigid bodies', proc.stdout)
        self.assertFalse(os.path.exists(os.path.join(out, 'rigid_core', 'bodies.csv')))
        self.assertTrue(os.path.exists(os.path.join(out, 'rigid_core', 'core_rmsd_by_structure.csv')))
        self.assertTrue(os.path.exists(os.path.join(out, 'report.pdf')))

    def test_summary_overwrite_keeps_a_custom_cache(self):
        # DEC2026 (PR #243 review): --overwrite does not delete a --cache file kept inside the output directory
        bank = os.path.join(self.tmp, 'TIM', 'raw_bank')
        write_bank(bank, two_domain_coords(n_struct=2), names=['pdb_00001ag1+01', 'pdb_00009zzz+01'])
        out = os.path.join(self.tmp, 'TIM', 'SUMMARY')
        cache = self.write(os.path.join('TIM', 'SUMMARY', 'cache', 'my_cache.json'), json.dumps({}))
        for _ in range(2):
            proc = self.run_script(['summary', bank, out, '--offline', '--cache', cache, '--overwrite'])
            self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
            self.assertTrue(os.path.exists(cache))

    def test_common_overwrite_keeps_input_files(self):
        # DEC2026 (PR #243 review 2): --overwrite does not delete --labels or --exclude files inside the output dir
        bank = os.path.join(self.tmp, 'resid_bank')
        names = write_bank(bank, two_domain_coords(n_struct=12))
        out = os.path.join(self.tmp, 'out_inputs')
        labels = self.write(os.path.join('out_inputs', 'inputs', 'labels.csv'),
                            'FileName,Group\n' + ''.join('{0}.cif,g{1}\n'.format(n, i % 2) for i, n in enumerate(names)))
        exclude = self.write(os.path.join('out_inputs', 'exclude.txt'), names[0] + '\n')
        self.write(os.path.join('out_inputs', 'run.log'), 'earlier run\n')
        for _ in range(2):
            proc = self.run_script(['common', bank, out, '--pca', 'distance', '--labels', labels, '--color-by',
                                    'Group', '--exclude', exclude, '--overwrite'])
            self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
            self.assertTrue(os.path.exists(labels) and os.path.exists(exclude))
            with open(os.path.join(out, 'structures_used.csv')) as f:
                self.assertNotIn(names[0], f.read())

    def test_common_overwrite_with_symlinked_inputs_and_label_named_cluster(self):
        # DEC2026 (PR #243 review 4): a --labels file that is a symlink inside the output dir is kept by --overwrite;
        # a bank that is a symlink inside the output dir is refused; a --color-by column named like a column of
        # pca_scores.csv ('cluster') is written as labels_cluster instead of replacing the DBSCAN clusters
        bank = os.path.join(self.tmp, 'resid_bank')
        names = write_bank(bank, two_domain_coords(n_struct=12))
        target = self.write('labels_elsewhere.csv', 'FileName,cluster\n' +
                            ''.join('{0}.cif,g{1}\n'.format(n, i % 2) for i, n in enumerate(names)))
        out = os.path.join(self.tmp, 'out_links')
        os.makedirs(out)
        self.write(os.path.join('out_links', 'run.log'), 'earlier run\n')
        labels = os.path.join(out, 'labels.csv')
        os.symlink(target, labels)
        proc = self.run_script(['common', bank, out, '--pca', 'distance', '--labels', labels, '--color-by',
                                'cluster', '--overwrite'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertTrue(os.path.islink(labels))
        with open(os.path.join(out, 'pca', 'pca_scores.csv')) as f:
            header = f.readline().strip().split(',')
            rows = [line.strip().split(',') for line in f if line.strip()]
        self.assertEqual(header[:4], ['structure', 'source', 'cluster', 'labels_cluster'])
        self.assertTrue(all(r[2].lstrip('-').isdigit() and r[3] in ('g0', 'g1') for r in rows))
        link_bank = os.path.join(out, 'bank_link')
        os.symlink(bank, link_bank)
        proc = self.run_script(['common', link_bank, out, '--pca', 'distance', '--overwrite'])
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn('would delete it', proc.stderr)
        self.assertTrue(os.path.islink(link_bank) and os.path.islink(labels))

    def test_common_pca_skipped_with_one_feature(self):
        # DEC2026 (PR #243 review 2): one distance feature gives one PC; the PCA is skipped with a warning
        bank = os.path.join(self.tmp, 'resid_bank')
        write_bank(bank, two_domain_coords(n_struct=12))
        out = os.path.join(self.tmp, 'out_onepair')
        proc = self.run_script(['common', bank, out, '--pca', 'distance', '--max-pairs', '1'])
        self.assertEqual(proc.returncode, 0, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertIn('PCA skipped', proc.stdout)
        self.assertTrue(os.path.exists(os.path.join(out, 'report.pdf')))
        self.assertFalse(os.path.exists(os.path.join(out, 'pca', 'pca_scores.csv')))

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
