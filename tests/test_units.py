"""
Unit tests for CIFcurator's pure functions. Offline, fast, no MUSCLE needed.

Run from the repository root:
    python -m unittest tests.test_units -v
"""
import contextlib
import gzip
import io
import itertools
import json
import os
import pathlib
import re
import runpy
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
from unittest import mock
from urllib.error import HTTPError

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _support  # noqa: E402  (makes CIFcurator importable from src/)

from CIFcurator import alignmentutils, cifcluster, cifcurator_io, cleanutils, pdbutils  # noqa: E402
from CIFcurator import cifcuratorresiduestandardizationutils as resstd  # noqa: E402
from CIFcurator import cifcuratorchainstandardizationutils as chainstd  # noqa: E402
from CIFcurator import cifcuratormolidcifutils as molidutils  # noqa: E402


def setUpModule():
    _support.quiet_known_warnings()


def quiet():
    """Silence the library's progress printing."""
    return contextlib.redirect_stdout(io.StringIO())


# Minimal mmCIF with every item cleanutils.clean_cif reads, and the categories the atoms refer to.
# Two biological assemblies: assembly 1 = chain A (ALA, GLY; SER not observed), assembly 2 = chain B (SER, LYS, TRP).
ATOM_HEADER = """loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
"""
ATOMS = """ATOM 1 C CA . ALA A 1 1 ? 1.000 1.000 1.000 1.00 10.00 1 ALA A CA 1
ATOM 2 C CA . GLY A 1 2 ? 4.800 1.000 1.000 1.00 10.00 2 GLY A CA 1
ATOM 3 C CA . SER B 2 1 ? 1.000 9.000 1.000 1.00 10.00 1 SER B CA 1
ATOM 4 C CA . LYS B 2 2 ? 4.800 9.000 1.000 1.00 10.00 2 LYS B CA 1
ATOM 5 N NZ . LYS B 2 2 ? 5.800 9.000 1.000 1.00 10.00 2 LYS B NZ 1
ATOM 6 C CA . TRP B 2 3 ? 8.600 9.000 1.000 1.00 10.00 3 TRP B CA 1
"""
COMMON = """data_9XYZ
#
_entry.id 9XYZ
#
_citation.title 'A synthetic test structure'
_citation.year 2026
_citation.pdbx_database_id_DOI ?
#
_citation_author.name 'Tester, T.'
#
_exptl.method 'X-RAY DIFFRACTION'
#
_refine.pdbx_refine_id 'X-RAY DIFFRACTION'
_refine.ls_d_res_high 2.00
#
loop_
_entity.id
_entity.type
_entity.src_method
_entity.pdbx_description
1 polymer man 'Test protein'
2 polymer man "Other: test protein's B chain"
#
loop_
_entity_poly.entity_id
_entity_poly.type
1 polypeptide(L)
2 polypeptide(L)
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
_entity_poly_seq.hetero
1 1 ALA n
1 2 GLY n
1 3 SER n
2 1 SER n
2 2 LYS n
2 3 TRP n
#
loop_
_chem_comp.id
_chem_comp.type
_chem_comp.mon_nstd_flag
_chem_comp.name
_chem_comp.formula
ALA 'L-peptide linking' y ALANINE 'C3 H7 N O2'
GLY 'peptide linking' y GLYCINE 'C2 H5 N O2'
LYS 'L-peptide linking' y LYSINE 'C6 H15 N2 O2 1'
SER 'L-peptide linking' y SERINE 'C3 H7 N O3'
TRP 'L-peptide linking' y TRYPTOPHAN 'C11 H12 N2 O2'
#
loop_
_struct_asym.id
_struct_asym.pdbx_blank_PDB_chainid_flag
_struct_asym.entity_id
A N 1
B N 2
#
loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.entity_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.mon_id
_pdbx_poly_seq_scheme.ndb_seq_num
_pdbx_poly_seq_scheme.pdb_seq_num
_pdbx_poly_seq_scheme.auth_seq_num
_pdbx_poly_seq_scheme.pdb_mon_id
_pdbx_poly_seq_scheme.auth_mon_id
_pdbx_poly_seq_scheme.pdb_strand_id
_pdbx_poly_seq_scheme.pdb_ins_code
_pdbx_poly_seq_scheme.hetero
A 1 1 ALA 1 1 1 ALA ALA A . n
A 1 2 GLY 2 2 2 GLY GLY A . n
A 1 3 SER 3 3 ? ? ? A . n
B 2 1 SER 1 1 1 SER SER B . n
B 2 2 LYS 2 2 2 LYS LYS B . n
B 2 3 TRP 3 3 3 TRP TRP B . n
#
"""
TWO_ASSEMBLIES = COMMON + """loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 1 A
2 1 B
#
""" + ATOM_HEADER + ATOMS + "#\n"
ONE_ASSEMBLY = COMMON + """_pdbx_struct_assembly_gen.assembly_id 1
_pdbx_struct_assembly_gen.oper_expression 1
_pdbx_struct_assembly_gen.asym_id_list A,B
#
""" + ATOM_HEADER + ATOMS + "#\n"
# A wwPDB assembly file, as downloaded in Step 1: no assembly tables, and the PDB ID is hidden.
ASSEMBLY_FILE = COMMON.replace('9XYZ', 'XXXX') + ATOM_HEADER + ATOMS + "#\n"
# OCT2026: an AlphaFold DB model, as downloaded by download_csm_from_keyword: no assembly tables and no
# experimental method (_exptl, _refine)
CSM_FILE = (COMMON.replace('9XYZ', 'AF-P99999-F1')
            .replace("_exptl.method 'X-RAY DIFFRACTION'\n#\n", '')
            .replace("_refine.pdbx_refine_id 'X-RAY DIFFRACTION'\n_refine.ls_d_res_high 2.00\n#\n", '')
            + ATOM_HEADER + ATOMS + "#\n")


class TempDirTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='cifc_unit_')
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def write(self, relpath, text):
        path = os.path.join(self.tmp, relpath)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'w') as f:
            f.write(text)
        return path


class TestResnConvert(unittest.TestCase):
    def test_standard_amino_acids(self):
        self.assertEqual(''.join(alignmentutils.ResnConvert(r) for r in ['MET', 'ALA', 'TRP', 'LYS']), 'MAWK')

    def test_modified_nucleotides_map_to_parent(self):
        self.assertEqual(alignmentutils.ResnConvert('PSU'), 'U')
        self.assertEqual(alignmentutils.ResnConvert('7MG'), 'G')

    def test_dna(self):
        # Before NOV2026 DNA residues were X; DNA chains must also be scored as nucleic acids in Step 4
        dna = ''.join(alignmentutils.ResnConvert(r) for r in ['DG', 'DA', 'DC', 'DT', 'DU', 'DI', 'DN'])
        self.assertEqual(dna, 'GACTUNN')
        self.assertLessEqual(set(dna), alignmentutils.NUCLEIC_LETTERS)

    def test_unknown_residue_is_X(self):
        self.assertEqual(alignmentutils.ResnConvert('HOH'), 'X')
        self.assertEqual(alignmentutils.ResnConvert('UNK'), 'X')


class TestGapPercentages(TempDirTestCase):
    def test_calculate_gap_percentages(self):
        gaps = alignmentutils.calculate_gap_percentages(['AC-D', 'A--D', 'ACGD', 'A--D'])
        self.assertEqual(list(gaps), [0.0, 50.0, 75.0, 0.0])

    def test_read_fasta_files(self):
        path = self.write('aln.fasta', '> Seq s1\nAC-\nDE\n> Seq s2\nA--DE\n')
        self.assertEqual(alignmentutils.read_fasta_files(path), ['AC-DE', 'A--DE'])


class TestScoreSequenceAlignment(unittest.TestCase):
    def test_identical(self):
        self.assertEqual(alignmentutils.ScoreSequenceAlignment('ACDE', 'ACDE'), 1.0)

    def test_fraction_of_reference_positions(self):
        self.assertEqual(alignmentutils.ScoreSequenceAlignment('AC-E', 'ACDF'), 0.5)

    def test_gaps_in_both_count_as_match(self):
        # Exact-identity scoring: '-' == '-' counts. Documented here so a change is noticed.
        self.assertEqual(alignmentutils.ScoreSequenceAlignment('A-', 'A-'), 1.0)



class TestPairwiseAlignment(TempDirTestCase):
    """NOV2026: Step 4 pairwise alignments with Biopython instead of a MUSCLE run (and a 1 s wait) per pair."""
    # Chain A of 1aw1 and of 2y62 (TIM, two organisms)
    TIM_1AW1 = ('MRHPVVMGNWKLNGSKEMVVDLLNGLNAELEGVTGVDVAVAPPALFVDLAERTLTEAGSAIILGAQNTDLNNSGAFTGDMSPAMLKEFGATHI'
                'IIGHSERREYHAESDEFVAKKFAFLKENGLTPVLCIGESDAQNEAGETMAVCARQLDAVINTQGVEALEGAIIAYEPIWAIGTGKAATAEDAQRI'
                'HAQIRAHIAEKSEAVAKNVVIQYGGSVKPENAAAYFAQPDIDGALVGGAALDAKSFAAIAKAAAEAKA')
    TIM_2Y62 = ('MSAKPQPIAAANWKCNGTTASIEKLVQVFNEHTISHDVQCVVAPTFVHIPLVQAKLRNPKYVISAQNAIAKSGAFTGEVSMPILKDIGVHWVIL'
                'GHSERRTYYGETDEIVAQKVSEACKQGFMVIACIGETLQQREANQTAKVVLSQTSAIAAKLTKDAWNQVVLAYEPVWAIGTGKVATPEQAQEVHL'
                'LLRKWVSENIGTDVAAKLRILYGGSVNAANAATLYAKPDINGFLVGGASLKPEFRDIIDATR')

    def setUp(self):
        super().setUp()
        alignmentutils.PairwiseIdentity.cache_clear()
        self.addCleanup(alignmentutils.PairwiseIdentity.cache_clear)

    def assert_aligned(self, aligned, seqs):
        self.assertEqual(len(aligned[0]), len(aligned[1]))
        self.assertEqual([a.replace('-', '') for a in aligned], list(seqs))

    def test_scores_close_to_muscle(self):
        # MUSCLE 5.3 scores, from the old AlignSequences: 1.000, 0.381, 0.250, 0.961
        a = self.TIM_1AW1
        cases = [(a, 1.0), (self.TIM_2Y62, 0.381), (self.TIM_2Y62[40:200], 0.250), (a[:100] + 'WWWWW' + a[110:], 0.961)]
        for other, muscle in cases:
            with self.subTest(length=len(other)):
                aligned = alignmentutils.AlignPair(a, other)
                self.assert_aligned(aligned, (a, other))
                self.assertAlmostEqual(alignmentutils.PairwiseIdentity(a, other), muscle, delta=0.01)

    def test_mutant_above_and_homolog_below_threshold(self):
        # Step 4 keeps a chain whose ID matches the standard when the score is at least 0.85
        a = self.TIM_1AW1
        self.assertGreaterEqual(alignmentutils.PairwiseIdentity(a, a[:120] + 'G' + a[121:]), 0.85)
        self.assertLess(alignmentutils.PairwiseIdentity(a, self.TIM_2Y62), 0.85)

    def test_unknown_letters_and_nucleic_acids(self):
        # X (unknown residue), U (from modified nucleotides) and O are given back as they came
        for seqs in [('MKVXAAG', 'MKVLAAG'), ('MKVUAAGO', 'MKVLAAG'), ('ACGUACGU', 'ACGUCGU'), ('ACGU', 'MKVL')]:
            with self.subTest(seqs=seqs):
                self.assert_aligned(alignmentutils.AlignPair(*seqs), seqs)
        self.assertEqual(alignmentutils.PairwiseIdentity('ACGUACGU', 'ACGUACGU'), 1.0)

    def test_empty_sequence(self):
        self.assertEqual(alignmentutils.AlignPair('', 'MKV'), ['---', 'MKV'])
        self.assertEqual(alignmentutils.PairwiseIdentity('MKV', ''), 0.0)

    def test_scores_are_remembered(self):
        for _ in range(3):
            alignmentutils.PairwiseIdentity(self.TIM_1AW1, self.TIM_2Y62)
        info = alignmentutils.PairwiseIdentity.cache_info()
        self.assertEqual((info.misses, info.hits), (1, 2))

    def test_two_sequences_do_not_start_muscle(self):
        with mock.patch.object(alignmentutils.subprocess, 'run') as run:
            aligned = alignmentutils.AlignSequences(['MKVLAAG', 'MKLAAG'])
        run.assert_not_called()
        self.assert_aligned(aligned, ('MKVLAAG', 'MKLAAG'))

    def test_muscle_is_waited_for(self):
        # More than two sequences still go to MUSCLE; the result is read once it is done, in input order
        def fake_muscle(cmd, check):
            fafile, afafile = cmd[2], cmd[4]
            with open(fafile) as f:
                records = f.read().split('>')[1:]
            with open(afafile, 'w') as f:
                for record in reversed(records):  # as if MUSCLE had reordered them
                    header, seq = record.split('\n', 1)
                    f.write('>' + header + '\n' + seq.strip().upper() + '\n')
        cwd = os.getcwd()
        os.chdir(self.tmp)
        self.addCleanup(os.chdir, cwd)
        with mock.patch.object(alignmentutils.subprocess, 'run', side_effect=fake_muscle):
            aligned = alignmentutils.AlignSequences(['mkv', 'mkl', 'mka'])
        self.assertEqual(aligned, ['MKV', 'MKL', 'MKA'])
        self.assertEqual(os.listdir(self.tmp), [])  # no Seq.fa or Seq.afa left in the current directory

    def test_missing_muscle_is_an_error(self):
        with mock.patch.object(alignmentutils.subprocess, 'run', side_effect=FileNotFoundError('muscle')):
            with self.assertRaisesRegex(RuntimeError, 'muscle was not found'):
                alignmentutils.run_muscle(['-version'])

    def test_failed_msa_leaves_no_alignment_to_reuse(self):
        # Step 5 reuses an existing <chain>.fasta (A_b.fasta for chain Ab), so a failed MUSCLE run must not leave one behind
        name = os.path.join(self.tmp, 'A')
        failed = subprocess.CalledProcessError(1, ['muscle'])
        with mock.patch.object(alignmentutils.subprocess, 'run', side_effect=failed):
            with self.assertRaises(subprocess.CalledProcessError):
                alignmentutils.AlignSequenceResNum(['MKV', 'MKL'], name, ['s1', 's2'])
        self.assertFalse(os.path.exists(name + '.fasta'))

    def fake_msa(self, calls):
        # Pads every sequence with gaps to the longest one, and records the MUSCLE mode and input sequences
        def fake_muscle(cmd, check):
            mode, fafile, afafile = cmd[1], cmd[2], cmd[4]
            with open(fafile) as f:
                records = [r.split('\n', 1) for r in f.read().split('>')[1:]]
            calls.append((mode, [seq.strip() for _, seq in records]))
            width = max(len(seq.strip()) for _, seq in records)
            with open(afafile, 'w') as f:
                for header, seq in records:
                    f.write('>' + header + '\n' + seq.strip().ljust(width, '-') + '\n')
        return fake_muscle

    def test_msa_uses_super5_for_long_sequences(self):
        name = os.path.join(self.tmp, 'A')
        calls = []
        with mock.patch.object(alignmentutils.subprocess, 'run', side_effect=self.fake_msa(calls)):
            aligned, _ = alignmentutils.AlignSequenceResNum(['MKVLAAGLLA', 'MKVLAAGLL'], name, ['s1', 's2'])
        self.assertEqual([mode for mode, _ in calls], ['-super5'])
        self.assertEqual(aligned, {'s1': 'MKVLAAGLLA', 's2': 'MKVLAAGLL-'})

    def test_msa_short_sequence_uses_align(self):
        # muscle -super5 crashes on sequences shorter than 8 (assert L >= m_WordLength), e.g. a few nucleotides
        name = os.path.join(self.tmp, 'Tb')
        calls = []
        with mock.patch.object(alignmentutils.subprocess, 'run', side_effect=self.fake_msa(calls)):
            aligned, _ = alignmentutils.AlignSequenceResNum(['ACGTACGTACGT', 'ACGTACGTACG', 'ACG'], name,
                                                            ['s1', 's2', 's3'])
        self.assertEqual([mode for mode, _ in calls], ['-align'])
        self.assertEqual(aligned['s3'], 'ACG---------')
        self.assertTrue(os.path.exists(os.path.join(self.tmp, 'T_b.fasta')))
        self.assertFalse(os.path.exists(os.path.join(self.tmp, 'T_b.fasta.part')))

    def test_msa_empty_sequences_are_gaps(self):
        # MUSCLE crashes on empty sequences: they are left out of MUSCLE and written as all gaps
        name = os.path.join(self.tmp, 'Tb')
        calls = []
        with mock.patch.object(alignmentutils.subprocess, 'run', side_effect=self.fake_msa(calls)):
            aligned, _ = alignmentutils.AlignSequenceResNum(['ACGTACGTACGT', '', 'ACGTACGTACG'], name,
                                                            ['s1', 's2', 's3'])
        self.assertEqual(calls, [('-super5', ['ACGTACGTACGT', 'ACGTACGTACG'])])
        self.assertEqual(aligned, {'s1': 'ACGTACGTACGT', 's3': 'ACGTACGTACG-', 's2': '------------'})
        self.assertEqual(sorted(os.listdir(self.tmp)), ['T_b.fa', 'T_b.fasta'])  # all sequences kept in T_b.fa
        with open(os.path.join(self.tmp, 'T_b.fa')) as f:
            self.assertEqual(f.read().count('>'), 3)

    def test_case_safe_name(self):
        self.assertEqual(alignmentutils.case_safe_name('Ab'), 'A_b')
        self.assertEqual(alignmentutils.case_safe_name('AB'), 'AB')
        self.assertEqual(alignmentutils.case_safe_name('A1b'), 'A1_b')
        self.assertEqual(alignmentutils.case_safe_name(os.path.join('Some', 'Ab')), os.path.join('Some', 'A_b'))

    def test_msa_chains_differing_only_in_case(self):
        # NOV2026: on macOS AB.fasta and Ab.fasta are the same file, so chain Ab reused the alignment of chain AB
        # (other structures) and Step 5 crashed with a KeyError
        calls = []
        with mock.patch.object(alignmentutils.subprocess, 'run', side_effect=self.fake_msa(calls)):
            first, _ = alignmentutils.AlignSequenceResNum(['MKVLAAGLLA', 'MKVLAAGLL'],
                                                          os.path.join(self.tmp, 'AB'), ['s1', 's2'])
            second, _ = alignmentutils.AlignSequenceResNum(['GGSSGGSSGG', 'GGSSGGSSG'],
                                                           os.path.join(self.tmp, 'Ab'), ['s3', 's4'])
        self.assertEqual(len(calls), 2)  # the second chain was aligned, not read from AB.fasta
        self.assertEqual(sorted(first), ['s1', 's2'])
        self.assertEqual(sorted(second), ['s3', 's4'])
        self.assertEqual(sorted(f for f in os.listdir(self.tmp) if f.endswith('.fasta')), ['AB.fasta', 'A_b.fasta'])

    def test_msa_single_sequence_skips_muscle(self):
        # MUSCLE also crashes with only one (non-empty) sequence
        name = os.path.join(self.tmp, 'A')
        with mock.patch.object(alignmentutils.subprocess, 'run') as run:
            aligned, _ = alignmentutils.AlignSequenceResNum(['MKV', ''], name, ['s1', 's2'])
        run.assert_not_called()
        self.assertEqual(aligned, {'s1': 'MKV', 's2': '---'})

class TestPdbUtils(TempDirTestCase):
    # As in the wwPDB beta archive pdb_seqres.fasta.gz (extended PDB IDs)
    SEQRES = (">pdb_0000101m_A mol:protein length:154  MYOGLOBIN\n"
              "MVLSEGEWQLVLHVWAKVEAD\n"
              ">pdb_00001aw1_A mol:protein length:255  TRIOSEPHOSPHATE ISOMERASE\n"
              "ARKFFVGGNWKMNGDKK\n"
              ">pdb_00001aw1_B mol:protein length:255  TRIOSEPHOSPHATE ISOMERASE\n"
              "ARKFFVGGNWKMNGDKK\n"
              ">pdb_00002y62_A mol:protein length:251  Triosephosphate isomerase\n"
              "MAPRKFFVGGNWKMNG\n")
    IDS = ['pdb_00001aw1', 'pdb_00002y62']

    def setUp(self):
        super().setUp()
        # One attempt only, so a failure is raised at once; the retry tests set their own values
        for name, value in [('DOWNLOAD_ATTEMPTS', 1), ('DOWNLOAD_WAIT', 0)]:
            patcher = mock.patch.object(pdbutils, name, value)
            patcher.start()
            self.addCleanup(patcher.stop)

    def test_extended_pdbid(self):
        for pdbid in ['1aw1', '1AW1', 'pdb_00001aw1', 'PDB_00001AW1', ' 1aw1\n']:
            with self.subTest(pdbid=pdbid):
                self.assertEqual(pdbutils.extended_pdbid(pdbid), 'pdb_00001aw1')
        for bad in ['1aw', 'pdb_1aw1', 'pdb_00001aw1x', '1aw1+01']:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                pdbutils.extended_pdbid(bad)

    def test_entry_url_hashes_on_characters_before_the_last(self):
        self.assertEqual(pdbutils.entry_url('1AW1'),
                         'https://files-beta.wwpdb.org/pub/wwpdb/pdb/data/entries/aw/pdb_00001aw1/')
        self.assertEqual(pdbutils.entry_url('pdb_1abc5678'),
                         'https://files-beta.wwpdb.org/pub/wwpdb/pdb/data/entries/67/pdb_1abc5678/')

    def test_get_idset_from_metadata(self):
        meta = ['>pdb_00001aw1_B mol:protein', '>pdb_00002y62_A mol:protein', '>pdb_00001aw1_A mol:protein']
        self.assertEqual(pdbutils.get_idset_from_metadata(meta), self.IDS)

    def test_get_idset_from_legacy_metadata(self):
        meta = ['>1aw1_B mol:protein', '>2y62_A mol:protein', '>pdb_00001aw1_A mol:protein']
        self.assertEqual(pdbutils.get_idset_from_metadata(meta), self.IDS)

    def test_keyword_search_is_case_insensitive_and_returns_next_line(self):
        seqfile = self.write('seqres.txt', self.SEQRES)
        seqs, meta = pdbutils.retrieve_sequence_from_PDB('triosephosphate isomerase', mode='metadata',
                                                         update=False, seqfile=seqfile)
        self.assertEqual(pdbutils.get_idset_from_metadata(meta), self.IDS)
        self.assertEqual([s.strip() for s in seqs], ['ARKFFVGGNWKMNGDKK', 'ARKFFVGGNWKMNGDKK', 'MAPRKFFVGGNWKMNG'])

    def test_sequence_search_returns_preceding_header(self):
        seqfile = self.write('seqres.txt', self.SEQRES)
        seqs, meta = pdbutils.retrieve_sequence_from_PDB('FFVGGNWKMNG', mode='sequence',
                                                         update=False, seqfile=seqfile)
        self.assertEqual(len(seqs), 3)
        self.assertEqual(pdbutils.get_idset_from_metadata(meta), self.IDS)

    def test_keyword_is_matched_as_plain_text(self):
        seqfile = self.write('seqres.txt', '>pdb_00001abc_A mol:protein length:4  NAD(P)H DEHYDROGENASE\nMKLV\n'
                                           '>pdb_00002abc_A mol:protein length:4  NADPH DEHYDROGENASE\nMKLW\n')
        seqs, meta = pdbutils.retrieve_sequence_from_PDB('nad(p)h', mode='metadata', update=False, seqfile=seqfile)
        self.assertEqual(pdbutils.get_idset_from_metadata(meta), ['pdb_00001abc'])
        seqs, meta = pdbutils.retrieve_sequence_from_PDB('NAD(P', mode='metadata', update=False, seqfile=seqfile)
        self.assertEqual(pdbutils.get_idset_from_metadata(meta), ['pdb_00001abc'])

    def test_keyword_is_matched_as_regex_on_request(self):
        seqfile = self.write('seqres.txt', '>pdb_00001abc_A mol:protein length:4  TRIOSE-PHOSPHATE ISOMERASE\nMKLV\n'
                                           '>pdb_00002abc_A mol:protein length:4  TRIOSEPHOSPHATE ISOMERASE\nMKLW\n'
                                           '>pdb_00003abc_A mol:protein length:4  TRIOSE PHOSPHATE KINASE\nMKLY\n')
        seqs, meta = pdbutils.retrieve_sequence_from_PDB('triose-?phosphate isomerase', mode='metadata',
                                                         update=False, seqfile=seqfile, regex=True)
        self.assertEqual(pdbutils.get_idset_from_metadata(meta), ['pdb_00001abc', 'pdb_00002abc'])
        seqs, meta = pdbutils.retrieve_sequence_from_PDB('triose-?phosphate isomerase', mode='metadata',
                                                         update=False, seqfile=seqfile)
        self.assertEqual(len(meta), 0)

    def test_failed_update_keeps_existing_seqfile(self):
        class Short(io.BytesIO):
            def info(self):
                return {'Content-Length': '4096'}
        seqfile = self.write('seqres.txt', self.SEQRES)
        with mock.patch.object(pdbutils, 'urlopen', return_value=Short(b'\x1f\x8b')):
            with self.assertRaises(pdbutils.ContentTooShortError):
                pdbutils.retrieve_sequence_from_PDB('triosephosphate isomerase', mode='metadata',
                                                    update=True, seqfile=seqfile)
        with open(seqfile) as f:
            self.assertEqual(f.read(), self.SEQRES)
        self.assertEqual(os.listdir(self.tmp), ['seqres.txt'])

    def test_update_replaces_existing_seqfile(self):
        seqfile = self.write('seqres.txt', self.SEQRES)
        new = self.SEQRES.replace('2y62', '3y62')
        class Response(io.BytesIO):
            def info(self):
                return {}
        with mock.patch.object(pdbutils, 'urlopen', return_value=Response(gzip.compress(new.encode()))), quiet():
            seqs, meta = pdbutils.retrieve_sequence_from_PDB('triosephosphate isomerase', mode='metadata',
                                                             update=True, seqfile=seqfile)
        self.assertEqual(pdbutils.get_idset_from_metadata(meta), ['pdb_00001aw1', 'pdb_00003y62'])
        with open(seqfile) as f:
            self.assertEqual(f.read(), new)

    def test_download_from_url(self):
        src = pathlib.Path(self.write('remote/file.cif', 'data_TEST\n'))
        target = os.path.join(self.tmp, 'local.cif')
        with quiet():
            pdbutils.download_from_url(src.as_uri(), target)
        with open(target) as f:
            self.assertEqual(f.read(), 'data_TEST\n')

    def test_download_from_url_rejects_truncated_response(self):
        class Short(io.BytesIO):
            def info(self):
                return {'Content-Length': '4096'}
        target = os.path.join(self.tmp, 'local.cif')
        with mock.patch.object(pdbutils, 'urlopen', return_value=Short(b'data_TEST\n')):
            with self.assertRaises(pdbutils.ContentTooShortError):
                pdbutils.download_from_url('https://example.org/file.cif', target)
        self.assertEqual(os.listdir(self.tmp), [])

    def test_download_from_url_concurrent_calls_do_not_share_staging_file(self):
        # While the first call is reading, a second, truncated download of the same target
        # runs and fails. The first must still publish its own complete data.
        target = os.path.join(self.tmp, 'local.cif')
        test = self

        class Response(io.BytesIO):
            def __init__(self, data, length):
                super().__init__(data)
                self.length = length

            def info(self):
                return {'Content-Length': str(self.length)}

        class Interrupted(Response):
            def read(self, *args):
                if self.tell() == 0:
                    with test.assertRaises(pdbutils.ContentTooShortError):
                        pdbutils.download_from_url('https://example.org/file.cif', target)
                return super().read(*args)

        full = b'data_TEST\n' * 100
        responses = iter([Interrupted(full, len(full)), Response(b'data_', len(full))])
        with mock.patch.object(pdbutils, 'urlopen', side_effect=lambda url, **kw: next(responses)), quiet():
            pdbutils.download_from_url('https://example.org/file.cif', target)
        with open(target, 'rb') as f:
            self.assertEqual(f.read(), full)
        self.assertEqual(os.listdir(self.tmp), ['local.cif'])

    def test_download_pdb_from_id_builds_beta_url(self):
        with mock.patch.object(pdbutils, 'download_from_url') as dl:
            pdbutils.download_pdb_from_id('1AW1', download_dir='/some/dir')
        dl.assert_called_once_with('https://files-beta.wwpdb.org/download/pdb_00001aw1.cif.gz',
                                   '/some/dir/pdb_00001aw1.cif', gunzip=True)

    def test_retrieve_seqfile_from_beta_archive(self):
        with mock.patch.object(pdbutils, 'download_from_url') as dl:
            pdbutils.retrieve_seqfile(seqfile='/some/dir/seqres.txt')
        dl.assert_called_once_with('https://files-beta.wwpdb.org/pub/wwpdb/pdb/derived_data/pdb_seqres.fasta.gz',
                                   '/some/dir/seqres.txt', gunzip=True)

    def test_download_from_url_gunzip(self):
        src = os.path.join(self.tmp, 'remote.cif.gz')
        with gzip.open(src, 'wb') as f:
            f.write(b'data_TEST\n')
        target = os.path.join(self.tmp, 'local.cif')
        with quiet():
            pdbutils.download_from_url(pathlib.Path(src).as_uri(), target, gunzip=True)
        with open(target) as f:
            self.assertEqual(f.read(), 'data_TEST\n')

    def test_list_assemblies_reads_entry_listing(self):
        listing = ('<a href="../">x</a><a href="pdb_00001aw1-assembly10.cif.gz">x</a>'
                   '<a href="pdb_00001aw1-assembly2.cif.gz">x</a><a href="pdb_00001aw1-assembly1.cif.gz">x</a>')
        with mock.patch.object(pdbutils, 'urlopen', return_value=io.BytesIO(listing.encode())) as op:
            names = pdbutils.list_assemblies_from_id('1AW1')
        op.assert_called_once_with('https://files-beta.wwpdb.org/pub/wwpdb/pdb/data/entries/aw/pdb_00001aw1/assemblies/',
                                   timeout=pdbutils.DOWNLOAD_TIMEOUT)
        self.assertEqual(names, ['pdb_00001aw1-assembly1.cif.gz', 'pdb_00001aw1-assembly2.cif.gz',
                                 'pdb_00001aw1-assembly10.cif.gz'])

    def test_list_assemblies_of_entry_without_assemblies(self):
        missing = pdbutils.HTTPError('https://example.org/', 404, 'Not Found', {}, None)
        with mock.patch.object(pdbutils, 'urlopen', side_effect=missing):
            self.assertEqual(pdbutils.list_assemblies_from_id('pdb_00001aw1'), [])

    def test_download_from_url_retries_after_dropped_connection(self):
        # NOV2026: files-beta.wwpdb.org dropped a connection during a TIM run (SSL UNEXPECTED_EOF_WHILE_READING)
        class Response(io.BytesIO):
            def info(self):
                return {}
        dropped = pdbutils.URLError(pdbutils.ssl.SSLEOFError(8, 'EOF occurred in violation of protocol'))
        target = os.path.join(self.tmp, 'local.cif')
        with mock.patch.object(pdbutils, 'DOWNLOAD_ATTEMPTS', 3), \
                mock.patch.object(pdbutils, 'urlopen', side_effect=[dropped, dropped, Response(b'data_TEST\n')]) as op, \
                mock.patch.object(pdbutils.time, 'sleep') as sleep, quiet() as out:
            pdbutils.download_from_url('https://example.org/file.cif', target)
        self.assertEqual(op.call_count, 3)
        self.assertEqual(sleep.call_args_list, [mock.call(0), mock.call(0)])
        self.assertIn('attempt 1/3', out.getvalue())
        with open(target) as f:
            self.assertEqual(f.read(), 'data_TEST\n')
        self.assertEqual(os.listdir(self.tmp), ['local.cif'])

    def test_retries_wait_longer_each_time_then_raise(self):
        dropped = pdbutils.URLError(ConnectionResetError(104, 'Connection reset by peer'))
        with mock.patch.object(pdbutils, 'DOWNLOAD_ATTEMPTS', 4), mock.patch.object(pdbutils, 'DOWNLOAD_WAIT', 5), \
                mock.patch.object(pdbutils, 'urlopen', side_effect=dropped) as op, \
                mock.patch.object(pdbutils.time, 'sleep') as sleep, quiet():
            with self.assertRaises(pdbutils.URLError):
                pdbutils.list_assemblies_from_id('1aw1')
        self.assertEqual(op.call_count, 4)
        self.assertEqual(sleep.call_args_list, [mock.call(5), mock.call(10), mock.call(20)])

    def test_truncated_download_is_retried(self):
        class Response(io.BytesIO):
            def __init__(self, data, length):
                super().__init__(data)
                self.length = length

            def info(self):
                return {'Content-Length': str(self.length)}
        full = gzip.compress(b'data_TEST\n')
        target = os.path.join(self.tmp, 'local.cif')
        with mock.patch.object(pdbutils, 'DOWNLOAD_ATTEMPTS', 2), \
                mock.patch.object(pdbutils, 'urlopen', side_effect=[Response(full[:5], len(full)), Response(full, len(full))]), \
                mock.patch.object(pdbutils.time, 'sleep'), quiet():
            pdbutils.download_from_url('https://example.org/file.cif.gz', target, gunzip=True)
        with open(target) as f:
            self.assertEqual(f.read(), 'data_TEST\n')
        self.assertEqual(os.listdir(self.tmp), ['local.cif'])

    def test_permanent_errors_are_not_retried(self):
        for error in [pdbutils.HTTPError('https://example.org/', 404, 'Not Found', {}, None),
                      pdbutils.HTTPError('https://example.org/', 403, 'Forbidden', {}, None),
                      PermissionError(13, 'Permission denied')]:
            with self.subTest(error=error), mock.patch.object(pdbutils, 'DOWNLOAD_ATTEMPTS', 5), \
                    mock.patch.object(pdbutils, 'urlopen', side_effect=error) as op, \
                    mock.patch.object(pdbutils.time, 'sleep') as sleep:
                with self.assertRaises(type(error)):
                    pdbutils.read_json_from_url('https://example.org/')
                self.assertEqual(op.call_count, 1)
                sleep.assert_not_called()

    def test_server_errors_are_retried(self):
        for code in [429, 500, 503]:
            error = pdbutils.HTTPError('https://example.org/', code, 'Busy', {}, None)
            with self.subTest(code=code), mock.patch.object(pdbutils, 'DOWNLOAD_ATTEMPTS', 2), \
                    mock.patch.object(pdbutils, 'urlopen', side_effect=[error, io.BytesIO(b'{"a": 1}')]) as op, \
                    mock.patch.object(pdbutils.time, 'sleep'), quiet():
                self.assertEqual(pdbutils.read_json_from_url('https://example.org/'), {'a': 1})
                self.assertEqual(op.call_count, 2)

    def test_download_assemblies_from_id_builds_beta_urls(self):
        names = ['pdb_00001aw1-assembly1.cif.gz', 'pdb_00001aw1-assembly2.cif.gz', 'pdb_00001aw1-assembly10.cif.gz']
        with mock.patch.object(pdbutils, 'list_assemblies_from_id', return_value=names), \
                mock.patch.object(pdbutils, 'download_from_url') as dl:
            pdbutils.download_assemblies_from_id('1aw1', download_dir='/some/dir')
        url = 'https://files-beta.wwpdb.org/pub/wwpdb/pdb/data/entries/aw/pdb_00001aw1/assemblies/'
        self.assertEqual(dl.call_args_list, [
            mock.call(url + 'pdb_00001aw1-assembly1.cif.gz', '/some/dir/pdb_00001aw1+01.cif', gunzip=True),
            mock.call(url + 'pdb_00001aw1-assembly2.cif.gz', '/some/dir/pdb_00001aw1+02.cif', gunzip=True),
            mock.call(url + 'pdb_00001aw1-assembly10.cif.gz', '/some/dir/pdb_00001aw1+10.cif', gunzip=True)])


    # NOV2026: a run that was interrupted picks up where it stopped
    def test_is_complete_cif(self):
        lines = ASSEMBLY_FILE.splitlines(keepends=True)
        cases = {'assembly.cif': (ASSEMBLY_FILE, True), 'csm.cif': (CSM_FILE, True),
                 'spaces.cif': (ASSEMBLY_FILE + '\n \n', True), 'cut.cif': (''.join(lines[:-3]), False),
                 'cut_in_line.cif': (ASSEMBLY_FILE[:-10], False), 'empty.cif': ('', False),
                 'html.cif': ('<html>Error</html>\n#\n', False)}
        for name, (text, complete) in cases.items():
            with self.subTest(name=name):
                self.assertEqual(pdbutils.is_complete_cif(self.write(name, text)), complete)
        self.assertFalse(pdbutils.is_complete_cif(os.path.join(self.tmp, 'missing.cif')))

    def test_download_assemblies_keeps_complete_files(self):
        names = ['pdb_00001aw1-assembly1.cif.gz', 'pdb_00001aw1-assembly2.cif.gz', 'pdb_00001aw1-assembly3.cif.gz']
        self.write('pdb_00001aw1+01.cif', ASSEMBLY_FILE)
        self.write('pdb_00001aw1+02.cif', ASSEMBLY_FILE[:len(ASSEMBLY_FILE)//2])
        url = 'https://files-beta.wwpdb.org/pub/wwpdb/pdb/data/entries/aw/pdb_00001aw1/assemblies/'
        with mock.patch.object(pdbutils, 'list_assemblies_from_id', return_value=names), \
                mock.patch.object(pdbutils, 'download_from_url') as dl, quiet() as out:
            pdbutils.download_assemblies_from_id('1aw1', download_dir=self.tmp)
        self.assertEqual(dl.call_args_list, [
            mock.call(url + 'pdb_00001aw1-assembly2.cif.gz', self.tmp + '/pdb_00001aw1+02.cif', gunzip=True),
            mock.call(url + 'pdb_00001aw1-assembly3.cif.gz', self.tmp + '/pdb_00001aw1+03.cif', gunzip=True)])
        self.assertIn('kept ' + self.tmp + '/pdb_00001aw1+01.cif', out.getvalue())
        self.assertIn(self.tmp + '/pdb_00001aw1+02.cif is incomplete', out.getvalue())
        with mock.patch.object(pdbutils, 'list_assemblies_from_id', return_value=names), \
                mock.patch.object(pdbutils, 'download_from_url') as dl, quiet():
            pdbutils.download_assemblies_from_id('1aw1', download_dir=self.tmp, redownload=True)
        self.assertEqual(dl.call_count, 3)

    def test_interrupted_download_picks_up_where_it_stopped(self):
        # As in the TIM run: the connection drops while the 3rd of 4 files is requested
        projdir = os.path.join(self.tmp, 'proj')
        os.mkdir(projdir)
        meta = ['>pdb_00001aw1_A mol:protein length:255  TRIOSEPHOSPHATE ISOMERASE\n',
                '>pdb_00002y62_A mol:protein length:251  Triosephosphate isomerase\n']
        listings = {'pdb_00001aw1': 2, 'pdb_00002y62': 2}
        requested = []

        def urlopen(url, timeout=None):
            requested.append(url)
            pdbid = re.search(r'(pdb_[0-9a-z]{8})/assemblies/', url).group(1)
            if url.endswith('/assemblies/'):
                links = ''.join('<a href="{0}-assembly{1}.cif.gz">x</a>'.format(pdbid, n)
                                for n in range(1, listings[pdbid]+1))
                return io.BytesIO(links.encode())
            if dropped and url.endswith('pdb_00002y62-assembly1.cif.gz'):
                raise pdbutils.URLError(pdbutils.ssl.SSLEOFError(8, 'EOF occurred in violation of protocol'))
            data = gzip.compress(ASSEMBLY_FILE.encode())

            class Response(io.BytesIO):
                def info(self):
                    return {'Content-Length': str(len(data))}
            return Response(data)

        dropped = True
        with mock.patch.object(pdbutils, 'urlopen', side_effect=urlopen), quiet():
            with self.assertRaises(pdbutils.URLError):
                pdbutils.download_pdb_from_metadata(meta, projdir=projdir)
        raw = os.path.join(projdir, 'raw_bank')
        self.assertEqual(sorted(os.listdir(raw)), ['pdb_00001aw1+01.cif', 'pdb_00001aw1+02.cif'])
        for name in os.listdir(raw):
            self.assertTrue(pdbutils.is_complete_cif(os.path.join(raw, name)))
        dropped = False
        requested.clear()
        with mock.patch.object(pdbutils, 'urlopen', side_effect=urlopen), quiet():
            pdbutils.download_pdb_from_metadata(meta, projdir=projdir)
        self.assertEqual([u.rsplit('/', 1)[-1] for u in requested if u.endswith('.gz')],
                         ['pdb_00002y62-assembly1.cif.gz', 'pdb_00002y62-assembly2.cif.gz'])
        self.assertEqual(sorted(os.listdir(raw)), ['pdb_00001aw1+01.cif', 'pdb_00001aw1+02.cif',
                                                   'pdb_00002y62+01.cif', 'pdb_00002y62+02.cif'])

class TestRetrieveSequencesMatching(TempDirTestCase):
    """OCT2026: Step 1 search by sequence, reading pdb_seqres once for all the reference sequences."""
    SEQRES = (">pdb_00001aaa_A mol:protein length:8  TEST PROTEIN\nMKVLAAGG\n"
              ">pdb_00001aaa_B mol:protein length:8  TEST PROTEIN\nMKVLAAGG\n"
              ">pdb_00002bbb_A mol:protein length:12  TAGGED TEST PROTEIN\nHHHHMKVLAAGG\n"
              ">pdb_00003ccc_A mol:protein length:12  LONGER TEST PROTEIN\nMKVLAAGGWWWW\n"
              ">pdb_00004ddd_A mol:protein length:6  OTHER PROTEIN\nPPPPPP\n"
              ">pdb_00005eee_A mol:protein length:6  OTHER PROTEIN\npppppp\n"
              ">pdb_00006fff_A mol:na length:4  RNA\nACGU\n")

    def test_same_chains_as_one_search_per_reference_sequence(self):
        seqfile = self.write('seqres.txt', self.SEQRES)
        # As in the Step 1 notebook: reference sequences keep their newline, and some repeat
        ref_sequences = ['MKVLAAGG\n', 'MKVLAAGG\n', 'PPPPPP\n']
        old_seq, old_met = [], []
        for seq in ref_sequences:
            s, m = pdbutils.retrieve_sequence_from_PDB(seq, mode='sequence', update=False, seqfile=seqfile)
            old_seq += list(s)
            old_met += list(m)
        new_seq, new_met = pdbutils.retrieve_sequences_matching_from_PDB(ref_sequences, seqfile)
        self.assertEqual(set(zip(new_met, new_seq)), set(zip(old_met, old_seq)))
        # Each chain once, in the order of the file; 3ccc_A only has the reference sequence in the middle
        self.assertEqual([m.split()[0] for m in new_met],
                         ['>pdb_00001aaa_A', '>pdb_00001aaa_B', '>pdb_00002bbb_A', '>pdb_00004ddd_A', '>pdb_00005eee_A'])
        self.assertEqual(pdbutils.get_idset_from_metadata(new_met),
                         ['pdb_00001aaa', 'pdb_00002bbb', 'pdb_00004ddd', 'pdb_00005eee'])


class TestCsmDownload(TempDirTestCase):
    """OCT2026: optional download of computed structure models (CSMs) from AlphaFold DB, found with the RCSB Search API."""
    def test_search_csm_from_keyword_asks_for_computational_models(self):
        hits = {'result_set': [{'identifier': 'AF_AFP60174F1'}, {'identifier': 'MA_MABAKCEPC'}]}
        with mock.patch.object(pdbutils, 'read_json_from_url', return_value=hits) as rd:
            self.assertEqual(pdbutils.search_csm_from_keyword('triosephosphate isomerase', max_models=2),
                             ['AF_AFP60174F1', 'MA_MABAKCEPC'])
        url, query = rd.call_args[0]
        self.assertEqual(url, pdbutils.RCSB_SEARCH_URL)
        self.assertEqual(query['query']['parameters']['value'], 'triosephosphate isomerase')
        self.assertEqual(query['request_options']['results_content_type'], ['computational'])
        self.assertEqual(query['request_options']['paginate'], {'start': 0, 'rows': 2})

    def test_search_csm_from_keyword_without_limit_returns_all_hits(self):
        with mock.patch.object(pdbutils, 'read_json_from_url', return_value={'result_set': []}) as rd:
            pdbutils.search_csm_from_keyword('lysozyme')
        self.assertTrue(rd.call_args[0][1]['request_options']['return_all_hits'])

    def test_search_csm_from_keyword_nothing_found(self):
        # The RCSB Search API answers 204 (No Content), read as None
        with mock.patch.object(pdbutils, 'read_json_from_url', return_value=None):
            self.assertEqual(pdbutils.search_csm_from_keyword('no such protein'), [])

    def test_csm_cif_url_from_alphafold_db(self):
        documents = {
            pdbutils.RCSB_ENTRY_URL + 'AF_AFP60174F1':
                {'rcsb_comp_model_provenance': {'entry_id': 'AF-P60174-F1', 'source_db': 'AlphaFoldDB'}},
            pdbutils.AFDB_API_URL + 'P60174':
                [{'entryId': 'AF-P60174-F1', 'cifUrl': 'https://alphafold.ebi.ac.uk/files/AF-P60174-F1-model_v6.cif'}]}
        with mock.patch.object(pdbutils, 'read_json_from_url', side_effect=lambda url: documents[url]):
            self.assertEqual(pdbutils.csm_cif_url('AF_AFP60174F1'),
                             'https://alphafold.ebi.ac.uk/files/AF-P60174-F1-model_v6.cif')

    def test_csm_cif_url_other_databases_are_not_supported(self):
        modelarchive = {'rcsb_comp_model_provenance': {'entry_id': 'ma-bak-cepc', 'source_db': 'ModelArchive'}}
        with mock.patch.object(pdbutils, 'read_json_from_url', return_value=modelarchive):
            self.assertIsNone(pdbutils.csm_cif_url('MA_MABAKCEPC'))

    def test_csm_cif_url_missing_from_alphafold_db(self):
        provenance = {'rcsb_comp_model_provenance': {'entry_id': 'AF-P99999-F1', 'source_db': 'AlphaFoldDB'}}
        def read(url):
            if url.startswith(pdbutils.AFDB_API_URL):
                raise HTTPError(url, 404, 'Not Found', None, None)
            return provenance
        with mock.patch.object(pdbutils, 'read_json_from_url', side_effect=read):
            self.assertIsNone(pdbutils.csm_cif_url('AF_AFP99999F1'))

    def test_csm_file_id_drops_model_version(self):
        self.assertEqual(pdbutils.csm_file_id('https://alphafold.ebi.ac.uk/files/AF-P60174-F1-model_v6.cif'),
                         'AF-P60174-F1')
        self.assertEqual(pdbutils.csm_file_id('https://alphafold.ebi.ac.uk/files/AF-A0A158Q4N9-F1-model_v12.cif'),
                         'AF-A0A158Q4N9-F1')

    def test_download_csm_from_keyword_saves_afid_plus_01(self):
        urls = {'AF_AFP60174F1': 'https://alphafold.ebi.ac.uk/files/AF-P60174-F1-model_v6.cif', 'MA_MABAKCEPC': None}
        with mock.patch.object(pdbutils, 'search_csm_from_keyword', return_value=list(urls)), \
                mock.patch.object(pdbutils, 'csm_cif_url', side_effect=urls.get), \
                mock.patch.object(pdbutils, 'download_from_url') as dl, quiet() as out:
            downloaded = pdbutils.download_csm_from_keyword('triosephosphate isomerase', projdir=self.tmp)
        self.assertEqual(downloaded, ['AF-P60174-F1'])
        dl.assert_called_once_with(urls['AF_AFP60174F1'], self.tmp + '/raw_bank/AF-P60174-F1+01.cif')
        self.assertIn('ONE PROTEIN CHAIN ONLY', out.getvalue())
        self.assertIn('Skipping MA_MABAKCEPC', out.getvalue())

    def test_download_csm_keeps_complete_files(self):
        # NOV2026: a complete model is kept; its file name comes from its URL, so the URL is still looked up
        self.write('raw_bank/AF-P60174-F1+01.cif', CSM_FILE)
        urls = {'AF_AFP60174F1': 'https://alphafold.ebi.ac.uk/files/AF-P60174-F1-model_v6.cif',
                'AF_AFP00940F1': 'https://alphafold.ebi.ac.uk/files/AF-P00940-F1-model_v6.cif'}
        with mock.patch.object(pdbutils, 'search_csm_from_keyword', return_value=list(urls)), \
                mock.patch.object(pdbutils, 'csm_cif_url', side_effect=urls.get), \
                mock.patch.object(pdbutils, 'download_from_url') as dl, quiet() as out:
            downloaded = pdbutils.download_csm_from_keyword('triosephosphate isomerase', projdir=self.tmp)
        self.assertEqual(downloaded, ['AF-P60174-F1', 'AF-P00940-F1'])
        dl.assert_called_once_with(urls['AF_AFP00940F1'], self.tmp + '/raw_bank/AF-P00940-F1+01.cif')
        self.assertIn('kept', out.getvalue())
        with mock.patch.object(pdbutils, 'search_csm_from_keyword', return_value=list(urls)), \
                mock.patch.object(pdbutils, 'csm_cif_url', side_effect=urls.get), \
                mock.patch.object(pdbutils, 'download_from_url') as dl, quiet():
            pdbutils.download_csm_from_keyword('triosephosphate isomerase', projdir=self.tmp, redownload=True)
        self.assertEqual(dl.call_count, 2)

    def test_afdb_server_error_is_retried(self):
        # 2026-11-30, server job BHFBC5DTDR8GGAQW: the AlphaFold DB API answered HTTP 500 once for Q6NKI3
        # and Step 1 stopped. Now the request is repeated, and the model is downloaded.
        answer = json.dumps([{'entryId': 'AF-Q6NKI3-F1',
                              'cifUrl': 'https://alphafold.ebi.ac.uk/files/AF-Q6NKI3-F1-model_v6.cif'}]).encode()
        provenance = json.dumps({'rcsb_comp_model_provenance': {'entry_id': 'AF-Q6NKI3-F1',
                                                                'source_db': 'AlphaFoldDB'}}).encode()
        calls = []
        def fake_urlopen(request, timeout=None):
            url = request if isinstance(request, str) else request.full_url
            calls.append(url)
            if url.startswith(pdbutils.AFDB_API_URL) and len([c for c in calls if c == url]) == 1:
                raise HTTPError(url, 500, 'Internal Server Error', None, None)
            return io.BytesIO(answer if url.startswith(pdbutils.AFDB_API_URL) else provenance)
        with mock.patch.object(pdbutils, 'urlopen', side_effect=fake_urlopen), \
                mock.patch.object(pdbutils, 'DOWNLOAD_ATTEMPTS', 5), mock.patch.object(pdbutils, 'DOWNLOAD_WAIT', 0), \
                quiet() as out:
            url = pdbutils.csm_cif_url('AF_AFQ6NKI3F1')
        self.assertEqual(url, 'https://alphafold.ebi.ac.uk/files/AF-Q6NKI3-F1-model_v6.cif')
        self.assertEqual(len([c for c in calls if c.startswith(pdbutils.AFDB_API_URL)]), 2)
        self.assertIn('WARNING', out.getvalue())


class TestCsmSequences(TempDirTestCase):
    """NOV2026 (PR #240, 112d87d): the sequences of the downloaded models are added to seqres.txt for Step 3."""
    def setUp(self):
        super().setUp()
        self.seqfile = self.write('seqres.txt', TestRetrieveSequencesMatching.SEQRES)
        self.csm = self.write('raw_bank/AF-P99999-F1+01.cif', CSM_FILE)

    def test_model_chains_appended(self):
        pdbutils.append_csm_sequences_to_seqres([self.csm], self.seqfile)
        with open(self.seqfile) as f:
            lines = f.read().splitlines()
        self.assertEqual(''.join(line + '\n' for line in lines[:14]), TestRetrieveSequencesMatching.SEQRES)
        # _entry.id, then the sequence of the modelled residues
        self.assertEqual([line.split()[:3] for line in lines[14::2]],
                         [['>AF-P99999-F1_A', 'mol:protein', 'length:2'], ['>AF-P99999-F1_B', 'mol:protein', 'length:3']])
        self.assertEqual(lines[15::2], ['AG', 'SKW'])

    def test_model_chains_appended_once(self):
        pdbutils.append_csm_sequences_to_seqres([self.csm], self.seqfile)
        with open(self.seqfile) as f:
            first = f.read()
        pdbutils.append_csm_sequences_to_seqres([self.csm], self.seqfile)
        pdbutils.append_csm_sequences_to_seqres([], self.seqfile)
        with open(self.seqfile) as f:
            self.assertEqual(f.read(), first)

    def test_download_time_is_kept(self):
        # DEC2026, Copilot review (PR #242): adding the models does not make the sequence file look newer than the
        # PDB download (the server compares it with the last weekly PDB release)
        os.utime(self.seqfile, (1000000000, 1000000000))
        pdbutils.append_csm_sequences_to_seqres([self.csm], self.seqfile)
        self.assertEqual(os.path.getmtime(self.seqfile), 1000000000)
        with open(self.seqfile) as f:
            self.assertIn('>AF-P99999-F1_A', f.read())

    def test_models_are_not_searched_as_pdb_entries(self):
        # Copilot review: a model in metadata must give 'not a PDB ID' (CIFcurator_Download.py leaves them out)
        pdbutils.append_csm_sequences_to_seqres([self.csm], self.seqfile)
        with open(self.seqfile) as f:
            metadata = [line for line in f if line.startswith('>AF-')]
        self.assertEqual(len(metadata), 2)
        self.assertRaises(ValueError, pdbutils.get_idset_from_metadata, metadata)

    def test_model_names_are_not_keyword_hits(self):
        # DEC2026, Copilot review (PR #242): the name of a model that an earlier run added to the shared sequence
        # file must not make its sequence a reference sequence of a later search (which would then download
        # the PDB entries with that sequence). The model's sequence is still found by the sequence search.
        pdbutils.append_csm_sequences_to_seqres([self.csm], self.seqfile)
        seqs, metadata = pdbutils.retrieve_sequence_from_PDB('TEST PROTEIN', mode='metadata', update=False,
                                                             seqfile=self.seqfile)
        # the PDB entries named TEST PROTEIN, not the two chains of the model (named 'Test protein ...')
        self.assertEqual([m.split()[0] for m in metadata],
                         ['>pdb_00001aaa_A', '>pdb_00001aaa_B', '>pdb_00002bbb_A', '>pdb_00003ccc_A'])
        self.assertEqual(len(seqs), 4)
        seqs, metadata = pdbutils.retrieve_sequence_from_PDB('SKW', mode='sequence', update=False, seqfile=self.seqfile)
        self.assertIn('>AF-P99999-F1_B', [m.split()[0] for m in metadata])
        self.assertTrue(pdbutils.is_csm_header('>af-P99999-F1_A mol:protein'))
        self.assertFalse(pdbutils.is_csm_header('>pdb_00001aff_A mol:protein length:3  AF-1 PROTEIN'))
        self.assertFalse(pdbutils.is_csm_header('AF-LIKE SEQUENCE'))


class TestRunScript(TempDirTestCase):
    def test_interrupt_kills_script_and_its_children(self):
        # The script starts a long-running child, as the alignment scripts start MUSCLE.
        pidfile = os.path.join(self.tmp, 'child.pid')
        script = self.write('script.py', (
            'import subprocess, sys, time\n'
            'child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])\n'
            'open({0!r}, "w").write(str(child.pid))\n'
            'time.sleep(60)\n').format(pidfile))

        def interrupt(*args, **kwargs):
            for _ in range(100):
                if os.path.exists(pidfile) and os.path.getsize(pidfile):
                    break
                time.sleep(0.1)
            raise KeyboardInterrupt

        with mock.patch.object(subprocess.Popen, 'communicate', interrupt):
            with self.assertRaises(KeyboardInterrupt):
                _support.run_script(script, [], '', cwd=os.path.join(self.tmp, 'cwd'),
                                    log_path=os.path.join(self.tmp, 'log'))
        with open(pidfile) as f:
            child = f.read()
        # The orphaned child is reaped by init shortly after it is killed.
        for _ in range(50):
            state = subprocess.run(['ps', '-o', 'stat=', '-p', child],
                                   stdout=subprocess.PIPE, text=True).stdout.strip()
            if state in ('', 'Z'):
                break
            time.sleep(0.1)
        self.assertIn(state, ('', 'Z'), 'child process {0} still running'.format(child))


class TestDownloadScriptArguments(TempDirTestCase):
    """CIFcurator_Download.py rejects bad --regex input before it creates or downloads anything."""
    def run_download(self, *args):
        projdir = os.path.join(self.tmp, 'proj')
        cmd, env = _support.script_command('CIFcurator_Download.py', list(args) + ['--projdir', projdir])
        proc = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=60)
        self.assertFalse(os.path.exists(projdir))
        return proc

    def test_regex_with_csm_needs_csm_keyword(self):
        proc = self.run_download('h(a)?emoglobin', '--regex', '--csm', 'True')
        self.assertEqual(proc.returncode, 2)
        self.assertIn('--regex with --csm True needs --csm-keyword', proc.stderr)

    def test_invalid_regex_is_an_error(self):
        proc = self.run_download('NAD(P', '--regex')
        self.assertEqual(proc.returncode, 2)
        self.assertIn('not a valid regular expression', proc.stderr)


class TestCheckProject(TempDirTestCase):
    def test_create_and_delete_levels(self):
        proj = os.path.join(self.tmp, 'TIM')
        with quiet():
            cifcurator_io.check_project(projdir=proj)
            cifcurator_io.check_project(projdir=proj, level='raw_bank')
        self.assertTrue(os.path.isfile(os.path.join(proj, 'raw_bank', 'info.txt')))
        with quiet():
            cifcurator_io.check_project(projdir=proj, level='raw_bank', action='delete')
        self.assertFalse(os.path.exists(os.path.join(proj, 'raw_bank')))
        self.assertTrue(os.path.isdir(proj))


class TestCleanCif(TempDirTestCase):
    """Step 2 (clean, OCT2026: merged with simplify) on full PDB entries: one file per biological assembly."""
    def clean(self, text, bank):
        old = self.write('raw_bank/9xyz.cif', text)
        new = os.path.join(self.tmp, bank, '9xyz.cif')
        os.makedirs(os.path.dirname(new), exist_ok=True)
        cleanutils.clean_cif(old, new, '.cif')
        return os.path.join(self.tmp, bank)

    def chains_in(self, path):
        (asym,) = _support.cif_columns(path, '_atom_site.label_asym_id')
        return sorted(set(asym))

    def test_one_file_per_assembly(self):
        bank = self.clean(TWO_ASSEMBLIES, 'clean_bank')
        self.assertEqual(sorted(os.listdir(bank)), ['9xyz+01.cif', '9xyz+02.cif'])
        self.assertEqual(self.chains_in(os.path.join(bank, '9xyz+01.cif')), ['A'])
        self.assertEqual(self.chains_in(os.path.join(bank, '9xyz+02.cif')), ['B'])

    def test_single_assembly_gets_plus00(self):
        bank = self.clean(ONE_ASSEMBLY, 'clean_bank')
        self.assertEqual(os.listdir(bank), ['9xyz+00.cif'])
        self.assertEqual(self.chains_in(os.path.join(bank, '9xyz+00.cif')), ['A', 'B'])

    def test_path_containing_cif_is_not_corrupted(self):
        # OCT2026 regression: ".cif" used to be applied as a regex to the whole path,
        # so "specific_cifbank" became "spec_bank" and the output landed elsewhere.
        bank = self.clean(TWO_ASSEMBLIES, 'cifcurator_specific_cifbank')
        self.assertEqual(sorted(os.listdir(bank)), ['9xyz+01.cif', '9xyz+02.cif'])
        self.assertEqual(sorted(os.listdir(self.tmp)), ['cifcurator_specific_cifbank', 'raw_bank'])

    def test_output_is_readable_by_residue_step(self):
        bank = self.clean(TWO_ASSEMBLIES, 'clean_bank')
        with quiet():
            seqs, resnums, structids, chids = resstd.pdb_to_structurelists(
                [os.path.join(bank, '9xyz+01.cif'), os.path.join(bank, '9xyz+02.cif')])
        self.assertEqual(sorted(seqs.values()), ['AG', 'SKW'])
        self.assertEqual(chids, ['A', 'B'])
        self.assertEqual(resnums[1]['B'], ['1 ', '2 ', '3 '])

    def test_consistent_with_mmcif_dictionary(self):
        # OCT2026 reviewer: categories and key items required by the data in the file
        for text in (TWO_ASSEMBLIES, ONE_ASSEMBLY):
            bank = self.clean(text, 'clean_bank')
            for name in os.listdir(bank):
                with self.subTest(name=name):
                    self.assertEqual(_support.mmcif_problems(os.path.join(bank, name)), [])

    def test_keeps_only_this_assemblys_chains(self):
        bank = self.clean(TWO_ASSEMBLIES, 'clean_bank')
        asym, scheme, symbols = _support.cif_columns(os.path.join(bank, '9xyz+01.cif'), '_struct_asym.id',
                                                     '_pdbx_poly_seq_scheme.asym_id', '_atom_type.symbol')
        self.assertEqual(asym, ['A'])
        self.assertEqual(set(scheme), {'A'})
        self.assertEqual(symbols, ['C'])

    def test_drops_other_categories(self):
        text = TWO_ASSEMBLIES.replace('_exptl.method', '_struct_keywords.text FOO\n#\n_exptl.method')
        bank = self.clean(text, 'clean_bank')
        with open(os.path.join(bank, '9xyz+01.cif')) as f:
            cleaned = f.read()
        self.assertTrue(cleaned.startswith('data_9xyz+01\n'))
        self.assertNotIn('_struct_keywords', cleaned)
        self.assertNotIn('_pdbx_struct_assembly_gen', cleaned)
        self.assertEqual(cleaned.count('\nATOM '), 2)

    def test_entity_names_upper_case_without_quotes_or_colons(self):
        bank = self.clean(ONE_ASSEMBLY, 'clean_bank')
        (names,) = _support.cif_columns(os.path.join(bank, '9xyz+00.cif'), '_entity.pdbx_description')
        self.assertEqual(names, ['TEST PROTEIN', 'OTHER TEST PROTEINS B CHAIN'])


class TestCleanAssemblyFile(TempDirTestCase):
    """Step 2 on wwPDB assembly files (PDBID+NN.cif): each is rewritten whole, under the same name."""
    def clean_bank(self, names):
        for name in names:
            self.write('raw_bank/' + name, ASSEMBLY_FILE)
        os.makedirs(os.path.join(self.tmp, 'clean_bank'))
        with quiet():
            cleanutils.process(projdir=self.tmp, step='clean', source='raw_bank', target='clean_bank')
        return os.path.join(self.tmp, 'clean_bank')

    def test_one_output_per_assembly_file(self):
        bank = self.clean_bank(['9xyz+01.cif', '9xyz+02.cif', '8abc+01.cif'])
        self.assertEqual(sorted(os.listdir(bank)), ['8abc+01.cif', '9xyz+01.cif', '9xyz+02.cif'])

    def test_keeps_every_atom(self):
        bank = self.clean_bank(['9xyz+01.cif'])
        (atoms,) = _support.cif_columns(os.path.join(bank, '9xyz+01.cif'), '_atom_site.id')
        self.assertEqual(atoms, ['1', '2', '3', '4', '5', '6'])

    def test_entry_id_comes_from_filename(self):
        bank = self.clean_bank(['9xyz+01.cif'])
        with open(os.path.join(bank, '9xyz+01.cif')) as f:
            text = f.read()
        self.assertIn("_entry.id   '9XYZ'", text)
        self.assertNotIn('XXXX', text)
        (exptl,) = _support.cif_columns(os.path.join(bank, '9xyz+01.cif'), '_exptl.entry_id')
        self.assertEqual(exptl, ['9XYZ'])

    def test_extended_entry_id_stays_lower_case(self):
        # As in the wwPDB beta archive entries: _entry.id pdb_00001aw1
        bank = self.clean_bank(['pdb_00009xyz+01.cif'])
        with open(os.path.join(bank, 'pdb_00009xyz+01.cif')) as f:
            text = f.read()
        self.assertTrue(text.startswith('data_pdb_00009xyz+01\n'))
        self.assertIn("_entry.id   'pdb_00009xyz'", text)
        self.assertNotIn('XXXX', text)

    def test_consistent_with_mmcif_dictionary(self):
        bank = self.clean_bank(['9xyz+01.cif'])
        self.assertEqual(_support.mmcif_problems(os.path.join(bank, '9xyz+01.cif')), [])

    def test_simplify_is_the_same_step(self):
        self.write('raw_bank/9xyz+01.cif', ASSEMBLY_FILE)
        os.makedirs(os.path.join(self.tmp, 'clean_bank'))
        os.makedirs(os.path.join(self.tmp, 'simple_bank'))
        with quiet():
            cleanutils.process(projdir=self.tmp, step='clean', source='raw_bank', target='clean_bank')
            cleanutils.process(projdir=self.tmp, step='simplify', source='raw_bank', target='simple_bank')
        with open(os.path.join(self.tmp, 'clean_bank', '9xyz+01.cif')) as a, \
                open(os.path.join(self.tmp, 'simple_bank', '9xyz+01.cif')) as b:
            self.assertEqual(a.read(), b.read())


class TestCleanCsmFile(TempDirTestCase):
    """OCT2026: Step 2 on a computed structure model (AFID+01.cif), which has no experimental method."""
    def clean_bank(self):
        self.write('raw_bank/AF-P99999-F1+01.cif', CSM_FILE)
        os.makedirs(os.path.join(self.tmp, 'clean_bank'))
        with quiet():
            cleanutils.process(projdir=self.tmp, step='clean', source='raw_bank', target='clean_bank')
        return os.path.join(self.tmp, 'clean_bank', 'AF-P99999-F1+01.cif')

    def test_no_exptl_is_written(self):
        path = self.clean_bank()
        with open(path) as f:
            text = f.read()
        self.assertIn("_entry.id   'AF-P99999-F1'", text)
        self.assertNotIn('_exptl', text)

    def test_consistent_with_mmcif_dictionary(self):
        self.assertEqual(_support.mmcif_problems(self.clean_bank()), [])


class TestStepsKeepFilesConsistent(TempDirTestCase):
    """
    OCT2026: Steps 3-5 rename chains and renumber residues. They must do the same in struct_asym and
    pdbx_poly_seq_scheme, so that the files stay consistent with the mmCIF dictionary.
    """
    def setUp(self):
        super().setUp()
        self.write('raw_bank/9xyz+01.cif', ASSEMBLY_FILE)
        os.makedirs(os.path.join(self.tmp, 'clean_bank'))
        os.makedirs(os.path.join(self.tmp, 'out'))
        with quiet():
            cleanutils.process(projdir=self.tmp, step='clean', source='raw_bank', target='clean_bank')
        self.path = os.path.join(self.tmp, 'clean_bank', '9xyz+01.cif')
        self.out = os.path.join(self.tmp, 'out', '9xyz+01.cif')

    def test_step3_renames_chains_everywhere(self):
        with quiet():
            master = molidutils.pdb_to_masterlist([self.path])
            master[0].chID_newchID_map.update({'A': 'X', 'B': 'Ab'})
            molidutils.masterlist_to_pdb([self.path], master, target_dir=os.path.join(self.tmp, 'out'))
        asym, auth, struct_asym, scheme = _support.cif_columns(
            self.out, '_atom_site.label_asym_id', '_atom_site.auth_asym_id', '_struct_asym.id',
            '_pdbx_poly_seq_scheme.pdb_strand_id')
        self.assertEqual(asym, ['X', 'X', 'Ab', 'Ab', 'Ab', 'Ab'])
        self.assertEqual(auth, asym)
        self.assertEqual(struct_asym, ['X', 'Ab'])
        self.assertEqual(scheme, ['X', 'X', 'X', 'Ab', 'Ab', 'Ab'])
        self.assertEqual(_support.mmcif_problems(self.out), [])

    def test_step3_concatenation_continues_numbering(self):
        # Two entities concatenated into one chain C. mmCIF allows one entity per chain, so struct_asym keeps
        # a single row (the first entity's) and the file is not fully consistent: a known limitation.
        with quiet():
            master = molidutils.pdb_to_masterlist([self.path])
            master[0].chID_newchID_map.update({'A': 'C', 'B': 'C'})
            master[0].concat_order.update({'A': 1, 'B': 2})
            molidutils.masterlist_to_pdb([self.path], master, target_dir=os.path.join(self.tmp, 'out'))
        auth, struct_asym, strand, pdb_num = _support.cif_columns(
            self.out, '_atom_site.auth_seq_id', '_struct_asym.id', '_pdbx_poly_seq_scheme.pdb_strand_id',
            '_pdbx_poly_seq_scheme.pdb_seq_num')
        # NOV2026: B continues after the last residue of A, the unobserved SER 3
        self.assertEqual(auth, ['1', '2', '4', '5', '5', '6'])
        self.assertEqual(struct_asym, ['C'])
        self.assertEqual(strand, ['C'] * 6)
        self.assertEqual(pdb_num, ['1', '2', '3', '4', '5', '6'])
        self.assertEqual(_support.mmcif_problems(self.out),
                         ['_pdbx_poly_seq_scheme chain C entity 2 not in _struct_asym'] * 3 +
                         ['chain C: atoms in entity 2, _struct_asym says 1'] * 3)

    def test_step4_progress_is_one_line_per_chain(self):
        # NOV2026: "Chain B: 2 of 2 done", not the whole list of chains already completed after every chain
        # (the log grew with the square of the number of chains: 5.8 GB for 828 chains)
        seqs = [{'A': 'AG', 'B': 'SKW'}]  # the residues of chains A and B in the file
        standard = {'A': 'AG', 'B': 'SKW', 'C': 'MKVLAAGG'}
        out = io.StringIO()
        with mock.patch('builtins.input', side_effect=['4', 'QUIT']), contextlib.redirect_stdout(out):
            chainstd.align_to_std_seq_and_save_to_disk(seqs, standard, [self.path], [self.path],
                                                       os.path.join(self.tmp, 'out'))
        text = out.getvalue()
        self.assertEqual(re.findall(r'Chain (\w+): (\d) of (\d) done', text),
                         [('A', '1', '3'), ('B', '2', '3'), ('C', '3', '3')])
        self.assertNotIn('already completed', text)
        self.assertTrue(os.path.isfile(self.out))

    def test_step4_swaps_chains_everywhere(self):
        with quiet():
            chainstd.reassignedmaps_to_pdb([self.path], [{'A': 'B', 'B': 'A'}], [self.path],
                                           target_dir=os.path.join(self.tmp, 'out'))
        asym, struct_asym, scheme = _support.cif_columns(self.out, '_atom_site.label_asym_id', '_struct_asym.id',
                                                         '_pdbx_poly_seq_scheme.asym_id')
        self.assertEqual(asym, ['B', 'B', 'A', 'A', 'A', 'A'])
        self.assertEqual(struct_asym, ['B', 'A'])
        self.assertEqual(scheme, ['B', 'B', 'B', 'A', 'A', 'A'])
        self.assertEqual(_support.mmcif_problems(self.out), [])

    def test_step5_renumbers_author_numbering_only(self):
        template = {self.path: {'A_1 ': 10, 'A_2 ': '10 A', 'B_1 ': 1, 'B_2 ': 2, 'B_3 ': '2 A'}}
        resstd.conversiontemplate_to_pdb_FAPA([self.path], template, target_dir=os.path.join(self.tmp, 'out'))
        label, auth, ins = _support.cif_columns(self.out, '_atom_site.label_seq_id', '_atom_site.auth_seq_id',
                                                '_atom_site.pdbx_PDB_ins_code')
        self.assertEqual(label, ['1', '2', '1', '2', '2', '3'])
        self.assertEqual(auth, ['10', '10', '1', '2', '2', '2'])
        self.assertEqual(ins, ['?', 'A', '?', '?', '?', 'A'])
        pdb_num, auth_num, pdb_ins = _support.cif_columns(self.out, '_pdbx_poly_seq_scheme.pdb_seq_num',
                                                          '_pdbx_poly_seq_scheme.auth_seq_num',
                                                          '_pdbx_poly_seq_scheme.pdb_ins_code')
        # The unobserved SER (3rd row) keeps its number
        self.assertEqual(pdb_num, ['10', '10', '3', '1', '2', '2'])
        self.assertEqual(auth_num, ['10', '10', '?', '1', '2', '2'])
        self.assertEqual(pdb_ins, ['?', 'A', '.', '?', '?', 'A'])
        self.assertEqual(_support.mmcif_problems(self.out), [])



# NOV2026 (PR #240): sequences as in pdb_seqres.fasta, for the clustering of Step 3. The entity names have the
# quote and colon that cleanutils.clean_cif removes from the CIF files.
SEQRES = """>pdb_00009xyz_A mol:protein length:30  Test protein
MKTAYIAKQRQISFVKSHFSRQLEERLGLI
>pdb_00009xyz_B mol:protein length:30  Other: test protein's B chain
GSHMLEDPVDAFQLGTVLWKHLRNRYPEAT
>pdb_00009abc_A mol:protein length:30  Test protein
MKTAYIAKQRQISFVKSHFSRQLEERLGLV
>pdb_00009abc_R mol:na length:24  RNA: loop
GGCGCUUAGCGCCAAAGGCGCUUA
>pdb_00009zzz_A mol:protein length:30  Same sequence as the test protein
MKTAYIAKQRQISFVKSHFSRQLEERLGLI
"""


class TestClustering(TempDirTestCase):
    """NOV2026 (PR #240): Step 3 clusters the polymer chains with MMseqs2 and writes an input file from the clusters."""
    def setUp(self):
        super().setUp()
        self.seqres = self.write('seqres.txt', SEQRES)
        self.storage = os.path.join(self.tmp, 'clustering_storage') + '/'

    def sub_seqres(self, ids=('PDB_00009XYZ', 'PDB_00009ABC')):
        os.makedirs(self.storage, exist_ok=True)
        cifcluster.writing_entity_FASTA(self.storage, cifcluster.entry_dict_seqres(self.seqres), list(ids))
        return os.path.join(self.storage, 'sub_seqres.txt')

    def cluster_files(self, group='PROTEIN'):
        return sorted(os.listdir(os.path.join(self.storage, group + '_clustering_storage', 'cluster_files')))

    def test_seqres_attributes(self):
        get = cifcluster.get_attributes_seqres
        self.assertEqual(get(self.seqres, 'PDBID_CHID')[:2], ['PDB_00009XYZ_A', 'PDB_00009XYZ_B'])
        # NOV2026 (2ab5087): the filter, renamed user_pdbid, is the whole structure ID, in any case
        self.assertEqual(get(self.seqres, 'PDBID', user_pdbid='pdb_00009abc'), ['PDB_00009ABC', 'PDB_00009ABC'])
        self.assertEqual(get(self.seqres, 'CHID', user_pdbid='PDB_00009ABC'), ['A', 'R'])
        self.assertEqual(get(self.seqres, 'MOL', user_pdbid='pdb_00009abc'), ['mol:protein', 'mol:na'])
        self.assertEqual(get(self.seqres, 'SEQUENCE', user_pdbid='pdb_00009abc')[1], 'GGCGCUUAGCGCCAAAGGCGCUUA')

    def test_seqres_headers_are_filtered(self):
        # NOV2026 (5eafdfc): HEADER used to be appended before the filter, so it returned every structure
        self.assertEqual(cifcluster.get_attributes_seqres(self.seqres, 'HEADER', user_pdbid='pdb_00009zzz'),
                         ['>pdb_00009zzz_A mol:protein length:30  Same sequence as the test protein'])

    def test_entity_labels_match_the_cleaned_cif_files(self):
        # The entity names of the cleaned CIF files (see TestCleanCif) are the keys of the input file
        labels = cifcluster.get_attributes_seqres(self.sub_seqres(), 'ENTITY_LABEL', user_pdbid='pdb_00009xyz')
        self.assertEqual(labels, ['TEST PROTEIN', 'OTHER TEST PROTEINS B CHAIN'])

    def test_sub_seqres_has_only_the_project_structures(self):
        ids = cifcluster.get_attributes_seqres(self.sub_seqres(), 'PDBID_CHID')
        self.assertEqual(ids, ['PDB_00009XYZ_A', 'PDB_00009XYZ_B', 'PDB_00009ABC_A', 'PDB_00009ABC_R'])

    def test_proteins_and_nucleic_acids_clustered_apart(self):
        sub = self.sub_seqres()
        with mock.patch.object(cifcluster, 'clustering') as clustering, quiet():
            cifcluster.processing_RNA_PROTEIN_cluster(self.storage, sub)
        self.assertEqual([os.path.basename(c.args[1]) for c in clustering.call_args_list],
                         ['PROTEIN_seqres.txt', 'RNA_DNA_seqres.txt'])
        self.assertEqual(cifcluster.get_attributes_seqres(clustering.call_args_list[1].args[1], 'PDBID_CHID'),
                         ['PDB_00009ABC_R'])

    def test_rerun_rewrites_sequences_and_removes_empty_group(self):
        # Copilot review: a rerun on fewer structures must not cluster the sequences of the first run
        with mock.patch.object(cifcluster, 'clustering'), quiet():
            cifcluster.processing_RNA_PROTEIN_cluster(self.storage, self.sub_seqres())
            cifcluster.processing_RNA_PROTEIN_cluster(self.storage, self.sub_seqres(['PDB_00009XYZ']))
        protein = os.path.join(self.storage, 'PROTEIN_clustering_storage', 'PROTEIN_seqres.txt')
        self.assertEqual(cifcluster.get_attributes_seqres(protein, 'PDBID_CHID'), ['PDB_00009XYZ_A', 'PDB_00009XYZ_B'])
        self.assertFalse(os.path.exists(os.path.join(self.storage, 'RNA_DNA_clustering_storage')))

    def test_rerun_removes_old_cluster_files(self):
        # Copilot review: old cluster files would be read as clusters of the new run
        path = os.path.join(self.storage, 'PROTEIN_clustering_storage', 'cluster_files')
        self.write(os.path.join(path, '7_PDB_00001OLD_A_cluster.txt'), '')
        seqres_dict = cifcluster.entry_dict_seqres(self.sub_seqres())
        cifcluster.writing_cluster_FASTA(seqres_dict, {'PDB_00009XYZ_A': {'PDB_00009XYZ_A', 'PDB_00009ABC_A'}}, path)
        self.assertEqual(self.cluster_files(), ['1_PDB_00009XYZ_A_cluster.txt'])

    def append_csm(self):
        """Add the AlphaFold model of TestCleanCsmFile to seqres.txt, as Step 1 does (NOV2026, 112d87d)."""
        path = self.write('clean_bank/AF-P99999-F1+01.cif', CSM_FILE)
        pdbutils.append_csm_sequences_to_seqres([path], self.seqres)
        return path

    def test_computed_model_ids_in_seqres(self):
        # Copilot review: '>AF-P99999-F1_A' raised IndexError (split on '_') or was dropped (12-character IDs)
        self.append_csm()
        get = cifcluster.get_attributes_seqres
        self.assertEqual(get(self.seqres, 'PDBID_CHID')[-2:], ['AF-P99999-F1_A', 'AF-P99999-F1_B'])
        self.assertEqual(get(self.seqres, 'CHID', user_pdbid='AF-P99999-F1'), ['A', 'B'])
        self.assertEqual(get(self.seqres, 'SEQUENCE', user_pdbid='af-p99999-f1'), ['AG', 'SKW'])
        self.assertEqual(sorted(cifcluster.entry_dict_seqres(self.seqres, ['AF-P99999-F1'])),
                         ['AF-P99999-F1_A', 'AF-P99999-F1_B'])
        ids = cifcluster.get_attributes_seqres(self.sub_seqres(['PDB_00009XYZ', 'AF-P99999-F1']), 'PDBID_CHID')
        self.assertEqual(ids, ['PDB_00009XYZ_A', 'PDB_00009XYZ_B', 'AF-P99999-F1_A', 'AF-P99999-F1_B'])

    def test_seqres_read_only_for_the_project_structures(self):
        # Copilot review: the whole PDB SEQRES file (~410 MB) was kept in memory during clustering
        entries = cifcluster.entry_dict_seqres(self.seqres, ['pdb_00009abc'])
        self.assertEqual(sorted(entries), ['PDB_00009ABC_A', 'PDB_00009ABC_R'])
        self.assertEqual(entries['PDB_00009ABC_R'][1], 'GGCGCUUAGCGCCAAAGGCGCUUA\n')
        self.assertEqual(len(cifcluster.entry_dict_seqres(self.seqres)), 5)  # no list: every entry

    def test_clustering_pipeline_includes_computed_models(self):
        # Copilot review: a model downloaded in Step 1 followed by Step 3
        csm = self.append_csm()
        os.makedirs(os.path.join(self.tmp, 'cwd'))
        with contextlib.chdir(os.path.join(self.tmp, 'cwd')), mock.patch.object(cifcluster, 'clustering'), quiet():
            cifcluster.run_clustering_pipeline(['clean_bank/pdb_00009xyz+01.cif', csm], self.tmp, self.seqres)
        protein = os.path.join(self.storage, 'PROTEIN_clustering_storage', 'PROTEIN_seqres.txt')
        self.assertEqual(cifcluster.get_attributes_seqres(protein, 'PDBID_CHID'),
                         ['PDB_00009XYZ_A', 'PDB_00009XYZ_B', 'AF-P99999-F1_A', 'AF-P99999-F1_B'])

    def test_cluster_files_in_stable_order(self):
        # Copilot review: the members are a set, so their order (and the labels of option 4) followed the hash seed
        path = os.path.join(self.storage, 'PROTEIN_clustering_storage', 'cluster_files')
        os.makedirs(path)
        seqres_dict = cifcluster.entry_dict_seqres(self.sub_seqres())
        cifcluster.writing_cluster_FASTA(seqres_dict, {'PDB_00009XYZ_B': {'PDB_00009XYZ_B'},
                                                       'PDB_00009XYZ_A': {'PDB_00009XYZ_A', 'PDB_00009ABC_A'}}, path)
        self.assertEqual(self.cluster_files(), ['1_PDB_00009XYZ_A_cluster.txt', '2_PDB_00009XYZ_B_cluster.txt'])
        self.assertEqual(cifcluster.get_attributes_seqres(os.path.join(path, '1_PDB_00009XYZ_A_cluster.txt'),
                                                          'PDBID_CHID'), ['PDB_00009ABC_A', 'PDB_00009XYZ_A'])

    def test_labels(self):
        # NOV2026 (2ab5087): get_label is module level, so option 5 continues the labels of option 4
        self.assertEqual([cifcluster.get_label(n) for n in (0, 1, 25, 26, 27, 701, 702, 710, 711)],
                         ['A', 'B', 'Z', 'AA', 'AB', 'ZZ', 'A1', 'A9', 'B1'])
        self.assertRaises(ValueError, cifcluster.get_label, -1)

    def write_clusters(self, clusters):
        """Write clusters.tsv and the cluster files of the PROTEIN group, as clustering() does after MMseqs2."""
        group = os.path.join(self.storage, 'PROTEIN_clustering_storage')
        self.write(os.path.join(group, 'clusters.tsv'),
                   ''.join('{0}\t{1}\n'.format(rep, mem) for rep, members in clusters for mem in members))
        os.makedirs(os.path.join(group, 'cluster_files'), exist_ok=True)
        seqres_dict = cifcluster.entry_dict_seqres(os.path.join(self.storage, 'sub_seqres.txt'))
        for n, (rep, members) in enumerate(clusters):
            with open(os.path.join(group, 'cluster_files', '{0}_{1}_cluster.txt'.format(n + 1, rep)), 'w') as f:
                for mem in members:
                    f.writelines(seqres_dict[mem])

    def test_no_problems_found(self):
        self.sub_seqres()
        self.write_clusters([('PDB_00009XYZ_A', ['PDB_00009XYZ_A', 'PDB_00009ABC_A']), ('PDB_00009XYZ_B', ['PDB_00009XYZ_B'])])
        with quiet():
            clusters, outliers = cifcluster.finding_problematic_cluster_results(self.storage)
        self.assertEqual(clusters, {'PDB_00009XYZ_A': {'PDB_00009XYZ_A', 'PDB_00009ABC_A'},
                                    'PDB_00009XYZ_B': {'PDB_00009XYZ_B'}})
        self.assertEqual(outliers, {})
        self.assertEqual([f for f in os.listdir(self.storage) if f.endswith('.csv')], [])

    def test_chain_in_two_clusters_is_reported(self):
        # Copilot review: used to raise AttributeError (dict.add) instead of writing the warning table
        self.sub_seqres()
        self.write_clusters([('PDB_00009XYZ_A', ['PDB_00009XYZ_A']), ('PDB_00009ABC_A', ['PDB_00009ABC_A', 'PDB_00009XYZ_A'])])
        with quiet():
            _, outliers = cifcluster.finding_problematic_cluster_results(self.storage)
        self.assertEqual(outliers, {'PDB_00009XYZ_A': {'TEST PROTEIN'}, 'PDB_00009ABC_A': {'TEST PROTEIN'}})
        with open(os.path.join(self.storage, 'duplicate_entities_warning.csv')) as f:
            self.assertEqual([line.split(',')[:3] for line in f][1:],
                             [['PDB_00009XYZ', 'TEST PROTEIN', 'A']] * 2)
        self.assertTrue(os.path.isfile(os.path.join(self.storage, 'duplicate_entries_warning.csv')))

    def test_entity_in_two_clusters_is_reported(self):
        self.sub_seqres()
        self.write_clusters([('PDB_00009XYZ_A', ['PDB_00009XYZ_A']), ('PDB_00009ABC_A', ['PDB_00009ABC_A'])])
        with quiet():
            _, outliers = cifcluster.finding_problematic_cluster_results(self.storage)
        self.assertEqual(outliers, {'PDB_00009XYZ_A': {'TEST PROTEIN'}, 'PDB_00009ABC_A': {'TEST PROTEIN'}})
        self.assertEqual(sorted(f for f in os.listdir(self.storage) if f.endswith('.csv')),
                         ['duplicate_entries_warning.csv'])

    def generate(self, structures, clusters, outliers=None):
        """
        Run option 4 (generate input file) on `structures`: {file: {entity name: (entity type, copies)}}.
        Returns the input file as {entity name: [chain IDs]}.
        """
        master, occur = [], {}
        for name, entities in structures.items():
            types = {str(i + 1): t for i, (t, _) in enumerate(entities.values())}
            names = {str(i + 1): e for i, e in enumerate(entities)}
            master.append(molidutils.MolID(name, types, names, {}, {}, {}, {}))
            for entity, (_, copies) in entities.items():
                occur[entity] = max(occur.get(entity, 0), copies)
        conversions = [molidutils.initial_MolIDConversion(e, n) for e, n in occur.items()]
        self.label_index = cifcluster.generate_chain_assignments(conversions, master, clusters, outliers or {},
                                                                 self.tmp)
        return molidutils.read_input_file(os.path.join(self.tmp, 'input_file.txt'))

    def test_generated_input_file(self):
        self.sub_seqres()
        generated = self.generate(
            {'clean_bank/pdb_00009xyz+01.cif': {'TEST PROTEIN': ('polymer', 2), 'WATER': ('water', 3)},
             'clean_bank/pdb_00009abc+01.cif': {'TEST PROTEIN': ('polymer', 1), 'OTHER TEST PROTEINS B CHAIN': ('polymer', 1),
                                                'WATER': ('water', 1)}},
            {'PDB_00009XYZ_A': {'PDB_00009XYZ_A', 'PDB_00009ABC_A'}, 'PDB_00009XYZ_B': {'PDB_00009XYZ_B'}})
        # One chain per cluster, copies of a polymer named A, Ab, ... (see chain-ID convention); all the copies of
        # a ligand in a file get the same chain, so they are concatenated
        self.assertEqual(generated, {'OTHER TEST PROTEINS B CHAIN': ['B'], 'TEST PROTEIN': ['A', 'Ab'],
                                     'WATER': ['C', 'C', 'C']})
        with open(os.path.join(self.tmp, 'input_file.txt')) as f:
            self.assertEqual(f.readline(), 'OTHER TEST PROTEINS B CHAIN:B\n')

    def test_generated_input_file_returns_the_next_label_index(self):
        # NOV2026 (2ab5087): A and B are taken, so option 5 starts its fresh labels at C
        self.test_generated_input_file()
        self.assertEqual(self.label_index, 3)

    def test_existing_input_file_overwritten_only_if_confirmed(self):
        # Copilot review: option 4 replaced the user's input file without asking
        self.sub_seqres()
        structures = {'pdb_00009xyz+01.cif': {'TEST PROTEIN': ('polymer', 1)}}
        clusters = {'PDB_00009XYZ_A': {'PDB_00009XYZ_A'}}
        self.write('input_file.txt', 'TEST PROTEIN:Q\n')
        for answer, expected, label_index in (('', ['Q'], None), ('n', ['Q'], None), ('y', ['A'], 1)):
            with self.subTest(answer=answer), mock.patch('builtins.input', return_value=answer), quiet():
                self.assertEqual(self.generate(structures, clusters), {'TEST PROTEIN': expected})
                # None: CIFcurator_MolID.py keeps the label index it had
                self.assertEqual(self.label_index, label_index)

    def test_generated_input_file_completes_the_conversion(self):
        self.sub_seqres()
        structures = {'pdb_00009xyz+01.cif': {'TEST PROTEIN': ('polymer', 3), 'SULFATE ION': ('non-polymer', 1)}}
        generated = self.generate(structures, {'PDB_00009XYZ_A': {'PDB_00009XYZ_A'}})
        self.assertEqual(generated, {'SULFATE ION': ['B'], 'TEST PROTEIN': ['A', 'Ab', 'Ac']})
        conversions = [molidutils.initial_MolIDConversion('TEST PROTEIN', 3),
                       molidutils.initial_MolIDConversion('SULFATE ION', 1)]
        with mock.patch('builtins.input', return_value=os.path.join(self.tmp, 'input_file.txt')):
            conversions = molidutils.add_user_conversion(conversions)
        self.assertEqual(molidutils.check_complete(conversions), '1')

    def test_regenerated_input_file_after_loading_it_is_unchanged(self):
        # Copilot review (231f562): option 4 counted only the unassigned conversions, so after option 3 (or after
        # "n" in the concatenation resolver) regenerating gave clustered polymers one chain and dropped water
        self.sub_seqres()
        structures = {'pdb_00009xyz+01.cif': {'TEST PROTEIN': ('polymer', 2), 'WATER': ('water', 3)}}
        clusters = {'PDB_00009XYZ_A': {'PDB_00009XYZ_A'}}
        generated = self.generate(structures, clusters)
        self.assertEqual(generated, {'TEST PROTEIN': ['A', 'Ab'], 'WATER': ['B', 'B', 'B']})
        # Option 3: load the generated file, every conversion is now complete
        master = [molidutils.MolID('pdb_00009xyz+01.cif', {'1': 'polymer', '2': 'water'},
                                   {'1': 'TEST PROTEIN', '2': 'WATER'}, {}, {}, {}, {})]
        conversions = [molidutils.initial_MolIDConversion('TEST PROTEIN', 2),
                       molidutils.initial_MolIDConversion('WATER', 3)]
        with mock.patch('builtins.input', return_value=os.path.join(self.tmp, 'input_file.txt')):
            conversions = molidutils.add_user_conversion(conversions)
        self.assertEqual(molidutils.check_complete(conversions), '1')
        # Option 4 again, confirming the overwrite
        with mock.patch('builtins.input', return_value='y'), quiet():
            cifcluster.generate_chain_assignments(conversions, master, clusters, {}, self.tmp)
        self.assertEqual(molidutils.read_input_file(os.path.join(self.tmp, 'input_file.txt')), generated)

    def test_outlier_entity_gets_its_own_chain(self):
        self.sub_seqres()
        generated = self.generate(
            {'pdb_00009xyz+01.cif': {'TEST PROTEIN': ('polymer', 1), 'OTHER TEST PROTEINS B CHAIN': ('polymer', 1)}},
            {'PDB_00009XYZ_A': {'PDB_00009XYZ_A', 'PDB_00009XYZ_B'}},
            {'PDB_00009XYZ_B': {'OTHER TEST PROTEINS B CHAIN'}})
        self.assertEqual(generated, {'OTHER TEST PROTEINS B CHAIN': ['B'], 'TEST PROTEIN': ['A']})

    def test_polymers_of_one_cluster_in_different_files_get_the_same_chains(self):
        # NOV2026 (a150fb0): the same protein under two names in two files: both are named A, Ab, ...
        # (5f14e4f, reverted, continued the copies of the second one as Ac, Ad)
        self.sub_seqres(('PDB_00009XYZ', 'PDB_00009ZZZ'))
        generated = self.generate(
            {'pdb_00009xyz+01.cif': {'TEST PROTEIN': ('polymer', 2)},
             'pdb_00009zzz+01.cif': {'SAME SEQUENCE AS THE TEST PROTEIN': ('polymer', 2)}},
            {'PDB_00009XYZ_A': {'PDB_00009XYZ_A', 'PDB_00009ZZZ_A'}})
        self.assertEqual(generated, {'SAME SEQUENCE AS THE TEST PROTEIN': ['A', 'Ab'], 'TEST PROTEIN': ['A', 'Ab']})

    def test_polymer_copies_have_no_digits(self):
        # NOV2026 (92293e8): copies are named with letters only, so they cannot collide with a base chain label
        # (Ab ... Az, then Abb, Abc, ...)
        self.sub_seqres()
        generated = self.generate({'pdb_00009xyz+01.cif': {'TEST PROTEIN': ('polymer', 28)}},
                                  {'PDB_00009XYZ_A': {'PDB_00009XYZ_A'}})
        chains = generated['TEST PROTEIN']
        self.assertEqual(chains[:3], ['A', 'Ab', 'Ac'])
        self.assertEqual(chains[24:], ['Ay', 'Az', 'Abb', 'Abc'])
        self.assertEqual(len(set(chains)), 28)
        self.assertTrue(all(c.isalpha() for c in chains))

    def test_entity_names_and_types_read_from_cif(self):
        # Copilot review: upper case, as the keys of the conversion and the labels of the clusters
        path = self.write('clean_bank/9xyz+00.cif', ONE_ASSEMBLY)
        with quiet():
            (molid,) = molidutils.pdb_to_masterlist([path])
        self.assertEqual(molid.entity_name_map, {'1': 'TEST PROTEIN', '2': "OTHER: TEST PROTEIN'S B CHAIN"})
        self.assertEqual(molid.entity_type_map, {'1': 'polymer', '2': 'polymer'})

    @unittest.skipIf(shutil.which('mmseqs') is None, 'mmseqs (MMseqs2) not on PATH')
    def test_pipeline_with_mmseqs(self):
        # Proteins only: MMseqs2 needs about 8.5 GB of memory to cluster even one nucleic acid sequence
        os.makedirs(os.path.join(self.tmp, 'cwd'))
        with contextlib.chdir(os.path.join(self.tmp, 'cwd')), quiet():
            cifcluster.run_clustering_pipeline(['clean_bank/pdb_00009xyz+01.cif', 'clean_bank/pdb_00009zzz+01.cif'],
                                               self.tmp, self.seqres)
            clusters, outliers = cifcluster.finding_problematic_cluster_results(self.storage)
        self.assertEqual(os.listdir(os.path.join(self.tmp, 'cwd')), [])
        # The two copies of the test protein in one cluster, the B chain in another
        self.assertEqual(sorted(sorted(m) for m in clusters.values()),
                         [['PDB_00009XYZ_A', 'PDB_00009ZZZ_A'], ['PDB_00009XYZ_B']])
        self.assertEqual(outliers, {})
        self.assertEqual(len(self.cluster_files()), 2)
        self.assertFalse(os.path.exists(os.path.join(self.storage, 'RNA_DNA_clustering_storage')))


class TestResolvePolymericChainConcatenations(unittest.TestCase):
    """
    NOV2026 (PR #240, Copilot review): option 5 renames the polymer chains that would be concatenated (with each
    other or with a ligand) before it finalizes; a polymer chain still marked incomplete raises a RuntimeError.
    """
    TYPES = {'PROTEIN': 'polymer', 'OTHER PROTEIN': 'polymer', 'LIGAND': 'non-polymer'}

    def molid(self, chains, file_name='pdb_00009xyz+01.cif', types=None):
        """
        A file whose chains are [(old chain, entity name, new chain)], in the order of the CIF.
        `types` replaces TYPES for this file.
        """
        types = types or self.TYPES
        entities = list(dict.fromkeys(entity for _, entity, _ in chains))
        type_map = {str(i + 1): types[e] for i, e in enumerate(entities)}
        names = {str(i + 1): e for i, e in enumerate(entities)}
        molid_chid = {e: [old for old, entity, _ in chains if entity == e] for e in entities}
        molid = molidutils.MolID(file_name, type_map, names, {old: new for old, _, new in chains},
                                 molid_chid, {}, {})
        molid.check_for_concatenations()
        return molid

    def resolve_files(self, molids, label_index=0):
        """Run the resolver of option 5 in a project directory; returns the directory."""
        project_dir = tempfile.mkdtemp(prefix='cifc_unit_')
        self.addCleanup(shutil.rmtree, project_dir, ignore_errors=True)
        with quiet():
            resolved, returned_to_menu = cifcluster.resolve_polymeric_chain_concatenations(
                molids, [], project_dir, label_index)
        self.assertFalse(returned_to_menu)
        self.assertEqual(resolved, molids)
        return project_dir

    def resolve(self, chains):
        """Resolve one file (see molid). Returns the MolID with the resolved {old chain: new chain}."""
        molid = self.molid(chains)
        self.resolve_files([molid])
        return molid

    def read(self, project_dir, name):
        with open(os.path.join(project_dir, name)) as f:
            return f.read().splitlines()

    def assert_polymers_resolved(self, molid):
        """Each polymer chain has its own destination, no ligand has it, and option 5 can finalize."""
        polymers = [ch for e, chs in molid.molID_chID.items() if self.TYPES[e] == 'polymer' for ch in chs]
        others = {molid.chID_newchID_map[ch] for ch in molid.chID_newchID_map if ch not in polymers}
        destinations = [molid.chID_newchID_map[ch] for ch in polymers]
        self.assertEqual(len(set(destinations)), len(destinations), destinations)
        self.assertFalse(others & set(destinations), destinations)
        self.assertTrue(all(molid.complete_order[ch] for ch in polymers), molid.complete_order)
        self.assertTrue(all(c.isalpha() for c in destinations), destinations)

    def test_repeated_polymer_destinations(self):
        molid = self.resolve([('A', 'PROTEIN', 'A'), ('B', 'PROTEIN', 'A'), ('C', 'PROTEIN', 'A')])
        self.assertEqual(molid.chID_newchID_map, {'A': 'A', 'B': 'Ab', 'C': 'Ac'})
        self.assert_polymers_resolved(molid)

    def test_reserved_suffix_ids_are_skipped(self):
        # Ab and Ac already belong to other chains, so the second copy of A becomes Ad
        molid = self.resolve([('A', 'PROTEIN', 'A'), ('B', 'PROTEIN', 'A'), ('C', 'OTHER PROTEIN', 'Ab'),
                              ('D', 'LIGAND', 'Ac')])
        self.assertEqual(molid.chID_newchID_map, {'A': 'A', 'B': 'Ad', 'C': 'Ab', 'D': 'Ac'})
        self.assert_polymers_resolved(molid)

    def test_repeated_reserved_suffix_id(self):
        # The copies of Ab must not take a name already given to a copy of A
        molid = self.resolve([('A', 'PROTEIN', 'A'), ('B', 'PROTEIN', 'A'), ('C', 'OTHER PROTEIN', 'Ab'),
                              ('D', 'OTHER PROTEIN', 'Ab')])
        self.assertEqual(molid.chID_newchID_map, {'A': 'A', 'B': 'Ac', 'C': 'Ab', 'D': 'Abb'})
        self.assert_polymers_resolved(molid)

    def test_polymer_before_ligand(self):
        # The polymer is first (concatenation order 1), but the ligand keeps the shared chain
        molid = self.resolve([('A', 'PROTEIN', 'A'), ('B', 'LIGAND', 'A')])
        self.assertEqual(molid.chID_newchID_map, {'A': 'Ab', 'B': 'A'})
        self.assert_polymers_resolved(molid)

    def test_ligand_before_polymer(self):
        molid = self.resolve([('A', 'LIGAND', 'A'), ('B', 'PROTEIN', 'A')])
        self.assertEqual(molid.chID_newchID_map, {'A': 'A', 'B': 'Ab'})
        self.assert_polymers_resolved(molid)

    def test_all_polymer_and_ligand_orders(self):
        # Ligand copies stay concatenated (option 5 accepts them), polymer copies never share a chain.
        # The suffix follows the concatenation order, which counts the ligands too, so letters can be skipped
        # (P1, L1, L2, P2 -> Ab, Ad)
        chains = [('P1', 'PROTEIN', 'A'), ('P2', 'PROTEIN', 'A'), ('L1', 'LIGAND', 'A'), ('L2', 'LIGAND', 'A')]
        for order in itertools.permutations(chains):
            with self.subTest(order=[old for old, _, _ in order]):
                molid = self.resolve(list(order))
                self.assert_polymers_resolved(molid)
                self.assertTrue(all(molid.chID_newchID_map[ch].startswith('A') for ch in ('P1', 'P2')))
                self.assertEqual([molid.chID_newchID_map[ch] for ch in ('L1', 'L2')], ['A', 'A'])
                self.assertFalse(molid.complete_order['L1'])

    def test_only_ligands_concatenated(self):
        # As in the pipeline: nothing to rename when only ligand copies share a chain
        molid = self.resolve([('A', 'PROTEIN', 'A'), ('B', 'OTHER PROTEIN', 'B'), ('C', 'LIGAND', 'C'),
                              ('D', 'LIGAND', 'C')])
        self.assertEqual(molid.chID_newchID_map, {'A': 'A', 'B': 'B', 'C': 'C', 'D': 'C'})
        self.assert_polymers_resolved(molid)

    def entity_in_two_types(self, label_index=0):
        """PEPTIDE is a polymer (chain B) in the first file and a ligand in the second (chains C, D)."""
        first = self.molid([('A', 'PROTEIN', 'A'), ('B', 'PEPTIDE', 'B'), ('C', 'PROTEIN', 'A')],
                           file_name='pdb_00009xyz+01.cif', types={'PROTEIN': 'polymer', 'PEPTIDE': 'polymer'})
        second = self.molid([('A', 'PROTEIN', 'A'), ('C', 'PEPTIDE', 'B'), ('D', 'PEPTIDE', 'B')],
                            file_name='pdb_00009abc+01.cif', types={'PROTEIN': 'polymer', 'PEPTIDE': 'non-polymer'})
        return first, second, self.resolve_files([first, second], label_index)

    def test_entity_polymer_in_one_file_and_ligand_in_another(self):
        # NOV2026 (2ab5087): the ligand copies get a fresh chain (A, B are taken in the second file), the polymer
        # keeps its chain, and both files are logged
        first, second, project_dir = self.entity_in_two_types()
        self.assertEqual(first.chID_newchID_map, {'A': 'A', 'B': 'B', 'C': 'Ab'})
        self.assertEqual(second.chID_newchID_map, {'A': 'A', 'C': 'C', 'D': 'C'})
        self.assertEqual(self.read(project_dir, 'conflicting_entity_types.txt')[1:],
                         ['structure_path,conflicting_entities', 'pdb_00009abc+01.cif,[PEPTIDE]',
                          'pdb_00009xyz+01.cif,[PEPTIDE]'])
        self.assertIn('pdb_00009abc+01.cif:PEPTIDE:[C, C]',
                      self.read(project_dir, 'per_file_entity_chain_differences.txt'))

    def test_fresh_ligand_chain_continues_the_labels_of_option_4(self):
        # Option 4 returns the next label index (generate_chain_assignments), so the new chain is not one of its labels
        _, second, _ = self.entity_in_two_types(label_index=5)
        self.assertEqual(second.chID_newchID_map, {'A': 'A', 'C': 'F', 'D': 'F'})

    def test_shorter_assignment_is_part_of_the_updated_input_file(self):
        # Copilot review: [A] and [A, Ab] are both reproduced by PROTEIN:A,Ab, so they do not differ
        first = self.molid([('A', 'PROTEIN', 'A')], file_name='pdb_00009xyz+01.cif')
        second = self.molid([('A', 'PROTEIN', 'A'), ('B', 'PROTEIN', 'A')], file_name='pdb_00009abc+01.cif')
        project_dir = self.resolve_files([first, second])
        self.assertEqual(self.read(project_dir, 'updated_input_file.txt'), ['PROTEIN:A,Ab'])
        self.assertFalse(os.path.exists(os.path.join(project_dir, 'per_file_entity_chain_differences.txt')))

    def test_reordered_assignment_is_reported(self):
        # Copilot review: same chains in another order give the same set, but not the same CIF
        first = self.molid([('A', 'PROTEIN', 'A'), ('B', 'PROTEIN', 'Ab')], file_name='pdb_00009xyz+01.cif')
        second = self.molid([('A', 'PROTEIN', 'Ab'), ('B', 'PROTEIN', 'A')], file_name='pdb_00009abc+01.cif')
        project_dir = self.resolve_files([first, second])
        self.assertEqual(self.read(project_dir, 'per_file_entity_chain_differences.txt')[2:],
                         ['pdb_00009xyz+01.cif:PROTEIN:[A, Ab]', 'pdb_00009abc+01.cif:PROTEIN:[Ab, A]'])


class TestInputFile(TempDirTestCase):
    """NOV2026 (PR #240): option 3 enters an input file of entity name:chain IDs, and option 6 reports the mapping."""
    def conversions(self, *files):
        """Enter the input files with option 3, one after another."""
        conversions = [molidutils.initial_MolIDConversion('TEST PROTEIN', 2)]
        for text in files:
            path = self.write('input_file.txt', text)
            with mock.patch('builtins.input', return_value=path), quiet():
                conversions = molidutils.add_user_conversion(conversions)
        return conversions

    def test_prohibited_characters(self):
        # '_' would make Step 3 file names ambiguous (2dedf09)
        for chains in ('A_1', 'A!', 'Ab?'):
            with self.subTest(chains=chains), quiet():
                self.assertEqual(molidutils.read_input_file(self.write('input_file.txt', 'TEST PROTEIN:' + chains)), {})

    def test_file_with_prohibited_characters_changes_nothing(self):
        # Copilot review: option 3 raised TypeError (None returned) and ended the session
        (conversion,) = self.conversions('TEST PROTEIN:A,Ab\n', 'TEST PROTEIN:C_1,Cb\n')
        self.assertEqual(conversion.chID_list, ['A', 'Ab'])
        self.assertTrue(conversion.complete)

    def test_reloaded_file_replaces_the_chains(self):
        # NOV2026 (5eafdfc): the chains of the second file were appended, so those of the first one were used
        (conversion,) = self.conversions('TEST PROTEIN:A,Ab\n', 'TEST PROTEIN:C,Cb\n')
        self.assertEqual(conversion.chID_list, ['C', 'Cb'])

    def tracking_report(self, new_chains):
        old = [chr(ord('A') + i) for i in range(len(new_chains))]
        molid = molidutils.MolID('clean_bank/pdb_00009xyz+01.cif', {'1': 'polymer'}, {'1': 'TEST PROTEIN'},
                                 dict(zip(old, new_chains)), {'TEST PROTEIN': old}, {}, {})
        with quiet():
            molidutils.show_full_conversion_and_file_list_by_number_chains(
                [molid], {'TEST PROTEIN': [molid.file_name]}, self.tmp)
        with open(os.path.join(self.tmp, 'OldChainID_NewChainID_numbered_MolID_Files_Map.csv')) as f:
            return f.read().splitlines()[1].split(':')[1]

    def test_tracking_report_lists_distinct_chains(self):
        # Copilot review: six copies A, Ab, ... Af were reported as 6xA
        self.assertEqual(self.tracking_report(['A', 'Ab', 'Ac', 'Ad', 'Ae', 'Af']), 'A,Ab,Ac,Ad,Ae,Af')
        self.assertEqual(self.tracking_report(['C'] * 6), '6xC')
        self.assertEqual(self.tracking_report(['C'] * 5), 'C,C,C,C,C')


class TestMolIDScriptHelp(unittest.TestCase):
    SCRIPT = os.path.join(_support.REPO_DIR, 'scripts', 'CIFcurator_MolID.py')

    @classmethod
    def setUpClass(cls):
        cmd, env = _support.script_command('CIFcurator_MolID.py', ['-h'])
        cls.result = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=60)
        with open(cls.SCRIPT) as f:
            source = f.read()
        # The code that follows the docstring: the menus the script really prints
        cls.code = source[source.index('from __future__'):]

    def test_help(self):
        self.assertEqual(self.result.returncode, 0)
        # NOV2026 (1c9c2fa): seqfile is an optional positional argument, after projdir
        self.assertIn('source_dir target_dir [projdir] [seqfile]', self.result.stdout)
        self.assertNotIn('--seqfile', self.result.stdout)

    def test_help_lists_the_options_of_the_menus(self):
        # Every "N) Option" line printed by the menus is described in -h, so the two cannot drift apart
        options = re.findall(r'^\s*(?:print\(")?\s*(\d\) [^\n"(]*[^\s"(])', self.code, re.MULTILINE)
        self.assertIn('4) Generate input file', options)
        self.assertIn('5) Continue to next step of curation', options)
        for option in options:
            self.assertIn(option, self.result.stdout)

    def test_messages_point_to_existing_options(self):
        # Copilot review (5cbb907): the completion message still said "option 7", but 5 continues the curation
        options = set(re.findall(r'^\s*(?:print\(")?\s*(\d)\) ', self.code, re.MULTILINE))
        mentioned = re.findall(r'option (\d)\b', self.code, re.IGNORECASE)
        self.assertIn('5', mentioned)
        for number in mentioned:
            self.assertIn(number, options)

    def test_help_does_not_list_removed_options(self):
        for removed in ('Search MolID to add chain ID conversion', 'Go entry by entry', 'Remove a chain ID conversion',
                        'A) Track changes',
                        # NOV2026 (cf32a18): the Concatenations Menu is gone, concatenations are accepted with 5
                        'Concatenations Menu', 'Accept ALL', 'Accept proposed concatenation one by one'):
            self.assertNotIn(removed, self.result.stdout)

    def test_help_and_menus_show_quit(self):
        self.assertIn("OR type 'QUIT' to exit", self.code)
        self.assertIn('QUIT   Exit without writing CIF files.', self.result.stdout)

    def test_projdir_is_optional(self):
        # nargs='?': without it argparse ignores default='.' and projdir is required
        cmd, env = _support.script_command('CIFcurator_MolID.py', ['only_source_dir'])
        result = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=60)
        self.assertEqual(result.returncode, 2)
        self.assertIn('error: the following arguments are required: target_dir\n', result.stderr)


class TestStandardSequencesFile(TempDirTestCase):
    """OCT2026: Step 4 saves the standard sequences as JSON, so they can be loaded again without editing the file."""
    STD_SEQS = {'A': 'MAGWK', 'B': 'SKW'}

    def test_saved_file_is_json(self):
        path = chainstd.save_standard_sequences(self.STD_SEQS, os.path.join(self.tmp, 'out'))
        self.assertEqual(path, os.path.join(self.tmp, 'out', 'StandardSequences.json'))
        with open(path) as f:
            self.assertEqual(json.load(f), self.STD_SEQS)

    def test_load_saved_file(self):
        path = chainstd.save_standard_sequences(self.STD_SEQS, self.tmp)
        self.assertEqual(chainstd.load_standard_sequences(path), self.STD_SEQS)

    def test_load_legacy_python_dict(self):
        # Files made by earlier versions: the dictionary as printed by Python, with single quotes
        path = self.write('refseqs.txt', str(self.STD_SEQS) + '\n')
        self.assertEqual(chainstd.load_standard_sequences(path), self.STD_SEQS)

    def test_script_saves_consensus_and_loads_it_again(self):
        # Step 4 skips chains of 4 residues or fewer: chain A has 6 residues, chain B 5
        atoms = ''.join('ATOM {0} C CA . {1} {2} 1 {3} ? {4}.000 1.000 1.000 1.00 10.00 {3} {1} {2} CA 1\n'.format(
                            n + 1, resn, chid, i + 1, n)
                        for n, (chid, i, resn) in enumerate([('A', i, r) for i, r in enumerate(['MET', 'ALA', 'GLY', 'TRP', 'LYS', 'SER'])] +
                                                            [('B', i, r) for i, r in enumerate(['SER', 'LYS', 'TRP', 'GLY', 'ALA'])]))
        source, target = os.path.join(self.tmp, 'in'), os.path.join(self.tmp, 'out')
        self.write('in/9xyz+01.cif', 'data_9xyz+01\n#\n' + ATOM_HEADER + atoms + '#\n')
        # 2 = consensus menu, 4 = generate consensus, then quit
        _support.run_script('CIFcurator_ChainStandardization.py', [source, target], '2\n4\nQUIT\n',
                            cwd=os.path.join(self.tmp, 'cwd1'), log_path=os.path.join(self.tmp, 'log1'))
        path = os.path.join(target, 'StandardSequences.json')
        with open(path) as f:
            self.assertEqual(json.load(f), {'A': 'MAGWKS', 'B': 'SKWGA'})
        # 2 = consensus menu, 5 = load a copy of the saved file, then quit: the loaded sequences are saved again
        refseqs = os.path.join(self.tmp, 'refseqs.json')
        os.rename(path, refseqs)
        _support.run_script('CIFcurator_ChainStandardization.py', [source, target], '2\n5\n{0}\nQUIT\n'.format(refseqs),
                            cwd=os.path.join(self.tmp, 'cwd2'), log_path=os.path.join(self.tmp, 'log2'))
        with open(path) as f:
            self.assertEqual(json.load(f), {'A': 'MAGWKS', 'B': 'SKWGA'})


class TestDownloadScript(TempDirTestCase):
    """OCT2026: Step 1 script, CIFcurator_Download.py (download from a keyword, then clean). Downloads are mocked."""
    SCRIPT = os.path.join(_support.SCRIPTS_DIR, 'CIFcurator_Download.py')

    def setUp(self):
        super().setUp()
        self.projdir = os.path.join(self.tmp, 'proj')
        self.seqfile = self.write('seqres.txt', TestRetrieveSequencesMatching.SEQRES)

    def run_subprocess(self, args):
        cmd, env = _support.script_command('CIFcurator_Download.py', args)
        return subprocess.run(cmd, cwd=self.tmp, env=env, capture_output=True, text=True, timeout=60)

    def run_in_process(self, args, models=()):
        """
        Run the script in this process, with every download mocked; the CSM search finds `models` (AFIDs).
        Returns the mocks.
        """
        def fake_assemblies(pdbid, download_dir=None, redownload=False):
            # One assembly per entry, as the wwPDB beta archive serves it
            with open(os.path.join(download_dir, pdbid + '+01.cif'), 'w') as f:
                f.write(ASSEMBLY_FILE)

        def fake_seqfile(seqfile=None):
            shutil.copy(self.seqfile, seqfile)
            return seqfile

        def fake_csm(keyword, projdir=None, max_models=None, redownload=False):
            for afid in models:
                with open(os.path.join(projdir, 'raw_bank', afid + '+01.cif'), 'w') as f:
                    f.write(CSM_FILE.replace('AF-P99999-F1', afid))
            return list(models)

        with mock.patch.object(pdbutils, 'download_assemblies_from_id', side_effect=fake_assemblies) as dl, \
                mock.patch.object(pdbutils, 'retrieve_seqfile', side_effect=fake_seqfile) as seq, \
                mock.patch.object(pdbutils, 'download_csm_from_keyword', side_effect=fake_csm) as csm, \
                mock.patch.object(sys, 'argv', [self.SCRIPT] + args), quiet():
            runpy.run_path(self.SCRIPT, run_name='__main__')
        return dl, seq, csm

    def test_help(self):
        result = self.run_subprocess(['-h'])
        self.assertEqual(result.returncode, 0)
        self.assertIn('--csm {True,False}', result.stdout)
        self.assertIn('keyword', result.stdout)

    def test_csm_must_be_true_or_false(self):
        result = self.run_subprocess(['TEST PROTEIN', '--projdir', self.projdir, '--csm', 'yes'])
        self.assertEqual(result.returncode, 2)
        self.assertIn('expected True or False', result.stderr)

    def test_keyword_without_hits_stops_before_downloading(self):
        result = self.run_subprocess(['NO SUCH PROTEIN', '--projdir', self.projdir, '--seqfile', self.seqfile])
        self.assertEqual(result.returncode, 1)
        self.assertIn('Nothing to download', result.stderr)
        self.assertFalse(os.path.exists(os.path.join(self.projdir, 'raw_bank')))

    def test_downloads_and_cleans_matching_entries(self):
        # The keyword finds 1aaa, 2bbb and 3ccc; their sequences find no other chain (4ddd, 5eee, 6fff)
        dl, seq, csm = self.run_in_process(['TEST PROTEIN', '--projdir', self.projdir, '--seqfile', self.seqfile])
        self.assertEqual([c.args[0] for c in dl.call_args_list], ['pdb_00001aaa', 'pdb_00002bbb', 'pdb_00003ccc'])
        seq.assert_not_called()  # the sequence file exists, so it is reused
        csm.assert_not_called()  # --csm is False by default
        self.assertTrue(all(c.kwargs['redownload'] is False for c in dl.call_args_list))  # NOV2026: resume by default
        names = ['pdb_00001aaa+01.cif', 'pdb_00002bbb+01.cif', 'pdb_00003ccc+01.cif']
        self.assertEqual(sorted(f for f in os.listdir(os.path.join(self.projdir, 'raw_bank')) if f.endswith('.cif')), names)
        self.assertEqual(sorted(f for f in os.listdir(os.path.join(self.projdir, 'clean_bank')) if f.endswith('.cif')), names)
        for name in names:
            with self.subTest(name=name):
                self.assertEqual(_support.mmcif_problems(os.path.join(self.projdir, 'clean_bank', name)), [])

    def test_keyword_with_several_words_is_one_argument(self):
        # 'TAGGED TEST PROTEIN' only matches 2bbb (the other entries are only 'TEST PROTEIN'), ignoring case
        dl, _, _ = self.run_in_process(['tagged test protein', '--projdir', self.projdir, '--seqfile', self.seqfile])
        self.assertEqual([c.args[0] for c in dl.call_args_list], ['pdb_00002bbb'])

    def test_csm_true_downloads_models(self):
        _, _, csm = self.run_in_process(['TEST PROTEIN', '--projdir', self.projdir, '--seqfile', self.seqfile,
                                         '--csm', 'True', '--max-models', '3'])
        csm.assert_called_once_with('TEST PROTEIN', projdir=self.projdir, max_models=3, redownload=False)
        _, _, csm = self.run_in_process(['TEST PROTEIN', '--projdir', self.projdir, '--seqfile', self.seqfile,
                                         '--csm', 'true'])
        csm.assert_called_once_with('TEST PROTEIN', projdir=self.projdir, max_models=None, redownload=False)

    def test_redownload_downloads_structures_again(self):
        # NOV2026: without --redownload, complete files in raw_bank are kept (resume after an interruption)
        dl, _, csm = self.run_in_process(['TEST PROTEIN', '--projdir', self.projdir, '--seqfile', self.seqfile,
                                          '--csm', 'True', '--redownload'])
        self.assertEqual(len(dl.call_args_list), 3)
        self.assertTrue(all(c.kwargs['redownload'] is True for c in dl.call_args_list))
        csm.assert_called_once_with('TEST PROTEIN', projdir=self.projdir, max_models=None, redownload=True)

    def test_model_sequences_added_to_the_sequence_file(self):
        # NOV2026 (PR #240, 112d87d): Step 3 clusters the models with the PDB chains
        self.run_in_process(['TEST PROTEIN', '--projdir', self.projdir, '--seqfile', self.seqfile, '--csm', 'True'],
                            models=['AF-P99999-F1'])
        self.assertEqual(cifcluster.get_attributes_seqres(self.seqfile, 'PDBID_CHID')[-2:],
                         ['AF-P99999-F1_A', 'AF-P99999-F1_B'])
        self.assertTrue(os.path.isfile(os.path.join(self.projdir, 'clean_bank', 'AF-P99999-F1+01.cif')))

    def test_models_in_the_sequence_file_are_not_downloaded_as_pdb_entries(self):
        # Copilot review: a second download that finds the model of the first one stopped with 'not a PDB ID',
        # with --csm True or False
        pdbutils.append_csm_sequences_to_seqres([self.write('AF-P99999-F1+01.cif', CSM_FILE)], self.seqfile)
        for csm in ('False', 'True'):
            with self.subTest(csm=csm):
                dl, _, _ = self.run_in_process(['TEST PROTEIN', '--projdir', self.projdir, '--seqfile', self.seqfile,
                                                '--csm', csm])
                self.assertEqual([c.args[0] for c in dl.call_args_list],
                                 ['pdb_00001aaa', 'pdb_00002bbb', 'pdb_00003ccc'])

    def test_sequence_file_downloaded_when_missing_or_update(self):
        _, seq, _ = self.run_in_process(['TEST PROTEIN', '--projdir', self.projdir])
        seq.assert_called_once()
        self.assertTrue(os.path.isfile(os.path.join(self.projdir, 'seqres.txt')))
        _, seq, _ = self.run_in_process(['TEST PROTEIN', '--projdir', self.projdir])
        seq.assert_not_called()
        _, seq, _ = self.run_in_process(['TEST PROTEIN', '--projdir', self.projdir, '--update'])
        seq.assert_called_once()


if __name__ == '__main__':
    unittest.main()
