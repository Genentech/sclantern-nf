"""Exercise clustering and preservation of caller-ready BAM records."""

import csv
import importlib.util
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import pysam


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('split_cluster_bams', ROOT / 'bin/split_cluster_bams.py')
splitter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(splitter)


class SplitClusterBamsTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.bam = self.root / 'input.bam'
        self.assignments = self.root / 'assignments.tsv'
        self.sample = 'sample_with_underscores'
        header = {'HD': {'VN': '1.6', 'SO': 'coordinate'},
                  'SQ': [{'SN': 'chr1', 'LN': 1000}],
                  'RG': [{'ID': 'rg1', 'SM': self.sample}]}
        self.records = []
        with pysam.AlignmentFile(str(self.bam), 'wb', header=header) as bam:
            for i, barcode in enumerate(['AAAA', 'CCCC', 'AAAA', 'GGGG', 'TTTT']):
                read = pysam.AlignedSegment(bam.header)
                read.query_name = f'molecule/{i}_{barcode}_ACGT_{self.sample}'
                read.query_sequence = 'ACGTACGTAA'
                read.query_qualities = [10, 20, 30, 40, 50, 15, 25, 35, 45, 55]
                read.flag = 2048 if i == 2 else 16
                read.reference_id = 0
                read.reference_start = 100 + i * 20
                read.mapping_quality = 37
                read.cigartuples = [(4, 2), (0, 8)]
                read.set_tag('RG', 'rg1')
                read.set_tag('SA', 'chr1,101,-,2S8M,37,1;')
                read.set_tag('NM', 1)
                if i == 1:
                    read.set_tag('CB', barcode)
                    read.set_tag('XM', 'ACGT')
                bam.write(read)
                self.records.append(read.to_string())

    def split(self, rows):
        with self.assignments.open('w') as handle:
            handle.write('cell\tcluster\n')
            for barcode, cluster in rows:
                handle.write(f'{self.sample}_{barcode}\t{cluster}\n')
        splitter.split_clusters(str(self.bam), self.assignments, self.sample,
                                self.root / 'clusters', self.root / 'summary.tsv')

    def test_records_qualities_flags_tags_and_sample_prefix_are_preserved(self):
        self.split([('AAAA', '2'), ('CCCC', '5'), ('GGGG', ''), ('ACAC', '9')])
        for cluster, expected in [('2', [0, 2]), ('5', [1])]:
            with pysam.AlignmentFile(str(self.root / f'clusters/cluster{cluster}.bam')) as bam:
                self.assertTrue(bam.has_index())
                self.assertEqual([r.to_string() for r in bam.fetch('chr1')],
                                 [self.records[i] for i in expected])
                self.assertEqual(bam.header['RG'][0]['SM'], self.sample)
        self.assertFalse((self.root / 'clusters/cluster9.bam').exists())
        self.assertIn('unassigned\t2', (self.root / 'summary.tsv').read_text())

    def test_empty_assignments_produce_no_bams(self):
        self.split([])
        self.assertEqual(list((self.root / 'clusters').glob('*.bam')), [])

    def test_duplicate_assignment_is_rejected(self):
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            self.split([('AAAA', '1'), ('AAAA', '2')])

    def test_foreign_sample_is_rejected(self):
        self.assignments.write_text('cell\tcluster\nother_AAAA\t1\n')
        with self.assertRaisesRegex(ValueError, 'does not belong'):
            splitter.split_clusters(str(self.bam), self.assignments, self.sample,
                                    self.root / 'clusters', self.root / 'summary.tsv')


@unittest.skipUnless(shutil.which('Rscript'), 'Rscript is required')
class PseudobulkClusteringTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def cluster(self, rows, *options):
        source = self.root / 'counts.tsv'
        with source.open('w') as handle:
            handle.write('cell\tumi\tallele\tlocus\tcount\tallele_type\n')
            handle.writelines('\t'.join(map(str, row)) + '\n' for row in rows)
        dest = self.root / 'clusters.tsv'
        result = subprocess.run(['Rscript', str(ROOT / 'bin/pseudobulk_clustering.R'),
                                 '--in_tsv', str(source), '--out_tsv', str(dest),
                                 *options], text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        with dest.open() as handle:
            return {r['cell']: r['cluster'] for r in csv.DictReader(handle, delimiter='\t')}

    def test_empty_counts(self):
        self.assertEqual(self.cluster([]), {})

    def test_one_cell_no_informative_loci(self):
        self.assertEqual(self.cluster([('s_AAAA', 'A', 'A', 'chr1_10', 1, 'REF')]),
                         {'s_AAAA': '1'})

    def test_all_ambiguous_umis_use_single_pseudobulk(self):
        self.assertEqual(self.cluster([
            ('s_AAAA', 'A', 'A', 'chr1_10', 1, 'REF'),
            ('s_AAAA', 'A', 'C', 'chr1_10', 1, 'ALT'),
        ]), {'s_AAAA': '1'})

    def test_two_clones_and_zero_evidence_cells(self):
        rows = []
        for i in range(10):
            for locus in ['chr1_10', 'chr1_20', 'chr1_30']:
                allele = 'A' if i < 6 else 'C'
                rows.append((f's_{i}', 'A', allele, locus, 1, 'REF' if i < 6 else 'ALT'))
        # With no surviving evidence, cells follow the dominant mixture component.
        rows.extend([('s_edit', 'A', 'A', 'chr1_40', 1, 'REF'),
                     ('s_edit', 'C', 'G', 'chr1_40', 1, 'ALT'),
                     ('s_edit2', 'A', 'G', 'chr1_40', 1, 'ALT')])
        options = ('--n_clusters', '2', '--min_cells', '2', '--reestimate_fmm', '1')
        result = self.cluster(rows, *options)
        self.assertEqual(result, self.cluster(rows, *options))
        self.assertEqual(len({result[f's_{i}'] for i in range(6)}), 1)
        self.assertEqual(len({result[f's_{i}'] for i in range(6, 10)}), 1)
        self.assertNotEqual(result['s_0'], result['s_6'])
        self.assertEqual(result['s_edit'], result['s_0'])
        self.assertEqual(result['s_edit2'], result['s_0'])

    def test_locus_without_observed_ref(self):
        rows = [(f's_{i}', 'A', 'C' if i < 2 else 'T', 'chr1_10', 1, 'ALT')
                for i in range(4)]
        result = self.cluster(rows, '--min_cells', '1', '--n_clusters', '2')
        self.assertNotEqual(result['s_0'], result['s_2'])

    def test_transition_option_and_cluster_count_cap(self):
        rows = [(f's_{i}', 'A', 'G' if i < 2 else 'A', 'chr1_10', 1,
                 'REF' if i < 2 else 'ALT') for i in range(4)]
        # The default eight model clusters must be capped for four cells.
        result = self.cluster(rows, '--min_cells', '1')
        self.assertNotEqual(result['s_0'], result['s_2'])
        result = self.cluster(rows, '--min_cells', '1', '--filter_all_transitions')
        self.assertEqual(set(result.values()), {'1'})


if __name__ == '__main__':
    unittest.main()
