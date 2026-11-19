"""Merging per-lineage BAMs prefixes barcodes and leaves everything else intact."""

import csv
from pathlib import Path
import sys
import tempfile
import unittest

import pysam


ROOT = Path(__file__).resolve().parents[1]
# A regular import, so multiprocessing workers can unpickle its functions.
sys.path.insert(0, str(ROOT / 'bin'))
import merge_sample_bams as merger  # noqa: E402


class MergeSampleBamsTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def write_bam(self, name, reads, contigs=(('chr1', 1000),), sort_order='coordinate'):
        """reads: (qname, start, CB or None, flag)."""
        path = self.root / f'{name}.bam'
        header = {'HD': {'VN': '1.6', 'SO': sort_order},
                  'SQ': [{'SN': sn, 'LN': ln} for sn, ln in contigs],
                  'RG': [{'ID': 'rg1', 'SM': 'UnnamedSample'}]}
        records = []
        with pysam.AlignmentFile(str(path), 'wb', header=header) as bam:
            for qname, start, cb, flag in reads:
                read = pysam.AlignedSegment(bam.header)
                read.query_name = qname
                read.query_sequence = 'ACGTACGTAA'
                read.query_qualities = [30] * 10
                read.flag = flag
                read.reference_id = 0
                read.reference_start = start
                read.mapping_quality = 60
                read.cigartuples = [(0, 10)]
                read.set_tag('RG', 'rg1')
                if cb:
                    read.set_tag('CB', cb)
                    read.set_tag('XM', 'UMI')
                bam.write(read)
                records.append(read)
        return path, records

    def write_sheet(self, rows):
        path = self.root / 'sheet.csv'
        with path.open('w', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(['sample_name', 'path', 'gender'])
            writer.writerows(rows)
        return path

    def merge(self, rows, name='merged'):
        return merger.merge_sample_bams(self.write_sheet(rows), name, self.root / 'out', threads=2)

    def test_merge(self):
        # Barcode AAAA and qname molecule/1 collide across inputs.
        a, a_reads = self.write_bam('a', [('molecule/1', 100, 'AAAA', 0),
                                          ('molecule/2', 300, 'CCCC', 2048),
                                          ('molecule/3', 500, None, 0)])
        b, _ = self.write_bam('b', [('molecule/1', 200, 'AAAA', 16),
                                    ('molecule/1', 400, 'AAAA', 0)])
        out_bam = self.merge([('lin.A', a, 'female'), ('lin.B', b, 'female')])

        with pysam.AlignmentFile(str(out_bam)) as bam:
            self.assertTrue(bam.has_index())
            self.assertEqual(bam.header['HD']['SO'], 'coordinate')
            merged = list(bam.fetch('chr1'))
        self.assertEqual([r.reference_start for r in merged], [100, 200, 300, 400, 500])
        self.assertEqual([r.get_tag('CB') if r.has_tag('CB') else None for r in merged],
                         ['lin.A_AAAA', 'lin.B_AAAA', 'lin.A_CCCC', 'lin.B_AAAA', None])
        # Apart from CB and RG (renamed when IDs collide), records are unchanged.
        def strip(read):
            fields = read.to_string().split('\t')
            return [f for f in fields if not f.startswith(('CB:', 'RG:'))]
        self.assertEqual([strip(r) for r in merged if r.get_tag('RG') == 'rg1'],
                         [strip(r) for r in a_reads])

        with (self.root / 'out/merged.barcodes.tsv').open() as handle:
            self.assertEqual(list(csv.reader(handle, delimiter='\t')), [
                ['source_sample', 'original_cb', 'cell', 'n_reads'],
                ['lin.A', 'AAAA', 'lin.A_AAAA', '1'],
                ['lin.A', 'CCCC', 'lin.A_CCCC', '0'],  # supplementary only
                ['lin.B', 'AAAA', 'lin.B_AAAA', '2'],
            ])
        self.assertEqual((self.root / 'out/merged.sample_sheet.csv').read_text(),
                         f'sample_name,path,gender\nmerged,{out_bam},female\n')
        self.assertEqual([p.name for p in (self.root / 'out').iterdir() if p.name.startswith('.')], [])

    def test_rejections(self):
        a, _ = self.write_bam('a', [('m/1', 100, 'AAAA', 0)])
        b, _ = self.write_bam('b', [('m/1', 100, 'AAAA', 0)])
        other_ref, _ = self.write_bam('c', [('m/1', 100, 'AAAA', 0)], contigs=(('chr1', 999),))
        unsorted, _ = self.write_bam('d', [('m/1', 100, 'AAAA', 0)], sort_order='unsorted')
        cases = [
            ([('x', a, '')], 'at least two'),
            ([('x', a, ''), ('x', b, '')], 'Duplicate'),
            ([('x y', a, ''), ('z', b, '')], 'Invalid sample name'),
            ([('x', a, 'male'), ('z', b, 'female')], 'one gender'),
            ([('x', a, ''), ('z', other_ref, '')], '@SQ'),
            ([('x', a, ''), ('z', unsorted, '')], 'coordinate-sorted'),
        ]
        for rows, message in cases:
            with self.subTest(message), self.assertRaisesRegex(ValueError, message):
                self.merge(rows)
        with self.assertRaisesRegex(ValueError, 'Invalid sample name'):
            self.merge([('x', a, ''), ('z', b, '')], name='bad/name')


if __name__ == '__main__':
    unittest.main()
