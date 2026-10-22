"""Integration tests using installed bcftools, vcflib, and pysam.

Run with: python -m unittest discover -s tests -v
"""

from pathlib import Path
import subprocess
import tempfile
import unittest

import pysam


MERGE = Path(__file__).resolve().parents[1] / 'bin' / 'merge_variant_sites.sh'


class MergeVariantSitesTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def vcf(self, name, records, info_type='Integer'):
        # All inputs intentionally have the same sample name and basename.
        path = self.root / name / 'calls.vcf'
        path.parent.mkdir()
        header = (
            '##fileformat=VCFv4.2\n'
            '##contig=<ID=chr1,length=1000>\n'
            f'##INFO=<ID=DP,Number=1,Type={info_type},Description="Caller depth">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
        )
        path.write_text(header + ''.join(
            f'chr1\t{pos}\t.\t{ref}\t{alt}\t30\tPASS\tDP=10\tGT\t0/1\n'
            for pos, ref, alt in records
        ))
        return path

    def merge(self, *inputs):
        output = self.root / 'combined.vcf.gz'
        result = subprocess.run(
            [str(MERGE), str(output), *map(str, inputs)],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(Path(str(output) + '.csi').is_file())
        with pysam.VariantFile(str(output)) as vcf:
            self.assertEqual(list(vcf.header.samples), [])
            records = list(vcf.fetch('chr1'))
        for record in records:
            self.assertNotIn('DP', record.info)
            self.assertEqual(len(record.alts), len(set(record.alts)))
        return [(r.pos, r.ref, set(r.alts)) for r in records]

    def test_cross_caller_overlaps_and_duplicate_samples(self):
        trgt = self.vcf('trgt', [(10, 'ACG', 'A,ATG'), (30, 'A', 'AT')])
        other = self.vcf('other', [(10, 'ACG', 'A'), (11, 'C', 'T'),
                                   (30, 'A', 'AT'), (50, 'C', 'G')], 'Float')
        self.assertEqual(self.merge(trgt, other), [
            (10, 'ACG', {'A', 'ATG'}),
            (30, 'A', {'AT'}),
            (50, 'C', {'G'}),
        ])

    def test_chained_overlaps(self):
        first = self.vcf('first', [(10, 'ACG', 'A')])
        second = self.vcf('second', [(12, 'GTA', 'G'), (14, 'A', 'C')])
        self.assertEqual(self.merge(first, second), [
            (10, 'ACGTA', {'ATA', 'ACG', 'ACGTC'}),
        ])

    def test_single_input_multiallelic_and_reference_only(self):
        source = self.vcf('single', [(10, 'A', 'C,G'), (20, 'T', '.')])
        self.assertEqual(self.merge(source), [(10, 'A', {'C', 'G'})])

    def test_empty_inputs(self):
        self.assertEqual(self.merge(self.vcf('one', []), self.vcf('two', [])), [])

    def test_empty_and_nonempty_inputs(self):
        self.assertEqual(self.merge(self.vcf('one', []), self.vcf('two', [(10, 'A', 'C')])),
                         [(10, 'A', {'C'})])


if __name__ == '__main__':
    unittest.main()
