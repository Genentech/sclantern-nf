"""Allele counting reads cell barcodes and UMIs from BAM tags."""

import csv
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

import pysam


ROOT = Path(__file__).resolve().parents[1]
COLUMNS = ['sample', 'cell', 'umi', 'allele', 'locus', 'allele_type', 'count']


class AlleleReadCountTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        rng = random.Random(0)
        self.ref = ''.join(rng.choice('ACGT') for _ in range(60))
        self.fasta = self.root / 'ref.fa'
        self.fasta.write_text(f'>chr1\n{self.ref}\n')
        pysam.faidx(str(self.fasta))

        self.alt = 'A' if self.ref[29] != 'A' else 'C'
        header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'chr1', 'LN': 60}]}
        unsorted = self.root / 'unsorted.bam'
        # (CB, XM, carries ALT); qnames repeat and are not molecule/N.
        reads = [('lineage_A-AAAA', 'U1', True), ('lineage_A-AAAA', 'U1', True),
                 ('BBBB', 'U2', False), (None, None, True)]
        with pysam.AlignmentFile(str(unsorted), 'wb', header=header) as bam:
            for cb, umi, is_alt in reads:
                seq = list(self.ref[10:50])
                if is_alt:
                    seq[19] = self.alt
                read = pysam.AlignedSegment(bam.header)
                read.query_name = 'm84/1/ccs'
                read.query_sequence = ''.join(seq)
                read.query_qualities = [30] * 40
                read.reference_id = 0
                read.reference_start = 10
                read.mapping_quality = 60
                read.cigartuples = [(0, 40)]
                if cb:
                    read.set_tag('CB', cb)
                    read.set_tag('XM', umi)
                bam.write(read)
        self.bam = self.root / 'reads.bam'
        pysam.sort('-o', str(self.bam), str(unsorted))
        pysam.index(str(self.bam))

    def write_vcf(self, records):
        path = self.root / 'variants.vcf'
        header = pysam.VariantHeader()
        header.contigs.add('chr1', length=60)
        with pysam.VariantFile(str(path), 'w', header=header) as vcf:
            for pos, ref, alt in records:
                vcf.write(vcf.new_record(contig='chr1', start=pos - 1, alleles=(ref, alt)))
        return path

    def count(self, vcf):
        out = self.root / 'counts.tsv'
        subprocess.run([sys.executable, str(ROOT / 'bin/allele_read_count.py'),
                        '--bam_file', str(self.bam), '--genome_fasta', str(self.fasta),
                        '--variants_vcf', str(vcf), '--sample_name', 'merged_sample',
                        '--out_count_path', str(out)], check=True)
        with out.open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            return reader.fieldnames, list(reader)

    def test_counts_use_tags(self):
        columns, rows = self.count(self.write_vcf([(30, self.ref[29], self.alt)]))
        self.assertEqual(columns, COLUMNS)
        got = {(r['sample'], r['cell'], r['umi'], r['locus'], r['allele_type'], r['count'])
               for r in rows}
        self.assertEqual(got, {
            ('merged_sample', 'lineage_A-AAAA', 'U1', 'chr1_30', 'ALT', '2'),
            ('merged_sample', 'BBBB', 'U2', 'chr1_30', 'REF', '1'),
        })

    def test_empty_vcf(self):
        self.assertEqual(self.count(self.write_vcf([])), (COLUMNS, []))


if __name__ == '__main__':
    unittest.main()
