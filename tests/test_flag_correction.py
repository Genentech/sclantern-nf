"""Flag correction restores primary flags without relying on qnames."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pysam


ROOT = Path(__file__).resolve().parents[1]


class FlagCorrectionTests(unittest.TestCase):
    def test_split_pieces_become_primary(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            sncr, out = root / 'sncr.bam', root / 'fc.bam'
            header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'chr1', 'LN': 1000}]}
            flags = [0, 2048, 16, 2064, 256]
            expected = []
            with pysam.AlignmentFile(str(sncr), 'wb', header=header) as bam:
                for i, flag in enumerate(flags):
                    read = pysam.AlignedSegment(bam.header)
                    read.query_name = 'molecule/1'  # duplicate qnames are fine
                    read.query_sequence = 'ACGTACGTAA'
                    read.query_qualities = [30] * 10
                    read.flag = flag
                    read.reference_id = 0
                    read.reference_start = 100 + i * 20
                    read.mapping_quality = 60
                    read.cigartuples = [(0, 10)]
                    read.set_tag('CB', 'AAAA')
                    read.set_tag('XM', 'CCCC')
                    bam.write(read)
                    read.flag = flag & 16
                    expected.append(read.to_string())
            subprocess.run([sys.executable, str(ROOT / 'bin/flagCorrection.py'),
                            str(sncr), str(out)], check=True)
            with pysam.AlignmentFile(str(out)) as bam:
                self.assertEqual([r.to_string() for r in bam], expected)


if __name__ == '__main__':
    unittest.main()
