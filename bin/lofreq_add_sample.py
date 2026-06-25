#!/usr/bin/env python3
"""Convert LoFreq INFO-only VCF to a standard single-sample VCF.

LoFreq outputs VCFs with no FORMAT or sample columns — all annotations
(DP, AF, DP4, etc.) live in INFO. Downstream tools like `bcftools merge`
require a sample column. This script adds FORMAT/GT and FORMAT/DP fields
with GT=1 (all LoFreq records are variant sites) and DP from INFO/DP.
"""

import argparse
import re
import sys


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_vcf", help="LoFreq VCF (INFO-only, no sample column)")
    parser.add_argument("sample_name", help="Sample name for the new column")
    parser.add_argument("output_vcf", help="Output VCF with sample column")
    args = parser.parse_args()

    dp_pattern = re.compile(r"(?:^|;)DP=(\d+)(?:;|$)")

    with open(args.input_vcf) as fin, open(args.output_vcf, "w") as fout:
        for line in fin:
            if line.startswith("##"):
                fout.write(line)
            elif line.startswith("#CHROM"):
                fout.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                fout.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">\n')
                fout.write(line.rstrip() + "\tFORMAT\t" + args.sample_name + "\n")
            else:
                fields = line.rstrip().split("\t")
                m = dp_pattern.search(fields[7]) if len(fields) > 7 else None
                dp = m.group(1) if m else "."
                fout.write(line.rstrip() + "\tGT:DP\t1:" + dp + "\n")


if __name__ == "__main__":
    main()
