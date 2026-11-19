#!/usr/bin/env python3
"""Restore primary flags on reads split by GATK SplitNCigarReads (SNCR).

SNCR marks every split piece after the first as supplementary (0x800), so
callers that skip supplementary alignments would ignore most of each spliced
read. The remapped input is filtered with `samtools view -F 2308`, so each
original record is primary; clearing 0x800 and 0x100 restores its flag while
keeping strand and every other field. This needs no qname lookup, which matters
because qnames are not unique when a BAM combines several SMRT cells.

Usage: flagCorrection.py SNCR_BAM OUTPUT_BAM [THREADS]
"""

import argparse

import pysam

NOT_PRIMARY = 0x800 | 0x100


def correct_flags(sncr_bam, output_bam, threads=1):
    with pysam.AlignmentFile(sncr_bam, "rb", threads=threads) as source, \
            pysam.AlignmentFile(output_bam, "wb", template=source, threads=threads) as out:
        for read in source:
            read.flag &= ~NOT_PRIMARY
            out.write(read)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("SNCR_BAM", help="BAM written by SplitNCigarReads")
    parser.add_argument("OUTPUT_BAM", help="Output BAM")
    parser.add_argument("THREADS", type=int, nargs="?", default=1,
                        help="BGZF compression threads")
    args = parser.parse_args()
    correct_flags(args.SNCR_BAM, args.OUTPUT_BAM, args.THREADS)


if __name__ == "__main__":
    main()
