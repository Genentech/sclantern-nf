#!/usr/bin/env python3

import argparse
from typing import Any, Iterable

import numpy as np
import pysam


def get_format(record: Any, key: str) -> Any:
    format_list = record.samples.items()[0][1].items()
    format_dict = dict(format_list)

    return format_dict[key]


def _norm_chrom_contig(contig: str) -> str:
    c = contig.strip()
    if c.lower().startswith("chr"):
        return c[3:]
    return c


def _is_sex_chromosome(contig: str) -> bool:
    """True for chrX/chrY or X/Y style contig names."""
    return _norm_chrom_contig(contig).upper() in ("X", "Y")


def _TRGT_record_filter_sex_single(
    record: Any, motif_len: int = 1, depth: int = 10, al: int = 1, ap: float = 0.5
) -> bool:
    """Filter hemizygous / single-allele TRGT rows on chrX or chrY (e.g. male sex chromosomes)."""
    coverage = get_format(record, "SD")
    if len(coverage) < 1 or coverage[0] is None or coverage[0] < depth:
        return False

    allele_length = get_format(record, "AL")
    if len(allele_length) < 1 or allele_length[0] < al:
        return False

    allele_purity = get_format(record, "AP")
    if len(allele_purity) < 1 or allele_purity[0] is None or allele_purity[0] < ap:
        return False

    genotype = get_format(record, "GT")
    if len(genotype) < 1 or genotype[0] is None:
        return False
    # Do not require heterozygosity on hemizygous sex chromosomes.

    motif = record.info["MOTIFS"]
    valid_motif_id = [len(i) >= motif_len for i in motif]
    if sum(valid_motif_id) == 0:
        return False

    motif_repeat = get_format(record, "MC")
    motif_repeat = [i.split("_") for i in motif_repeat]
    if len(motif_repeat) < 1:
        return False
    if len(motif_repeat) == 1:
        return True
    flag = np.array(motif_repeat[0])[valid_motif_id] != np.array(motif_repeat[1])[valid_motif_id]
    return sum(flag) > 0


def TRGT_record_filter(record: Any, motif_len: int = 1, depth: int = 10, al: int = 1, ap: float = 0.5) -> bool:
    coverage = get_format(record, "SD")
    # Male chrX/chrY (hemizygous): FORMAT often has one value per tag; keep these calls.
    if _is_sex_chromosome(record.chrom) and len(coverage) == 1:
        return _TRGT_record_filter_sex_single(record, motif_len, depth, al, ap)

    # Autosomes and diploid chrX (e.g. female): require two alleles at FORMAT.
    if len(coverage) < 2:
        return False
    if (coverage[0] is None) or ((coverage[0] < depth) or (coverage[1] < depth)):
        return False

    allele_length = get_format(record, "AL")
    if len(allele_length) < 2:
        return False
    if (allele_length[0] < al) or (allele_length[1] < al):
        return False
    allele_purity = get_format(record, "AP")
    if len(allele_purity) < 2:
        return False
    if (allele_purity[0] is None) or ((allele_purity[0] < ap) or (allele_purity[1] < ap)):
        return False

    genotype = get_format(record, "GT")
    if len(genotype) < 2:
        return False
    if (genotype[0] is None) or (genotype[0] == genotype[1]):
        return False

    motif = record.info["MOTIFS"]
    valid_motif_id = [len(i) >= motif_len for i in motif]
    if sum(valid_motif_id) == 0:
        return False
    motif_repeat = get_format(record, "MC")
    motif_repeat = [i.split("_") for i in motif_repeat]
    if len(motif_repeat) < 2:
        return False
    flag = np.array(motif_repeat[0])[valid_motif_id] != np.array(motif_repeat[1])[valid_motif_id]
    if sum(flag) == 0:
        return False
    return True
#TODO: ADD purity, length, and output motif
def TRGT_vcf_filter(vcf_file,out_file, motif_len = 1,depth=10, al=1, ap = 0.5):
    vcf = pysam.VariantFile(vcf_file,"r")
    out = pysam.VariantFile(out_file,"wb",header=vcf.header)

    out_list = []
    
    for record in vcf:
        if(TRGT_record_filter(record,motif_len,depth)):
            out_list.append(record)
            out.write(record)
    #pysam.tabix_index(out_file, preset="vcf", force=True)
    return(out_list)

def _dv_gt_has_alt(genotype: Iterable[Any] | None) -> bool:
    """True if any called allele is non-reference."""
    if not genotype:
        return False
    return any(a is not None and a > 0 for a in genotype)


def DV_record_filter(
    record: Any,
    qual: int = 10,
    depth: int = 10,
    karyotype: str = "XX",
) -> bool:
    """Filter DeepVariant records; XY males use relaxed rules on chrX/chrY (haploid-style GT)."""
    coverage = get_format(record, "DP")
    if (coverage is None) or (coverage < depth):
        return False

    if record.qual < qual:
        return False

    genotype = get_format(record, "GT")
    if genotype[0] is None:
        return False

    # Male sex chromosomes: DeepVariant haploid output is hom-ref / hom-alt, not HET.
    if karyotype == "XY" and _is_sex_chromosome(record.chrom):
        return _dv_gt_has_alt(genotype)

    if genotype[0] == genotype[1]:
        return False

    return True


def DV_vcf_filter(
    vcf_file: str,
    out_file: str,
    qual: int = 10,
    depth: int = 10,
    karyotype: str = "XX",
) -> list[Any]:
    vcf = pysam.VariantFile(vcf_file, "r")
    out = pysam.VariantFile(out_file, "wb", header=vcf.header)

    out_list = []

    for record in vcf:
        if DV_record_filter(record, qual, depth, karyotype=karyotype):
            out_list.append(record)
            out.write(record)
    #pysam.tabix_index(out_file, preset="vcf", force=True)
    return(out_list)

def main() -> None:
    parser = argparse.ArgumentParser(description="Filter TRGT VCF entries before variant calling")
    parser.add_argument("--in_vcf", required=True, help="Path to original VCF")
    parser.add_argument("--out_vcf", required=True, help="Path to filtered VCF")
    parser.add_argument("--mode", required=True, help="Either dv (for deepvariant) or trgt")
    parser.add_argument(
        "--karyotype",
        default="XX",
        choices=("XX", "XY"),
        help="Sample karyotype (dv mode only); XY enables haploid-style chrX/chrY filtering",
    )
    args = parser.parse_args()

    if args.mode == "dv":
        DV_vcf_filter(args.in_vcf, args.out_vcf, karyotype=args.karyotype)
    elif args.mode == "trgt":
        TRGT_vcf_filter(args.in_vcf, args.out_vcf)
    else:
        raise ValueError(f"Unrecognized mode {args.mode}: must be one of dv, trgt")

if __name__ == "__main__":
    main()
