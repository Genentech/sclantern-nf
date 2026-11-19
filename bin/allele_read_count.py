#!/usr/bin/env python

import argparse

import pysam
from Bio import Align
import numpy as np
import pandas as pd

def sub_reads(read,start,end):
    pos = read.pos
    if(pos > start):
        return(None)
    vec = []
    for i in read.cigartuples:
        id = []
        if(i[0] in [0,7,8]):
            id = list(range(pos,pos+i[1]))
            pos = pos+i[1]-1
        elif(i[0] == 1):
            id = list(np.repeat(pos,i[1]))
            pos = pos+1
        elif(i[0]==2):
            pos = pos+i[1]+1
        vec = vec+id
        if pos > end:
            break
    vec = np.array(vec)
    if (len(vec) == 0) or (np.max(vec) < end):
        return(None)
    indices = np.where((vec >= start) & (vec <= end))[0]
    
    out = ""
    if(len(indices) > 0):
        out = read.query_alignment_sequence[min(indices):max(indices)]
    
    return(out)

def ref_to_alt(seq,ref,alts,pos):
    out = [seq]
    if alts is None:
        alts = [""]
    for i in alts:
        out = out+[seq[0:pos]+i+seq[(pos+len(ref)):]]
    out = sorted(out, key=len, reverse=True)
    return(out)

def aligner_init(match = 2,mismatch = -1,internal_gap = -1, end_gap = -0.5,mode = "global"):
    aligner = Align.PairwiseAligner()
    aligner.mode = mode
    aligner.match_score = match
    aligner.mismatch_score = mismatch
    aligner.internal_gap_score = internal_gap
    aligner.end_gap_score = end_gap
    # aligner.open_gap_score  = open_gap
    # aligner.extend_gap_score = extend_gap
    return(aligner)


def loci_assign_reads(bam, fasta, chrom,pos,ref,alts,flank = 0):
    reference_seq = fasta.fetch(start = pos-flank-1,end = pos+len(ref)+flank-1,region = chrom)
    alted_ref = ref_to_alt(reference_seq,ref,alts,flank)

    # result = pd.DataFrame({'cell': [], 'UMI': [], "allele":[]})
    #result = pd.DataFrame({'qname': [], "allele":[],"score":[]})
    result = []
    aligner = aligner_init()
    for read in bam.fetch(chrom, pos-flank-1, pos+len(ref)+flank-1):
        if not (read.has_tag("CB") and read.has_tag("XM")):
            continue
        subseq = sub_reads(read,pos-flank-1, pos+len(ref)+flank-1)
        if(subseq == None):
            continue
#         print(subseq)
        scores = []
        for i in alted_ref:
            temp = -1
            if((len(subseq) > 0) & (len(i) > 0)):
                alignments = aligner.align(subseq,i)
                temp = alignments.score
            else:
                temp = -abs(len(i)-len(subseq))
            scores.append(temp)
#         print(scores)
#         print(alted_ref)
        if(sum(np.array(scores) > 0) > 0):
            id = np.where(np.array(scores)==max(scores))[0][0]
            new_row = {'cell': read.get_tag("CB"), 'umi': read.get_tag("XM"),
                       "allele": alted_ref[id], "score": max(scores)}
            # Candidates are length-sorted, so REF is not necessarily first.
            new_row['allele_type'] = 'REF' if alted_ref[id] == reference_seq else 'ALT'
            result.append(new_row)
    # result = result.groupby(["cell","UMI","allele"]).size().reset_index(name='count')
    result = pd.DataFrame(result, columns=["cell", "umi", "allele", "score", "allele_type"])
    result["chrom"] = chrom
    result["pos"] = pos 
    return(result)


#def allele_count(
def assign_reads(
        bam_file, genome_fasta, vcf_file, flank = 0,
):
    bam = pysam.AlignmentFile(bam_file, "rb")
    genome= pysam.FastaFile(genome_fasta)
    vcf = pysam.VariantFile(vcf_file)
    
    result = []

    for record in vcf:
        sub = loci_assign_reads(bam,genome,record.chrom,record.pos,record.ref,record.alts,flank)
        result.append(sub)

    if result:
        result = pd.concat(result, ignore_index=True)
    else:
        result = pd.DataFrame([], columns=["cell", "umi", "allele", "score", "allele_type",
                                           "chrom", "pos"])

    return result

# df_assignments should be a dataframe returned by assign_reads()
def assignments_to_counts(df_assignments, sample=""):
    df = df_assignments.assign(
        sample=sample,
        locus=df_assignments['chrom'].astype(str) + "_" + df_assignments['pos'].astype(str),
    )
    return (
        df.groupby(['sample', 'cell', 'umi', 'allele', 'locus', 'allele_type'])
        .size()
        .reset_index(name='count')
    )

def main():
    parser = argparse.ArgumentParser(description="Call variants on UMIs and summarize read counts.")
    parser.add_argument("--bam_file", required=True, help="Input bam file.")
    parser.add_argument("--genome_fasta", required=True, help="Reference fasta.")
    parser.add_argument("--variants_vcf", required=True, help="VCF used for variant positions and alleles.")
    parser.add_argument("--out_count_path", required=True, help="Output csv path.")
    parser.add_argument("--sample_name", required=False, default="", help="Value of the sample column")
    args = parser.parse_args()

    df_assignments = assign_reads(
        args.bam_file,
        args.genome_fasta,
        args.variants_vcf,
    )

    counts = assignments_to_counts(df_assignments, args.sample_name)

    counts.to_csv(
        args.out_count_path,
        sep='\t', index=False
    )

if __name__ == "__main__":
    main()
