#!/usr/bin/env python
"""Merge separately sequenced BAMs (e.g. one per lineage) into one pipeline sample.

Calling variants on each lineage separately makes lineage-specific variants
easier to find than in a real mixed sample. This merges the inputs so they can
be run as one sample while keeping the ground truth.

Each CB tag becomes `{source_sample}_{CB}`, so barcodes cannot collide across
inputs. Qnames and all other record fields are unchanged; the pipeline reads
barcodes from tags and does not need unique qnames.

Input is a sample sheet in the pipeline's format (sample_name,path,gender);
each sample_name labels one input BAM. Outputs, in --outdir:
  {merged}.bam, {merged}.bam.bai   merged, coordinate-sorted BAM
  {merged}.barcodes.tsv            source_sample, original_cb, cell, n_reads;
                                   `cell` matches the pipeline's count tables
  {merged}.sample_sheet.csv        one-row sheet for the pipeline's --sample_sheet
"""

import argparse
from collections import Counter
import csv
from multiprocessing import Pool
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import pysam

CB_TAG = "CB"


def read_sample_sheet(path, merged_name):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        missing = {"sample_name", "path"} - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Sample sheet lacks column(s): {', '.join(sorted(missing))}")
        rows = [{k: (v or "").strip() for k, v in row.items()} for row in reader]
    if len(rows) < 2:
        raise ValueError("Need at least two input BAMs to merge")
    for name in [merged_name] + [r["sample_name"] for r in rows]:
        if not re.fullmatch(r"[^\s/,]+", name):
            raise ValueError(f"Invalid sample name {name!r}: must be non-empty, "
                             "without whitespace, '/' or ','")
    labels = [r["sample_name"] for r in rows]
    duplicates = sorted({x for x in labels if labels.count(x) > 1})
    if duplicates:
        raise ValueError(f"Duplicate sample_name(s): {', '.join(duplicates)}")
    genders = {r.get("gender", "").lower() for r in rows}
    if not genders <= {"", "male", "female"}:
        raise ValueError(f"gender must be 'male', 'female' or empty, got: {sorted(genders)}")
    if len(genders) > 1:
        raise ValueError(f"Inputs must share one gender (one karyotype), got: {sorted(genders)}")
    return rows, genders.pop()


def check_headers(paths):
    reference = None
    for path in paths:
        with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
            header = bam.header.to_dict()
        if header.get("HD", {}).get("SO") != "coordinate":
            raise ValueError(f"{path} is not coordinate-sorted (run samtools sort)")
        contigs = [(sq["SN"], sq["LN"]) for sq in header.get("SQ", [])]
        if reference is None:
            reference = (path, contigs)
        elif contigs != reference[1]:
            raise ValueError(f"@SQ lines of {path} differ from {reference[0]}")


def prefix_barcodes(label, in_path, out_path, threads, command):
    """Copy in_path to out_path with CB prefixed by label; count primary reads per CB."""
    counts = Counter()
    prefix = label + "_"
    with pysam.AlignmentFile(in_path, "rb", threads=threads) as source:
        header = source.header.to_dict()
        header.setdefault("PG", []).append(
            {"ID": "merge_sample_bams", "PN": "merge_sample_bams.py", "CL": command})
        with pysam.AlignmentFile(out_path, "wb", header=header, threads=threads) as out:
            for read in source:
                if read.has_tag(CB_TAG):
                    barcode = read.get_tag(CB_TAG)
                    read.set_tag(CB_TAG, prefix + barcode, value_type="Z")
                    # List every barcode, even one seen only on non-primary records.
                    counts[barcode] += not (read.is_secondary or read.is_supplementary)
                out.write(read)
    return counts


def merge_sample_bams(sample_sheet, merged_name, outdir, threads=1):
    rows, gender = read_sample_sheet(sample_sheet, merged_name)
    paths = [str(Path(r["path"]).resolve()) for r in rows]
    check_headers(paths)

    outdir = Path(outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    out_bam = outdir / f"{merged_name}.bam"
    command = " ".join(sys.argv)
    workers = max(1, min(threads, len(rows)))
    with tempfile.TemporaryDirectory(dir=outdir, prefix=".merge_tmp_") as temp:
        tmp_bams = [str(Path(temp) / f"{i}.bam") for i in range(len(rows))]
        jobs = [(r["sample_name"], path, tmp, max(1, threads // workers), command)
                for r, path, tmp in zip(rows, paths, tmp_bams)]
        with Pool(workers) as pool:
            all_counts = pool.starmap(prefix_barcodes, jobs)

        barcodes = [(r["sample_name"], cb, f"{r['sample_name']}_{cb}", n)
                    for r, counts in zip(rows, all_counts)
                    for cb, n in sorted(counts.items())]
        cells = [b[2] for b in barcodes]
        if len(set(cells)) != len(cells):
            raise ValueError("Prefixed barcodes collide; choose sample names that are "
                             "not a prefix of another sample name plus '_'")

        # Colliding @RG IDs get unique suffixes, keeping read-group provenance.
        subprocess.run(["samtools", "merge", "-f", "-@", str(threads),
                        "-o", str(out_bam)] + tmp_bams, check=True)
    subprocess.run(["samtools", "index", "-@", str(threads), str(out_bam)], check=True)

    with open(outdir / f"{merged_name}.barcodes.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["source_sample", "original_cb", "cell", "n_reads"])
        writer.writerows(barcodes)
    with open(outdir / f"{merged_name}.sample_sheet.csv", "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["sample_name", "path", "gender"])
        writer.writerow([merged_name, str(out_bam), gender])
    return out_bam


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample_sheet", required=True,
                        help="CSV with sample_name,path[,gender]; one row per input BAM")
    parser.add_argument("--merged_name", required=True, help="Sample name of the merged BAM")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument("--threads", type=int, default=1, help="Threads to use")
    args = parser.parse_args()
    try:
        merge_sample_bams(args.sample_sheet, args.merged_name, args.outdir, args.threads)
    except ValueError as err:
        sys.exit(f"merge_sample_bams.py: error: {err}")


if __name__ == "__main__":
    main()
