#!/usr/bin/env python
"""Subset flag-corrected alignments without changing any BAM record fields."""

import argparse
import csv
from pathlib import Path
import re
from contextlib import ExitStack

import pysam


def split_clusters(bam_path, assignments_path, sample, outdir, summary_path):
    assignments = {}
    prefix = sample + "_"
    with open(assignments_path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"cell", "cluster"}.issubset(reader.fieldnames or []):
            raise ValueError("Assignments must have cell and cluster columns")
        for row in reader:
            cell, cluster = row["cell"], row["cluster"]
            if not cell.startswith(prefix) or not cell[len(prefix):]:
                raise ValueError(f"Cell {cell!r} does not belong to sample {sample!r}")
            barcode = cell[len(prefix):]
            if barcode in assignments:
                raise ValueError(f"Duplicate cell assignment: {cell}")
            if cluster and not re.fullmatch(r"[1-9][0-9]*", cluster):
                raise ValueError(f"Invalid cluster ID: {cluster!r}")
            assignments[barcode] = cluster

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    # bam_for_cv appends CB, XM, and the original sample before remapping.
    # Remapping removes CB/XM tags, but keeps this qname intact.
    qname_pattern = re.compile(r"^.+_([ACGT]+)_([ACGT]+)_" + re.escape(sample) + r"$")
    counts = {}
    skipped = 0
    with ExitStack() as stack:
        source = stack.enter_context(pysam.AlignmentFile(bam_path, "rb"))
        writers = {}
        for read in source:
            if read.has_tag("CB"):
                barcode = read.get_tag("CB")
            else:
                match = qname_pattern.fullmatch(read.query_name or "")
                if match is None:
                    raise ValueError(f"Cannot recover cell barcode from read {read.query_name!r}")
                barcode = match.group(1)
            cluster = assignments.get(barcode)
            if not cluster:
                skipped += 1
                continue
            if cluster not in writers:
                writers[cluster] = stack.enter_context(pysam.AlignmentFile(
                    str(outdir / f"cluster{cluster}.bam"), "wb", template=source))
                counts[cluster] = 0
            writers[cluster].write(read)
            counts[cluster] += 1
    # A coordinate-sorted input remains sorted after subsetting. Do not emit
    # empty BAMs: callers need not run on chromosomes without cluster reads.
    for cluster in counts:
        pysam.index(str(outdir / f"cluster{cluster}.bam"))
    with open(summary_path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["cluster", "reads"])
        for cluster in sorted(counts, key=int):
            writer.writerow([cluster, counts[cluster]])
        writer.writerow(["unassigned", skipped])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--assignments", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()
    split_clusters(args.bam, args.assignments, args.sample, args.outdir, args.summary)


if __name__ == "__main__":
    main()
