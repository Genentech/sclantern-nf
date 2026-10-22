#!/usr/bin/env bash
# Build a sites-only allele catalog from filtered VCFs across samples/callers.
set -euo pipefail

if (( $# < 2 )); then
    echo "Usage: merge_variant_sites.sh OUTPUT.vcf.gz INPUT.vcf[.gz] [...]" >&2
    exit 1
fi

output=$1
shift
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT

i=0
for vcf in "$@"; do
    # Counts are recomputed from BAMs. Remove samples (including duplicate
    # names) and caller annotations, which are not comparable across callers.
    # vcfcreatemulti requires one ALT per input record. Reference-only records
    # do not contribute candidate variants to the catalog.
    bcftools view -G --min-alleles 2 -Ou "$vcf" \
        | bcftools annotate -x ID,QUAL,FILTER,INFO,FORMAT -Ou \
        | bcftools norm -m -any -Oz -o "$scratch/$i.vcf.gz"
    bcftools index "$scratch/$i.vcf.gz"
    printf '%s\n' "$scratch/$i.vcf.gz" >> "$scratch/inputs.txt"
    i=$((i + 1))
done

# Keep the original variant spans (no left alignment or atomization). Exact
# duplicate alleles are removed before merging overlapping reference spans.
bcftools concat -a -f "$scratch/inputs.txt" -Ou \
    | bcftools sort -T "$scratch/sort" -Ou \
    | bcftools norm -d exact -Ov -o "$scratch/union.vcf"
vcfcreatemulti --quiet "$scratch/union.vcf" > "$scratch/multi.vcf"

# Distinct input representations can become identical after padding to the
# merged span. Deduplicate those ALTs before rebuilding multiallelic records.
bcftools norm -m -any "$scratch/multi.vcf" -Ou \
    | bcftools norm -d exact -Ou \
    | bcftools norm -m +any -Oz -o "$output"
bcftools index "$output"
