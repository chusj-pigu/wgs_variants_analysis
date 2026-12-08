#!/usr/bin/env bash
# Build the technical-bias mask used by the bias annotation (--bias_annotation).
#
# Usage: bias_mask.sh <repeats.bed[.gz]> <out.bed>
#
# Input: the karyotype_repeats BED of the samplesheet (repeats + centromeres/satellites
# + segmental duplications + N gaps). Only the categories that make read depth unreliable
# are kept; interspersed repeats (Alu, L1, MIR...) and short tandem repeats are ignored
# (about half of every bin, they do not tell bins apart).
#   segdup  : 4-column lines whose name is the duplication partner (e.g. chrX:156020216)
#   cen_sat : centromere models (GJ2118xx accessions) and satellite repeats (ALR/Alpha, HSAT, BSR...)
#   gap     : N_gap
#   telomere: lines labelled as telomere (name containing "telo") or telomeric repeat tracts
#             ((TTAGGG)n, its rotations and reverse complement). Optional: absent if the BED has none
#   any     : union of the categories above
# Output: chrom, start, end, category. Overlaps are merged within each category, so the
# overlap with a category can be summed without counting a base twice.
# Chromosome names get a "chr" prefix when missing; only autosomes (chr1-22) are kept (sex chromosomes are not annotated).
set -euo pipefail

in="$1"
out="$2"

reader=cat
case "$in" in *.gz) reader=zcat ;; esac

$reader "$in" | awk -F'\t' 'BEGIN { OFS = "\t" }
    {
        c = $1
        if (c !~ /^chr/) c = "chr" c
        if (c !~ /^chr[0-9]+$/) next
        n = $4
        if (NF == 4 && n ~ /^chr[^:]+:[0-9]+$/)                       cat = "segdup"
        else if (NF == 4 && n ~ /^GJ[0-9]+/)                          cat = "cen_sat"
        else if (n == "N_gap")                                       cat = "gap"
        else if (tolower(n) ~ /telo/ || n ~ /^\((TTAGGG|TAGGGT|AGGGTT|GGGTTA|GGTTAG|GTTAGG|CCCTAA|CCTAAC|CTAACC|TAACCC|AACCCT|ACCCTA)\)n$/) cat = "telomere"
        else if (n ~ /^(ALR|BSR|HSAT|SST1|CER|GSAT|TAR1|ACRO|SATR|D20S16|LSAU|MSR1|REP522|SUBTEL_sat)/) cat = "cen_sat"
        else next
        print c, $2, $3, cat
        print c, $2, $3, "any"
    }' > categories.tmp

: > "$out"
for cat in segdup cen_sat gap telomere any; do
    awk -v c="$cat" '$4 == c' categories.tmp \
        | sort -k1,1 -k2,2n \
        | bedtools merge -i - \
        | awk -v c="$cat" 'BEGIN { OFS = "\t" } { print $1, $2, $3, c }' >> "$out"
done
rm -f categories.tmp

if [ ! -s "$out" ]; then
    echo "ERROR: no segmental duplication, centromere/satellite or N gap region found in ${in}" >&2
    exit 1
fi
