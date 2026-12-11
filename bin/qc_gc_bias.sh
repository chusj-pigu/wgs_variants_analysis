#!/usr/bin/env bash
# Library GC bias of one sample, for the sample-quality warnings of the Mapping_QC report section.
#
# Usage: qc_gc_bias.sh <sample> <bam> <reference.fa> <reference.fai> <window (bp)> <out.tsv>
#
# Autosomes (chr1-22 / 1-22) are cut into windows. For each window: GC content of the reference
# (bedtools nuc, on A/C/G/T only; windows with > 10% N are dropped) and number of reads with MAPQ >= 20
# (bedtools multicov). Depth is normalised by the median of the windows with reads, then:
#   gc_rich_ratio = median normalised depth of the 10% most GC-rich windows
#   gc_poor_ratio = median normalised depth of the 10% most GC-poor windows
# Both are 1.0 without GC bias. Output (header + one line):
#   sample  windows  gc_rich_ratio  gc_poor_ratio
set -euo pipefail

sample="$1"
bam="$2"
ref="$3"
fai="$4"
window="$5"
out="$6"

awk -F'\t' -v OFS='\t' '$1 ~ /^(chr)?[0-9]+$/ { print $1, $2 }' "$fai" > genome.txt
bedtools makewindows -g genome.txt -w "$window" > windows.bed

# GC fraction on A/C/G/T (nuc columns: 4 pct_at, 5 pct_gc, 6-9 A C G T, 10 N, 11 other, 12 length)
bedtools nuc -fi "$ref" -bed windows.bed \
    | awk -F'\t' -v OFS='\t' 'NR > 1 {
            acgt = $6 + $7 + $8 + $9
            if ($12 > 0 && $10 / $12 <= 0.1 && acgt > 0) print $1, $2, $3, ($7 + $8) / acgt
        }' > gc.bed

bedtools multicov -q 20 -bams "$bam" -bed gc.bed \
    | awk -F'\t' -v OFS='\t' '$5 > 0 { print $4, $5 }' \
    | sort -k1,1g > gc_counts.tsv          # GC, read count; sorted by GC

median() { sort -g | awk '{ v[NR] = $1 } END { if (NR == 0) print "NA"; else if (NR % 2) print v[(NR + 1) / 2]; else print (v[NR / 2] + v[NR / 2 + 1]) / 2 }'; }

n=$(wc -l < gc_counts.tsv)
if [ "$n" -lt 20 ]; then
    printf "sample\twindows\tgc_rich_ratio\tgc_poor_ratio\n%s\t%s\tNA\tNA\n" "$sample" "$n" > "$out"
    exit 0
fi

decile=$(( n / 10 ))
med_all=$(cut -f2 gc_counts.tsv | median)
med_poor=$(head -n "$decile" gc_counts.tsv | cut -f2 | median)
med_rich=$(tail -n "$decile" gc_counts.tsv | cut -f2 | median)

awk -v OFS='\t' -v s="$sample" -v n="$n" -v a="$med_all" -v r="$med_rich" -v p="$med_poor" 'BEGIN {
    print "sample", "windows", "gc_rich_ratio", "gc_poor_ratio"
    print s, n, sprintf("%.3f", r / a), sprintf("%.3f", p / a)
}' > "$out"
rm -f genome.txt windows.bed gc.bed gc_counts.tsv
