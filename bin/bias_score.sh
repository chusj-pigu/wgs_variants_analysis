#!/usr/bin/env bash
# Score each CNV call of one tool for technical bias (--bias_annotation). Calls are annotated, never removed.
#
# Usage: bias_score.sh <sample> <tool> <tool.bed> <overlaps.tsv> <min call size (bp)> <out.tsv> <mask.bed>
#
#   tool.bed     : from bias_tool_bed.sh (chrom start end kind id value call; kind C = call, B = bin)
#   overlaps.tsv : bedtools intersect -a <mask> -b <tool.bed> -wa -wb
#                  (mask chrom start end category, then the tool.bed line)
#   mask.bed     : from bias_mask.sh (only read to know whether it has telomere regions)
#
# Output (no header, one line per call >= min size):
#   sample, tool, region (1-based), size (Mb), call, tool value,
#   % segmental duplication, % centromere/satellite, % N gap, telomere overlap (bp; NA if the mask has
#   no telomere region), % unique,
#   unique bins / bins, mean bin signal (all bins), mean bin signal (unique bins), flag
#
# Unique = not covered by any of the mask categories (telomeres included). A bin is "unique" when >= 80% of it is unique.
# Flag:
#   with bins (Delly, ichorCNA, NASVAR): compares the mean bin signal in the unique bins of the call
#   with the mean over all its bins (deviation from the neutral level: CN 2, or log2 ratio 0 for ichorCNA)
#     supported      : unique bins deviate in the call's direction by at least half the deviation of all bins
#     bias-prone     : the deviation is not kept in the unique bins (or not seen in the bins at all)
#     not assessable : the call has no unique bin
#   without bins (QDNAseq): low bias risk if >= 50% of the call is unique, bias-prone otherwise
set -euo pipefail

sample="$1"
tool="$2"
toolbed="$3"
overlaps="$4"
min_size="$5"
out="$6"
mask="$7"

has_telo=0
awk -F'\t' '$4 == "telomere" { found = 1; exit } END { exit !found }' "$mask" && has_telo=1

base=2
[ "$tool" = "ichorcna" ] && base=0

awk -F'\t' -v OFS='\t' -v sample="$sample" -v tool="$tool" -v minsize="$min_size" -v base="$base" -v has_telo="$has_telo" '
    # Overlaps: masked bp per (call or bin, category). Categories are merged, so sums do not double count.
    FNR == NR {
        s = ($2 > $6) ? $2 : $6
        e = ($3 < $7) ? $3 : $7
        if (e > s) ov[$9, $4] += e - s
        next
    }
    # tool.bed is sorted by chrom and start: bins are stored per chromosome in position order
    $4 == "B" {
        k = ++nb[$1]
        bs[$1, k] = $2; be[$1, k] = $3; bid[$1, k] = $5; bv[$1, k] = $6
        next
    }
    $4 == "C" { nc++; cc[nc] = $1; cs[nc] = $2; ce[nc] = $3; cid[nc] = $5; cv[nc] = $6; cl[nc] = $7 }

    function pct(x) { return sprintf("%.1f", 100 * x) }
    function dir(label) { return (label ~ /^(GAIN|AMP)$/) ? 1 : -1 }

    END {
        for (i = 1; i <= nc; i++) {
            c = cc[i]; len = ce[i] - cs[i]
            if (len < minsize) continue

            # Bins whose midpoint falls in the call: binary search for the first one, then walk
            nall = 0; nuni = 0; sall = 0; suni = 0
            lo = 1; hi = nb[c] + 0
            while (lo <= hi) { mid = int((lo + hi) / 2); if ((bs[c, mid] + be[c, mid]) / 2 < cs[i]) lo = mid + 1; else hi = mid - 1 }
            for (k = lo; k <= nb[c]; k++) {
                m = (bs[c, k] + be[c, k]) / 2
                if (m >= ce[i]) break
                blen = be[c, k] - bs[c, k]
                if (blen <= 0) continue
                nall++; sall += bv[c, k]
                if (1 - ov[bid[c, k], "any"] / blen >= 0.8) { nuni++; suni += bv[c, k] }
            }

            uniq = 1 - ov[cid[i], "any"] / len
            if (uniq < 0) uniq = 0
            mall = (nall ? sall / nall : "")
            muni = (nuni ? suni / nuni : "")

            if (nb[c] + 0 == 0) {
                flag = (uniq >= 0.5) ? "low bias risk" : "bias-prone"
                bins = "NA"; mall_s = "NA"; muni_s = "NA"
            } else {
                bins = nuni "/" nall
                mall_s = (nall ? sprintf("%.3f", mall) : "NA")
                muni_s = (nuni ? sprintf("%.3f", muni) : "NA")
                d = dir(cl[i])
                if (nuni == 0)                                                   flag = "not assessable"
                else if (d * (mall - base) > 0 && d * (muni - base) >= 0.5 * d * (mall - base)) flag = "supported"
                else                                                             flag = "bias-prone"
            }

            print sample, tool, c ":" cs[i] + 1 "-" ce[i], sprintf("%.2f", len / 1e6), cl[i], cv[i],
                pct(ov[cid[i], "segdup"] / len), pct(ov[cid[i], "cen_sat"] / len), pct(ov[cid[i], "gap"] / len), (has_telo ? ov[cid[i], "telomere"] + 0 : "NA"), pct(uniq),
                bins, mall_s, muni_s, flag
        }
    }
' "$overlaps" "$toolbed" \
    | sort -t$'\t' -k3,3V > "$out"
