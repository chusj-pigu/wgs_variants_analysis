#!/usr/bin/env bash
# Sniffles SVs as a BED, to list the SVs of the "low bias risk" CNV segments (--bias_annotation qdnaseq).
#
# Usage: bias_sv_bed.sh <sniffles.vcf.gz> <min SV size (bp)> <min support (reads)> <out.bed>
#
# Kept: FILTER = PASS, autosomes only (as the bias annotation), SUPPORT >= min support (reads), and
#   DEL / DUP / INV / INS / CNV with |SVLEN| >= min size, plus every BND (translocation / breakend, no length).
# Output (0-based BED, sorted): chrom  start  end  id  type  length  support  vaf  mate
#   BND: start-end = the breakend (1 bp), mate = partner breakend (chrom:pos); "." otherwise
set -euo pipefail

vcf="$1"
min_size="$2"
min_support="$3"
out="$4"

zcat -f "$vcf" | awk -F'\t' -v OFS='\t' -v minsize="$min_size" -v minsup="$min_support" '
    /^#/ { next }
    {
        c = $1
        if (c !~ /^chr/) c = "chr" c
        if (c !~ /^chr[0-9]+$/ || $7 != "PASS") next

        type = ""; len = ""; end = ""; sup = "NA"; vaf = "NA"
        n = split($8, kv, ";")
        for (i = 1; i <= n; i++) {
            split(kv[i], p, "=")
            if (p[1] == "SVTYPE")       type = p[2]
            else if (p[1] == "SVLEN")   len = p[2]
            else if (p[1] == "END")     end = p[2]
            else if (p[1] == "SUPPORT") sup = p[2]
            else if (p[1] == "VAF" || p[1] == "AF") vaf = p[2]
        }
        if (minsup + 0 > 0 && (sup == "NA" || sup + 0 < minsup + 0)) next
        pos = $2 + 0
        mate = "."

        if (type == "BND") {
            end = pos; len = "NA"
            if (match($5, /[^\[\]]+:[0-9]+/)) mate = substr($5, RSTART, RLENGTH)
        } else {
            if (len == "") next
            l = (len < 0) ? -len : len
            if (l < minsize) next
            len = l
            if (end == "" || end + 0 < pos) end = pos
        }
        print c, pos - 1, end, $3, type, len, sup, vaf, mate
    }
' | sort -k1,1 -k2,2n > "$out"
