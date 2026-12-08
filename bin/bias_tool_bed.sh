#!/usr/bin/env bash
# Convert the output of one CNV tool to the common BED used by the bias annotation (--bias_annotation).
#
# Usage:
#   bias_tool_bed.sh qdnaseq  <out.bed> <*_calls.bed> <*_segs.bed>
#   bias_tool_bed.sh delly    <out.bed> <delly segments (bcftools query)> <*.cov.gz>
#   bias_tool_bed.sh ichorcna <out.bed> <id>.cna.seg
#   bias_tool_bed.sh nasvar   <out.bed> <*.coverage.tsv> <arms.tsv>
#
# Output (0-based BED, sorted, autosomes chr1-22 only: sex chromosomes are not annotated), one line per call (kind C) and per bin (kind B):
#   chrom  start  end  kind  id  value  call
#     calls: value = the tool's own estimate (QDNAseq: segment log2 ratio, Delly: RDCN,
#            ichorCNA: corrected copy number, NASVAR: arm copy number); call = GAIN/LOSS/...
#     bins : value = per-bin signal (Delly: copy number, ichorCNA: log2 ratio,
#            NASVAR: copy number relative to the autosome median); call = "."
#   QDNAseq only exports segmented values, so it has calls but no bins.
set -euo pipefail

tool="$1"
out="$2"
shift 2

# Common filter: "chr" prefix and autosomes only (chrX / chrY are excluded from the annotation)
norm='function norm(c) { if (c !~ /^chr/) c = "chr" c; return (c ~ /^chr[0-9]+$/) ? c : "" }'

case "$tool" in

qdnaseq)
    # calls.bed / segs.bed: one line per bin (after a "track" line), call or segment value in column 5.
    # Calls = runs of consecutive bins with the same non-zero call (filtered bins are absent and do not break a run).
    awk -F'\t' -v OFS='\t' "$norm"'
        FNR == 1 && $1 ~ /^track/ { next }
        FNR == NR { seg[$1 ":" $2] = $5; next }
        {
            c = norm($1); if (c == "") next
            call = $5 + 0
            if (open && (c != rc || call != rcall)) flush()
            if (call == 0) next
            if (!open) { open = 1; rc = c; rs = $2; rcall = call; sum = 0; n = 0 }
            re = $3
            v = seg[$1 ":" $2]
            if (v != "" && v != "NA") { sum += v; n++ }
        }
        function flush() {
            label = (rcall <= -2) ? "DOUBLE_LOSS" : (rcall < 0) ? "LOSS" : (rcall >= 2) ? "AMP" : "GAIN"
            print rc, rs, re, "C", "C" (++id), (n ? sprintf("%.3f", sum / n) : "NA"), label
            open = 0
        }
        END { if (open) flush() }
    ' "$2" "$1" > unsorted.bed
    ;;

delly)
    # Segments from bcftools query: CHROM POS END ID RDCN (POS 1-based). Calls = RDCN != 2.
    awk -F'\t' -v OFS='\t' "$norm"'
        {
            c = norm($1); if (c == "" || $5 == "" || $5 == ".") next
            cn = $5 + 0
            if (cn == 2) next
            label = (cn == 0) ? "DOUBLE_LOSS" : (cn < 2) ? "LOSS" : (cn >= 4) ? "AMP" : "GAIN"
            print c, $2 - 1, $3, "C", "C" (++id), cn, label
        }
    ' "$1" > unsorted.bed
    # Coverage: header "chr start end ... <sample>_CN"; the copy-number column is found by name (last column otherwise)
    zcat -f "$2" | awk -F'\t' -v OFS='\t' "$norm"'
        NR == 1 { col = NF; for (i = 1; i <= NF; i++) if ($i ~ /CN$/) col = i; if ($2 !~ /^[0-9]+$/) next }
        {
            c = norm($1); if (c == "" || $col == "" || $col == "NA" || $col == "nan") next
            print c, $2, $3, "B", "B" (++id), $col, "."
        }
    ' >> unsorted.bed
    ;;

ichorcna)
    # cna.seg: chr start end <id>.copy.number <id>.event <id>.logR ... <id>.Corrected_Copy_Number <id>.Corrected_Call ...
    # (start 1-based). Calls = runs of consecutive bins with the same Corrected_Call other than NEUT.
    awk -F'\t' -v OFS='\t' "$norm"'
        NR == 1 {
            for (i = 1; i <= NF; i++) {
                if ($i ~ /\.logR$/) lr = i
                if ($i ~ /\.Corrected_Call$/) cl = i
                if ($i ~ /\.Corrected_Copy_Number$/) cn = i
            }
            if (!lr || !cl || !cn) { print "ERROR: unexpected ichorCNA cna.seg header" > "/dev/stderr"; exit 1 }
            next
        }
        {
            c = norm($1); if (c == "") next
            s = $2 - 1
            if ($lr != "NA" && $lr != "") print c, s, $3, "B", "B" (++bid), $lr, "."
            call = $cl
            if (open && (c != rc || call != rcall)) flush()
            if (call == "NEUT" || call == "NA" || call == "") next
            if (!open) { open = 1; rc = c; rs = s; rcall = call; rcn = $cn }
            re = $3
        }
        function flush() { print rc, rs, re, "C", "C" (++cid), rcn, rcall; open = 0 }
        END { if (open) flush() }
    ' "$1" > unsorted.bed
    ;;

nasvar)
    # coverage.tsv: chromosome bin_start bin_end n_reads gc_content n_reads_gc_adj (GC-adjusted count used when present).
    # Bin value = 2 x count / median count of the autosome bins with reads.
    zcat -f "$1" | awk -F'\t' -v OFS='\t' "$norm"'
        NR == 1 && $2 !~ /^[0-9]+$/ { next }
        {
            c = norm($1); if (c == "") next
            v = ($6 != "" && $6 != "NA") ? $6 : $4
            print c, $2, $3, v
        }
    ' > bins.tmp
    median=$(awk -F'\t' '$1 ~ /^chr[0-9]+$/ && $4 > 0 { print $4 }' bins.tmp | sort -g \
        | awk '{ v[NR] = $1 } END { if (NR == 0) print 0; else if (NR % 2) print v[(NR + 1) / 2]; else print (v[NR / 2] + v[NR / 2 + 1]) / 2 }')
    awk -F'\t' -v OFS='\t' -v med="$median" '
        { print $1, $2, $3, "B", "B" NR, (med > 0 ? sprintf("%.3f", 2 * $4 / med) : "NA"), "." }
    ' bins.tmp > unsorted.bed
    # Arms: "CEN chrom start end" and "ARM chrom p|q|whole CN" lines (built from the NASVAR json files).
    # Only autosome arms are kept: bins.tmp has no chrX / chrY, so their arms have no extent.
    # Arm extent: first bin start to centromere start (p), centromere end to last bin end (q).
    awk -F'\t' -v OFS='\t' '
        FNR == NR { if (!($1 in lo) || $2 < lo[$1]) lo[$1] = $2; if ($3 > hi[$1]) hi[$1] = $3; next }
        $1 == "CEN" { cs[$2] = $3; ce[$2] = $4; next }
        $1 == "ARM" { arm[++n] = $2 SUBSEP $3 SUBSEP $4; next }
        END {
            for (i = 1; i <= n; i++) {
                split(arm[i], a, SUBSEP); c = a[1]; cn = a[3] + 0
                if (cn == 2 || !(c in hi)) continue
                if (a[2] == "p" && (c in cs))      { s = lo[c]; e = cs[c] }
                else if (a[2] == "q" && (c in ce)) { s = ce[c]; e = hi[c] }
                else if (a[2] == "whole")          { s = lo[c]; e = hi[c] }
                else continue
                if (e <= s) continue
                label = (cn == 0) ? "DOUBLE_LOSS" : (cn < 2) ? "LOSS" : (cn >= 4) ? "AMP" : "GAIN"
                print c, s, e, "C", "C" i, cn, label
            }
        }
    ' bins.tmp "$2" >> unsorted.bed
    rm -f bins.tmp
    ;;

*)
    echo "ERROR: unknown tool '${tool}' (expected qdnaseq, delly, ichorcna or nasvar)" >&2
    exit 1
    ;;
esac

sort -k1,1 -k2,2n unsorted.bed > "$out"
rm -f unsorted.bed
