// Technical-bias annotation of CNV calls (--bias_annotation <tool>[,<tool>...], off by default).
//
// Each call of the selected tools (QDNAseq, Delly, ichorCNA, NASVAR; channels of the others are empty) is annotated (never removed) with the share of it lying in
// regions where read depth is unreliable, taken from the samplesheet karyotype_repeats BED: segmental
// duplications, centromeres / satellites and N gaps; calls near a chromosome end (--bias_near_end) are marked. Autosomes only. When the tool gives per-bin values, the call's
// signal is also checked in its "unique" bins (>= 80% outside those regions): a call carried only by
// masked bins is flagged bias-prone. See bin/bias_score.sh for the exact rules.

// Import modules
include { BIAS_MASK                                    } from '../../../modules/local/bias_annotation/main.nf'
include { BIAS_TOOL_BED                                } from '../../../modules/local/bias_annotation/main.nf'
include { BIAS_SCORE                                   } from '../../../modules/local/bias_annotation/main.nf'
include { BIAS_SV_BED                                  } from '../../../modules/local/bias_annotation/main.nf'
include { BEDTOOLS_INTERSECT as BEDTOOLS_INTERSECT_SV   } from '../../../modules/local/bedtools/main.nf'
include { QUARTO_TABLE_COLNAMES as QUARTO_TABLE_SV     } from '../../../modules/local/quarto/main.nf'
include { QUARTO_SECTION as QUARTO_SECTION_SV          } from '../../../modules/local/quarto/main.nf'
include { QUARTO_TEXT as QUARTO_TEXT_SV                } from '../../../modules/local/quarto/main.nf'
include { BEDTOOLS_INTERSECT as BEDTOOLS_INTERSECT_BIAS } from '../../../modules/local/bedtools/main.nf'
include { QUARTO_TABLE_COLNAMES as QUARTO_TABLE_BIAS   } from '../../../modules/local/quarto/main.nf'
include { getBiasTools                                 } from '../utils_nfcore_cnvanalysis_pipeline'

workflow BIAS_ANNOTATION {
    take:
    repeats         // tuple(meta, karyotype_repeats BED) from the samplesheet (empty when the column is not filled)
    qdnaseq         // tuple(meta, *_calls.bed, *_segs.bed)
    delly           // tuple(meta, Delly segments (bcftools query), *.cov.gz)
    ichorcna        // tuple(meta, ichorCNA output files)
    nasvar          // tuple(meta, *.coverage.tsv, *.result.json, NASVAR reference json); empty without --karyotype
    sniffles        // tuple(meta, Sniffles SV vcf.gz): SVs listed for the "low bias risk" segments (SV report section)
    mean_cov        // tuple(meta, mean coverage) from MAPPING (cramino): default minimum SV support = half of it
    sv_min_support  // tuple(sample id, samplesheet sv_min_support or null)
    ref_fai         // tuple(sample id, reference .fai): chromosome lengths for the near-end column
    qc_warnings     // tuple(sample id, Mapping_QC warnings ['short reads', 'GC bias'] or []): near-end QDNAseq calls -> possible bias

    main:

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        MASK (one per distinct repeats BED)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    ch_repeats = repeats
        .filter { meta, bed ->
            if (!bed) {
                log.warn "Bias annotation: no karyotype_repeats BED in the samplesheet for ${meta.id}, its CNV calls are not annotated"
            }
            bed
        }
        .map { meta, bed -> tuple(meta, file(bed.toString())) }

    BIAS_MASK (
        ch_repeats
            .map { meta, bed -> bed }
            .unique()
            .map { bed -> tuple(bed.toString(), bed) }
    )

    // tuple(sample id, mask)
    ch_sample_mask = ch_repeats
        .map { meta, bed -> tuple(bed.toString(), meta.id) }
        .combine(BIAS_MASK.out.mask, by: 0)
        .map { key, id, mask -> tuple(id, mask) }

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        CALLS AND BINS OF EACH TOOL, IN A COMMON BED
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    // tuple(meta, tool, files in the order read by bin/bias_tool_bed.sh, NASVAR arms)
    ch_qdnaseq  = qdnaseq.map { meta, calls, segs -> tuple(meta, 'qdnaseq', [calls, segs], '') }

    ch_delly    = delly.map { meta, segs, cov -> tuple(meta, 'delly', [segs, cov], '') }

    ch_ichorcna = ichorcna
        .map { meta, files ->
            def cna = [files].flatten().find { f -> f.name == "${meta.id}.cna.seg" }
            tuple(meta, 'ichorcna', [cna], '')
        }
        .filter { meta, tool, files, arms -> files[0] }

    // NASVAR only gives a copy number per arm (result.json): arms are placed with the centromeres of the
    // NASVAR reference json (p = before the centromere, q = after it, X / Y without arm = whole chromosome)
    ch_nasvar = nasvar
        .map { meta, cov, json, ref_json ->
            def karyo   = new groovy.json.JsonSlurper().parse(json.toFile())?.karyotype?.karyotype ?: [:]
            def ref_cfg = new groovy.json.JsonSlurper().parse(file(ref_json.toString()).toFile())
            def lines   = (ref_cfg?.centromeres ?: [:]).collect { chrom, pos -> "CEN,${chrom},${pos[0]},${pos[1]}" }
            karyo.each { arm, cn ->
                def m = (arm.toString() =~ /^(?:chr)?(\d+|X|Y)([pq]?)$/)
                if (m.matches()) {
                    lines << "ARM,chr${m.group(1)},${m.group(2) ?: 'whole'},${cn}"
                }
            }
            tuple(meta, 'nasvar', [cov], lines.join(';'))
        }

    // Only samples with a mask
    ch_tool_inputs = ch_qdnaseq
        .mix(ch_delly, ch_ichorcna, ch_nasvar)
        .map { meta, tool, files, arms -> tuple(meta.id, meta, tool, files, arms) }
        .combine(ch_sample_mask, by: 0)
        .map { id, meta, tool, files, arms, mask -> tuple(meta, tool, files, arms) }

    BIAS_TOOL_BED (ch_tool_inputs)

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        OVERLAP WITH THE MASK (bedtools module)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    // BEDTOOLS_INTERSECT runs "bedtools intersect -a <file2> -b <file1> -wa -wb":
    // file2 = the sample's mask, file1 = the tool BED. The tool is added to meta (and given as "extra",
    // used in the output name) to keep one task per sample and tool. multiMap keeps the inputs paired.
    ch_in_intersect = BIAS_TOOL_BED.out.bed
        .map { meta, tool, bed -> tuple(meta.id, meta, tool, bed) }
        .combine(ch_sample_mask, by: 0)
        .multiMap { id, meta, tool, bed, mask ->
            bed  : tuple(meta + [bias_tool: tool], bed, [])
            mask : mask
            tool : tool
        }

    BEDTOOLS_INTERSECT_BIAS (
        ch_in_intersect.bed,
        ch_in_intersect.mask,
        ch_in_intersect.tool,
        'tsv'
    )

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        SCORE EACH CALL
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    ch_in_score = BIAS_TOOL_BED.out.bed
        .map { meta, tool, bed -> tuple(meta + [bias_tool: tool], meta, tool, bed) }
        .join(BEDTOOLS_INTERSECT_BIAS.out.mapped_features)
        .map { key, meta, tool, bed, overlaps -> tuple(meta.id, meta, tool, bed, overlaps) }
        .combine(ref_fai, by: 0)                                // one .fai per sample, several tools per sample
        .combine(qc_warnings, by: 0)
        .map { id, meta, tool, bed, overlaps, fai, warnings -> tuple(meta, tool, bed, overlaps, fai, warnings ? warnings.join(',') : 'none') }

    BIAS_SCORE (ch_in_score, params.bias_min_size, params.bias_near_end)

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        TABLES: one per project (published with a header, and in the report)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    def project   = file(params.outdir).name
    def tool_names = [qdnaseq: 'QDNAseq', delly: 'Delly', ichorcna: 'ichorCNA', nasvar: 'NASVAR']
    def selected  = getBiasTools().collect { t -> tool_names[t] }.join(', ')
    def near_mb   = new BigDecimal(params.bias_near_end.toString()).divide(1000000G).stripTrailingZeros().toPlainString()   // e.g. 5
    def min_mb    = new BigDecimal(params.bias_min_size.toString()).divide(1000000G).stripTrailingZeros().toPlainString()   // e.g. 1, 0.5
    def col_names = "Sample, Tool, Region, Size (Mb), Call, Tool value, Seg. dup. %, Cen./sat. %, N gap %, Near end (< ${near_mb} Mb), Unique %, Unique bins, Mean bin signal (all), Mean bin signal (unique), Flag"

    ch_tables = BIAS_SCORE.out.table.map { meta, tool, table -> table }

    // Published table (all tools), sorted by sample then tool
    // (copied rather than written with collectFile(storeDir:), which kept an older file on -resume)
    def bias_outdir = "${params.outdir}/variants/bias_annotation"
    ch_tables
        .collectFile(
            name     : "${project}_bias_annotation.tsv",
            seed     : col_names.split(/,\s*/).join('\t') + '\n',
            sort     : { f -> f.name }
        )
        .subscribe { f -> file(bias_outdir).mkdirs(); f.copyTo("${bias_outdir}/${f.name}") }

    // Report table: --ichorcna false also leaves the ichorCNA calls out of it
    ch_report_table = BIAS_SCORE.out.table
        .filter { meta, tool, table -> tool != 'ichorcna' || params.ichorcna }
        .map { meta, tool, table -> table }
        .collectFile(name: "${project}_bias_annotation_report.tsv", sort: { f -> f.name })
        .filter { table -> table.size() > 0 }
        .map { table ->
            def caption = "Technical-bias annotation of the CNV calls of at least ${min_mb} Mb for ${project}"
            tuple([id: project], table, caption, col_names, "BIAS_CNV", "bias-annotation")
        }

    QUARTO_TABLE_BIAS (ch_report_table)

    // Tab of the CNV report section: tuple(tab order, tab title, tab description, folders)
    ch_bias_tab = QUARTO_TABLE_BIAS.out.quarto_table
        .map { meta, section, dir ->
            tuple(5, "Bias annotation",
                "Each CNV call of at least ${min_mb} Mb from the selected tools (${selected}) is annotated with the share of it lying in regions where read depth is unreliable " +
                "(karyotype_repeats BED of the samplesheet): segmental duplications (**Seg. dup.**), centromeres and satellites (**Cen./sat.**) and N gaps. **Near end** is *yes* (with the distance) when the call starts or ends less than ${near_mb} Mb from a chromosome end: depth there is often biased (GC-rich, hard-to-map sequence) even though it is unique sequence, so check these calls with the sample-quality warnings of Mapping_QC. " +
                "**Unique %** is the share outside all of them. Sex chromosomes (X, Y) are not annotated. Calls are annotated, not removed.\n\n" +
                "When the tool gives per-bin values (Delly and NASVAR: copy number, neutral = 2; ichorCNA: log2 ratio, neutral = 0), the mean bin signal over the call " +
                "is compared with the mean over its **unique bins** (bins at least 80% unique; QDNAseq only exports segmented values, so it has no bin columns).\n\n" +
                "- **supported**: the unique bins keep at least half of the call's deviation from neutral\n" +
                "- **bias-prone**: the deviation is carried by the masked bins only (or is not seen in the bins); check the call with another tool or the BAM\n" +
                "- **not assessable**: the call has no unique bin\n" +
                "- **low bias risk** (QDNAseq): at least 50% of the call is unique\n" +
                "- **possible bias** (QDNAseq): would be low bias risk, but the call is near a chromosome end in a sample with a short-reads or GC-bias warning (Mapping_QC), " +
                "where depth is the least reliable; its Sniffles SVs are still listed in the SV section",
                [dir])
        }

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        SNIFFLES SVs OF THE "LOW BIAS RISK" SEGMENTS (SV report section)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    // "low bias risk" and "possible bias" are only given to QDNAseq segments; both are searched for SVs. Each segment is padded by one QDNAseq bin on both sides,
    // so SVs at its breakpoints are kept even when the segment edge is off by a bin.
    // Segments as one line per segment: "chrom,start,end,region,tool|call|flag,value" (0-based padded start, padded end;
    // flag = low bias risk or possible bias, without its reasons, which hold "," and ";")
    def sv_pad = (params.qdnaseq_binsize as Long) * 1000       // qdnaseq_binsize is in kb

    ch_low_risk = BIAS_SCORE.out.table
        .map { meta, tool, table ->
            def lines = table.readLines()
                .collect { line -> line.split('\t') }
                .findAll { f -> f.size() >= 15 && (f[-1] == 'low bias risk' || f[-1].startsWith('possible bias')) }
                .collect { f ->
                    def m = (f[2] =~ /^(.+):(\d+)-(\d+)$/)
                    m.matches()
                        ? [m.group(1), Math.max(0L, (m.group(2) as Long) - 1 - sv_pad), (m.group(3) as Long) + sv_pad, f[2], "${f[1]}|${f[4]}|${f[-1].startsWith('possible bias') ? 'possible bias' : 'low bias risk'}", f[5]].join(',')
                        : null
                }
                .findAll { line -> line }
            tuple(meta.id, lines)
        }
        .groupTuple()
        .map { id, lines -> tuple(id, lines.flatten()) }
        .filter { id, lines -> lines }

    // Minimum Sniffles SUPPORT (reads) per sample: samplesheet sv_min_support (own channel, not in meta), else half the
    // sample's mean coverage (cramino, Mapping_QC table): a heterozygous SV is expected on about half of the reads.
    // No filter if neither is available.
    // tuple(sample id, min support, source shown in the report)
    ch_min_support = mean_cov
        .map { meta, cov -> tuple(meta.id, meta, cov) }
        .join(sv_min_support)
        .map { id, meta, cov, sheet ->
            def covNum = cov?.toString()?.replaceAll(/[^\d.]/, '')
            if (sheet != null) {
                return tuple(meta.id, sheet as Double, 'samplesheet')
            }
            if (covNum) {
                return tuple(meta.id, (covNum as Double) / 2, 'half the mean coverage')
            }
            log.warn "SV section: no sv_min_support and no mean coverage for ${meta.id}, its SVs are not filtered on support"
            tuple(meta.id, 0d, 'none')
        }

    ch_in_sv_bed = sniffles
        .map { meta, vcf -> tuple(meta.id, meta, vcf) }
        .join(ch_low_risk)
        .join(ch_min_support)
        .map { id, meta, vcf, lines, min_support, source -> tuple(meta, vcf, lines.join(';'), min_support) }

    BIAS_SV_BED (ch_in_sv_bed, params.bias_sv_min_size)

    // bedtools intersect -a <padded segments> -b <SVs> -wa -wb (multiMap keeps each sample's two files paired)
    ch_in_intersect_sv = BIAS_SV_BED.out.beds
        .multiMap { meta, segments, svs ->
            svs      : tuple(meta, svs, [])
            segments : segments
        }

    BEDTOOLS_INTERSECT_SV (
        ch_in_intersect_sv.svs,
        ch_in_intersect_sv.segments,
        'sv',
        'tsv'
    )

    // One row per (segment, SV): segment columns 1-6, SV columns 7-15 of the intersect output
    def sv_col_names = "Sample, Tool, Segment, Segment flag, Segment call, Segment value, SV ID, SV type, SV region, SV length (bp), Mate breakend, Support (reads), VAF, Distance to segment edge (kb)"

    // Every "low bias risk" / "possible bias" segment of a sample gets its rows: one per Sniffles SV, or a single "No Sniffles call" row
    def no_call_row = ['No Sniffles call'] + ['-'] * 7          // SV columns of a segment without SV

    // tuple(sample id, segments "chrom,start,end,region,tool|call|flag,value")
    ch_sv_segments = ch_in_sv_bed
        .map { meta, vcf, lines, min_support -> tuple(meta.id, lines.tokenize(';')) }

    ch_sv_rows = BEDTOOLS_INTERSECT_SV.out.mapped_features
        .map { meta, overlaps -> tuple(meta.id, meta, overlaps) }
        .join(ch_sv_segments)
        .map { id, meta, overlaps, segments ->
            // SVs per segment region (column 4 of the segment part)
            def svs = overlaps.readLines()
                .collect { line -> line.split('\t') }
                .findAll { f -> f.size() >= 15 }
                .groupBy { f -> f[3] }

            def rows = segments.collectMany { seg ->
                def g       = seg.tokenize(',')
                def region  = g[3]
                def (seg_tool, seg_call, seg_flag) = g[4].tokenize('|')
                def m       = (region =~ /^(?:chr)?(.+):(\d+)-(\d+)$/)
                m.matches()
                def chr_num = m.group(1).isInteger() ? (m.group(1) as Integer) : 99
                def seg_s   = m.group(2) as Long
                def seg_e   = m.group(3) as Long
                def seg_cols = [id, seg_tool, region, seg_flag, seg_call, g[5]]

                if (!svs[region]) {
                    return [[[chr_num, seg_s, 0L], (seg_cols + no_call_row).join('\t')]]
                }
                svs[region].collect { f ->
                    def sv_s    = (f[7] as Long) + 1
                    def sv_e    = f[8] as Long
                    def dist_kb = [sv_s - seg_s, sv_s - seg_e, sv_e - seg_s, sv_e - seg_e].collect { d -> Math.abs(d) }.min() / 1000
                    [[chr_num, seg_s, sv_s], (seg_cols + [f[9], f[10], "${f[6]}:${sv_s}-${sv_e}", f[11], f[14], f[12], f[13],
                        String.format(Locale.ROOT, '%.1f', dist_kb as Double)]).join('\t')]
                }
            }
            .sort { a, b -> (a[0][0] <=> b[0][0]) ?: (a[0][1] <=> b[0][1]) ?: (a[0][2] <=> b[0][2]) }   // segment, then SV position
            .collect { row -> row[1] }
            tuple(id, rows)
        }

    // One table for all samples, sorted by sample (published with a header, and in the report)
    ch_sv_table = ch_sv_rows
        .toSortedList { a, b -> a[0] <=> b[0] }
        .filter { samples -> samples }
        .map { samples -> samples.collect { s -> s[1] }.flatten().join('\n') + '\n' }

    ch_sv_table
        .collectFile(
            name     : "${project}_low_bias_risk_sv.tsv",
            seed     : sv_col_names.split(/,\s*/).join('\t') + '\n'
        )
        .subscribe { f -> file(bias_outdir).mkdirs(); f.copyTo("${bias_outdir}/${f.name}") }

    def sv_min_kb = new BigDecimal(params.bias_sv_min_size.toString()).divide(1000G).stripTrailingZeros().toPlainString()

    ch_in_quarto_sv = ch_sv_table
        .collectFile(name: "${project}_low_bias_risk_sv_report.tsv")
        .map { table ->
            def caption = "Sniffles SVs of the low bias risk and possible bias CNV segments for ${project}"
            tuple([id: project], table, caption, sv_col_names, "SV", "sv-low-bias-risk")
        }

    QUARTO_TABLE_SV (ch_in_quarto_sv)

    def sv_description = "Sniffles structural variants (FILTER PASS) found in the CNV segments flagged **low bias risk** or **possible bias** (**Segment flag**) in the Bias annotation tab of the CNV section " +
        "(QDNAseq segments, padded by one QDNAseq bin on each side). Deletions, duplications, inversions and insertions of at least ${sv_min_kb} kb are listed, " +
        "as well as every breakend (BND, with its **Mate breakend**). An SV whose breakpoint lies close to a segment edge (**Distance to segment edge**) " +
        "supports the copy-number change. Sex chromosomes are not included. " +
        "Only SVs with at least the minimum number of supporting reads are listed: the samplesheet **sv_min_support**, or by default half the sample's mean coverage (Mapping_QC). " +
        "A segment without any Sniffles call passing these filters is listed once, with **No Sniffles call**."

    // Thresholds actually used, listed under the description
    ch_support_text = ch_min_support
        .join(ch_in_sv_bed.map { meta, vcf, lines, min_support -> tuple(meta.id, true) })    // samples of the SV section only
        .map { id, min_support, source, in_section -> tuple(id, min_support, source) }
        .toSortedList { a, b -> a[0] <=> b[0] }
        .map { rows ->
            rows ? "\n\nMinimum supporting reads: " +
                   rows.collect { id, min_support, source ->
                       "${id} = ${String.format(Locale.ROOT, '%.1f', min_support as Double)} (${source})"
                   }.join(', ') + "."
                 : ""
        }

    // No "low bias risk" segment at all (QDNAseq annotated): the SV section is still printed, with a note instead of a table
    ch_no_segment_text = ch_sv_rows
        .count()
        .filter { n -> n == 0 && 'qdnaseq' in getBiasTools() }
        .map { n ->
            tuple([id: project],
                "::: {.callout-note}\nNo CNV segment was flagged **low bias risk** or **possible bias**, so there is no Sniffles call to report.\n:::\n",
                "SV", "sv-low-bias-risk-none")
        }

    QUARTO_TEXT_SV (ch_no_segment_text)

    // ... and the published SV table only has its header (replaces a table left by an earlier run)
    ch_no_segment_text.subscribe { item ->
        file(bias_outdir).mkdirs()
        file("${bias_outdir}/${project}_low_bias_risk_sv.tsv").text = sv_col_names.split(/,\s*/).join('\t') + '\n'
    }

    ch_in_section_sv = QUARTO_TABLE_SV.out.quarto_table
        .mix(QUARTO_TEXT_SV.out.quarto_text)
        .combine(ch_support_text)
        .map { meta, section, dir, support_text -> tuple(meta, section, [dir], sv_description + support_text) }

    QUARTO_SECTION_SV (ch_in_section_sv)

    ch_versions = BIAS_MASK.out.versions
                    .mix(BEDTOOLS_INTERSECT_BIAS.out.versions)
                    .mix(QUARTO_TABLE_BIAS.out.versions)
                    .mix(BEDTOOLS_INTERSECT_SV.out.versions)
                    .mix(QUARTO_TABLE_SV.out.versions)
                    .mix(QUARTO_SECTION_SV.out.versions)

    emit:
    tables   = BIAS_SCORE.out.table      // tuple(meta, tool, table) per sample and tool
    cnv_tab  = ch_bias_tab               // Bias annotation tab of the CNV report section
    sv_section = QUARTO_SECTION_SV.out.quarto_section   // SV report section (Sniffles SVs of the "low bias risk" segments)
    versions = ch_versions
}
