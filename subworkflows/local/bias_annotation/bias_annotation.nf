// Technical-bias annotation of CNV calls (--bias_annotation <tool>[,<tool>...], off by default).
//
// Each call of the selected tools (QDNAseq, Delly, ichorCNA, NASVAR; channels of the others are empty) is annotated (never removed) with the share of it lying in
// regions where read depth is unreliable, taken from the samplesheet karyotype_repeats BED: segmental
// duplications, centromeres / satellites, N gaps and telomeres (when the BED has any). Autosomes only. When the tool gives per-bin values, the call's
// signal is also checked in its "unique" bins (>= 80% outside those regions): a call carried only by
// masked bins is flagged bias-prone. See bin/bias_score.sh for the exact rules.

// Import modules
include { BIAS_MASK                                    } from '../../../modules/local/bias_annotation/main.nf'
include { BIAS_TOOL_BED                                } from '../../../modules/local/bias_annotation/main.nf'
include { BIAS_SCORE                                   } from '../../../modules/local/bias_annotation/main.nf'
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
        .combine(ch_sample_mask, by: 0)
        .map { id, meta, tool, bed, overlaps, mask -> tuple(meta, tool, bed, overlaps, mask) }

    BIAS_SCORE (ch_in_score, params.bias_min_size)

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        TABLES: one per project (published with a header, and in the report)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    def project   = file(params.outdir).name
    def tool_names = [qdnaseq: 'QDNAseq', delly: 'Delly', ichorcna: 'ichorCNA', nasvar: 'NASVAR']
    def selected  = getBiasTools().collect { t -> tool_names[t] }.join(', ')
    def min_mb    = new BigDecimal(params.bias_min_size.toString()).divide(1000000G).stripTrailingZeros().toPlainString()   // e.g. 1, 0.5
    def col_names = "Sample, Tool, Region, Size (Mb), Call, Tool value, Seg. dup. %, Cen./sat. %, N gap %, Telomere (bp), Unique %, Unique bins, Mean bin signal (all), Mean bin signal (unique), Flag"

    ch_tables = BIAS_SCORE.out.table.map { meta, tool, table -> table }

    // Published table (all tools), sorted by sample then tool
    ch_tables
        .collectFile(
            name     : "${project}_bias_annotation.tsv",
            seed     : col_names.split(/,\s*/).join('\t') + '\n',
            sort     : { f -> f.name },
            storeDir : "${params.outdir}/variants/bias_annotation"
        )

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
                "(karyotype_repeats BED of the samplesheet): segmental duplications (**Seg. dup.**), centromeres and satellites (**Cen./sat.**), N gaps and telomeric repeats (**Telomere**, overlap in bp; NA when the BED has no telomere region). " +
                "**Unique %** is the share outside all of them. Sex chromosomes (X, Y) are not annotated. Calls are annotated, not removed.\n\n" +
                "When the tool gives per-bin values (Delly and NASVAR: copy number, neutral = 2; ichorCNA: log2 ratio, neutral = 0), the mean bin signal over the call " +
                "is compared with the mean over its **unique bins** (bins at least 80% unique; QDNAseq only exports segmented values, so it has no bin columns).\n\n" +
                "- **supported**: the unique bins keep at least half of the call's deviation from neutral\n" +
                "- **bias-prone**: the deviation is carried by the masked bins only (or is not seen in the bins); check the call with another tool or the BAM\n" +
                "- **not assessable**: the call has no unique bin\n" +
                "- **low bias risk** (QDNAseq): at least 50% of the call is unique",
                [dir])
        }

    ch_versions = BIAS_MASK.out.versions
                    .mix(BEDTOOLS_INTERSECT_BIAS.out.versions)
                    .mix(QUARTO_TABLE_BIAS.out.versions)

    emit:
    tables   = BIAS_SCORE.out.table      // tuple(meta, tool, table) per sample and tool
    cnv_tab  = ch_bias_tab               // Bias annotation tab of the CNV report section
    versions = ch_versions
}
