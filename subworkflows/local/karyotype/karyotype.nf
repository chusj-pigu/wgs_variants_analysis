// Import modules
include { getGenomeName } from '../utils_nfcore_cnvanalysis_pipeline'   // genome build from the reference file name
include { NASVAR_COVERAGE                        } from '../../../modules/local/nasvar_dev/main.nf'
include { NASVAR_KARYOTYPE                       } from '../../../modules/local/nasvar_dev/main.nf'
include { QUARTO_TABLE_COLNAMES as QUARTO_TABLE1 } from '../../../modules/local/quarto/main.nf'
include { QUARTO_SECTION                         } from '../../../modules/local/quarto/main.nf'          // Quarto section for karyotype table
include { QUARTO_FIGURE                          } from '../../../modules/local/quarto/main.nf'
include { QUARTO_TEXT as QUARTO_TEXT_WARNING     } from '../../../modules/local/quarto/main.nf'   // NASVAR warnings shown in the NASVAR CNV section

// Define the main workflow
workflow KARYOTYPE {
    take:
    bam         // channel: from mapping workflow, includes index
    ch_ref      // ch with necessary references to run nasvar
    mean_cov    // mean coverage from mapping subworkflow

    main:
    ch_versions = Channel.empty() // For collecting version info

    //Prepare NASVAR_COVERAGE input channel: tuple(meta, bam, bai, ref json, repeats bed, ref fasta, ref fai)
    // The FASTA (+ .fai) lets NASVAR compute per-bin GC content; without it GC correction is silently skipped
    ch_ref_coverage = ch_ref.map { meta, ref, karyotype_ref, karyotype_repeats, karyotype_config, karyotype_cov_cutoff ->
            tuple(meta, karyotype_ref, karyotype_repeats, file(ref), file("${ref}.fai", checkIfExists: true))
        }
    
    ch_in_nasvar = bam
        .join(ch_ref_coverage)

    NASVAR_COVERAGE (ch_in_nasvar)

    // Optional overrides of thresholds.karyotype values in the NASVAR config.
    // Only the params given on the command line (non-null) are applied.
    def karyotype_overrides = [
        spread_warning  : params.karyotype_spread_warning
    ].findAll { key, value -> value != null }
     .collectEntries { key, value -> [ key, value as Double ] }

    if (karyotype_overrides) {
        log.info "Overriding NASVAR karyotype config thresholds: ${karyotype_overrides}"
    }

    //Prepare NASVAR_KARYOTYPE input channel (config patched if overrides were given)
    ch_ref_karyotype = ch_ref.map { meta, ref, karyotype_ref, karyotype_repeats, karyotype_config, karyotype_cov_cutoff ->
            if (!karyotype_overrides) {
                return tuple(meta, karyotype_config, karyotype_ref)   // config used as provided
            }
            def config_file = file(karyotype_config)
            def cfg = new groovy.json.JsonSlurper().parseText( config_file.text )
            cfg.thresholds           = cfg.thresholds ?: [:]
            cfg.thresholds.karyotype = (cfg.thresholds.karyotype ?: [:]) + karyotype_overrides
            def patched_json = groovy.json.JsonOutput.prettyPrint( groovy.json.JsonOutput.toJson(cfg) )

            // Write the patched copy in the work dir; rewrite only if the content changed so -resume keeps working
            def patched_config = file("${workflow.workDir}/karyotype_configs/${meta.id}_${config_file.name}")
            if (!patched_config.exists() || patched_config.text != patched_json) {
                patched_config.parent.mkdirs()
                patched_config.text = patched_json
            }
            tuple(meta, patched_config, karyotype_ref)
        }

    ch_in_karyotype = NASVAR_COVERAGE.out.cov
        .join(ch_ref_karyotype)
    
    NASVAR_KARYOTYPE (ch_in_karyotype)

    // Extract coverage bin size from the NASVAR karyotype config
    ch_bin_size = ch_ref
        .map { meta, ref, karyotype_ref, karyotype_repeats, karyotype_config, karyotype_cov_cutoff ->
            def cfg = new groovy.json.JsonSlurper().parseText( file(karyotype_config).text )
            def bin = cfg?.thresholds?.coverage?.bin_size
            bin != null ? "${(bin as Long).intdiv(1000)}kb" : "NA"
        }
        .first()   // same config for every sample: keep one value

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        TABLE INPUT
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        NASVAR WARNINGS (used in the Karyotype table and the NASVAR CNV section)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    // Warnings come from the "warnings" entry of the result json when NASVAR writes it
    // (a single string or a list of strings). Older NASVAR versions (e.g. 1.1.0) only log them:
    // the within-segment spread warning is then rebuilt from karyotype.within_segment_spread
    // and the spread_warning threshold actually used (param override > config > NASVAR default).
    // Output: tuple(meta, List<String>), empty list when there is no warning.
    ch_nasvar_warnings = NASVAR_KARYOTYPE.out.karyo_json
        .join( ch_ref.map { meta, ref, karyotype_ref, karyotype_repeats, karyotype_config, karyotype_cov_cutoff -> tuple(meta, karyotype_config) } )
        .map { meta, json, karyotype_config ->
            def result   = new groovy.json.JsonSlurper().parse(json.toFile())
            def karyo    = result.karyotype ?: [:]
            def raw      = karyo.containsKey('warnings') ? karyo.warnings : result.warnings
            def warnings = (raw == null ? [] : (raw instanceof Collection ? raw : [raw]))
                .collect { it.toString().replaceAll(/\s+/, ' ').trim() }
                .findAll { it }

            if (raw == null) {
                def cfg       = new groovy.json.JsonSlurper().parseText( file(karyotype_config).text )
                def threshold = (params.karyotype_spread_warning != null
                                    ? params.karyotype_spread_warning
                                    : (cfg?.thresholds?.karyotype?.spread_warning ?: 0.08)) as Double
                def spread    = karyo.within_segment_spread
                if (spread != null && (spread as Double) > threshold) {
                    warnings << String.format(Locale.ROOT,
                        "High within-segment spread (>%.2f): %.4f. This may indicate poor quality data or waviness.",
                        threshold, spread as Double)
                }
            }
            tuple(meta, warnings)
        }

    // Get only necessary lines from nasvar json output
    def desired_stats = [ 'karyotype_string', 'iscn_string' ]

    // Join karyotype results with mean coverage per-sample (keyed by meta.id)
    ch_karyo_with_cov = NASVAR_KARYOTYPE.out.karyo_json
        .map { meta, json -> tuple(meta.id, meta, json) }
        .join( mean_cov.map { meta, cov -> tuple(meta.id, cov) } )
        .join( ch_ref.map { meta, ref, karyotype_ref, karyotype_repeats, karyotype_config, karyotype_cov_cutoff -> tuple(meta.id, ref, karyotype_cov_cutoff) } )
        .join( ch_nasvar_warnings.map { meta, warnings -> tuple(meta.id, warnings) } )
        .map { id, meta, json, cov, ref, cutoff, warnings -> tuple(meta, json, ref, cov, cutoff, warnings) }

    ch_nasvar_summary = ch_karyo_with_cov
        .map { meta, json, ref, cov, cutoff, warnings ->
            def project = file(params.outdir).name
            def refname = getGenomeName(ref)
            // Parse nasvar's json output into a lookup map
            def karyo_result = new groovy.json.JsonSlurper()
                .parse(json.toFile())
                .karyotype
                ?: [:]
            tuple(project, meta.id, refname, karyo_result, cov, cutoff, warnings)
        }
        .collectFile(sort: true) { List row ->
            def (project, sampleId, refname, karyo_result, cov, cutoff, warnings) = row
            def covStr   = cov?.toString()?.trim()
            def covValue = (covStr == null || covStr == 'NA' || covStr.isEmpty())
                ? null
                : covStr.replaceAll(/[^\d.]/, '') ?: null
            def isLowCov = (covValue == null) || ((covValue as Double) < (cutoff as Double))

            def isMm10 = (refname == "mm10")

            def fields = isMm10
                ? desired_stats.collect { "not_available"}
                : isLowCov
                    ? desired_stats.collect { "low_coverage(<${cutoff})" }
                    : desired_stats.collect { karyo_result[it]?.toString() ?: 'NA' }

            // NASVAR warnings: same placeholder as the other columns when results are not reported
            def warningField = isMm10
                ? "not_available"
                : isLowCov
                    ? "low_coverage(<${cutoff})"
                    : (warnings ? warnings.join('; ') : '-')

            def tsvRow = ([sampleId] + [refname] + fields + [warningField]).join('\t')

            return [ "${project}_karyotype_results.tsv", "${tsvRow}\n" ]
    
        }

    ch_quarto_table = ch_nasvar_summary
        .map { table ->
            def meta_project = table.name.replace('_karyotype_results.tsv', '')
            tuple(id:meta_project,table)                    // Convert meta project to meta id
        }
        .map { meta, table ->
            def caption = "Summary karyotype stats for ${meta.id} on BAM files (no filtering)"
            def col_names = "Sample, Ref, Karyotype, ISCN, NASVAR warnings"
            def section = "Karyotype"
            def process = "karyotype-${meta.id}"
            tuple(meta, table, caption, col_names, section, process)
        }
    

    QUARTO_TABLE1(
        ch_quarto_table
        )

    ch_section_inputs = QUARTO_TABLE1.out.quarto_table


    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        QUARTO_SECTION (TABLE INPUT)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    ch_section_description = channel.of("Karyotype results from NASVAR")

    ch_section_inputs = ch_section_inputs
        .groupTuple()
        .map { id, section, filePaths ->
            [id, section[0], filePaths]
        }
        .combine(ch_section_description)

    QUARTO_SECTION(
        ch_section_inputs
    )

    ch_section = QUARTO_SECTION.out.quarto_section


    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        FIGURE INPUT (karyotype plots)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    // GC-corrected karyotype plot: the raw one (karyo_svg) shows GC-rich arms (16, 17, 19, 20, 22)
    // slightly high when the library has a GC bias. The raw plot is still published in variants/nasvar.
    ch_figure_input = NASVAR_KARYOTYPE.out.karyo_gc_corrected_svg
        .join( ch_ref.map { meta, ref, karyotype_ref, karyotype_repeats, karyotype_config, karyotype_cov_cutoff -> tuple(meta, ref) } )
        .map { meta, figure, ref ->
            def refname = getGenomeName(ref)
            def section = "NASVAR_CNV"
            def process = "cnv-nasvar-${meta.id}"
            def caption = "GC-corrected coverage plot for ${meta.id} on ${refname} aligned BAM files (no filtering)"
            tuple(meta, figure, caption, section, process)
        }

    QUARTO_FIGURE(
        ch_figure_input
    )

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        NASVAR WARNINGS (shown above each sample's plot in the NASVAR tab of the CNV section)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    // Warnings computed once in ch_nasvar_warnings (see "NASVAR WARNINGS" above the karyotype table)
    ch_warning_text = ch_nasvar_warnings
        .filter { meta, warnings -> warnings }
        .map { meta, warnings ->
            def text = "::: {.callout-warning}\n" +
                       "**NASVAR warning for ${meta.id}**\n\n" +
                       warnings.collect { "- ${it}" }.join("\n") +
                       "\n:::\n"
            tuple(meta, text, "NASVAR_CNV", "cnv-nasvar-${meta.id}-warning")
        }

    QUARTO_TEXT_WARNING(
        ch_warning_text
    )

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        NASVAR TAB (of the CNV report section, assembled in workflows/cnvanalysis.nf)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    ch_plots_description = ch_bin_size
        .map { bin -> "GC-corrected CNV profiles generated by NASVAR for each sample. Window = ${bin}." }

    // Tab: tuple(tab order, tab title, tab description, folders sorted by sample id).
    // Within a sample, its warning (if any) comes right above its plot.
    ch_nasvar_tab = QUARTO_TEXT_WARNING.out.quarto_text
        .map { meta, section, dir -> [meta.id, 0, dir] }
        .mix( QUARTO_FIGURE.out.quarto_figure.map { meta, section, dir -> [meta.id, 1, dir] } )
        .toSortedList { a, b -> (a[0] <=> b[0]) ?: (a[1] <=> b[1]) }
        .filter { items -> items }
        .map { items -> [items] }       // wrap: combine would otherwise flatten the list into the tuple
        .combine( ch_plots_description )
        .map { items, description -> tuple(4, "NASVAR", description, items.collect { it[2] }) }

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        COLLECT VERSIONS
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    ch_versions = NASVAR_COVERAGE.out.versions
                    .mix(NASVAR_KARYOTYPE.out.versions)
                    .mix(QUARTO_TABLE1.out.versions)
                    .mix(QUARTO_SECTION.out.versions)
                    .mix(QUARTO_FIGURE.out.versions)

    emit:
    nasvar_cov         = NASVAR_COVERAGE.out.cov
    nasvar_karyo       = NASVAR_KARYOTYPE.out.karyo_json
    section            = QUARTO_SECTION.out.quarto_section     // Karyotype table section
    cnv_tab            = ch_nasvar_tab                         // NASVAR tab of the CNV report section
    versions           = ch_versions

}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/