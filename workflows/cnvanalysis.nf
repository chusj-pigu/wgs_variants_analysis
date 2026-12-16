/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { QC                     } from '../subworkflows/local/qc/qc.nf'
include { MAPPING                } from '../subworkflows/local/mapping/mapping.nf'
include { CNV_CHECK              } from '../subworkflows/local/cnv_check/cnv_check.nf'
include { SNP_CHECK              } from '../subworkflows/local/snp_check/snp_check.nf'
include { YCHROM_VALIDATION      } from '../subworkflows/local/ychrom_validation/ychrom_validation.nf'
include { KARYOTYPE              } from '../subworkflows/local/karyotype/karyotype.nf'
include { BIAS_ANNOTATION        } from '../subworkflows/local/bias_annotation/bias_annotation.nf'
include { QUARTO_TEXT            } from '../modules/local/quarto/main.nf'
include { QUARTO_SECTION         } from '../modules/local/quarto/main.nf'
include { QUARTO_TEXT    as QUARTO_TEXT_CNV    } from '../modules/local/quarto/main.nf'   // tabset markup of the CNV section
include { QUARTO_SECTION as QUARTO_SECTION_CNV } from '../modules/local/quarto/main.nf'   // CNV section (one tab per tool)
include { QUARTO_REPORT          } from '../modules/local/quarto/main.nf'
include { QUARTO_TABLE           } from '../modules/local/quarto/main.nf'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_cnvanalysis_pipeline'
include { getGenomeName          } from '../subworkflows/local/utils_nfcore_cnvanalysis_pipeline'
include { getBiasTools           } from '../subworkflows/local/utils_nfcore_cnvanalysis_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow CNVANALYSIS {

    take:
    ch_samplesheet     // channel: samplesheet read in from --input
    ch_sv_min_support  // channel: tuple(sample id, samplesheet sv_min_support or null) (SV report section)
    main:

    ch_versions = Channel.empty()

    if (params.karyotype) {
        ch_karyotype_refs = ch_samplesheet.map { meta, fastqFiles, ref, karyotype_ref, karyotype_repeats, karyotype_config, karyotype_cov_cutoff ->
            tuple(meta, ref, karyotype_ref, karyotype_repeats, karyotype_config, karyotype_cov_cutoff)
        }
    }

    // karyotype_repeats BED per sample: also the mask of the bias annotation (--bias_annotation)
    ch_bias_repeats = ch_samplesheet.map { row -> tuple(row[0], row[4]) }

    ch_samplesheet = ch_samplesheet.map { row ->
        def (meta, fastqFiles, ref) = row
        tuple(meta, fastqFiles, ref)
    }

    ch_qc = ch_samplesheet.map { meta, fastqFiles, ref ->
            tuple(meta, fastqFiles instanceof List ? fastqFiles.flatten() : [fastqFiles])
        }

    QC (
        ch_qc
    )

    //
    // Run Mapping modules
    //
    MAPPING (
       ch_samplesheet
    )
    

    // Prep reference channel with refID only
    ch_ref = ch_samplesheet.map { meta, fastqFiles, ref -> 
    def refName = getGenomeName(ref)
    tuple(meta, refName, ref)
    }

    // Run CNV_check modules
    CNV_CHECK (
       MAPPING.out.bam,
       ch_ref
    )

    // Prep reference channel and bam channel for SNP_check
    ch_refinfo = ch_samplesheet.map { meta, fastqFiles, ref -> 
    def refName = getGenomeName(ref)
    tuple(meta, refName, ref, ref + '.fai')
    }
    ch_baminfo = ch_samplesheet.map{item -> item[0]}
        .join(MAPPING.out.bam) //contains both paths to .bam and .bai files
    // Run SNP_check modules
    SNP_CHECK (
       ch_baminfo,
       ch_refinfo
    )

    

    if (params.karyotype) {

        log.info "Karyotype analysis is enabled. Running KARYOTYPE module."

        YCHROM_VALIDATION (
            MAPPING.out.bam,
            MAPPING.out.mean_cov
        )

        KARYOTYPE (
            MAPPING.out.bam,
            ch_karyotype_refs,
            MAPPING.out.mean_cov
        )
    }

    //
    // Technical-bias annotation of the CNV calls (optional, --bias_annotation <tool>[,<tool>...])
    // Only the selected tools are annotated; nothing runs when the parameter is not given.
    //
    def biasTools = getBiasTools()

    if (biasTools) {

        log.info "Bias annotation is enabled for: ${biasTools.join(', ')}. Annotating their CNV calls with the karyotype_repeats BED."

        if ('nasvar' in biasTools && !params.karyotype) {
            log.warn "--bias_annotation nasvar: NASVAR only runs with --karyotype, so no NASVAR call is annotated"
        }
        if ('ichorcna' in biasTools && !params.ichorcna) {
            log.warn "--bias_annotation ichorcna with --ichorcna false: the ichorCNA annotation is published in variants/bias_annotation but left out of the report"
        }

        // NASVAR calls only exist with --karyotype: tuple(meta, coverage.tsv, result.json, NASVAR reference json)
        ch_bias_nasvar = ('nasvar' in biasTools && params.karyotype)
            ? KARYOTYPE.out.nasvar_cov
                .join(KARYOTYPE.out.nasvar_karyo)
                .join(ch_karyotype_refs.map { meta, ref, karyotype_ref, karyotype_repeats, karyotype_config, karyotype_cov_cutoff -> tuple(meta, karyotype_ref) })
            : channel.empty()

        // Tools not selected get an empty channel
        BIAS_ANNOTATION (
            ch_bias_repeats,
            'qdnaseq'  in biasTools ? CNV_CHECK.out.qdnaseq_calls_bed.join(CNV_CHECK.out.qdnaseq_segs_bed) : channel.empty(),
            'delly'    in biasTools ? CNV_CHECK.out.delly_segs.join(CNV_CHECK.out.delly_cov)               : channel.empty(),
            'ichorcna' in biasTools ? CNV_CHECK.out.ichorcna_dir                                           : channel.empty(),
            ch_bias_nasvar,
            SNP_CHECK.out.sniffles_vcf,
            MAPPING.out.mean_cov,
            ch_sv_min_support,
            ch_ref.map { meta, refName, ref -> tuple(meta.id, file("${ref}.fai", checkIfExists: true)) },
            MAPPING.out.qc_warnings
        )
    }


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Collect sections for report
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
    ch_sections = QC.out.section
                    .mix(MAPPING.out.section)
    if (params.karyotype) {
        ch_sections = ch_sections.mix(YCHROM_VALIDATION.out.section)
                    .mix(KARYOTYPE.out.section)
    }

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CNV section: one Quarto tab per tool (QDNAseq, Delly, NASVAR)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
    // Each tab: tuple(tab order, tab title, tab description, folders already sorted by sample id)
    ch_cnv_tabs = CNV_CHECK.out.cnv_tabs
    if (params.karyotype) {
        ch_cnv_tabs = ch_cnv_tabs.mix(KARYOTYPE.out.cnv_tab)
    }
    if (biasTools) {
        ch_cnv_tabs = ch_cnv_tabs.mix(BIAS_ANNOTATION.out.cnv_tab)
        ch_sections = ch_sections.mix(BIAS_ANNOTATION.out.sv_section)   // SV section: Sniffles SVs of the "low bias risk" segments
    }

    def cnv_project = [id: file(params.outdir).name]

    // All tabs in one list, in tab order (nothing emitted if no tool produced a figure)
    ch_cnv_tab_list = ch_cnv_tabs
        .toSortedList { a, b -> a[0] <=> b[0] }
        .filter { tabs -> tabs }

    // Tabset markup: opening div (rank 0), one "## <tool>" header + description per tab (rank 1..n),
    // closing div (rank n+1). The rank is kept in meta to put the pieces back in order.
    ch_cnv_markup = ch_cnv_tab_list
        .flatMap { tabs ->
            // Disclaimer shown as a callout box above the tabs (written by QUARTO_TEXT as-is, so quotes are safe here)
            def disclaimer = '::: {.callout-important title="Disclaimer"}\n' +
                             'Only **arm-level** CNV events should be considered for interpretation. ' +
                             '**Focal** CNV events are not reliable and should be interpreted with caution.\n' +
                             ':::\n\n'
            def items = [ [ cnv_project + [rank: 0], disclaimer + "::: {.panel-tabset}\n", "CNV", "cnv-tabs-open" ] ]
            tabs.eachWithIndex { tab, i ->
                def (order, title, description, dirs) = tab
                items << [ cnv_project + [rank: i + 1], "\n## ${title}\n\n${description}\n", "CNV", "cnv-tab-${i + 1}" ]
            }
            items << [ cnv_project + [rank: tabs.size() + 1], "\n:::\n", "CNV", "cnv-tabs-close" ]
            items
        }

    QUARTO_TEXT_CNV(
        ch_cnv_markup
    )

    // Section content order: open, (tab header, tab figures...) for each tab, close
    ch_cnv_section_inputs = QUARTO_TEXT_CNV.out.quarto_text
        .toSortedList { a, b -> a[0].rank <=> b[0].rank }
        .map { markup -> [markup] }            // wrap: combine would otherwise flatten the list into the tuple
        .combine( ch_cnv_tab_list.map { tabs -> [tabs] } )
        .map { markup, tabs ->
            def dirs = [ markup[0][2] ]
            tabs.eachWithIndex { tab, i ->
                dirs << markup[i + 1][2]
                dirs.addAll(tab[3])
            }
            dirs << markup[-1][2]
            tuple(cnv_project, "CNV", dirs,
                "Copy number profiles for each sample, one tab per CNV caller.")
        }

    QUARTO_SECTION_CNV(
        ch_cnv_section_inputs
    )

    ch_sections = ch_sections.mix(QUARTO_SECTION_CNV.out.quarto_section)
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SOFTWARE VERSIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
    // Collect versions
    ch_versions = ch_versions
        .mix(QC.out.versions)
        .mix(MAPPING.out.versions)
        .mix(CNV_CHECK.out.versions)
        .mix(SNP_CHECK.out.versions)
        .mix(QUARTO_SECTION_CNV.out.versions)
    if (params.karyotype) {
        ch_versions = ch_versions.mix(KARYOTYPE.out.versions)
    }
    if (biasTools) {
        ch_versions = ch_versions.mix(BIAS_ANNOTATION.out.versions)
    }

    ch_samples = QC.out.reads
    .map { meta, _reads ->
        def meta_reduced = file(params.outdir).name
        tuple(id: meta_reduced)
    }
    .unique()

    // Extract all versions into a single channel of values
    versions = softwareVersionsToYAML(ch_versions)
    // Collapse the channel of versions into a single value
    versions = versions.collect().map { it.join('\n\n') }
    versions = ch_samples
        .combine(versions)

    // Give it an ID of versions
    versions = versions
        .map {
            versions_out ->
            def section = "Versions"
            def process = "versions"

            [versions_out[0], versions_out[1]] + [section, process]
            }

    QUARTO_TEXT(
        versions
        )

    ch_section_description = channel.of("Software Versions")

    ch_section_inputs = QUARTO_TEXT.out.quarto_text
        .combine(ch_section_description)

    QUARTO_SECTION(
        ch_section_inputs
    )
    // Add the versions to the channel of sections for every report

    ch_sections = ch_sections.mix(QUARTO_SECTION.out.quarto_section)


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    REPORT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

    ch_template = channel.fromPath(params.report_template)
    ch_subtitle = channel.of('wgs_variants_analysis workflow results report')
    ch_title    = channel.of('MPGI CNV Analysis')

    //Fix sections order in final report
    def sectionOrder = [
        'Reads_QC',
        'Mapping_QC',
        'CNV',
        'SV',
        'chrY_Validation',
        'Karyotype',
        'Software Versions'
    ]

    ch_report_sections = ch_sections
        .groupTuple()
        .map { meta, sections, filePaths, reports ->
            def zipped = [sections, filePaths, reports].transpose()
            zipped = zipped.sort(false) { a, b ->
                def ia = sectionOrder.indexOf(a[0])
                def ib = sectionOrder.indexOf(b[0])
                if (ia < 0) ia = sectionOrder.size()
                if (ib < 0) ib = sectionOrder.size()
                ia <=> ib
            }

            def sortedSections  = zipped.collect { it[0] }
            def sortedFilePaths = zipped.collect { it[1] }
            def sortedReports   = zipped.collect { it[2] }

            [meta, sortedSections, sortedFilePaths, sortedReports]
        }
        .combine(ch_title)
        .combine(ch_subtitle)
        .combine(ch_template)

    QUARTO_REPORT(
        ch_report_sections
    )

    ch_report = QUARTO_REPORT.out.report



    emit:
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
