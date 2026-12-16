// Import modules
include { getGenomeName } from '../utils_nfcore_cnvanalysis_pipeline'   // genome build from the reference file name
include { MINIMAP2_ALIGN         } from '../../../modules/local/minimap2/main.nf'         // minimap2 alignment
include { SAMTOOLS_TOBAM         } from '../../../modules/local/samtools/main.nf'         // Convert SAM to BAM
include { SAMTOOLS_SORT          } from '../../../modules/local/samtools/main.nf'         // Sort BAM
include { SAMTOOLS_INDEX         } from '../../../modules/local/samtools/main.nf'         // Index BAM
include { CRAMINO_STATS          } from '../../../modules/local/cramino/main.nf'          // Coverage stats
include { QUARTO_TABLE_COLNAMES as QUARTO_TABLE1           } from '../../../modules/local/quarto/main.nf'
include { QUARTO_SECTION         } from '../../../modules/local/quarto/main.nf'
include { QUARTO_TEXT as QUARTO_TEXT_QC_WARNING } from '../../../modules/local/quarto/main.nf'   // sample-quality warnings (Mapping_QC)
include { QC_GC_BIAS             } from '../../../modules/local/qc_gc_bias/main.nf'      // library GC bias

// Define the main workflow
workflow MAPPING {
    take:
    ch_samplesheet

    main:
    ch_versions = Channel.empty() // For collecting version info

    // Align reads to reference genome
    MINIMAP2_ALIGN (ch_samplesheet)
    
    // Convert SAM to BAM
    SAMTOOLS_TOBAM(MINIMAP2_ALIGN.out.sam)

    // Sort and index BAM
    SAMTOOLS_SORT(SAMTOOLS_TOBAM.out.bamfile)
    SAMTOOLS_INDEX(SAMTOOLS_SORT.out.sortedbam)

    // Compute coverage stats
    CRAMINO_STATS(SAMTOOLS_INDEX.out.bamfile_index)


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    TABLE INPUT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

    // Get only necessary lines from cramino summary

    def desired_stats = [
    'Number of alignments',
    '% from total alignments',
    'Yield [Gb]',
    'Mean coverage',
    'N50',
    'Mean length',
    'Mean identity'
    ]

    ch_cramino_parsed = CRAMINO_STATS.out.stats
        .map { meta, table ->
            def stats = table.readLines()
                .findAll { it.contains('\t') }
                .collectEntries { line ->
                    def parts = line.split('\t', 2)
                    [(parts[0]): parts[1]]
                }
            tuple(meta, stats)
        }

    ch_mean_coverage = ch_cramino_parsed
        .map { meta, stats -> tuple(meta, stats['Mean coverage'] ?: 'NA') }

    ch_cramino_summary = ch_cramino_parsed
        .join (ch_samplesheet)
        .map { meta, stats, fastqfiles, ref ->
            def project = file(params.outdir).name
            def refname = getGenomeName(ref)
            tuple(project, meta.id, refname, stats)
        }
        .collectFile(sort: true) { project, sample, refname, stats ->
            def row = ([sample] + [refname] + desired_stats.collect { stats[it] ?: 'NA' }).join('\t')
            return [ "${project}_mapping_stats.tsv", "${row}\n" ]
        }

    ch_quarto_table = ch_cramino_summary
        .map { table ->
            def meta_project = table.name.replace('_mapping_stats.tsv', '')
            tuple(id: meta_project, table)
        }
        .map { meta, table ->
            def caption   = "Summary mapping stats for ${meta.id} on BAM files (no filtering)"
            def col_names = "Sample, Ref, # Alignments, % from total alignments, Yield [Gb], Mean Coverage, N50, Mean length, Mean identity"
            def section   = "Mapping_QC"
            def process   = "mapping-qc-${meta.id}"
            tuple(meta, table, caption, col_names, section, process)
        }
    

    QUARTO_TABLE1(
        ch_quarto_table
        )

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SAMPLE-QUALITY WARNINGS (short reads, GC bias), shown under the mapping table
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

    // GC bias: depth of the 10% most GC-rich / GC-poor 1 Mb autosome windows relative to the median depth
    ch_in_gc_bias = SAMTOOLS_INDEX.out.bamfile_index
        .join(ch_samplesheet)
        .map { meta, bam, bai, fastqfiles, ref ->
            tuple(meta, bam, bai, file(ref), file("${ref}.fai", checkIfExists: true))
        }

    QC_GC_BIAS (ch_in_gc_bias, params.qdnaseq_binsize*1000)  // window size in bp (default 1 Mb)

    // Warnings per sample: cramino N50 below --qc_min_read_n50, GC-rich or GC-poor depth off by more than --qc_max_gc_bias
    // tuple(sample id, warning texts, short labels) for every sample (empty lists without warning)
    ch_qc_all = ch_cramino_parsed
        .join(QC_GC_BIAS.out.gc_bias)
        .map { meta, stats, gc_file ->
            def warnings = []
            def labels   = []

            def n50 = stats['N50']?.toString()?.replaceAll(/[^\d.]/, '')
            if (n50 && (n50 as Double) < params.qc_min_read_n50) {
                warnings << String.format(Locale.ROOT, "short reads: N50 %,d bp (< %,d bp)", (n50 as Double) as Long, params.qc_min_read_n50 as Long)
                labels   << 'short reads'
            }

            def gc = gc_file.readLines()
            if (gc.size() > 1) {
                def f    = gc[1].split('\t')
                def rich = f[2] == 'NA' ? null : (f[2] as Double)
                def poor = f[3] == 'NA' ? null : (f[3] as Double)
                def max  = params.qc_max_gc_bias as Double
                if ((rich != null && Math.abs(rich - 1) > max) || (poor != null && Math.abs(poor - 1) > max)) {
                    warnings << String.format(Locale.ROOT,
                        "GC bias: the 10%% most GC-rich windows are at %.2fx and the 10%% most GC-poor at %.2fx the median depth (limit 1 ± %.2f)",
                        rich, poor, max)
                    labels << 'GC bias'
                }
            }
            tuple(meta.id, warnings, labels)
        }

    // Samples with a warning only
    ch_qc_warnings = ch_qc_all
        .filter { id, warnings, labels -> warnings }
        .map { id, warnings, labels -> tuple(id, warnings) }

    // One callout for the project, samples sorted by ID (nothing when no sample has a warning)
    ch_qc_warning_text = ch_qc_warnings
        .toSortedList { a, b -> a[0] <=> b[0] }
        .filter { samples -> samples }
        .map { samples ->
            def text = "::: {.callout-warning title=\"Sample quality warnings\"}\n" +
                samples.collect { id, warnings -> "- **${id}**: " + warnings.join('; ') }.join('\n') +
                "\n\nShort or GC-biased libraries give uneven depth: their CNV calls near chromosome ends (see **Near end** in the Bias annotation tab) " +
                "and on GC-rich chromosomes (16, 17, 19, 20, 22) may be technical. With --bias_annotation, their QDNAseq calls near a chromosome end are flagged **possible bias** instead of low bias risk.\n:::\n"
            tuple([id: file(params.outdir).name], text, "Mapping_QC", "qc-warnings")
        }

    QUARTO_TEXT_QC_WARNING (ch_qc_warning_text)

    // Mapping table first, then the warnings (folders sorted by name: ...mapping-qc... < ...qc-warnings...)
    ch_section_inputs = QUARTO_TABLE1.out.quarto_table
        .mix(QUARTO_TEXT_QC_WARNING.out.quarto_text)


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    QUARTO_SECTION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

    ch_section_description = channel.of("Summary Statistics for BAM files")

    ch_section_inputs = ch_section_inputs
        .groupTuple()
        .map { id, section, filePaths ->
            [id, section[0], filePaths.sort { f -> f.name }]
        }.combine(ch_section_description)

    QUARTO_SECTION(
        ch_section_inputs
    )

    ch_section = QUARTO_SECTION.out.quarto_section

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    COLLECT VERSIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

    // Collect versions from all modules
    ch_versions = MINIMAP2_ALIGN.out.versions
        .mix(SAMTOOLS_TOBAM.out.versions)
        .mix(SAMTOOLS_SORT.out.versions)
        .mix(SAMTOOLS_INDEX.out.versions)
        .mix(CRAMINO_STATS.out.versions)
        .mix(QC_GC_BIAS.out.versions)
        .mix(QUARTO_TABLE1.out.versions)
        .mix(QUARTO_SECTION.out.versions)

    emit:
    bam      = SAMTOOLS_INDEX.out.bamfile_index       // Final sorted BAM with index
    coverage = CRAMINO_STATS.out.stats                // Coverage stats
    mean_cov = ch_mean_coverage                       // Mean coverage for each sample
    qc_warnings = ch_qc_all.map { id, warnings, labels -> tuple(id, labels) }   // tuple(sample id, ['short reads', 'GC bias'] or []) for every sample
    section  = QUARTO_SECTION.out.quarto_section      // Quarto section for mapping stats
    versions = ch_versions                            // All tool versions

}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/