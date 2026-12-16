# wgs_variants_analysis (cnvanalysis): development branch

> [!WARNING]
> This is the **`dev`** branch. It contains features that are still being tested: Delly and ichorCNA CNV calling, the tabbed CNV report section, NASVAR CNV plots, NASVAR warnings and the CNV bias annotation. Outputs and parameters may change without notice. For production runs, use the [`master`](https://github.com/chusj-pigu/wgs_variants_analysis/tree/master) branch.

A Nextflow (DSL2) pipeline for low-pass whole-genome sequencing from long reads. It takes FastQ files and a reference genome, then:

- maps the reads;
- calls copy number variants (CNVs) with **QDNAseq**, **Delly** and **ichorCNA**;
- calls structural variants with **Sniffles**;
- optionally (`--karyotype`), checks chromosome Y coverage and builds a karyotype with **NASVAR**.

All results are gathered into a single HTML report built with **Quarto**.

## Pipeline steps

| Step | Tools | Report section |
| --- | --- | --- |
| 1. Read QC | `cat` (merge FastQ files per sample), SeqKit stats | `Reads_QC` |
| 2. Mapping | minimap2 (`-ax lr:hq`), samtools sort/index, cramino; library GC bias (bedtools) | `Mapping_QC`, with sample-quality warnings |
| 3. CNV calling | QDNAseq; Delly `cnv`, then bcftools query and figeno pan-genome plot; HMMcopy `readCounter`, then ichorCNA (hg38/hg19 only) | `CNV` (QDNAseq, Delly and ichorCNA tabs) |
| 4. SV calling | Sniffles | `SV` *(with `--bias_annotation qdnaseq`)*: SVs of the `low bias risk` and `possible bias` CNV segments |
| 5. chrY validation *(with `--karyotype`)* | samtools split on the MSY locus, mosdepth | `chrY_Validation` |
| 6. Karyotype *(with `--karyotype`)* | NASVAR coverage and karyotype | `Karyotype`, plus the NASVAR tab in `CNV` |
| 7. Bias annotation *(with `--bias_annotation <tools>`)* | bedtools intersect of the selected tools' CNV calls with the `karyotype_repeats` BED | `Bias annotation` tab in `CNV` |
| 8. Report | Quarto | – |

### CNV section of the report

The `CNV` section has **one tab per CNV caller**. Within each tab, samples are always in the same order, sorted by sample ID.

- **QDNAseq**: normalised read-count profiles. Window = `--qdnaseq_binsize` kb.
- **Delly**: genome-wide read-depth copy number plotted with figeno. Gains are shown in red and losses in blue. Window = `--delly_bin_size`, shown in kb.
- **ichorCNA** (hg38/hg19 samples only): genome-wide copy number of the selected solution, with ichorCNA's colours. Neutral bins are **blue** (unlike Delly), gains dark red, amplifications red, losses dark/light green. The "Tumor Fraction" above the plot is the estimated fraction of cells carrying the changes. Window = `--ichor_bin_size`, shown in kb.
- **NASVAR** (only with `--karyotype`): NASVAR CNV plots. Any warning NASVAR reports, such as high within-segment spread, is shown in a callout above that sample's plot. The same warning also appears in the `NASVAR warnings` column of the `Karyotype` table.
- **Bias annotation** (only with `--bias_annotation <tools>`): one table listing every call of at least `--bias_min_size` from the tools listed in `--bias_annotation` only (NASVAR only with `--karyotype`; ichorCNA rows are left out of the report with `--ichorcna false`). Calls are **annotated, not removed**. See [Bias annotation](#bias-annotation).

> [!IMPORTANT]
> Only **arm-level** CNV events should be considered for interpretation. **Focal** CNV events are not reliable.

## Usage

### Samplesheet

Pass a CSV file with `--input`. Each row is one sample (or one run of a sample: rows that share a `sample` name are merged).

```csv
sample,path_to_fastq,ref,karyotype_ref,karyotype_repeats,karyotype_config,karyotype_cov_cutoff,sv_min_support
Sample1,/path/to/fastq/dir,/path/to/refs/hg38.fa,/path/to/refs/hg38.json,/path/to/refs/repeat_hg38.bed,/path/to/refs/nasvar_config.json,1,
```

| Column | Required | Description |
| --- | --- | --- |
| `sample` | yes | Sample ID, with no spaces. Used to sort samples in the report. |
| `path_to_fastq` | yes | **Directory** containing the sample's `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz` files. |
| `ref` | yes | Reference FASTA. A `.fai` index must exist next to it. The genome name (`hg38`, `hg19`, `mm10`…) is the file name up to the first `.` or `_`: `hg38.fa`, `hg38_noalt.fa` and `hg38.analysisSet.fa` all give `hg38`. |
| `karyotype_ref` | with `--karyotype` | NASVAR reference (`.json`). |
| `karyotype_repeats` | with `--karyotype` or `--bias_annotation` | NASVAR repeats (`.bed`). Also the source of the regions used by `--bias_annotation`. It must be on the same genome build as `ref`. |
| `karyotype_config` | with `--karyotype` | NASVAR config (`.json`). |
| `karyotype_cov_cutoff` | no | Mean coverage below which the sample is shown as `low_coverage(<cutoff)` in the Karyotype table (NASVAR still runs). Minimum `0.1`. If the column is missing or the cell is empty, `1.0` is used. Ignored when `--karyotype_cov_cutoff` is set on the command line. |
| `sv_min_support` | no | `SV` section only (`--bias_annotation qdnaseq`): fewest Sniffles supporting reads for an SV to be listed. Minimum `1`. If the column is missing or the cell is empty, half the sample's mean coverage (cramino, `Mapping_QC` table) is used. |

See [assets/samplesheet.csv](assets/samplesheet.csv) for an example.

### Running

Clone with submodules, because the local modules come from [chusj-pigu/wf-modules](https://github.com/chusj-pigu/wf-modules):

```bash
git clone --recurse-submodules -b dev https://github.com/chusj-pigu/wgs_variants_analysis.git
```

```bash
nextflow run wgs_variants_analysis/main.nf \
    -profile drac \
    --input samplesheet.csv \
    --outdir results \
    --karyotype
```

Nextflow ≥ 24.04.2 is required.

### Main parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `--input` | – | Samplesheet (CSV). |
| `--outdir` | `output` | Output directory. Its name is also used as the report ID. |
| `--karyotype` | `false` | Run chrY validation and NASVAR karyotyping. |
| `--karyotype_spread_warning` | config value | Overrides `thresholds.karyotype.spread_warning` in the NASVAR config. |
| `--karyotype_cov_cutoff` | `1.0` | Low-coverage cutoff for the Karyotype table (minimum `0.1`). When set, it **replaces the samplesheet value for all samples**. When not set, each sample uses its samplesheet value, or `1.0` if there is none. |
| `--qdnaseq_binsize` | `1000` | QDNAseq bin size, **in kb**. |
| `--delly_bin_size` | `1000000` | Delly window size and offset (`-i`, `-w`, `-j`), **in bp**. |
| `--ichorcna` | `true` | Show the ichorCNA tab in the report. ichorCNA runs either way; with `false`, its results are only in `variants/ichorcna/`. |
| `--ichor_bin_size` | `1000000` | ichorCNA / HMMcopy window, **in bp**: `10000`, `50000`, `500000` or `1000000`. ichorCNA's panel of normals exists only for `500000` and `1000000`. |
| `--ichorcna_purity` | `0.5` | Starting guess for the fraction of altered cells; ichorCNA estimates the final value. |
| `--ichorcna_min_mapq` | `20` | Minimum mapping quality of reads counted for ichorCNA. |
| `--bias_annotation` | not set | Comma-separated CNV tools whose calls are annotated: `qdnaseq`, `delly`, `ichorcna`, `nasvar` (e.g. `--bias_annotation qdnaseq,nasvar`). Only those tools are annotated and shown in the `Bias annotation` tab. Not set: no annotation. See [Bias annotation](#bias-annotation). |
| `--bias_min_size` | `1000000` | Calls shorter than this, **in bp**, are not annotated. |
| `--bias_near_end` | `5000000` | Calls starting or ending closer than this, **in bp**, to a chromosome end are marked in the `Near end` column. |
| `--bias_sv_min_size` | `10000` | `SV` section: smallest Sniffles deletion, duplication, inversion or insertion, **in bp**, listed for the `low bias risk` and `possible bias` segments. Breakends (BND) are always listed. |
| `--qc_min_read_n50` | `10000` | `Mapping_QC` warning when the read N50 (cramino) is below this, **in bp**. |
| `--qc_max_gc_bias` | `0.10` | `Mapping_QC` warning when the 10% most GC-rich or GC-poor 1 Mb autosome windows are off the median depth by more than this fraction. |
| `--mapping_small` | `true` | Request a shorter time allocation for mapping (small datasets). |
| `--msy_locus` | `assets/msy_locus.bed` | MSY region used for chrY validation. |
| `--report_template` | `assets/templates/report_template.qmd` | Quarto template for the report. |

### Sample-quality warnings

The `Mapping_QC` section shows a warning box listing the samples that have:

- **short reads**: read N50 (cramino) below `--qc_min_read_n50` (default 10 kb);
- **GC bias**: depth of the 10% most GC-rich or the 10% most GC-poor 1 Mb autosome windows more than `--qc_max_gc_bias` (default 10%) away from the median depth. GC content is taken from the reference (`bedtools nuc`) and depth is counted from reads with MAPQ ≥ 20 (`bedtools multicov`). The values for every sample are in `reports/gc_bias/<sample>_gc_bias.tsv` (1.0 = no bias).

Short or GC-biased libraries give uneven depth. Their CNV calls near chromosome ends and on GC-rich chromosomes (16, 17, 19, 20, 22) are more likely to be technical. No box is shown when no sample is flagged.

### Bias annotation

With `--bias_annotation <tools>`, each CNV call of the listed tools is scored for technical bias using the `karyotype_repeats` BED of the samplesheet. Samples with no BED in that column are skipped, with a warning. Only **autosomes** (chr1–22) are annotated: calls and bins on chrX and chrY are left out. The following regions from the BED are used:

| Column | Regions in the BED |
| --- | --- |
| `Seg. dup. %` | segmental duplications: 4-column lines whose name is the duplicated location, e.g. `chrX:156020216` |
| `Cen./sat. %` | centromere models (`GJ…` names) and satellite repeats (`ALR/Alpha`, `HSAT…`, `BSR…`, …) |
| `N gap %` | `N_gap` lines |

Examples: `--bias_annotation qdnaseq` annotates QDNAseq calls only; `--bias_annotation qdnaseq,nasvar` annotates both (NASVAR needs `--karyotype`). Unknown tool names stop the run. `--bias-annotation` is accepted too.

Interspersed repeats (Alu, L1…) and short tandem repeats are ignored. They cover about half of every bin, so they cannot tell bins apart. `Unique %` is the share of the call outside all of these regions.

`Near end (< 5 Mb)` is `yes`, with the distance in Mb, when the call starts or ends closer than `--bias_near_end` (default 5 Mb) to a chromosome end (lengths from the reference `.fai`), and `no` otherwise. These regions are mostly unique sequence, so they would score as `low bias risk`, but depth there is often uneven (GC-rich, hard-to-map sequence near the ends), especially in short or GC-biased libraries. When the sample has a short-reads or GC-bias warning in `Mapping_QC`, such a QDNAseq call is flagged `possible bias` instead (see below). A bin is **unique** when at least 80% of it is unique.

For tools that report a value per bin (Delly copy number, ichorCNA log2 ratio, NASVAR copy number relative to the autosome median), the pipeline compares the mean value of the call's unique bins with the mean of all its bins. The `Flag` column gives the result:

| Flag | Meaning |
| --- | --- |
| `supported` | The unique bins keep at least half of the call's deviation from neutral. |
| `bias-prone` | The deviation comes only from masked bins, or the bins do not show it at all. Check the call with another tool or in the BAM. |
| `not assessable` | The call has no unique bin. |
| `low bias risk` | QDNAseq only. At least 50% of the call is unique. QDNAseq exports only segmented values, so its unique bins cannot be checked. |
| `possible bias (near end; <warnings>)` | QDNAseq only. Would be `low bias risk`, but the call is near a chromosome end (`Near end` = yes) and the sample has a short-reads and/or GC-bias warning in `Mapping_QC` (listed in the flag). Its Sniffles SVs are still listed in the `SV` section, so a real CNV with SV support is not missed. |

NASVAR calls are the arms with a copy number other than 2. Each arm is placed using the centromeres in the NASVAR reference JSON.

#### SV section

For every segment flagged `low bias risk` or `possible bias` (QDNAseq), the `SV` section of the report lists the Sniffles SVs found in that segment. Each segment is widened by one QDNAseq bin on each side, so SVs at its breakpoints are included even when the segment edge is off by a bin.

- **Listed:** Sniffles SVs with FILTER `PASS`, on autosomes, with at least the minimum number of supporting reads (`SUPPORT`). That minimum is the samplesheet `sv_min_support`, or by default half the sample's mean coverage (a heterozygous SV is expected on about half of the reads). The value used for each sample is shown under the section description. If neither is available, SVs are not filtered on support, with a warning. Deletions, duplications, inversions and insertions are included if they are at least `--bias_sv_min_size` long; breakends (BND) are always included.
- **Columns:** the segment (tool, region, call, value) and the SV (ID, type, region, length, mate breakend for BND, supporting reads, VAF).
- **`Distance to segment edge (kb)`:** the distance from the nearest SV breakpoint to the nearest segment edge. An SV with a breakpoint close to an edge supports the copy-number change.
- **Rows** are sorted by sample, segment, then SV position. A segment with no Sniffles call passing these filters still gets one row, with `No Sniffles call` in place of the SV columns.
- **The section is always printed** with `--bias_annotation qdnaseq`. If no segment is flagged `low bias risk` or `possible bias`, it shows a note instead of a table, and the published TSV has only its header.


### Profiles

| Profile | Use |
| --- | --- |
| `drac` | DRAC clusters (SLURM and Apptainer). Retries tasks that time out or hit resource limits, and retries Apptainer start-up failures (exit 255). |
| `narval`, `rorqual` | Cluster-specific DRAC settings. |
| `drac_test`, `test`, `test_full` | Test runs. |

## Outputs

```
<outdir>/
├── reads/                      merged FastQ files
├── alignments/                 sorted and indexed BAM files
├── reports/                    final HTML report, plus seqkit/ and cramino/ stats, and gc_bias/ (GC bias per sample)
└── variants/
    ├── qdnaseq/                QDNAseq calls and plots
    ├── delly/                  Delly BCF, coverage, stats and CNV segments
    ├── ichorcna/               HMMcopy read counts (.wig), ichorCNA results and plots
    ├── sniffles/               Sniffles SV calls
    ├── bias_annotation/        bias annotation, per sample and selected tool plus one table for all samples (--bias_annotation),
    │                           and <outdir name>_low_bias_risk_sv.tsv (Sniffles SVs of the low bias risk and possible bias segments)
    ├── ychr_validation/        chrY BAM and mosdepth output   (--karyotype)
    └── nasvar/                 NASVAR coverage and karyotype  (--karyotype)
```

Report sections, in order: `Reads_QC`, `Mapping_QC`, `CNV`, `SV` (with `--bias_annotation qdnaseq`), `chrY_Validation`, `Karyotype`, `Software Versions`.

## Credits

Written by [msagniez](https://github.com/msagniez) ([chusj-pigu](https://github.com/chusj-pigu)), based on the nf-core template. Third-party tools are listed in [CITATIONS.md](CITATIONS.md).
