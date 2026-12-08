# wgs_variants_analysis (cnvanalysis): development branch

> [!WARNING]
> This is the **`dev`** branch. It contains features that are still being tested: Delly and ichorCNA CNV calling, the tabbed CNV report section, NASVAR CNV plots and NASVAR warnings. Outputs and parameters may change without notice. For production runs, use the [`master`](https://github.com/chusj-pigu/wgs_variants_analysis/tree/master) branch.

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
| 2. Mapping | minimap2 (`-ax lr:hq`), samtools sort/index, cramino | `Mapping_QC` |
| 3. CNV calling | QDNAseq; Delly `cnv`, then bcftools query and figeno pan-genome plot; HMMcopy `readCounter`, then ichorCNA (hg38/hg19 only) | `CNV` (QDNAseq, Delly and ichorCNA tabs) |
| 4. SV calling | Sniffles | – |
| 5. chrY validation *(with `--karyotype`)* | samtools split on the MSY locus, mosdepth | `chrY_Validation` |
| 6. Karyotype *(with `--karyotype`)* | NASVAR coverage and karyotype | `Karyotype`, plus the NASVAR tab in `CNV` |
| 7. Report | Quarto | – |

### CNV section of the report

The `CNV` section has **one tab per CNV caller**. Within each tab, samples are always in the same order, sorted by sample ID.

- **QDNAseq**: normalised read-count profiles. Window = `--qdnaseq_binsize` kb.
- **Delly**: genome-wide read-depth copy number plotted with figeno. Gains are shown in red and losses in blue. Window = `--delly_bin_size`, shown in kb.
- **ichorCNA** (hg38/hg19 samples only): genome-wide copy number of the selected solution, with ichorCNA's colours. Neutral bins are **blue** (unlike Delly), gains dark red, amplifications red, losses dark/light green. The "Tumor Fraction" above the plot is the estimated fraction of cells carrying the changes. Window = `--ichor_bin_size`, shown in kb.
- **NASVAR** (only with `--karyotype`): NASVAR CNV plots. Any warning NASVAR reports, such as high within-segment spread, is shown in a callout above that sample's plot. The same warning also appears in the `NASVAR warnings` column of the `Karyotype` table.

> [!IMPORTANT]
> Only **arm-level** CNV events should be considered for interpretation. **Focal** CNV events are not reliable.

## Usage

### Samplesheet

Pass a CSV file with `--input`. Each row is one sample (or one run of a sample: rows that share a `sample` name are merged).

```csv
sample,path_to_fastq,ref,karyotype_ref,karyotype_repeats,karyotype_config,karyotype_cov_cutoff
Sample1,/path/to/fastq/dir,/path/to/refs/hg38.fa,/path/to/refs/hg38.json,/path/to/refs/repeat_hg38.bed,/path/to/refs/nasvar_config.json,1
```

| Column | Required | Description |
| --- | --- | --- |
| `sample` | yes | Sample ID, with no spaces. Used to sort samples in the report. |
| `path_to_fastq` | yes | **Directory** containing the sample's `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz` files. |
| `ref` | yes | Reference FASTA. A `.fai` index must exist next to it. The genome name (`hg38`, `hg19`, `mm10`…) is the file name up to the first `.` or `_`: `hg38.fa`, `hg38_noalt.fa` and `hg38.analysisSet.fa` all give `hg38`. |
| `karyotype_ref` | with `--karyotype` | NASVAR reference (`.json`). |
| `karyotype_repeats` | with `--karyotype` | NASVAR repeats (`.bed`). |
| `karyotype_config` | with `--karyotype` | NASVAR config (`.json`). |
| `karyotype_cov_cutoff` | no | Mean coverage below which the sample is shown as `low_coverage(<cutoff)` in the Karyotype table (NASVAR still runs). Minimum `0.1`. If the column is missing or the cell is empty, `1.0` is used. Ignored when `--karyotype_cov_cutoff` is set on the command line. |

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
| `--mapping_small` | `true` | Request a shorter time allocation for mapping (small datasets). |
| `--msy_locus` | `assets/msy_locus.bed` | MSY region used for chrY validation. |
| `--report_template` | `assets/templates/report_template.qmd` | Quarto template for the report. |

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
├── reports/                    final HTML report, plus seqkit/ and cramino/ stats
└── variants/
    ├── qdnaseq/                QDNAseq calls and plots
    ├── delly/                  Delly BCF, coverage, stats and CNV segments
    ├── ichorcna/               HMMcopy read counts (.wig), ichorCNA results and plots
    ├── sniffles/               Sniffles SV calls
    ├── ychr_validation/        chrY BAM and mosdepth output   (--karyotype)
    └── nasvar/                 NASVAR coverage and karyotype  (--karyotype)
```

Report sections, in order: `Reads_QC`, `Mapping_QC`, `CNV`, `chrY_Validation`, `Karyotype`, `Software Versions`.

## Credits

Written by [msagniez](https://github.com/msagniez) ([chusj-pigu](https://github.com/chusj-pigu)), based on the nf-core template. Third-party tools are listed in [CITATIONS.md](CITATIONS.md).
