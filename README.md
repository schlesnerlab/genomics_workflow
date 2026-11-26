# genomics_workflow

[![Snakemake](https://img.shields.io/badge/snakemake-7.32.4-blue.svg?style=flat-square)](https://snakemake.readthedocs.io)
[![Workflow dry-run](https://github.com/schlesnerlab/genomics_workflow/actions/workflows/dryrun.yml/badge.svg)](https://github.com/schlesnerlab/genomics_workflow/actions/workflows/dryrun.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg?style=flat-square)](LICENSE)

Snakemake workflow for comparing germline variants between a **case cohort and a control cohort**
of whole-genome sequencing (WGS) data, aimed at rare-disease cohorts. Starting from aligned reads,
it calls

- single-nucleotide variants and short indels (DeepVariant + GLnexus, and GATK HaplotypeCaller),
- copy-number variants (GATK gCNV ∩ Delly),
- structural variants (GRIDSS ∩ Delly),
- short tandem repeats (ExpansionHunter at catalogue loci, ExpansionHunter Denovo genome-wide),
- mitochondrial variants and haplogroups (GATK Mutect2, haplocheck, HaploGrep 3),

and then tests each variant class for differences between cases and controls: single-variant and
gene-burden association with REGENIE, case/control and case-only analyses of CNVs and SVs, STR
expansion analyses, mtDNA variant enrichment and runs of homozygosity (ROH).

The workflow was developed for the author's PhD thesis (unpublished), which describes the methods
in detail. Software versions follow the thesis (Supplementary Table S1).

---

## Contents

- [Overview](#overview)
- [Requirements](#requirements)
- [Reference data](#reference-data)
- [Input data](#input-data)
- [Configuration](#configuration)
- [Running the workflow](#running-the-workflow)
- [Outputs](#outputs)
- [Testing](#testing)
- [Repository layout](#repository-layout)
- [Known limitations](#known-limitations)
- [License and citation](#license-and-citation)

## Overview

The workflow has two stages. Stage 1 is run once per cohort; stage 2 compares the two cohorts.

```mermaid
flowchart LR
    S1[nf-core/sarek<br>cases] --> M1[snakefile_main<br>case_or_control: case]
    S2[nf-core/sarek<br>controls] --> M2[snakefile_main<br>case_or_control: control]
    M1 & M2 --> A1[snakefile_snps<br>SNVs/indels, burden, ROH]
    M1 & M2 --> A2[snakefile_cnv_analysis]
    M1 & M2 --> A3[snakefile_sv_analysis]
    M1 & M2 --> A4[snakefile_str_analysis]
    M1 & M2 --> A5[snakefile_mt]
```

| Entry point | Config | What it does |
|---|---|---|
| `snakefile_main` | `scripts/config_main.yaml` | Stage 1: variant calling of all classes for one cohort; sample relatedness (VCFtools `--relatedness2`); variants in ncRNA genes |
| `snakefile_snps` | `scripts/config_snp.yaml` | Joint genotyping of both cohorts (GLnexus), QC, PCA, REGENIE single-variant and gene-burden tests (five DeepRVAT-based masks), optional ROH analysis |
| `snakefile_cnv_analysis` | `scripts/config_cnv.yaml` | CNV case-only analysis (strata A1–A4) and optional case/control test |
| `snakefile_sv_analysis` | `scripts/config_sv.yaml` | Same for SVs |
| `snakefile_str_analysis` | `scripts/config_str.yaml` | ExpansionHunter genotypes (allele-length tests) and ExpansionHunter Denovo outlier and case/control analyses (locus and motif level) |
| `snakefile_mt` | `scripts/config_mt.yaml` | mtDNA variant enrichment; haplogroup enrichment as an additional target |

Alignment is not part of the workflow: the input is the output of
[nf-core/sarek](https://nf-co.re/sarek) (version 3.2.3 in the thesis), run separately for cases and controls.

## Requirements

- Linux with SLURM (a Snakemake SLURM profile is included) and Singularity/Apptainer (1.3.6)
- Conda/Miniconda (23.3.1) and Snakemake 7.32.4 with Python 3.10, e.g.
  `mamba create -n snakemake -c conda-forge -c bioconda python=3.10 snakemake=7.32.4 pulp=2.7.0`
  (Snakemake 7.32 does not work with pulp ≥ 2.8)
- Python 3 on the host (`scripts/change_gridss_columns.py` runs without a container)

### Singularity images

Rules that run a container expect the image in `container/`, named exactly as below.

| Image | Tool | Version |
|---|---|---|
| `bcftools.sif` | bcftools (incl. bgzip/tabix) | 1.17 |
| `bedtools.sif` | BEDTools | 2.30.0 |
| `deepvariant.sif` | DeepVariant (`/opt/deepvariant/bin/run_deepvariant`) | 1.6.0 |
| `delly.sif` | Delly | 1.1.8 |
| `expansion-hunter.sif` | ExpansionHunter | 5.0.0 |
| `expansion-hunter-denovo_0.9.0.sif` | ExpansionHunter Denovo, release unpacked to `/opt/ExpansionHunterDenovo-v0.9.0-linux_x86_64/` (binary in `build/`, `casecontrol.py`/`outlier.py` in `scripts/`) | 0.9.0 |
| `gatk.sif` | GATK | 4.4.0.0 |
| `glnexus.sif` | GLnexus (`/usr/local/bin/glnexus_cli`) | 1.4.1 |
| `gridss.sif` | GRIDSS | 2.13.2 |
| `regenie.sif` | REGENIE | 3.4.1 |
| `samtools.sif` | samtools | 1.17 |
| `vcftools.sif` | VCFtools | 0.1.16 |

For example: `singularity pull container/deepvariant.sif docker://google/deepvariant:1.6.0`,
`singularity pull container/gatk.sif docker://broadinstitute/gatk:4.4.0.0`,
`singularity pull container/glnexus.sif docker://ghcr.io/dnanexus-rnd/glnexus:v1.4.1`.
The other tools are available from [BioContainers](https://biocontainers.pro).

### Other executables

| What | Where | Used by |
|---|---|---|
| PLINK 2 (2.00a5.11LM) | `scripts/plink2` | `snakefile_snps` (PCA, REGENIE input) |
| Picard (`picard.jar`) | `scripts/picard.jar` | `snakefile_main`, `gather_gvcfs` (SortVcf) |
| PLINK 1.9 | `plink` in `scripts/config_snp.yaml` | ROH (`--homozyg` is not available in PLINK 2) |
| HaploGrep 3 (3.3.2) with PhyloTree 17.2 | `path_to_haplogrep`, `phylogenetic_tree` in `scripts/config_main.yaml` | mtDNA haplogroups |
| [DeepRVAT](https://github.com/PMBio/deeprvat) (0.1.0) | cloned into `deeprvat/`, with its conda environments `deeprvat_preprocess` and `deeprvat_annotations` and the annotation resources (VEP 109 cache and plugins, CADD, SpliceAI, PrimateAI, AbSplice) | burden-test annotations in `snakefile_snps` |

The DeepRVAT config files are templates in `scripts/deeprvat_regenie/config/`. Replace the
`<REPO_ROOT>` and `<PATH_TO_..._DATA>` placeholders with absolute paths: the DeepRVAT rules change
into `deeprvat/` before running, so relative paths do not work there.

### Conda environments

All Python/R steps run in conda environments defined in `scripts/conda_*.yaml` (versions pinned
to the thesis). Snakemake creates them on first use with `--use-conda`, which the included
profile sets.

## Reference data

All coordinates are GRCh38. Paths in `scripts/config_main.yaml` from `ref_fasta` to
`rna_central_bed` are relative to `ref_dir_gatk`; the default sub-paths follow the
[nf-core iGenomes](https://nf-co.re/docs/usage/reference_genomes) GATK GRCh38 layout.

| Config key(s) | Content |
|---|---|
| `ref_fasta`, `ref_dict`, `intervals_list`, `intervals_bed`, `dbsnp_dir`, `snps_*`, `indel_*` | GATK resource bundle (reference, calling regions, dbSNP 146, HapMap 3.3, Omni 2.5, 1000G phase 1 SNPs, Mills and 1000G gold-standard indels, known indels) |
| `intervals_list_dir`, `number_of_interval_lists` | One interval list per calling region for GenomicsDBImport, numbered from `0.interval_list`. Create them by running `scripts/create_genomicsDB_intervallists.sh` in that folder (it reads `wgs_calling_regions.hg38.interval_list`); set `number_of_interval_lists` to the number of files written |
| `par_bed` | Pseudo-autosomal regions (BED) |
| `gridss_ref_fasta` | A separate copy of the reference FASTA for GRIDSS, which writes its own index files next to it |
| `gridss_blacklist` | ENCODE unified GRCh38 blacklist (ENCFF356LFX) |
| `rna_central_bed` | [RNAcentral](https://rnacentral.org) genome coordinates (BED) |
| `cpp_table` | Contig-ploidy priors for GATK `DetermineGermlineContigPloidy` |
| `mappability_map` | Delly GRCh38 mappability map (provided by the Delly authors) |
| `variant_catalog` | ExpansionHunter variant catalogue (Illumina genome-wide STR catalogue) |
| `genes` / `genes_bed` → `references/genes.bed` | GENCODE v45 gene coordinates, see below |

Files used by the analysis stage (defaults in `references/`, configurable in the respective config):

| File | Content | Used by |
|---|---|---|
| `references/genes.bed` | GENCODE v45 genes | all |
| `gnomad.v4.0.constraint_metrics.tsv` | gnomAD v4.0 gene constraint (lof oe, pLI, lof z) | CNV, SV, STR |
| `constraint_z_genome_1kb.qc.download.txt.gz` | gnomAD genomic constraint z-scores per 1 kb | CNV, SV |
| `gnomad.genomes.r3.0.1.coverage.summary.tsv.bgz` | gnomAD v3.0.1 genome coverage summary | CNV, SV |
| `GRCh38_PAR.bed` | Pseudo-autosomal regions | CNV, SV |
| `hg38.fa`, `hg38.fa.fai` | Reference FASTA and index | STR |
| `references/str_reference_locus.tsv` (included) | Reference repeat counts per ExpansionHunter catalogue locus | STR |
| `references/mask_file_*.txt` (included) | REGENIE mask definitions for the five burden masks | SNVs |

`references/genes.bed` (chromosome, 0-based start, end, gene name of every GENCODE v45 gene) is
created from the GENCODE annotation with:

```bash
zcat gencode.v45.annotation.gtf.gz \
  | awk -F'\t' 'BEGIN{OFS="\t"} $3=="gene" { match($9, /gene_name "[^"]+"/); print $1, $4-1, $5, substr($9, RSTART+11, RLENGTH-12) }' \
  > references/genes.bed
```

## Input data

**Aligned reads.** Run nf-core/sarek separately for each cohort with `--outdir results_case` and
`--outdir results_control` inside the working directory (`absolute_path_to_workdir`). The
workflow reads

- `results_<cohort>/preprocessing/recalibrated/<sample>/<sample>.recal.cram` (variant calling) and
- `results_<cohort>/preprocessing/markduplicates/<sample>/<sample>.md.cram` (mtDNA calling).

Other locations can be set with `folder_for_recalibrated` / `folder_for_marked_duplicates`;
BAM input with `alignment_format: "bam"`. Use the same ID in the `patient` and `sample`
columns of the sarek samplesheet and do not use underscores in IDs: the workflow matches the
read-group sample name `<patient>_<sample>` against the sample ID.

**Sample list** (`sample_file`): one sample ID per line, one file per cohort.

**Family file** (`family_file_cases`): tab-separated `SampleID<TAB>FamilyID`, no header, cases
only. Samples that are not listed count as singletons. Related cases are collapsed to one
representative per family in the analyses.

**Samples to exclude** (`samples_to_exclude`, in every stage 2 config): one sample ID per line
(may be empty); these samples are left out of all case/control analyses. In the thesis, the list
contained case libraries with marked GC bias and cases carrying known pathogenic variants or a
C9orf72 repeat expansion. The GC-bias score
(fraction of 20–70 % GC bins with |log2(observed/expected)| > 0.5 in deepTools
`computeGCBias`) is computed with `scripts/compute_gc_bias_score.py`; a library was flagged if its
score exceeded the mean score of the reference controls. Controls were not filtered.

## Configuration

Edit before the first run:

- `scripts/config_main.yaml`: working directory, sample file, reference paths, external tools
- `scripts/config_snp.yaml`, `config_cnv.yaml`, `config_sv.yaml`, `config_str.yaml`,
  `config_mt.yaml`: inputs (defaults point to the stage 1 outputs), reference files, family file,
  exclusion list and thresholds
- `scripts/snakemake_profile_cookiecutter/config.yaml`: SLURM settings. Partition names (`epyc`,
  `epyc-mem`, `gpu`) are those of the cluster the thesis was run on; `high_memory_queue` and
  `gpu_queue` in the configs must match partitions of your cluster

Thresholds that differed between the thesis cohorts:

| Setting | German fALS/FTD | Egyptian ALS |
|---|---|---|
| CNV/SV `n_non_reference_min` (minimum number of carriers among cases) | 5 (fALS), 3 (FTD) | 3 |
| STR `min_aff` / `max_ctrl` (outliers need more than `min_aff` cases and at most `max_ctrl` controls) | 3 / 3 | 2 / 2 |

To run only some of the variant classes in stage 1, remove the corresponding targets from
`rule all` in `snakefile_main`.

## Running the workflow

All commands are run from the repository root. Bind every folder outside the repository
(references, sarek output, …) into the containers with `--singularity-args`.

```bash
PROFILE=scripts/snakemake_profile_cookiecutter
BIND="--singularity-args '-B $(pwd) -B /path/to/references'"

# Stage 1: variant calling, once per cohort
snakemake -s snakefile_main --profile $PROFILE $BIND --config case_or_control=case    sample_file=cases.txt
snakemake -s snakefile_main --profile $PROFILE $BIND --config case_or_control=control sample_file=controls.txt

# Stage 2: case/control analyses
snakemake -s snakefile_snps         --profile $PROFILE $BIND
snakemake -s snakefile_cnv_analysis --profile $PROFILE $BIND
snakemake -s snakefile_sv_analysis  --profile $PROFILE $BIND
snakemake -s snakefile_str_analysis --profile $PROFILE $BIND
snakemake -s snakefile_mt           --profile $PROFILE $BIND
```

Add `-n` for a dry run. Additional targets:

| Target | Command |
|---|---|
| Runs of homozygosity | `snakemake -s snakefile_snps results/roh/roh_results.tsv …` |
| CNV/SV case/control test (Mann–Whitney U) | `snakemake -s snakefile_cnv_analysis case_control …` (same for SV) |
| Regional analysis (subset of the genome) | `regional_analysis: "yes"` in `config_main.yaml`, with a BED file or a gene list |

## Outputs

**Stage 1**, per cohort in `results_<cohort>/`:

| Path | Content |
|---|---|
| `variant_calling/SNP/deepvariant/<sample>.deepvariant.g.vcf.gz` | Per-sample gVCFs (input of `snakefile_snps`) |
| `variant_calling/SNP/deepvariant/cohort.SNP_QC_norm.vcf.gz` | Cohort SNVs/indels, normalised and QC-filtered |
| `variant_calling/SNP/haplotypecaller/genotype_gvcf/` | GATK HaplotypeCaller calls (VQSR) |
| `variant_calling/CNV/CNV_germline.vcf.gz` | CNVs called by both GATK gCNV and Delly |
| `variant_calling/SV/SV_germline.vcf.gz` | SVs called by both GRIDSS (QUAL > 500) and Delly |
| `variant_calling/merged_STR.vcf.gz`, `variant_calling/STR/denovo/` | ExpansionHunter genotypes; ExpansionHunter Denovo profiles |
| `variant_calling/MT_analysis/` | `merged.vcf.gz` (mtDNA variants), `haplogrep3`, `haplocheck.txt`, `haplocheck_contaminated_samples.txt` (> 3 % contamination) |
| `relatedness.relatedness2` | Pairwise relatedness (VCFtools) |
| `ncRNA/` | Variants of each class overlapping RNAcentral ncRNA genes |

**Stage 2**, in `results/`:

| Path | Content |
|---|---|
| `snp/snp_Case.regenie` | REGENIE single-variant results |
| `snp/snp_gene_<mask>_Case.regenie` | Gene-burden results per mask (`plof`, `mis_soft`, `mis_hard`, `spl_soft`, `spl_hard`) at AF thresholds 5 %, 10 % and singletons |
| `roh/roh_results.tsv` | ROH case/control results per SNV (optional target) |
| `cnv/results_only_cases_A1_gene.tsv` | Case-only CNVs: autosomal, within a gene ±100 kb |
| `cnv/results_only_cases_A2_chrX_gene.tsv` | Case-only CNVs: chromosome X, within a gene ±100 kb |
| `cnv/results_only_cases_A3_chrY_gene.tsv` | Case-only CNVs: chromosome Y, within a gene ±100 kb (not evaluated in the thesis) |
| `cnv/results_only_cases_A4_no_gene.tsv` | Case-only CNVs: autosomal, intergenic |
| `cnv/cnvs_significant_gc*.txt` | Case/control test (optional target) |
| `sv/` | Same files for SVs |
| `str/str_out_{min,max,p}.tsv`, `str/only_cases.tsv` | ExpansionHunter allele-length tests |
| `str_denovo/{outliers,case_control}{,_motif}.tsv` | ExpansionHunter Denovo results, annotated |
| `mt_analysis/variant_enrichment.tsv` | mtDNA variant enrichment; excluded samples in `mt_excluded_samples.txt` |

## Testing

```bash
bash .test/run_dryrun.sh
```

dry-runs every entry point, including the additional targets, against empty placeholder files
created in `.test/data/`. This checks that all Snakefiles parse and that every rule graph
resolves; no tool is run. It runs in GitHub Actions on every push.

## Repository layout

```
├── snakefile_main               stage 1: variant calling per cohort
├── snakefile_snps               stage 2: SNVs/indels, burden tests, ROH
├── snakefile_cnv_analysis       stage 2: CNVs
├── snakefile_sv_analysis        stage 2: SVs
├── snakefile_str_analysis       stage 2: STRs
├── snakefile_mt                 stage 2: mtDNA
├── scripts/
│   ├── snakefile_*              rules included by snakefile_main
│   ├── config_*.yaml            configuration
│   ├── conda_*.yaml             conda environments
│   ├── *.py, *.sh               analysis scripts called by the rules
│   ├── deeprvat_regenie/config/ DeepRVAT config templates
│   └── snakemake_profile_cookiecutter/   SLURM profile
├── references/                  mask definitions, STR reference table (other reference files go here)
├── container/                   Singularity images (not tracked)
├── thesis_analyses/             scripts for thesis figures and tables, not part of the workflow
└── .test/                       dry-run test
```

The scripts in `thesis_analyses/` produced figures and tables of the thesis from the workflow
outputs; see [`thesis_analyses/README.md`](thesis_analyses/README.md).

## Known limitations

- GRCh38 and WGS only. Comments in `scripts/snakefile_cnv` and `scripts/snakefile_snp_indel` list
  what to change for exome data.
- The haplogroup enrichment target of `snakefile_mt` (`haplogroup_output`) is not part of the
  default targets: `scripts/MT_haplogroup_enrichment.py` reads its input as comma-separated,
  while HaploGrep 3 writes tab-separated files.

## License and citation

MIT, see [LICENSE](LICENSE). Citation metadata is in [CITATION.cff](CITATION.cff).
