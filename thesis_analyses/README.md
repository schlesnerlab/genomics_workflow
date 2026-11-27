# Thesis analyses

The scripts in this folder produce the figures and tables of the thesis from the
outputs of the workflow, together with the sample-level quality control that
precedes the association tests (coverage, GC bias, ancestry, screening for known
disease variants). They are not part of the Snakemake workflow and are run by
hand. Some of them are specific to the three case-control cohorts analysed in the
thesis (German fALS, German FTD, Egyptian ALS); this is noted per script below.

All paths are passed on the command line; `path/to/...` in the examples stands
for your own files. No sample data are included in the repository.

## Thesis figures and tables

| Thesis | Section | Script(s) |
|---|---|---|
| Figure 1 | 2.2.3 | `gc_bias_compute.sh`, `../scripts/compute_gc_bias_score.py`, `plot_cnv_counts_vs_gc_bias.py`, `plot_str_motif_counts_vs_gc_bias.py` (STR locus calls: `plot_str_counts_vs_gc_bias.py`) |
| GC-bias exclusions (Table 4) | 2.2.3 | `flag_gc_biased_samples.py` |
| Figures 2, 3, 6 | 2.2.1 | PCA: rule `plink2_pca` in `../snakefile_snps`; plots and outliers: `PCA.R` |
| Figure 2B | 2.2.1 | `PCA_sensitivity.sh`, then `PCA.R` |
| Figures 4, 5 | 2.2.2 | `mean_coverage_histogram.py` |
| Tables 2, 3, 5 | 2.2.1 | `disease_gene_screening.sh` (gene list `als_ftd_genes.txt` = Table S5), followed by manual review |
| Tables 6, 7; Figures 7, 8 | 2.3.6 | `count_variants.sh`, `variant_count_statistics.py` |
| Figures 9, 11, 13; Tables 8, 10, 12 | 2.3.1 | REGENIE single-variant test in `../snakefile_snps`; plot and lowest-P variants: `manhattan_single_variant.py` |
| Figures 10, 12, 14, S1–S3 | 2.3.1 | REGENIE gene-burden tests in `../snakefile_snps`; BH correction and plots: `gene_burden_BH_correction.py` |
| Tables 9, 11, 13 | 2.3.2 | `../snakefile_cnv_analysis`, `../snakefile_sv_analysis`, followed by manual review |
| mtDNA depth | 2.3.4 | `MT_depth_chrM.sh` |
| ROH | 2.3.5 | `ROH_analysis.sh`, `ROH_fam_adjustment.sh`, `ROH_analysis.ipynb` (workflow version: ROH target of `../snakefile_snps`) |

## Software

- The Python scripts and `../scripts/compute_gc_bias_score.py` run in the
  environment defined by `../scripts/conda_plotting.yaml` (pandas, numpy, scipy,
  statsmodels, matplotlib, seaborn), which also provides deepTools
  `computeGCBias` and `faToTwoBit` for `gc_bias_compute.sh`.
- `PCA.R` runs in `../scripts/conda_r.yaml` (R 4.3.1, ggplot2, tidyverse).
- `PCA_sensitivity.sh` needs a PLINK 1.9 binary (the thesis run used v1.90b7.2)
  and `bcftools`.
- `count_variants.sh`, `ROH_analysis.sh` and `plot_cnv_counts_vs_gc_bias.py` need
  `bcftools` (declared in `../scripts/conda_snp.yaml`; the plot script also
  accepts `--bcftools`). `gc_bias_compute.sh` needs samtools 1.17 (Singularity
  image listed in the main README; it is not declared in
  `conda_plotting.yaml` because its zlib pin conflicts with `faToTwoBit`).
- `disease_gene_screening.sh` needs bedtools 2.30.0, bgzip/tabix and VEP
  (release 109) with its GRCh38 cache and the CADD plugin.
- `ROH_analysis.ipynb` needs pandas, numpy, statsmodels and `fisher`, all
  declared in `../scripts/conda_snp.yaml` (`fisher` is only there), plus
  Jupyter, which neither conda file declares.
- `MT_depth_chrM.sh` needs Singularity/Apptainer and a samtools image (samtools
  1.17, as listed in the main README). It contains `#SBATCH` headers but also
  runs with plain `bash`; the same holds for `gc_bias_compute.sh`.
- `ROH_fam_adjustment.sh` needs bash, awk and GNU `find`.

## mean_coverage_histogram.py

Genome-wide mean coverage per sample: the mean of the per-region mean depths of
the nf-core/sarek mosdepth output (`reports/mosdepth/<sample>/<sample>.recal.regions.bed.gz`)
on chr1-22, chrX and chrY. Prints N, mean and SD of the cohort and draws the
histogram with `seaborn.histplot` (Figure 4). With `--exclude`, the listed
samples (e.g. GC-biased libraries) are left out (Figure 5).

```bash
python mean_coverage_histogram.py --mosdepth-dir path/to/results_case/reports/mosdepth \
  --samples cases.txt --exclude gc_critical_samples.txt \
  --output-plot coverage_cases.png --output-tsv coverage_cases.tsv
```

**Outputs.** The histogram (PNG, 600 dpi) and a TSV with `sample` and
`mean_coverage`.

## GC bias: gc_bias_compute.sh, compute_gc_bias_score.py, flag_gc_biased_samples.py

1. `gc_bias_compute.sh` runs deepTools `computeGCBias` for one library: the CRAM
   is converted to a temporary BAM (samtools view/index), the GRCh38 reference
   is needed in .2bit format (`faToTwoBit Homo_sapiens_assembly38.fasta
   Homo_sapiens_assembly38.2bit`, once). It writes the observed/expected counts
   per GC bin to `<out_dir>/freq/<sample>.txt` and a bias plot to
   `<out_dir>/plots/<sample>.png`.

   ```bash
   for cram in path/to/results_case/preprocessing/recalibrated/*/*.recal.cram; do
       sbatch gc_bias_compute.sh "$cram" path/to/Homo_sapiens_assembly38.fasta \
           path/to/Homo_sapiens_assembly38.2bit gc_bias
   done
   ```

2. `../scripts/compute_gc_bias_score.py` turns these files into one score per
   sample, the fraction of GC bins in the 20-70% GC range with
   |log2(observed/expected)| > 0.5:

   ```bash
   python ../scripts/compute_gc_bias_score.py --freq-dir gc_bias/freq \
     --sample-list path/to/samples.txt --output path/to/cohortA_gc_bias.tsv
   ```

   The output is a TSV with a header line and the columns `list1` (sample ID)
   and `list2` (score).

3. `flag_gc_biased_samples.py` uses the mean score of the reference controls as
   cut-off and lists every case library above it. The list goes into
   `samples_to_exclude` of the workflow configs and is the
   `--gc-critical-samples` input of the plots below. Controls are not filtered.

   ```bash
   python flag_gc_biased_samples.py --control-scores controls_gc_bias.tsv \
     --case-scores cases_gc_bias.tsv --output gc_critical_samples.txt
   ```

## plot_cnv_counts_vs_gc_bias.py

Scatter plot of the number of CNV calls per sample against the GC-bias score,
with Spearman's rho, for one or more cohorts drawn on shared axis limits.
GC-critical samples are shown in red.

**Inputs.** Per cohort, a GC-bias TSV (see above) and, optionally, a sample
whitelist and a GC-critical sample list (one ID per line, or `NONE`). The CNV
count is the number of records with `FILTER=="PASS" && QUAL>20` in the delly CNV
calls `<result_dir>/variant_calling/CNV/delly/<sample>.bcf` (rule
`CNV_delly_call`); `--cnv-dirs` lists the folders to search.

```bash
python plot_cnv_counts_vs_gc_bias.py \
  --label cohortA cohortB \
  --gc-bias-tsv path/to/cohortA_gc_bias.tsv path/to/cohortB_gc_bias.tsv \
  --sample-whitelist path/to/cohortA_samples.txt NONE \
  --gc-critical-samples path/to/cohortA_gc_critical.txt NONE \
  --cnv-dirs path/to/results_cohortA/variant_calling/CNV/delly \
             path/to/results_cohortB/variant_calling/CNV/delly \
  --output-plot cohortA_cnv_vs_gc.png cohortB_cnv_vs_gc.png \
  --output-counts cohortA_cnv_vs_gc.tsv cohortB_cnv_vs_gc.tsv \
  --output-stats cohortA_cnv_vs_gc_rho.txt cohortB_cnv_vs_gc_rho.txt \
  --log-y
```

**Outputs** (one per cohort): the plot (PNG, 300 dpi), a TSV with `sample`,
`gc_bias`, `cnv_count` and `gc_critical`, and a text file with Spearman's rho,
its p-value and n.

## plot_str_counts_vs_gc_bias.py

Same plot for the number of ExpansionHunter Denovo locus calls per sample (data
rows of `<sample>.locus.tsv`).

**Inputs.** As above, with `--str-dirs` pointing to
`<result_dir>/variant_calling/STR/denovo` of each cohort.

```bash
python plot_str_counts_vs_gc_bias.py \
  --label cohortA cohortB \
  --gc-bias-tsv path/to/cohortA_gc_bias.tsv path/to/cohortB_gc_bias.tsv \
  --gc-critical-samples path/to/cohortA_gc_critical.txt NONE \
  --str-dirs path/to/results_cohortA/variant_calling/STR/denovo \
             path/to/results_cohortB/variant_calling/STR/denovo \
  --output-plot cohortA_str_vs_gc.png cohortB_str_vs_gc.png \
  --output-counts cohortA_str_vs_gc.tsv cohortB_str_vs_gc.tsv \
  --output-stats cohortA_str_vs_gc_rho.txt cohortB_str_vs_gc_rho.txt
```

**Outputs.** As above, with the count column `str_count`.

## plot_str_motif_counts_vs_gc_bias.py

Same plot for the number of ExpansionHunter Denovo motif calls per sample (data
rows of `<sample>.motif.tsv`). Arguments are identical to
`plot_str_counts_vs_gc_bias.py`; the count column is `motif_count`.

```bash
python plot_str_motif_counts_vs_gc_bias.py \
  --label cohortA \
  --gc-bias-tsv path/to/cohortA_gc_bias.tsv \
  --str-dirs path/to/results_cohortA/variant_calling/STR/denovo \
  --output-plot cohortA_motif_vs_gc.png \
  --output-counts cohortA_motif_vs_gc.tsv \
  --output-stats cohortA_motif_vs_gc_rho.txt
```

## PCA.R

Plots PC1 against PC2 of the PLINK 2 PCA computed by rule `plink2_pca` in
`../snakefile_snps` (`pca_results.eigenvec`/`.eigenval` in the SNV output
folder) with ggplot2, and flags ancestry outliers beyond 1.5 x IQR of PC1 or PC2.
The workflow's `sample_map` translates the integer IDs of the PLINK files back to
sample names. Samples are coloured by the groups in an optional
`sample<TAB>group` table; without it, 1000 Genomes samples (IDs starting with
`NA` or `HG`) are labelled as controls.

```bash
Rscript PCA.R path/to/results/snp fALS pca_fALS path/to/sample_map.tsv [groups.tsv]
```

**Outputs.** `pca_plot.png`, `pca_plot_outliers_filtered.png`, `pve_plot.png`,
`processed_pca.tsv` and `outliers.tsv`.

## PCA_sensitivity.sh

Removes the outliers from the cohort VCF (`bcftools view -S ^outliers.txt`) and
recomputes the top ten PCs with PLINK 1.9 (`--pca 10 var-wts`, half-calls set to
missing). The result is written as `<out_dir>/pca_results.eigenvec/.eigenval`,
so `PCA.R` plots it.

```bash
tail -n +2 pca_fALS/outliers.tsv | cut -f1 > pca_fALS/outliers.txt
bash PCA_sensitivity.sh path/to/cohort.vcf.gz pca_fALS/outliers.txt path/to/plink pca_fALS_wo_outliers
Rscript PCA.R pca_fALS_wo_outliers fALS pca_fALS_wo_outliers/plots
```

## disease_gene_screening.sh

Screening of the cases for potentially disease-explaining SNVs/InDels: the genes
of `als_ftd_genes.txt` (the 55 genes of thesis Table S5) are taken from the
GENCODE v45 gene BED (`../references/genes.bed`, see the main README) and
extended by 100 kb on both sides with awk; the cohort VCF of the cases is
intersected with these intervals (bedtools intersect) and annotated with VEP 109
offline (`--af_gnomadg`, `--variant_class`, `--plugin CADD`).

```bash
bash disease_gene_screening.sh path/to/results_case/variant_calling/SNP/deepvariant/cohort.SNP.vcf.gz \
  als_ftd_genes.txt ../references/genes.bed path/to/Homo_sapiens_assembly38.fasta \
  path/to/.vep path/to/whole_genome_SNVs.tsv.gz path/to/gnomad.genomes.r4.0.indel.tsv.gz \
  screening/cases
```

**Outputs.** `<out_prefix>.genes.bed` (extended intervals),
`<out_prefix>.vcf.gz` (variants within them) and `<out_prefix>.vep.vcf.gz`
(annotated), the input of the manual review.

## count_variants.sh

Per-sample variant counts of one cohort and variant class, from the stage 1
outputs of the workflow: SNVs, InDels and Ti/Tv from `bcftools stats` on the
DeepVariant calls with FILTER=PASS and QUAL > 20 (`snv`), Delly SV and CNV calls
with FILTER=PASS and QUAL > 20 (`sv`, `cnv`), mtSNVs (`mt`) and the rows of the
ExpansionHunter Denovo locus and motif tables (`str_locus`, `str_motif`).
Samples of the exclusion list are marked `skip`; mean and SD of the others are
printed.

```bash
for cohort in case control; do
  res=path/to/results_$cohort/variant_calling
  bash count_variants.sh snv       $res/SNP/deepvariant  ${cohort}s.txt exclude.txt counts/snv_$cohort.tsv
  bash count_variants.sh sv        $res/SV/delly         ${cohort}s.txt exclude.txt counts/sv_$cohort.tsv
  bash count_variants.sh cnv       $res/CNV/delly        ${cohort}s.txt exclude.txt counts/cnv_$cohort.tsv
  bash count_variants.sh mt        $res/MT_analysis/vcfs ${cohort}s.txt exclude.txt counts/mt_$cohort.tsv
  bash count_variants.sh str_locus $res/STR/denovo       ${cohort}s.txt exclude.txt counts/str_locus_$cohort.tsv
  bash count_variants.sh str_motif $res/STR/denovo       ${cohort}s.txt exclude.txt counts/str_motif_$cohort.tsv
done
```

## variant_count_statistics.py

Reads the tables of `count_variants.sh` (`<class>_<label>.tsv`), reports mean
and SD per cohort and the P-value of a two-sided Mann-Whitney U test of each
case cohort against the controls (unadjusted), and draws the per-sample counts
with `seaborn.swarmplot`. An optional `sample<TAB>group` table colours selected
samples separately (in the thesis: public-repository Egyptian controls).

```bash
python variant_count_statistics.py --counts-dir counts --control control --cases case \
  --out-dir variant_counts
```

**Outputs.** `variant_count_statistics.tsv` (class, cohort, n, mean, sd, p_mwu)
and `swarmplot_<class>.png` per variant class.

## manhattan_single_variant.py

Manhattan plot of the REGENIE single-variant results
(`snp_<phenotype>.regenie` of `../snakefile_snps`): variants on chr1-22 and chrX
on a continuous coordinate from the cumulative GRCh38 contig lengths (`.fai`),
a dashed line at P = 5e-8 and the three most significant variants labelled. The
same variants are printed and, with `--output-top`, written to a TSV.

```bash
python manhattan_single_variant.py --regenie path/to/results/snp/snp_Case.regenie \
  --reference-fai path/to/Homo_sapiens_assembly38.fasta.fai \
  --output-plot manhattan_fALS.png --output-top top_variants_fALS.tsv
```

## gene_burden_BH_correction.py

Applies Benjamini-Hochberg FDR correction to the REGENIE gene-burden tests, both
within each mask (pooling its three AF thresholds) and across all five masks of
a cohort. It also draws the 15 gene-burden Manhattan plots (5 masks x 3
cohorts).

**Inputs.** REGENIE step-2 gene-burden results (rule `regenie_step2_gene_burden`
in `snakefile_snps`) for the masks `plof`, `mis_hard`, `mis_soft`, `spl_hard`
and `spl_soft`. The script expects them under `--regenie_dir` with the file names
of the thesis runs:

```
results_fALS/fALS_gene_<mask>_ALS.regenie
results_FTD/FTD_gene_<mask>_FTD.regenie
results/egypt_sALS_gene_<mask>_ALS.regenie
```

The workflow writes these files as `<out_dir>/snp_gene_<mask>_<phenotype>.regenie`,
so link or copy them to the names above. The script also needs the `.fai` index
of the GRCh38 reference FASTA.

```bash
python gene_burden_BH_correction.py \
  --regenie_dir path/to/regenie \
  --reference_fai path/to/Homo_sapiens_assembly38.fasta.fai \
  --out_dir path/to/gene_burden_BH
```

**Outputs** (in `--out_dir`): `tables/<cohort>_gene_burden_BH.tsv`,
`tables/all_cohorts_gene_burden_BH.tsv` (P, `q_within_mask`, `q_within_cohort`
for every test), and `figures/manhattan_<cohort>_<mask>.png`.

## MT_depth_chrM.sh

Mean chrM sequencing depth per sample (`samtools coverage -r chrM -q 60`) and
the cohort mean and SD (thesis Section 2.3.4).

**Inputs.** The duplicate-marked CRAMs from nf-core/sarek
(`<cram_dir>/<sample>/<sample>.md.cram`), a sample list (one ID per line), the
reference FASTA and a samtools Singularity image. If the data lie outside the
paths Singularity/Apptainer mounts by default, set `SINGULARITY_BIND` (or
`APPTAINER_BIND`).

```bash
sbatch MT_depth_chrM.sh path/to/preprocessing/markduplicates path/to/samples.txt \
  cohortA path/to/Homo_sapiens_assembly38.fasta path/to/container/samtools.sif
```

**Outputs** (in the working directory): `MT_depth_chrM_q60_<out_prefix>.tsv`
(sample, mean depth) and `MT_depth_chrM_q60_<out_prefix>_summary.txt`.

## ROH_analysis.sh

Standalone runs-of-homozygosity calling as run for the thesis cohorts: variant QC
with bcftools (QUAL > 20; DP > 7 for SNVs and > 10 for indels; allele balance of
heterozygous calls > 0.15 for SNVs and > 0.20 for indels), conversion to PLINK
format, then PLINK 1.9 `--homozyg` (window 50 SNPs, ≥ 50 SNPs and ≥ 1500 kb per
ROH, gap 1000 kb, density 50, ≤ 5 missing and ≤ 1 heterozygous call per window).

**Inputs.** The joint-genotyped cohort VCF/BCF (e.g. `results/snp/cohort.SNP.vcf.gz`),
the number of threads, a PLINK 1.9 binary and an output prefix. The `--homozyg`
step needs `<prefix>/correct.fam` with case/control status; create it from
`<prefix>.fam` with `ROH_fam_adjustment.sh` after the first step (the script
stops after the first step while the file is missing). Needs `bcftools` on the
`PATH`.

```bash
bash ROH_analysis.sh path/to/cohort.SNP.vcf.gz 5 path/to/plink path/to/ROH/fALS
```

**Output.** `<prefix>.bed/.bim/.fam` and `<prefix>/roh.hom`, `roh.hom.summary`,
`roh.hom.indiv`, … (PLINK `--homozyg` output).

## ROH_fam_adjustment.sh

Sets the phenotype column of a PLINK `.fam` file for the ROH analysis: 1
(control) if the sample's original name is a sub-directory of `<control_dir>`, 2
(case) otherwise, -9 if the sample is not in the rename file. Used between the
two steps of `ROH_analysis.sh`. (The workflow's ROH target in `snakefile_snps`
builds this `.fam` file itself, rules `prepare_fam_for_roh` and `roh_analysis`.)

**Inputs.** The `.fam` file, the `old_name new_name` sample rename file (the
workflow's `sample_map`, see `scripts/config_snp.yaml`), and a directory with one
sub-directory per control sample (e.g. the control cohort's sarek
`preprocessing/recalibrated`).

```bash
bash ROH_fam_adjustment.sh path/to/roh/cohort.fam path/to/sample_map.tsv \
  path/to/roh/correct.fam path/to/results_control/preprocessing/recalibrated
```

**Output.** The updated `.fam` file (space-separated).

## ROH_analysis.ipynb

Notebook version of the ROH case/control test (workflow: `scripts/ROH_analysis.py`,
rule `post_analysis_roh`): Fisher's exact test of ROH frequency in cases vs controls
for every SNP, with BH correction, then merging of SNPs that are more frequent
in ROH in cases with nominal p < 0.05 into intervals (gap > 100 kb starts a new
interval).

**Inputs.** Set in the parameter cell: `roh.hom.summary` and `roh.hom` from the
workflow's PLINK `--homozyg` run (rule `roh_analysis`, folder `out_dir_roh`), a
family file (sample ID, family ID; tab-separated, no header), the numbers of
cases and controls, and the output path.

**Output.** A tab-separated interval table (chromosome, start, end, number of
SNPs, mean p-value, mean case/control ROH counts, samples whose ROH segment
starts in the interval and multi-member families among them, Fisher p-value
from the mean counts).
