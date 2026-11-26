# Thesis analyses

The scripts in this folder generate figures and tables for the thesis from the
outputs of the workflow. They are not part of the Snakemake workflow and are run
by hand after it has finished. Several of them are specific to the three
case-control cohorts analysed in the thesis (German fALS, German FTD, Egyptian
ALS): cohort names, case/control counts and expected file names are fixed in the
code and described per script below.

All paths are passed on the command line; `path/to/...` in the examples stands
for your own files.

## Software

- `gene_burden_BH_correction.py`, `plot_cnv_counts_vs_gc_bias.py`,
  `plot_str_counts_vs_gc_bias.py`, `plot_str_motif_counts_vs_gc_bias.py` and
  `../scripts/compute_gc_bias_score.py` run in the environment defined by
  `../scripts/conda_plotting.yaml` (pandas, numpy, scipy, statsmodels,
  matplotlib, seaborn).
- `genomic_inflation_qq.py` uses the same environment plus `tabulate`
  (needed by `pandas.DataFrame.to_markdown` for `report.md`), which is not
  declared in any of the repository's conda files. It also calls `awk` and `wc`.
- `plot_cnv_counts_vs_gc_bias.py` needs a `bcftools` executable (on `PATH` or
  given with `--bcftools`); `bcftools` is declared in `../scripts/conda_snp.yaml`.
- `ROH_analysis.ipynb` needs pandas, numpy, statsmodels and `fisher`, all
  declared in `../scripts/conda_snp.yaml` (`fisher` is only there), plus
  Jupyter, which neither conda file declares.
- `MT_depth_chrM.sh` needs Singularity/Apptainer and a samtools image (samtools
  1.17, as listed in the main README). It contains `#SBATCH` headers but also
  runs with plain `bash`.
- `ROH_fam_adjustment.sh` needs bash, awk and GNU `find`.

## GC-bias scores (prerequisite for the three GC-bias plots)

The GC-bias plots read per-sample scores written by
`../scripts/compute_gc_bias_score.py` from deepTools `computeGCBias
--GCbiasFrequenciesFile` output (one `<sample>.txt` per sample):

```bash
python ../scripts/compute_gc_bias_score.py \
  --freq-dir path/to/computeGCBias_frequencies \
  --sample-list path/to/samples.txt \
  --output path/to/cohortA_gc_bias.tsv
```

The output is a TSV with a header line and the columns `list1` (sample ID) and
`list2` (score = fraction of GC bins in the 20-70% GC range with
|log2(observed/expected)| > 0.5). No cut-off is applied. The list of GC-critical
samples (`--gc-critical-samples` below, and `samples_to_exclude` in the workflow
configs) is a separate file with one sample ID per line.

## gene_burden_BH_correction.py

Applies Benjamini-Hochberg FDR correction to the REGENIE gene-burden tests, both
within each mask (pooling its three AF thresholds) and across all five masks of
a cohort. It also redraws the 15 gene-burden Manhattan plots (5 masks x 3
cohorts) without the P = 5e-8 line.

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
for every test), and `figures/manhatten_<cohort>_<mask>.png`.

## genomic_inflation_qq.py

Computes the genomic-control inflation factor (lambda_GC = median(CHISQ) /
0.4549) and draws a QQ plot with a 95% null band for the single-variant test and
each of the five gene-burden masks in each cohort (18 tests).

**Inputs.** REGENIE step-2 results under `--regenie_dir`, in the same layout as
for `gene_burden_BH_correction.py`, plus the single-variant files
`results_fALS/fALS_ALS.regenie`, `results_FTD/FTD_FTD.regenie` and
`results/egypt_sALS_ALS.regenie` (rule `regenie_step2`; workflow file name
`<out_dir>/snp_<phenotype>.regenie`). Single-variant files are read by column
position (CHISQ = column 11, LOG10P = column 12, i.e. REGENIE output from PLINK
`--bed` input without an INFO column). The case/control counts shown in the plot
titles are fixed in the script.

```bash
python genomic_inflation_qq.py \
  --regenie_dir path/to/regenie \
  --out_dir path/to/genomic_inflation
```

**Outputs** (in `--out_dir`): `tables/lambda_summary.tsv`,
`tables/lambda_by_af_threshold.tsv`, `figures/qq_<cohort>_<test>.png` and
`report.md`. The tables and plots in `report.md` are generated from the data;
its interpretation sections are fixed text written for the thesis cohorts.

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

## MT_depth_chrM.sh

Mean chrM sequencing depth per sample (`samtools coverage -r chrM -q 60`) and
the cohort mean and SD. The header comment of the script describes how the
`-q 60` setting was chosen and how the results compare with previously reported
values.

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
The workflow's optional ROH target in `snakefile_snps` uses the same PLINK
parameters on the QC'd cohort VCF, without the QUAL filter.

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

Exploratory version of `scripts/ROH_analysis.py` (workflow rule
`post_analysis_roh`): Fisher's exact test of ROH frequency in cases vs controls
for every SNP, with BH correction, then merging of SNPs that are more frequent
in ROH in cases with nominal p < 0.05 into intervals (gap > 100 kb starts a new
interval). The workflow script differs in two points: it selects SNPs by
BH-adjusted p < 0.05, and it reads `roh.hom.summary` after removing SNPs with no
ROH in any sample, so its BH correction covers fewer tests.

**Inputs.** Set in the parameter cell: `roh.hom.summary` and `roh.hom` from the
workflow's PLINK `--homozyg` run (rule `roh_analysis`, folder `out_dir_roh`), a
family file (sample ID, family ID; tab-separated, no header), the numbers of
cases and controls, and the output path.

**Output.** A tab-separated interval table (chromosome, start, end, number of
SNPs, mean p-value, mean case/control ROH counts, samples whose ROH segment
starts in the interval and multi-member families among them, Fisher p-value
from the mean counts).
