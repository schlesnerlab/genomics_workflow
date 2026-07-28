![Snakemake](https://img.shields.io/badge/snakemake-Workflow-blue.svg?style=flat-square) 

[![Cookiecutter](https://img.shields.io/badge/built_with-Cookiecutter-green.svg?style=flat-square)](https://cookiecutter.readthedocs.io/)




# Genomics_workflow for comparison of a case against a control cohort.
This workflow provides an integration of existing tools in order to check for significant enrichments of variants in case vs control cohorts. It is esp. suitable for large rare disease cohorts.


## Pipeline structure
This pipeline takes aligned cram files as input. Optimally, the alignment process was done using nf-core/sarek workflow separately on case and control cohorts, so that 2 output folders exist. If one uses another workflow to get the aligned files, it should have the same folder structure as the output of sarek.

The main workflow is then run two times, once for cases / controls. In this step, SNPs, SVs, CNVs, STRs and SNPs on MT are called and merged into multisample vcf files. When this is done, for each variant class (except for SNPs on MT) a subanalysis is run (snakefile_cnv_analysis, snakefile_sv_analysis, snakefile_str_analysis, snakefile_snp_analysis), which compares variant frequencies between cohorts. For each variant class, output files are generated for manual curation of the output, including top differences between the two cohorts.
For MT SNPs, haplogroups are called during the main workflow. An analysis of a haplogroup enrichment is not included so far.


## Dependencies
### Core environment
 - Python >= 3.10.8
 - Snakemake == 7.32.4
 - Conda == 23.3.1

### Container
In order to run the full workflow, the following singularity container should be added to the containers folder and named as indicated with a .sif suffix (in brackets version are given which are known to generate compatible formats throughout the workflow):
 - vcftools (1.17)
 - bedtools (2.30.0)
 - gatk (4.4.0.0)
 - samtools (1.17)
 - deepvariant (1.6.0)
 - glnexus (1.4.1)
 - bcftools (1.17)
 - regenie (3.4.1)
 - delly (1.1.8)
 - gridss (2.13.2)
 - expansion-hunter (5.0.0)
 - expansion-hunter-denovo_0.9.0 (0.9.0)

### Deeprvat
DeepRVAT preprocessing and annotation should be set up and all necessary dependencies installed, incl. annotations folder, vep cache etc. 

### Additional executables
Plink2 executable should be added to the scripts folder and named plink2.

### Conda
Conda dependencies are specified by the corresponding yaml files and can be installed beforehand or during workflow execution.


## Configuration
Before starting, adjust the following files to your specific environment:
 - config_cnv.yaml
 - config_main.yaml
 - config_str.yaml
 - config_sv.yaml
 - config_snp.yaml
 - snakemake_profile_cookiecutter

If only a subset of analysis is supposed to run (e.g. only SNPs), remove unwanted output files from snakemake rule all


## Family file:
Tsv file with two columns: sampleID, FamilID
