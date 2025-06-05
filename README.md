![Snakemake](https://img.shields.io/badge/snakemake-Workflow-blue.svg?style=flat-square) 

[![Cookiecutter](https://img.shields.io/badge/built_with-Cookiecutter-green.svg?style=flat-square)](https://cookiecutter.readthedocs.io/)




# Genomics_workflow for comparison of a case against a control cohort. Esp. suitable for larger rare disease analysis.

This workflow has to be run in subsequent steps:
 - as input for this workflow, bam / cram files of two cohorts are necessary (cases and controls). These should be created by running the nf-core/sarek workflow in advance (other pipelines can be used, but the output folder structure should remain the same). There should be one results folder for cases and one for controls
 - these files are input for the snakefile_main workflow. This workflow has to be run two times, once for cases, once for controls. 
   In this workflow, variants are called cohort wide for:
    - SNPs
    - CNVs
    - SVs
    - STRs
    - SNPs (MT)
 - After having called variants cohort wide for cases and controls, a comparison can be run for each variant class individually (snakefile_cnv_analyis, snakefile_sv_analysis, snakefile_str_analysis, snakefile_snp_analysis). For SNPs (MT), in the main workflow haplogroups are called for all samples without any subanylsis.


Necessary: plink2 executable in scripts folder
If gene based regenie is to be run, deepRVAT preprocessing and annotation pipelines are necessary to be installed and available. deeprvat_annotation folder has to be set up in the appropriate place and plugins etc. installed

Regenie v3.4.1
