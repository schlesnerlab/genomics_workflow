![Snakemake](https://img.shields.io/badge/snakemake-Workflow-blue.svg?style=flat-square) 

[![Cookiecutter](https://img.shields.io/badge/built_with-Cookiecutter-green.svg?style=flat-square)](https://cookiecutter.readthedocs.io/)




# Genomics_workflow for comparison of a case against a control cohort.
This workflow provides an integration of exisiting tools in order to check for significant enrichments of variants in case vs control cohorts. It is esp. suitable for large rare disease cohorts.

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


