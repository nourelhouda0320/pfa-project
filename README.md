# RNA-seq Tumor Immune Microenvironment Analysis - GSE46602

This project analyzes the expression of immune-related genes in prostate tumor and benign tissue samples using the GSE46602 dataset.

## Objective

The objective is to investigate the tumor immune microenvironment by analyzing the expression of four immune-related genes:

- CD4
- CD8A
- PDCD1
- CTLA4

## Methods

The analysis was performed in R using Bioconductor packages. The pipeline includes:

- GEO dataset loading
- Probe-to-gene annotation using hgu133a.db
- Extraction of selected immune genes
- Tumor vs benign statistical comparison
- Visualization using ggplot2 and pheatmap

## Main Result

PDCD1 showed statistically significant overexpression in tumor tissue compared with benign tissue, suggesting a possible involvement of the PD-1 immune checkpoint pathway in the prostate tumor immune microenvironment.

## Repository Structure

```text
data/       input dataset
figures/    generated plots
results/    exported statistical tables
docs/       additional schemas or documentation
