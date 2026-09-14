# RSV Pipeline Scripts

This repository contains custom scripts and pipeline configurations for the Respiratory Syncytial Virus (RSV) project.

## Structure

* **`ORF_construction/`**: Scripts for extracting representative codons, calculating mutation prevalence, and generating mutant ORF sequences from viral clade alignments.
* **`RNAseq_pipeline/`**: A Nextflow pipeline (`main.nf`) and downstream analysis scripts (in `bin/`) for processing RNA-seq data (kallisto, DESeq2) to quantify RSV ORF expression and human transcriptome responses.
