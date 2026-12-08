# CropGenWeaver

CropGenWeaver is an automated genome annotation pipeline designed for plant genomes. The pipeline integrates multiple sources of transcript and protein evidence with ab initio gene prediction methods to generate high-confidence protein-coding gene models. CropGenWeaver combines ONT full-length cDNA sequencing data, RNA-seq data, protein homology information, and predictions from AUGUSTUS, Braker3, and GenomeThreader, and subsequently integrates these annotations using EVidenceModeler. The pipeline is provided with preconfigured Singularity containers, enabling straightforward deployment without the need for manual installation of software dependencies.

**Key features include:**
- Primary gene prediction based on ONT full-length cDNA sequencing data (Dataset 1).
- Generation of complementary gene prediction evidence using Braker3 (RNA-seq), AUGUSTUS (<i>ab initio</i> prediction), and GenomeThreader (protein homology) (Dataset 2).
- Consensus gene model construction from Dataset 2 using EVidenceModeler.
- Integration of the primary ONT-based gene models (Dataset 1) with the consensus models from Dataset 2, with support from RNA-seq alignments, InterPro domain annotations, and other evidence sources to improve annotation accuracy.
- Automated annotation refinement workflow.
- Singularity-based deployment for reproducible analyses without manual software installation.

## Prerequisites
This pipeline has been tested under the following environment:

### Operating System
- Ubuntu 24.04 LTS
- Perl 5.38.2

Required Perl modules:
- strict
- warnings
- Cwd
- threads
- FindBin
- Getopt::Long
- Sys::Hostname
- File::HomeDir
- Digest::SHA qw(hmac_sha256_hex)

### Dependencies 
- singularity-ce version 4.2.0

## Minimum System Requirements
- CPU: AMD Ryzen 9 3950X or equivalent (or higher)
- Memory: 128 GB RAM minimum
- Recommended memory: 512 GB RAM or more

## Singularity container and tutorial dataset
Singularity container and tutorial dataset are provided via:
[Link](https://cgdb.dna.naro.go.jp/data/github/CropGenWeaver/dnl)
<br>(~20 Gbytes)






