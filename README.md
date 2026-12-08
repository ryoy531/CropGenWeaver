# CropGenWeaver

CropGenWeaver is an automated genome annotation pipeline designed for plant genomes. The pipeline integrates multiple sources of transcript and protein evidence with ab initio gene prediction methods to generate high-confidence protein-coding gene models. CropGenWeaver combines ONT full-length cDNA sequencing data, RNA-seq data, protein homology information, and predictions from AUGUSTUS, Braker3, and GenomeThreader, and subsequently integrates these annotations using EVidenceModeler. The pipeline is provided with preconfigured Singularity containers, enabling straightforward deployment without the need for manual installation of software dependencies.

