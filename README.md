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

## Download Pipeline
To download pipeline, type the following command:
```
$ git clone https://github.com/ryoy531/CropGenWeaver
```

## Singularity Container and Tutorial Dataset
Singularity container and tutorial dataset are provided via:
[Link](https://cgdb.dna.naro.go.jp/data/github/CropGenWeaver/dnl)
<br>(~20 Gbytes)<br>
*Downloads may be temporarily unavailable when the number of simultaneous accesses exceeds the rate limit.
<br>

The following programs are pre-installed in the container `container_ryv2d.sif`:
```
 [hisat2] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif hisat2] (version 2.2.1)
 [minimap2] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif minimap2] (2.28-r1209)
 [samtools] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif samtools] (samtools 1.21)
 [gffread] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif gffread]
 [blastn] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif blastn] (2.10.1+)
 [blastp] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif blastp] (2.10.1+)
 [hmmsearch] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif hmmsearch] (HMMER 3.4)
 [makeblastdb] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif makeblastdb] (2.10.1+)
 [cluster_gff] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif cluster_gff]
 [collapse_partials] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif collapse_partials]
 [polish_clusters] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif polish_clusters]
 [spliced_bam2gff] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif spliced_bam2gff]
 [busco] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif busco] <5.8.3>
 [stringtie] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif stringtie] (2.2.2)
 [blat] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif blat] (35x1 fast sequence search command line tool)
 [blat2hints] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif blat2hints.pl]
 [augustus-3.5.0] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif augustus] (3.5.0)
 [braker] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif braker.pl] (3.0.8)
 [gth] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif gth] (1.7.0)
 [evidence_modeler] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif evidence_modeler.pl]
 [EVM_to_GFF3] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif EVM_to_GFF3.pl]
 [interproscan] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif interproscan.sh] (5.65-97.0)
 [cmscan] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif cmscan] (1.1.2)
 [tRNAscan-SE] = [LC_ALL=C singularity exec /path/to/container_ryv2d.sif tRNAscan-SE] (2.0.6)
 ```
Note: Users of this pipeline are requested to cite the original publications describing the individual software tools incorporated into the workflow, in addition to citing CropGenWeaver.
<br>

## Additional Setup
Tutorial data directory contains the following files:
```
$ ls -all tutrial_CGWpipeline/
```
```
-rw-rw-r-- 1 user group   273 Date 21:34 cmd_example.sh
-rwxr-x--- 1 user group   388 Date 21:31 config_ex.tsv
drwxrwxr-x 5 user group  4096 Date 21:27 data
drwxr-xr-x 5 user group  4096 Date 22:10 embryophyta_odb12
drwxr-xr-x 2 user group 65536 Date 22:10 embryophyta_odb9
drwxrwxr-x 2 user group  4096 Date 22:10 RfamDB
drwxrwxr-x 2 user group  4096 Date 21:28 sif
```
The BUSCO datasets `embryophyta_odb12` and `embryophyta_odb9` are not distributed with this pipeline. Users must download them separately from the BUSCO website and place them in the designated directories before running the workflow.
The `data` directory contains a small-scale dataset for tutorial purposes.
<br>

The `config_ex.tsv` file is an example configuration file containing the paths to the FASTQ file lists and other input resources required for the pipeline.

| data_type | list_path | CPU_thread | nprocess |
|-----------|-----------|------------|----------|
| RNAseq_fastq_list | data/shortread_RNAseq/template_fastq_path_table.tsv | 4 | 22 |
| ONT_direct_RNAseq | - | - | - |
| ONT_cDNAseq | data/longread_RNAseq/template_fastq_path_table.tsv | 32 | - |
| hint_transcript | data/hint_transcript.fasta | - | - |
| Augustus_species | data/augustus-3.5.0/config/species/Enrei341a | 32 | - |
| protein_fasta_for_gth | data/other_species_protein.fasta | 32 | - |

*Users should modify the settings as needed when using their own datasets.
<br><br>

## Command Line
Example command for running the pipeline with the tutorial dataset:
```
$ cd tutrial_CGWpipeline/
$ /path/to/CGWannot-pipe run /path/to/singularity/container_ryv2d.sif 
```
```
! usage : CGWannot-pipe run -g [fasta] -c [config (.tsv)] -e [expected num_gene] -t [cpu] -o [output directory] -p [geneID prefix] -r [final GFF name] -i [STR for col.2 of GFF] -x [embryophyta_odb12] -y [embryophyta_odb9] -z [RfamDB]

  --genome or -g             : assembly fasta (required)
  --config or -c             : config TSV file containing informatino of RNAseq and hint sequence datasets
  --output_dir or -d         : output directory
  --result_gff or -r         : result GFF file name
  --prefix_geneID or -p      : Gene ID prefix
  --digit_geneID or -d       : Gene ID numbering digit
  --annotation_version or -a : version prefix attached to Gene ID string
  --institute or -i          : Description in column.2 of GFF
  --x or -x                  : path of busco lineage embryophyta12 (required)
  --y or -y                  : path of busco lineage embryophyta9 (required)
  --z or -z                  : path of RfamDB (required)
  --wo_braker or -w          : not use braker but use augustus + RNAseq hints
```
<br>

To run the pipeline with the tutorial datasets, use a command similar to the following:
```
$ /path/to/CGWannot-pipe run /path/to/singularity/container_ryv2d.sif -g ./data/assembly.fasta -c config_ex.tsv -e 100 -t 32 -o test01 -p GeneID -i CGWpipeline -x ./embryophyta_odb12 -y ./embryophyta_odb9 -z ./RfamDB -r final_result.gff
```
<br>

If pipeline finishes successfully, the following files are generated:
```
$ ls -all test01/
```
```
-rw-rw-r--  1 user group 242668 Date 13:33 final_result.gff   # GFF file
-rw-rw-r--  1 user group 214075 Date 13:33 final_result_cds.fasta
-rw-rw-r--  1 user group 287585 Date 13:33 final_result_exon.fasta
-rw-rw-r--  1 user group  75693 Date 13:33 final_result_protein.fasta
```

## Citations
To be announced. A manuscript describing this pipeline is currently under review.













