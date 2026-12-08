#!/usr/bin/perl -w
use strict;
use warnings;
use Cwd;
use threads;
use FindBin;
use Getopt::Long;
use File::HomeDir;
use Sys::Hostname;
use lib "$FindBin::Bin/script";
use Personal_common;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "ont4genepredict, version 1.11\n";
$version .= "last update: [2025\/7\/6]\n";
$version .= "developed by: Ryoichi Yano\n";
$version .= "\n";
#-------------------------------------------------------------------------------

#---------------------------------------------------------//
my $help_command =<<"EOS";

Basic usage: 
  /path/to/ont4genepredict -g [refseq.fasta] -d [ONT_direct_RNA-seq.fastq] -r [ONT_cDNA_RNA-seq.fastq] -i [Isoseq_cDNA.fastq] -a [hint_transcript.fasta] -o [Result_directory] --cpu [CPU thread number] -y [busco_odb9]

--genome or -g           : reference sequence (fasta)
--drnaseq or -d          : ONT direct RNA-seq (fastq)
--rnaseq or -r           : ONT cDNA RNA-seq (fastq)
--isoseq or -i           : Iso-seq FLNC read (fasta)
--additive_hint or -a    : additional known transcript sequences (fasta, optional)
--protein_dbseq or -p    : protein sequence used to verify predicted ORF (fasta, optional)
--transcript_dbseq or -t : transcript sequence used to verify predicted ORF (fasta, optional)
--output_dir or -o       : output directory
--cpu or -c              : CPU thread number (default 4)
--sif or -s              : singularity container
--y or -y                : busco odb9
--help or -h             : display usage

*Either direct RNA-seq or cDNA RNA-seq is reqired. It is also possible to use both.

EOS

my $host = hostname();
if($host =~ /gsc0/ || $host eq 'gsc10'){
	$host = "shiho_gsc";
}

my $wpath = getcwd();
my $user = getpwuid($>);

my $status;
my $HOME = File::HomeDir->my_home;

my $script_path = $FindBin::Bin;
#print "\n$script_path\n";

#---------------------------------------------------------//
#gettin parameters from command line
my $ref_dnaseq;
my $ONT_drnaseq;
my $ONT_cdnaseq;
my $isoseq_flnc;
my $hint_seq;
my $prot_dbseq;
my $nucl_dbseq;
my $help;
my $wdir;
my $cpu = 4;
my $test_mode = 0;
my $hpath = {};
my $expect_numgene = 50000;
my $sif;
my $busco_odb9;

GetOptions('--genome=s' => \$ref_dnaseq, '--drnaseq=s' => \$ONT_drnaseq, '--rnaseq=s' => \$ONT_cdnaseq, '--isoseq=s' => \$isoseq_flnc, '--additive_hint=s' => \$hint_seq, '--protein_dbseq=s' => \$prot_dbseq,  '--transcript_dbseq=s' => \$nucl_dbseq, '--expect_numgene=i' => \$expect_numgene, '--y=s' => \$busco_odb9, '--cpu=i' => \$cpu, '--output_dir=s' => \$wdir, '--sif=s' => \$sif, '--mode=i' => \$test_mode, '--help' => \$help);

if($help){
	print $help_command;
	goto END2;
}
if(! $test_mode){
	print "\n############################################################\n";
	print "$version";
	print "! Please cite the following paper: \n";
	print "  Yano et al. (2020) Communications Biology 3:432 \"Comparative genomics of muskmelon reveals a potential role for retrotransposons in the modification of gene expression\"\n";
	print "\n############################################################\n";
}

print "\n";
my $err;
if(! $ref_dnaseq){
	print "! error : string not found for \'--genome\'\n";
	$err++;
}
elsif(! -e $ref_dnaseq){
	print "! error : file not found [$ref_dnaseq]\n";
	$err++;
}

my $mode = "ONT";
if(! $ONT_drnaseq && ! $ONT_cdnaseq && ! $isoseq_flnc){
	print "! error : no input for -d, -r, -i\n";
	$err++;
}
else{
	if($ONT_drnaseq && ! -e $ONT_drnaseq){
		print "! error : file not found [$ONT_drnaseq]\n";
		$err++;
	}
	elsif($ONT_drnaseq && -e $ONT_drnaseq){
		my $check = Checkfastq($ONT_drnaseq, 300);
		if($check eq 'false'){
			$err++;
		}
	}
	if($ONT_cdnaseq && ! -e $ONT_cdnaseq){
		print "! error : file not found [$ONT_cdnaseq]\n";
		$err++;
	}
	elsif($ONT_cdnaseq && -e $ONT_cdnaseq){
		my $check = Checkfastq($ONT_cdnaseq, 300);
		if($check eq 'false'){
			$err++;
		}
	}
	if($isoseq_flnc){
		if(! -e $isoseq_flnc){
			print "! error : file not found [$isoseq_flnc]\n";
			$err++;
		}
		else{
			if($ONT_drnaseq || $ONT_cdnaseq){
				print "! error : unable to specify both ONT and Iso-seq...\n";
				$err++;
			}
			else{
				$mode = "isoseq";
			}
		}
	}
}
if(! $sif || ! -e $sif){
	print "! error : missing singularity container...\n";
	$err++;
}
if(! $busco_odb9 || ! -d $busco_odb9){
	print "! missing busco lineage embryophyta_odb9 directory...\n";
	$err++;
}

if(! $expect_numgene){
	print "! missing --expect_numgene, will set to 50000\n";
	$expect_numgene = 50000;
}
elsif($expect_numgene =~ /\D/ || $expect_numgene !~ /\d/){
	print "! missing --expect_numgene, will set to 50000\n";
	$expect_numgene = 50000;
}

if(! $hint_seq){
	$hint_seq = "-";
}
elsif(! -e $hint_seq){
	$hint_seq = "-";
}

if(! $prot_dbseq){
	$prot_dbseq = "$script_path/default_dbseq/prot.fasta.gz";
}
elsif(! -e $prot_dbseq){
	$prot_dbseq = "$script_path/default_dbseq/prot.fasta.gz";
}

if(! $nucl_dbseq){
	$nucl_dbseq = "$script_path/default_dbseq/cds.fasta.gz";
}
elsif(! -e $nucl_dbseq){
	$nucl_dbseq = "$script_path/default_dbseq/cds.fasta.gz";
}

if($err){
	print "! abort script due to error..., please confirm input filename.\n";
	print $help_command;
	goto END2;
}

#---------------------------------------------------------//
#setting names of required programs
my $hbinpath = {};
print "! checking PATH of required programs...\n";
my $hbinpath->{container_sif} = $sif;
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "hisat2", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "minimap2", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "samtools", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "gffread", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "blastn", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "blastp", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "hmmsearch", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "makeblastdb", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "cluster_gff", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "collapse_partials", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "polish_clusters", $wpath, $host, $HOME, $user);
$hbinpath = Search_singularity_app($hbinpath, $hbinpath->{container_sif}, "spliced_bam2gff", $wpath, $host, $HOME, $user);

if($hbinpath->{err}){
	print "! abort script due to missing program(s) or version inconsistency...\n";
	goto END2;
}

$hbinpath = Personal_common::HashSpace2comma($hbinpath);		# singularity exec app -> singularity,exec,app

print "\n! All programs found (looks good)\n";

#---------------------------------------------------------//
unless($wdir){
	$wdir = "ONT4genepredict_result";
}
unless(-e $wdir){
	system("mkdir $wdir");
}

$nucl_dbseq = CpDefaults($wdir, $nucl_dbseq);
$prot_dbseq = CpDefaults($wdir, $prot_dbseq);

chdir $wdir;
$ref_dnaseq = LnFile($ref_dnaseq);
$ONT_drnaseq = LnFile($ONT_drnaseq);
$ONT_cdnaseq = LnFile($ONT_cdnaseq);
$isoseq_flnc = LnFile($isoseq_flnc);
$hint_seq = LnFile($hint_seq);

my $qprefix_r = QPrefix($ONT_drnaseq);
my $qprefix_c = QPrefix($ONT_cdnaseq);
my $qprefix_i = QPrefix($isoseq_flnc);
my $hprefix = QPrefix($hint_seq);

print "\n----------------------------------------------------------------------------------------------\n";
print "reference sequence            = [$ref_dnaseq]\n";
print "ONT direct RNA-seq            = [$ONT_drnaseq]\n";
print "ONT cDNA RNA-seq              = [$ONT_cdnaseq]\n";
print "Iso-seq FLNC read             = [$isoseq_flnc]\n";
print "hint transcript               = [$hint_seq]\n";
print "known seq db (cds/transcript) = [$nucl_dbseq]\n";
print "known seq db (protein)        = [$prot_dbseq]\n";
print "expected num genes            = [$expect_numgene]\n";
print "CPU thread                    = [$cpu]\n";
print "----------------------------------------------------------------------------------------------\n";

my $lineage = $busco_odb9;
my $rgff_merged1 = "./AttachORFinfo_1/pinfish_transcript_plusCDSmerged.gff3";
my $rgff_merged2 = "./AttachORFinfo_2/pinfish_transcript_plusCDSmerged_FixnonfirstexonATG.gff3";
my $merged_gff1 = "pinfish_transcript_plusCDSmerged.gff3";
my $merged_gff2 = "pinfish_transcript_plusCDSmerged_FixnonfirstexonATG.gff3";

#goto Jump;

if($test_mode && $test_mode eq '1'){
	goto END2;
}

unless(-e $ref_dnaseq){
	system("ln -s ../$ref_dnaseq ./");
}
if($hint_seq ne '-' && -e "../$hint_seq" && ! -e $hint_seq){
	system("ln -s ../$hint_seq ./");
}

#---------------------------------------------------------//
#read quality control
print "\n#---------------------------------------------------------//\n";
if($ONT_drnaseq && -e $ONT_drnaseq){
	print "! quality control of fastq data...\n";
	unless(-e "drnaseq.fastq.gz"){
		my @Fq;
		my @files = split(/,/, $ONT_drnaseq);
		my $numf = @files;
		
		my $d = int($numf / $cpu) + 1;
		for(my $i = 0; $i < $d; $i++){
			my $p0 = $i * $cpu;
			my $p1 = ($i + 1) * $cpu;
			
			my $thrs = [];
			for(my $j = $p0; $j < $p1; $j++){
				if($files[$j]){
					my $each_rfile = $files[$j];
					$each_rfile =~ s/\.fastq.gz//;
					$each_rfile =~ s/\.fq.gz//;
					$each_rfile =~ s/\.fastq//;
					$each_rfile =~ s/\.fq//;
					$each_rfile .= "_qc.fastq";
					
					if($each_rfile eq $files[$j]){
	#						print "! error : file name identical [$files[$j]] [$each_rfile]\n";
						next;
					}
					if(-e $each_rfile){
						system("rm $each_rfile");
					}
					
					my $thr = threads->create(\&Findseq, $files[$j], $each_rfile, 20, $j);
					push(@{$thrs}, $thr);
				}
			}
			foreach my $thr (@{$thrs}){
				my $each_rfile = $thr->join();
				push(@Fq, $each_rfile);
			}
		}
		
		if($numf > 1){
			my $cmdcat = "cat ".join(" ", @Fq)." | gzip -c > drnaseq.fastq.gz";
			system($cmdcat);
		}
		else{
			system("mv $Fq[0] drnaseq.fastq");
			system("gzip drnaseq.fastq");
		}
	}
	else{
		print "! [drnaseq.fastq.gz] already exists, skipping...\n";
	}
	
	$ONT_drnaseq = "drnaseq.fastq.gz";
}

if($ONT_cdnaseq && -e $ONT_cdnaseq){
	print "! quality control of fastq data...\n";
	unless(-e "cdnaseq.fastq.gz"){
		my @Fq;
		my @files = split(/,/, $ONT_cdnaseq);
		my $numf = @files;
		
		my $d = int($numf / $cpu) + 1;
		for(my $i = 0; $i < $d; $i++){
			my $p0 = $i * $cpu;
			my $p1 = ($i + 1) * $cpu;
			
			my $thrs = [];
			for(my $j = $p0; $j < $p1; $j++){
				if($files[$j]){
					my $each_rfile = $files[$j];
					$each_rfile =~ s/\.fastq.gz//;
					$each_rfile =~ s/\.fq.gz//;
					$each_rfile =~ s/\.fastq//;
					$each_rfile =~ s/\.fq//;
					$each_rfile .= "_qc.fastq";
					
					if($each_rfile eq $files[$j]){
	#						print "! error : file name identical [$files[$j]] [$each_rfile]\n";
						next;
					}
					if(-e $each_rfile){
						system("rm $each_rfile");
					}
					
					push(@Fq, $each_rfile);
					my $thr = threads->create(\&Findseq_with_polyAtail, $files[$j], $each_rfile, 100, 30, 26, $j);
					push(@{$thrs}, $thr);
				}
			}
			foreach my $thr (@{$thrs}){
				my $each_rfile = $thr->join();
			}
		}
		
		if($numf > 1){
			my $cmdcat = "cat ".join(" ", @Fq)." | gzip -c > cdnaseq.fastq.gz";
			system($cmdcat);
		}
		else{
			system("mv $Fq[0] cdnaseq.fastq");
			system("gzip cdnaseq.fastq");
		}
	}
	else{
		print "! [cdnaseq.fastq.gz] already exists, skipping...\n";
	}
	
	$ONT_cdnaseq = "cdnaseq.fastq.gz";
}

if($isoseq_flnc && -e $isoseq_flnc){
	print "! preparing data... ($mode)\n";
	unless(-e "isoseq.fastq.gz"){
		my @Fq;
		my @files = split(/,/, $isoseq_flnc);
		my $numf = @files;
		
		my $d = int($numf / $cpu) + 1;
		for(my $i = 0; $i < $d; $i++){
			my $p0 = $i * $cpu;
			my $p1 = ($i + 1) * $cpu;
			
			my $thrs = [];
			for(my $j = $p0; $j < $p1; $j++){
				if($files[$j]){
					my $each_rfile = $files[$j];
					$each_rfile =~ s/\.fasta.gz//;
					$each_rfile =~ s/\.fa.gz//;
					$each_rfile =~ s/\.fasta//;
					$each_rfile =~ s/\.fa//;
					$each_rfile .= "_qc.fastq";
					
					if($each_rfile eq $files[$j]){
	#						print "! error : file name identical [$files[$j]] [$each_rfile]\n";
						next;
					}
					if(-e $each_rfile){
						system("rm $each_rfile");
					}
					
					push(@Fq, $each_rfile);
					my $thr = threads->create(\&Fasta2fastq, $files[$j], $each_rfile, 1, $j);
					push(@{$thrs}, $thr);
				}
			}
			foreach my $thr (@{$thrs}){
				my $each_rfile = $thr->join();
			}
		}
		
		if($numf > 1){
			my $cmdcat = "cat ".join(" ", @Fq)." | gzip -c > isoseq.fastq.gz";
			system($cmdcat);
		}
		else{
			system("mv $Fq[0] isoseq.fastq");
			system("gzip isoseq.fastq");
		}
	}
	else{
		print "! [isoseq.fastq] already exists, skipping...\n";
	}
	
	$isoseq_flnc = "isoseq.fastq.gz";
}

#---------------------------------------------------------//
#Pinfish
my @RF;
if($ONT_drnaseq && -e $ONT_drnaseq){
	print "\n#---------------------------------------------------------//\n";
	print "! predict gene structure with pinfish (1st round)...\n";
	print "! query = [$ONT_drnaseq]\n";
	my @CS;
	push(@CS, 10);
	push(@CS, 5);
	push(@CS, 3);
	push(@CS, 2);
	
	foreach my $cs (@CS){
		my $rfasta = "./Pinfish_1st/pinfish_exons_q-drnaseq_cs-$cs.fasta";
		unless(-e $rfasta){
			my $cmd_pinfish = "perl $script_path/script/Pinfish.pl $hbinpath->{minimap2} $hbinpath->{cluster_gff} $hbinpath->{collapse_partials} $hbinpath->{polish_clusters} $hbinpath->{spliced_bam2gff} $hbinpath->{samtools} $hbinpath->{gffread} Pinfish_1st $ref_dnaseq $ONT_drnaseq y 0 1000 $cs n n $cpu y";
			print "! cmd = [$cmd_pinfish]\n";
			if(system("$cmd_pinfish") != 0){
				print "! failed.\n";
				die;
			}
		}
		else{
			print "! [$rfasta] already exists.\n";
		}
		my $cnt_seq = Countseq($rfasta);
		if($cnt_seq >= $expect_numgene){
			last;
		}
		push(@RF, $rfasta);
	}
}

if($ONT_cdnaseq && -e $ONT_cdnaseq){
	print "\n#---------------------------------------------------------//\n";
	print "! predict gene structure with pinfish (1st round)...\n";
	print "! query = [$ONT_cdnaseq]\n";
	my @CS;
	if($mode eq 'ONT'){
		push(@CS, 10);
		push(@CS, 5);
	}
	else{
#		push(@CS, 40);
#		push(@CS, 20);
		push(@CS, 10);
		push(@CS, 5);
	}
	
	foreach my $cs (@CS){
		my $rfasta = "./Pinfish_1st/pinfish_exons_q-cdnaseq_cs-$cs.fasta";
		unless(-e $rfasta){
			my $cmd_pinfish = "perl $script_path/script/Pinfish.pl $hbinpath->{minimap2} $hbinpath->{cluster_gff} $hbinpath->{collapse_partials} $hbinpath->{polish_clusters} $hbinpath->{spliced_bam2gff} $hbinpath->{samtools} $hbinpath->{gffread} Pinfish_1st $ref_dnaseq $ONT_cdnaseq y 0 1000 $cs n n $cpu y";
			print "! cmd = [$cmd_pinfish]\n";
			if(system("$cmd_pinfish") != 0){
				print "! failed.\n";
				die;
			}
		}
		else{
			print "! [$rfasta] already exists.\n";
		}
		my $cnt_seq = Countseq($rfasta);
		if($cnt_seq >= $expect_numgene){
			last;
		}
		push(@RF, $rfasta);
	}
}

if($isoseq_flnc && -e $isoseq_flnc){
	print "\n#---------------------------------------------------------//\n";
	print "! predict gene structure with pinfish (1st round)...\n";
	print "! query = [$isoseq_flnc]\n";
	my @CS;
	if($mode eq 'ONT'){
		push(@CS, 10);
		push(@CS, 5);
	}
	else{
#		push(@CS, 40);
#		push(@CS, 20);
		push(@CS, 10);
		push(@CS, 5);
	}
	
	foreach my $cs (@CS){
		my $rfasta = "./Pinfish_1st/pinfish_exons_q-isoseq_cs-$cs.fasta";
		unless(-e $rfasta){
			my $cmd_pinfish = "perl $script_path/script/Pinfish.pl $hbinpath->{minimap2} $hbinpath->{cluster_gff} $hbinpath->{collapse_partials} $hbinpath->{polish_clusters} $hbinpath->{spliced_bam2gff} $hbinpath->{samtools} $hbinpath->{gffread} Pinfish_1st $ref_dnaseq $isoseq_flnc y 0 1000 $cs n n $cpu y";
			print "! cmd = [$cmd_pinfish]\n";
			if(system("$cmd_pinfish") != 0){
				print "! failed.\n";
				die;
			}
		}
		else{
			print "! [$rfasta] already exists.\n";
		}
		my $cnt_seq = Countseq($rfasta);
		if($cnt_seq >= $expect_numgene){
			last;
		}
		push(@RF, $rfasta);
	}
}

if(-e $hint_seq){
	push(@RF, $hint_seq);
}

my $m = 10;
my $rfasta_cmb = "pseudo_exons_combined_x".$m.".fasta";
Combine_and_multiply(\@RF, $rfasta_cmb, $m);
print "! finished Pinfish (1st)...\n";

#---------------------------------------------------------//
print "\n#---------------------------------------------------------//\n";
print "! predict gene structure with pinfish (2nd round)...\n";
my $cmd_pinfish2 = "perl $script_path/script/Pinfish.pl $hbinpath->{minimap2} $hbinpath->{cluster_gff} $hbinpath->{collapse_partials} $hbinpath->{polish_clusters} $hbinpath->{spliced_bam2gff} $hbinpath->{samtools} $hbinpath->{gffread} Pinfish_2nd $ref_dnaseq $rfasta_cmb y 1 1000 10 n n $cpu y";
print "! cmd = [$cmd_pinfish2]\n";
if(system("$cmd_pinfish2") != 0){
	print "! failed.\n";
	die;
}

my $pinfish_gff = "pinfish_transcript.gff";
my $rgff_pinfish = "./Pinfish_2nd/collapsed_output_q-"."pseudo_exons_combined_x".$m."_cs-10.gff";
if(-e $rgff_pinfish){
	system("cp $rgff_pinfish $pinfish_gff");
}
print "! finished Pinfish (2nd)...\n";
CleanUp($rfasta_cmb);

#---------------------------------------------------------//
print "\n#---------------------------------------------------------//\n";
print "! searching for ORF and verify protein sequence with hmmsearch...\n";
unless(-e $lineage){
	print "! missing required directory [$lineage], abort script...\n";
	goto END;
}

my $cmd_attachORF = "perl $script_path/script/AttachORFinfo.pl $script_path/script $lineage $hbinpath->{hmmsearch} $hbinpath->{gffread} $hbinpath->{blastn} $hbinpath->{blastp} $hbinpath->{makeblastdb} AttachORFinfo_1 $pinfish_gff $ref_dnaseq $cpu y";
print "! cmd = [$cmd_attachORF]\n";
if(system("$cmd_attachORF") != 0){
	print "! failed.\n";
	die;
}

unless(-e $rgff_merged1){
	print "! missing result file: [$merged_gff1] | error happens after AttachORFinfo.pl ..., stop script.\n";
}
else{
	system("cp $rgff_merged1 $merged_gff1");
}

unless(-e $rgff_merged2){
	print "\n#---------------------------------------------------------//\n";
	my $cmd_recheck = "perl $script_path/script/Recheck.pl $script_path/script $lineage $hbinpath->{hmmsearch} $hbinpath->{gffread} AttachORFinfo_2 $merged_gff1 $ref_dnaseq $cpu y";
	print "! cmd = [$cmd_recheck]\n";
	if(system("$cmd_recheck") != 0){
		print "! failed.\n";
		die;
	}
}
else{
	print "! [$rgff_merged2] already present, skip Recheck...\n";
}

Jump:{
	print "\n";
}

unless(-e $rgff_merged2){
	system("cp $merged_gff1 $merged_gff2");
}
else{
	system("cp $rgff_merged2 $merged_gff2");
}
CleanUp($pinfish_gff);
CleanUp($merged_gff1);

#---------------------------------------------------------//
print "\n#---------------------------------------------------------//\n";
print "! searching for confident protein sequences based on blast...\n";
my $cmd_keepseq = "perl $script_path/script/KeepConfident.pl $script_path/script $prot_dbseq $nucl_dbseq $lineage $hbinpath->{hmmsearch} $hbinpath->{gffread} $hbinpath->{blastn} $hbinpath->{blastp} $hbinpath->{makeblastdb} KeepConfident $merged_gff2 $ref_dnaseq $wdir $cpu y";
print "! cmd = [$cmd_keepseq]\n";
if(system("$cmd_keepseq") != 0){
	print "! failed.\n";
	die;
}

CleanUp($merged_gff2);
CleanUp($ref_dnaseq);
CleanUp($hint_seq);
CleanUp($nucl_dbseq);
CleanUp($prot_dbseq);

#---------------------------------------------------------//
END:{
	print "\n! End of script. Bye.\n";
}
END2:{
	print "\n";
	my $end2 = 1;
}

######################################################################
#---------------------------------------------------------------------
sub Countseq{
my $file = shift;

my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
}
else{
	open($fh, "<", $file) or die;
}

my $read_cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	my @A = split(//, $line);
	if($line =~ /\>/){
		$read_cnt++;
	}
}
close $fh;

print "! [$read_cnt] seq entries in [$file]\n";

return $read_cnt;
}


#---------------------------------------------------------------------
sub Fasta2fastq{
my $file = shift;
my $rfile = shift;
my $multiply = shift;
my $t = shift;

if(-e $rfile){
	print " thread [$t] : [$rfile] already exists, skip...\n";
	return;
}

print " thread [$t] : reading [$file]...\n";
my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
}
else{
	open($fh, "<", $file) or die;
}

my $converted = "";
my $read_cnt = 0;
my $seg = 100000;
my $add = $seg;
my $ID;
my $seq;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	my @A = split(//, $line);
	if($line =~ /\>/){
		$line =~ s/\>//g;
		my @tmp = split(/\s/, $line);
		$line = $tmp[0];
		
		unless($read_cnt == 0){
			my $qual;
			my $ln = length($seq);
			for(my $i = 0; $i < $ln; $i++){
				$qual .= "I";
			}
			my $r = $ID."\n".$seq."\n+\n".$qual."\n";
			
			for(my $i = 0; $i < $multiply; $i++){
				$converted .= $r;
			}
		}
		
		$ID = "@".$line;
		$seq = "";
		$read_cnt++;
		
		if($read_cnt == $seg){
#			print " [$read_cnt] : $file\n";
			
			if($converted){
				open(my $rfh, ">>", $rfile) or die;
				print $rfh $converted;
				close $rfh;
				$converted = "";
			}
			
			$seg += $add;
		}
	}
	else{
		$seq .= $line;
	}
}
close $fh;

if($seq){
	my $qual;
	my $ln = length($seq);
	for(my $i = 0; $i < $ln; $i++){
		$qual .= "I";
	}
	my $r = $ID."\n".$seq."\n+\n".$qual."\n";
	
	for(my $i = 0; $i < $multiply; $i++){
		$converted .= $r;
	}
}
if($converted){
	open(my $rfh, ">>", $rfile) or die;
	print $rfh $converted;
	close $rfh;
	$converted = "";
}

#print "! output [$rfile] : $read_cnt reads.\n";

}


#---------------------------------------------------------------------
sub Findseq_with_polyAtail{
my $file = shift;
my $rfile = shift;
my $lenth = shift;
my $search_len = shift;
my $lenth_polyA = shift;
my $t = shift;

print "! reading [$file]...\n";
my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
}
else{
	open($fh, "<", $file) or die;
}

my $nfasta = "";
my $bfasta = "";
my $l1;
my $l2;
my $l3;
my $l4;
my $cnt = 0;
my $nread = 0;
my $ncnt = 0;
my $bcnt = 0;
my $lcnt = 0;
my $total_len = 0;
my $total_nlen = 0;
my $total_blen = 0;
my $total_llen = 0;
my $seg = 10000;
my $add = $seg;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($cnt%4 == 0){
		$l1 = $line;
	}
	elsif($cnt%4 == 1){
		$l2 = $line;
	}
	elsif($cnt%4 == 2){
		$l3 = $line;
	}
	elsif($cnt%4 == 3){
		$l4 = $line;
		$nread++;
		
		if($nread > 0){
			my $len = length($l2);
			if($len - $search_len >= $lenth){
				my $five_prime_seq = substr($l2, 0, $search_len);
				my $three_prime_seq = substr($l2, $len - $search_len);
				
				$five_prime_seq =~ tr/atcgn/ATCGN/;
				$five_prime_seq =~ tr/A//d;
				$five_prime_seq =~ tr/C//d;
				$five_prime_seq =~ tr/G//d;
				$five_prime_seq =~ tr/N//d;
				
				$three_prime_seq =~ tr/atcgn/ATCGN/;
				$three_prime_seq =~ tr/C//d;
				$three_prime_seq =~ tr/G//d;
				$three_prime_seq =~ tr/T//d;
				$three_prime_seq =~ tr/N//d;
				
				my $len5 = length($five_prime_seq);
				my $len3 = length($three_prime_seq);
				
				my @chars = split(//, $l4);
				my $avrQ = 10;
	#			my $avrQ = 0;
	#			foreach my $ch (@chars){
	#				my $Q = ord($ch) - 33;
	#				$avrQ += $Q;
	#			}
	#			$avrQ = $avrQ / $len;
				
				if($len5 >= $lenth_polyA && $len3 < ($lenth_polyA / 2)){
					# e.g. TTTTTTTTTTATTTTTTTTTTTTxxxxxxxxxxxxxxxxxxxxxxxx
					
					$l2 =~ tr/acgt/ACGT/;
					$l2 =~ tr/ACGT/TGCA/;
					$l2 = reverse($l2);
					$l4 = reverse($l4);
					
					$nfasta .= $l1."\n";
					$nfasta .= $l2."\n";
					$nfasta .= $l3."\n";
					$nfasta .= $l4."\n";
					
					$ncnt++;
					$total_nlen += $len;
				}
				elsif($len5 < ($lenth_polyA / 2) && $len3 >= $lenth_polyA){
					# e.g. xxxxxxxxxxxxxxxxxxxxxxxxAAAAAAAAAAAAAATAAAAAAAA
					
					$l2 =~ tr/acgt/ACGT/;
					
					$nfasta .= $l1."\n";
					$nfasta .= $l2."\n";
					$nfasta .= $l3."\n";
					$nfasta .= $l4."\n";
					
					$ncnt++;
					$total_nlen += $len;
				}
				
				$total_len += $len;
			}
			
			if($nread == $seg){
				if($nfasta){
					open(my $rfh1, ">>", $rfile);
					print $rfh1 $nfasta;
					close $rfh1;
				}
				
				$nfasta = "";
				$seg += $add;
			}
		}
	}
	$cnt++;
}
close $fh;

if($nfasta){
	open(my $rfh1, ">>", $rfile);
	print $rfh1 $nfasta;
	close $rfh1;
#	print "! output [$rfile]\n";
}

print "! [$file] | [$ncnt] reads with length >= [$lenth] bp : [$total_nlen] bp\n";

return $rfile;
}


#---------------------------------------------------------------------
sub Findseq{
my $file = shift;
my $rfile = shift;
my $lenth = shift;
my $t = shift;

print "! reading [$file]...\n";
my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
}
else{
	open($fh, "<", $file) or die;
}

my $nfasta = "";
my $l1;
my $l2;
my $l3;
my $l4;
my $cnt = 0;
my $nread = 0;
my $ncnt = 0;
my $total_len = 0;
my $total_nlen = 0;
my $seg = 10000;
my $add = $seg;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($cnt%4 == 0){
		$l1 = $line;
	}
	elsif($cnt%4 == 1){
		$l2 = $line;
	}
	elsif($cnt%4 == 2){
		$l3 = $line;
	}
	elsif($cnt%4 == 3){
		$l4 = $line;
		$nread++;
		
		if($nread > 0){
			my $len = length($l2);
			if($len >= $lenth){
				$nfasta .= $l1."\n";
				$nfasta .= $l2."\n";
				$nfasta .= $l3."\n";
				$nfasta .= $l4."\n";
				
				$ncnt++;
				$total_nlen += $len;
			}
			
			if($nread == $seg){
				if($nfasta){
					open(my $rfh1, ">>", $rfile);
					print $rfh1 $nfasta;
					close $rfh1;
				}
				
				$nfasta = "";
				$seg += $add;
			}
		}
	}
	$cnt++;
}
close $fh;

if($nfasta){
	open(my $rfh1, ">>", $rfile);
	print $rfh1 $nfasta;
	close $rfh1;
}

print "! [$file] | [$ncnt] reads with length >= [$lenth] bp : [$total_nlen] bp\n";

return $rfile;
}


#---------------------------------------------------------------------
sub QPrefix{
my $pref = shift;

if($pref =~ /\.fasta/){
	$pref =~ s/\.fasta//;
}
elsif($pref =~ /\.fastq/){
	$pref =~ s/\.fastq//;
}
elsif($pref =~ /\.fa/){
	$pref =~ s/\.fa//;
}
if($pref =~ /\.gz/){
	$pref =~ s/\.gz//;
}

return $pref;
}


#---------------------------------------------------------------------
sub CpDefaults{
my $wdir = shift;
my $path = shift;

if($path && -e $path){
	my @tmp = split(/\//, $path);
	my $n = @tmp;
	my $file = $tmp[$n - 1];
	
	unless(-e "./$wdir/$file"){
		system("cp $path ./$wdir/$file");
	}
	if($file =~ /\.gz/){
		system("gunzip ./$wdir/$file");
		$file =~ s/\.gz//;
	}
	return $file;
}
else{
	return "-";
}

}


#---------------------------------------------------------------------
sub LnDefaults{
my $wdir = shift;
my $path = shift;

if($path && -e $path){
	my @tmp = split(/\//, $path);
	my $n = @tmp;
	my $file = $tmp[$n - 1];
	
	unless(-e "./$wdir/$file"){
		system("ln -s $path ./$wdir/$file");
	}
	return $file;
}
else{
	return "-";
}

}


#---------------------------------------------------------------------
sub LnFile{
my $file = shift;

if($file && $file ne 'null'){
	my $fname = $file;
	if($file =~ /\//){
		my @D = split(/\//, $file);
		my $nD = @D;
		$fname = $D[$nD - 1];
	}
	
	if(! -e $fname){
		if($file =~ /\// && -e $file){
			system("ln -s $file ./");
		}
		elsif(-e "../$fname"){
			system("ln -s ../$fname ./");
		}
	}
	return $fname;
}
else{
	return "-";
}

}


#---------------------------------------------------------------------
sub CopyFiles{
my $wdir = shift;
my $path = shift;

if($path && -e $path){
	my @tmp = split(/\//, $path);
	my $n = @tmp;
	my $file = $tmp[$n - 1];
	
	unless(-e "./$wdir/$file"){
		system("cp $path ./$wdir");
	}
	return $file;
}
else{
	return "-";
}

}


#---------------------------------------------------------------------
sub Checkfastq{
my $file = shift;
my $th = shift;

my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
}
else{
	open($fh, "<", $file) or die;
}

my $check = "false";
my $cnt = 0;
my $rcnt = 0;
my $seg = 10000;
my $total_bp = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
		next;
	}
	elsif($cnt == 0 && $line =~ /\>/){
		print "! [$file] appears to be fasta. Please use fastq as input.\n";
		return $check;
	}
	
	my $tmpl = $line."t";
	
	if($tmpl ne 't'){
		if($cnt%4 == 1){
			$rcnt++;
			$total_bp += length($line);
		}
	}
	
	if($rcnt == $seg){
		last;
	}
	$cnt++;
}
close $fh;

if($rcnt > 0){
	my $avr = $total_bp / $rcnt;
	if($avr >= $th){
		$check = "true";
	}
}

if($check eq 'false'){
	print "! [$file] appears to be short read with average seq length < $th bp. Please use longer reads.\n";
}

return $check;
}


#---------------------------------------------------------------------
sub CleanUp{
my $file = shift;

if($file && -e $file){
	system("rm $file");
}

}


#---------------------------------------------------------------------
sub Combine_and_multiply{
my $RF = shift;
my $rfile = shift;
my $m = shift;

my $nfasta = "";
foreach my $file (@{$RF}){
	print " - combining [$file]...\n";
	open(my $fh, "<", $file) or die;
	my $ID;
	my $seq;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line =~ />/){
			if($seq){
				for(my $i = 0; $i < $m; $i++){
					my $nID = $ID."_".$i;
					$nfasta .= ">".$nID."\n".$seq."\n";
				}
			}
			
			$ID = $line;
			$ID =~ s/\>//;
			my @tmp = split(/\s/, $ID);
			$ID = $tmp[0];
			$seq = "";
		}
		else{
			if($line){
				$seq .= $line;
			}
		}
	}
	close $fh;

	if($seq){
		for(my $i = 0; $i < $m; $i++){
			my $nID = $ID."_".$i;
			$nfasta .= ">".$nID."\n".$seq."\n";
		}
	}
}

if($nfasta){
	open(my $rfh, ">", $rfile);
	print $rfh $nfasta;
	close $rfh;
}

}


#---------------------------------------------------------------------
sub Search_app{
my $hbin = shift;
my $APP = shift;
my $hpath = shift;
my $tmp = "_Search_app_temp.txt";

my $hash = {};
foreach my $app (@{$APP}){
	my $Bin = $hbin->{$app};
	if($hpath->{$app} && -e $hpath->{$app}){
		my @F = glob("$hpath->{$app}/*");
		foreach my $bin (@{$Bin}){
			foreach my $f (@F){
				if($f =~ /$bin/){
					$hash->{$bin} = $f;
				}
			}
		}
	}
	else{
		foreach my $bin (@{$Bin}){
			system("which $bin > $tmp");
			
			open(my $fh, "<", $tmp);
			while(my $line = <$fh>){
				$line =~ s/\n//;
				$line =~ s/\r//;
				
				if($line && $line =~ /$bin/i){
					$hash->{$bin} = $line;
				}
			}
			close $fh;
			
			system("rm $tmp");
		}
	}
	
	foreach my $bin (@{$Bin}){
		if($hash->{$bin} && -e $hash->{$bin}){
			print " [$bin] = [$hash->{$bin}] <OK>\n";
		}
		else{
			print " NOT found [$bin], please check PATH\n";
			$hash->{err} += 1;
		}
	}
}
print "\n";

return $hash;
}


#---------------------------------------------------------------------
sub Search_singularity_app{
my ($hbinpath, $path_sif, $app, $wpath, $host, $HOME, $user, $token) = @_;

my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
}
if(defined $token){
	$tmp .= "_".$token;
}

my $cmd = "";
my $hapath = {};
if($path_sif && -e $path_sif){
	$cmd = "which singularity > $tmp 2>&1";
	if(system($cmd) != 0){
		print "! error : unable to find path of singularity...\n";
		$hbinpath->{err} += 1;
	}
	
	open(my $fh, "<", $tmp);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line){
			my @A = split(/\//, $line);
			my $numA = @A;
			if($A[$numA - 1] eq 'singularity'){
	#			print " [singularity] = [$line] <OK>\n";
				$hbinpath->{singularity} = $line;
				last;
			}
		}
	}
	close $fh;
	system("rm $tmp");
	
	if(! $hbinpath->{singularity} || ! -e $hbinpath->{singularity}){
		print " NOT found [singularity], please check PATH\n";
		$hbinpath->{err} += 1;
	}
}
else{
	$cmd = "which $app > $tmp 2>&1";
	if($app eq 'augustus-3.5.0'){
		$cmd = "which augustus | grep '3\\.5\\.\\0' > $tmp 2>&1";
	}
	if($app eq 'evidence_modeler' && -e '/usr/local/EVM-1.1.1/evidence_modeler.pl'){
		$cmd = "ls /usr/local/EVM-1.1.1/evidence_modeler.pl > $tmp 2>&1";
	}
	if($app eq 'EVM_to_GFF3' && -e '/usr/local/EVM-1.1.1/EvmUtils/EVM_to_GFF3.pl'){
		$cmd = "ls /usr/local/EVM-1.1.1/EvmUtils/EVM_to_GFF3.pl > $tmp 2>&1";
	}
	if(system($cmd) != 0){
		$cmd = "which $app".".pl > $tmp 2>&1";
		if(system($cmd) != 0){
			$cmd = "which $app".".sh > $tmp 2>&1";
			if(system($cmd) != 0){
				$cmd = "err";
			}
		}
	}
	if($cmd eq 'err'){
		print "! error : unable to find path of [$app]...\n";
	}
	
	open(my $fh, "<", $tmp);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line){
			my @A = split(/\//, $line);
			my $numA = @A;
			if($A[$numA - 1] eq $app || $A[$numA - 1] eq "$app.pl" || $A[$numA - 1] eq "$app.sh"){
				$hapath->{$app} = $line;
				last;
			}
			elsif($app eq 'augustus-3.5.0' && $line =~ /augustus/){
				$hapath->{$app} = $line;
				last;
			}
		}
	}
	close $fh;
	system("rm $tmp");
	
	if(! $hapath->{$app}){
		print " NOT found [$app], please check PATH\n";
		$hbinpath->{err} += 1;
	}
}

if($hapath->{$app} || ($path_sif && -e $path_sif && ! $hbinpath->{err}) ){
	$cmd = "";
	if($app eq 'vg'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app version > $tmp 2>&1";
		}
	}
	elsif($app eq 'bowtie2' || $app eq 'gatk' || $app eq 'hisat2' || $app eq 'stringtie' || $app eq 'minimap2' || $app eq 'sniffles' || $app eq 'matcher' || $app eq 'plink' || $app eq 'plink2' || $app eq 'vcftools' || $app eq 'lastal' || $app eq 'last-split' || $app eq 'lastdb' || $app eq 'busco' || $app eq 'miniprot' || $app eq 'cactus-pangenome'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} --version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app --version > $tmp 2>&1";
		}
	}
	elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} --version | grep $app > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app --version | grep $app > $tmp 2>&1";
		}
	}
	elsif($app eq 'gffread' || $app eq 'hisat2_extract_splice_sites.py' || $app eq 'htseq-count' || $app eq 'clustalw' || $app eq 'maf-convert' || $app eq 'hmmsearch' || $app eq 'cluster_gff' || $app eq 'collapse_partials' || $app eq 'polish_clusters' || $app eq 'spliced_bam2gff' || $app eq 'cmscan' || $app eq 'tRNAscan-SE'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} -h > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app -h > $tmp 2>&1";
		}
	}
	elsif($app eq 'blastn' || $app eq 'blastp' || $app eq 'blastx' || $app eq 'makeblastdb'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} -version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app -version > $tmp 2>&1";
		}
	}
	elsif($app eq 'gth'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} -version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif /usr/local/gth-1.7.0/bin/gth -version > $tmp 2>&1";
		}
	}
	elsif($app eq 'paftools.js'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif /opt/miniconda3/bin/k8 /opt/miniconda3/bin/paftools.js > $tmp 2>&1";
		}
	}
	elsif($app eq 'blat'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app > $tmp 2>&1";
		}
	}
	elsif($app eq 'blat2hints'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app.pl > $tmp 2>&1";
		}
	}
	elsif($app eq 'busco'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} -v > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app -v > $tmp 2>&1";
		}
	}
	elsif($app eq 'augustus-3.5.0'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} --version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif /usr/local/augustus-3.5.0/bin/augustus --version > $tmp 2>&1";
		}
	}
	elsif($app eq 'braker'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} --version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app.pl --version > $tmp 2>&1";
		}
	}
	elsif($app eq 'evidence_modeler'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif /usr/local/EVM-1.1.1/evidence_modeler.pl > $tmp 2>&1";
		}
	}
	elsif($app eq 'EVM_to_GFF3'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif /usr/local/EVM-1.1.1/EvmUtils/EVM_to_GFF3.pl > $tmp 2>&1";
		}
	}
	elsif($app eq 'interproscan'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} -version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app.sh -version > $tmp 2>&1";
		}
	}
	elsif($app =~ /jvarkit\.jar/){
		if($hapath->{$app}){
			$cmd = "java -jar $hapath->{$app} --version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/ngstools/jvarkit.jar --version > $tmp 2>&1";
		}
	}
	elsif($app =~ /\.jar/){
		if($hapath->{$app}){
			$cmd = "java -jar $hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/bin/$app > $tmp 2>&1";
		}
	}
	
	if($cmd){
		system($cmd);
		
		my @WD = split(/\//, $wpath);
		my $spath = "/".$WD[1];
		if($WD[2]){
			$spath .= "/".$WD[2];
		}
		
		my $app_judge = "false";
		open(my $fh, "<", $tmp);
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if(! $line || $line =~ /executable file not found/){
				next;
			}
			
			if($app eq 'vg' && $line =~ /vg version/){
				$line =~ s/vg version //;
				$line =~ s/ \"Annicco\"//;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'java' && $line =~ /openjdk /){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gatk' && $line =~ /The Genome Analysis Toolkit /){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'bowtie2' && $line =~ /bowtie2-align-s version/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
					$hbinpath->{bt2build} = "LC_ALL=C singularity exec --bind $spath $path_sif bowtie2-build";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'hisat2' && $app ne 'hisat2_extract_splice_sites.py' && $line =~ /hisat2-align-s version/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
					$hbinpath->{bt2build} = "LC_ALL=C singularity exec --bind $spath $path_sif hisat2-build";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'stringtie' && $line =~ /2.2.2/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix' || $app eq 'matcher'){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /plink/ && $line =~ /PLINK v\d{1}.\d{1}/){
				$line =~ s/PLINK v//;
				my @tmp = split(/\s/, $line);
				$line = $tmp[0];
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'vcftools' && $line =~ /VCFtools \(\d{1,2}\.\d{1,2}\.\d{1,2}\)/){
				$line =~ s/VCFtools \(//;
				$line =~ s/\)//;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'miniprot' && $line =~ /\d{1,2}\.\d{1,2}-r\d{1,3}/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gth' && $line =~ /gth \(GenomeThreader\) 1\.7\.0/){
				$line =~ s/gth \(GenomeThreader\) //;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'blat' && $line =~ /blat - Standalone BLAT v\. 35x1/){
				$line =~ s/blat - Standalone BLAT v\. //;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'blat2hints' && $line =~ /Usage: /){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app.pl";
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif( ($app eq 'lastal' || $app eq 'last-split' || $app eq 'lastdb') && ($line =~ /lastal \d{1,4}/ || $line =~ /last-split \d{1,4}/ || $line =~ /lastdb \d{1,4}/) ){
				$line =~ s/lastal //;
				$line =~ s/last-split //;
				$line =~ s/lastdb //;
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/g;
				
				if($hapath->{$app}){
					$hbinpath->{$app_prefix} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'minimap2' || $app eq 'sniffles'){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'hisat2_extract_splice_sites.py' && $line =~ /USAGE/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gffread' && $line =~ /USAGE/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'busco' && $line =~ /BUSCO \d{1}.\d{1}.\d{1}/){
				$line =~ s/BUSCO //;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'cactus-pangenome' && $line =~ /9.\d{1}.\d{1}/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'htseq-count' && $line =~ /version 2\./i){
				my @tmp = split(/version /, $line);
				$line = "ver. ".$tmp[1];
				my $appmod = 'htseq_count';
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$appmod}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$appmod});
				$hbinpath->{$appmod} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif( ($app eq 'blastn' || $app eq 'blastp' || $app eq 'blastx' || $app eq 'makeblastdb') && ($line =~ /blast\D{1}: \d{1}.\d{1,2}/ || $line =~ /makeblastdb: \d{1}.\d{1,2}/) ){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				
				my @tmp = split(/: /, $line);
				if($tmp[1]){
					print " [$app] = [$hbinpath->{$app}] <OK> ($tmp[1])\n";
					
					my @PD = split(/\s/, $hbinpath->{$app});
					$hbinpath->{$app} = join(",", @PD);
					
					$app_judge = "true";
					last;
				}
			}
			elsif($app eq 'clustalw' && $line =~ /CLUSTAL 2\./i){
				my @tmp = split(/ Multiple Sequence Alignments/, $line);
				$tmp[0] =~ s/CLUSTAL//gi;
				$tmp[0] =~ s/\s//g;
				$line = "ver. ".$tmp[0];
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'maf-convert' && $line =~ /Read MAF-format alignments/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/;
				
				if($hapath->{$app}){
					$hbinpath->{$app_prefix} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'paftools.js' && $line =~ /Usage: paftools.js/i){
				my $app_prefix = $app;
				$app_prefix =~ s/\./_/;
				
				if($hapath->{$app}){
					$hbinpath->{$app_prefix} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif /opt/miniconda3/bin/k8 /opt/miniconda3/bin/paftools.js";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'braker' && $line =~ /braker.pl version 3/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app.pl";
				}
				
				$line =~ s/braker\.pl version //;
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'cluster_gff' || $app eq 'collapse_partials' || $app eq 'polish_clusters' || $app eq 'spliced_bam2gff'){
				if($line =~ /USAGE/i){
					if($hapath->{$app}){
						$hbinpath->{$app} = $hapath->{$app};
					}
					else{
	
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
					}
					print " [$app] = [$hbinpath->{$app}] <OK>\n";
					
					my @PD = split(/\s/, $hbinpath->{$app});
					$hbinpath->{$app} = join(" ", @PD);
					
					$app_judge = "true";
					last;
				}
			}
			elsif($app eq 'hmmsearch' && $line =~ /HMMER 3\.\d/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				
				my @tmpL = split(/ \(/, $line);
				$tmpL[0] =~ s/\# //;
				print " [$app] = [$hbinpath->{$app}] <OK> ($tmpL[0])\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /augustus-3\.5\./ && $line =~ /AUGUSTUS \(3\./i){
				my $app_str = "/usr/local/augustus-3.3.2/bin/augustus";
				if($app =~ /augustus-3\.5\./){
					$app_str = "/usr/local/augustus-3.5.0/bin/augustus";
				}
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app_str";
				}
				
				$line =~ s/AUGUSTUS \(//;
				$line =~ s/\) is a gene prediction tool.//;
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				if($app =~ /augustus-3\.5\./){
					$hbinpath->{augustus350} = join(" ", @PD);
				}
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'evidence_modeler' && $line =~ /Evidence Modeler/i){
				my $app_str = "/usr/local/EVM-1.1.1/evidence_modeler.pl";
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app_str";
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'EVM_to_GFF3' && $line =~ /usage/i){
				my $app_str = "/usr/local/EVM-1.1.1/EvmUtils/EVM_to_GFF3.pl";
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app_str";
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'interproscan' && $line =~ /InterProScan version /i){
				my $app_str = "interproscan.sh";
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app_str";
				}
				
				$line =~ s/InterProScan version //;
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'busco' && $line =~ /BUSCO 5.8.3/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (5.8.3)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /blast./ && $line =~ /2\.10\.1/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (2.10.1+)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'blat' && $line =~ /Standalone BLAT v\. 35x1/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (35x1)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gth' && $line =~ /1\.7\.0/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif timeout 6000 $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (1.7.0)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'cmscan' && $line =~ /INFERNAL 1\.1\.2/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (1.1.2)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'tRNAscan-SE' && $line =~ /tRNAscan-SE 2\.0\.6/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (2.0.6)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /jvarkit\.jar/ && $line =~ /55ae70c49/i){
				my $app_prefix = $app;
				$app_prefix =~ s/\.jar//;
				
				if($hapath->{$app}){
					$hbinpath->{$app_prefix} = "java -jar $hapath->{$app}";
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif java -jar /usr/local/ngstools/jvarkit.jar";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /\.jar/ && $line =~ /USAGE/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-0\.38\.jar//;
				$app_prefix =~ s/\.jar//;
				
				if($hapath->{$app}){
					$hbinpath->{$app_prefix} = "java -jar $hapath->{$app}";
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif java -jar /usr/local/bin/$app";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
		}
		close $fh;
		system("rm $tmp");
		
		if($app_judge eq 'false'){
			print " NOT found [$app], please check PATH\n";
			$hbinpath->{err} += 1;
		}
	}
	else{
		print " NOT found [$app], please check PATH\n";
		$hbinpath->{err} += 1;
	}
}

return $hbinpath;
}



