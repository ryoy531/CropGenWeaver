#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;
use lib "$FindBin::Bin";
use Personal_common;

my $bin_minimap2 = shift;
my $bin_cluster_gff = shift;
my $bin_collapse_partials = shift;
my $bin_polish_clusters = shift;
my $bin_spliced_bam2gff = shift;
my $bin_samtools = shift;
my $bin_gffread = shift;
my $rdir = shift;
my $ref_dnaseq = shift;
my $qfile = shift;
my $splice_align = shift;
my $mode = shift;
my $mismatch_th = shift;
my $cs = shift;
my $strict = shift;
my $secondary = shift;
my $core = shift;
my $q = shift;

my $wpath = getcwd();

unless($ref_dnaseq || $qfile){
	goto END;
}

$bin_minimap2 = Personal_common::Comma2space($bin_minimap2);
$bin_cluster_gff = Personal_common::Comma2space($bin_cluster_gff);
$bin_collapse_partials = Personal_common::Comma2space($bin_collapse_partials);
$bin_polish_clusters = Personal_common::Comma2space($bin_polish_clusters);
$bin_spliced_bam2gff = Personal_common::Comma2space($bin_spliced_bam2gff);
$bin_samtools = Personal_common::Comma2space($bin_samtools);
$bin_gffread = Personal_common::Comma2space($bin_gffread);

#	print "\n--------------------------------------------------------------------------\n";
#	print "condition : [0] -ax splice -uf -k15 (ONT direct RNA-seq, default)\n";
#	print "          : [1] -ax splice -uf -C5 (ISO-seq, traditional mRNA)\n";
#	print "          : [2] -ax splice (ONT 2D-seq)\n";
#	print "          : [3] -ax splice -uf -k15 -G 20k (ONT cDNA-seq)\n";
#	print "--------------------------------------------------------------------------\n";

if($mode eq '1' || $mode eq '2' || $mode eq '-'){
	unless($mismatch_th){
		print "\nEnter mismatch/gap threshold (NM:i tag, default 50): ";
		$mismatch_th = <STDIN>;
		$mismatch_th =~ s/\n//;
		$mismatch_th =~ s/\r//;
		unless($mismatch_th){
			$mismatch_th = 50;
		}
		if($mismatch_th =~ /[a-z]/i){
			$mismatch_th = 50;
		}
		print "! [$mismatch_th]\n";
	}
}
else{
	$mismatch_th = 1000;
}

unless($cs){
	print "\nEnter minimum cluster size in pinfish (default 5): ";
	$cs = <STDIN>;
	$cs =~ s/\n//;
	$cs =~ s/\r//;
	unless($cs){
		$cs = 5;
	}
	unless($cs =~ /[0-9]/){
		if($cs =~ /[a-z]/i){
			print "! error: not numerous input [$cs]\n";
			goto END;
		}
	}
	print "! [$cs]\n";
}

unless($strict){
	print "\nEnable strict filtering for nanopore read? (MAPQ >= 60, softclip < 100 bp, Y/n): ";
	$strict = <STDIN>;
	$strict =~ s/\n//;
	$strict =~ s/\r//;
	unless($strict){
		$strict = "y";
	}
	unless($strict =~ /y/i || $strict =~ /n/i){
		print "! error: abmormal input [$strict]\n";
		goto END;
	}
	print "! [$strict]\n";
}

unless($secondary){
	print "\nInclude secondary alignment? (y/N): ";
	$secondary = <STDIN>;
	$secondary =~ s/\n//;
	$secondary =~ s/\r//;
	unless($secondary){
		$secondary = "n";
	}
	unless($secondary =~ /y/i || $secondary =~ /n/i){
		print "! error: abmormal input [$secondary]\n";
		goto END;
	}
	print "! [$secondary]\n";
}

unless($core){
	print "\nEnter CPU threads used for each analysis (default 8): ";
	$core = <STDIN>;
	$core =~ s/\n//;
	$core =~ s/\r//;
	unless($core){
		$core = 8;
	}
	unless($core =~ /[0-9]/){
		if($core =~ /[a-z]/i){
			print "! error: not numerous input [$core]\n";
			goto END;
		}
	}
	print "! [$core]\n";
}

my $minimap2_option = "-";
if($mode eq '0'){
	$minimap2_option = "-ax splice -uf -k15";
#	$minimap2_option = "-ax splice -uf -k15 -B 3 -O 6,36 -E 6,3";
}
elsif($mode eq '1'){
	$minimap2_option = "-ax splice -uf -C5";
}
elsif($mode eq '2'){
	$minimap2_option = "-ax splice";
}
elsif($mode eq '3'){
	$minimap2_option = "-ax splice -uf -k15 -G 20k";
}
else{
	$minimap2_option = "-ax splice -uf -k15";
}

my $analysis_log = "";
$analysis_log .= "\n------------------------------------------------------------------------------------\n";
$analysis_log .= "reference               [$ref_dnaseq]\n";
$analysis_log .= "query                   [$qfile]\n";
$analysis_log .= "alignment program       [minimap2]\n";			#fixed
$analysis_log .= "splice alignment        [$splice_align]\n";
$analysis_log .= "include secondary       [$secondary]\n";
$analysis_log .= "parameters              [$minimap2_option]\n";
$analysis_log .= "mismatch/gap threshold  [$mismatch_th]\n";
$analysis_log .= "minimum cluster size    [$cs] (pinfish)\n";
$analysis_log .= "strict read filtering   [$strict]\n";
$analysis_log .= "CPU thread              [$core]\n";
$analysis_log .= "------------------------------------------------------------------------------------\n";

unless($q){
	print "\nOK? (Y/n): ";
	$q = <STDIN>;
	$q =~ s/\n//;
	$q =~ s/\r//;
	unless($q){
		print "\n! abort script to prevent non-intentional exection...\n";
		goto END;
	}
}

if($q =~ /y/i){
	my $dbprefix = $ref_dnaseq;
	if($dbprefix =~ /\.fasta/){
		$dbprefix =~ s/\.fasta//;
	}
	elsif($dbprefix =~ /\.fa/){
		$dbprefix =~ s/\.fa//;
	}
	
	my $timestamp;
	unless($timestamp){
		my ($sec, $min, $hour, $mday, $mon, $year, $wday, $yday, $isdst) = localtime;
		$year += 1900;
		$mon = Num2Month($mon);
		if($hour < 10){
			$hour = "0".$hour;
		}
		if($min < 10){
			$min = "0".$min;
		}
		if($sec < 10){
			$sec = "0".$sec;
		}
		unless($timestamp){
			$timestamp = $year.$mon.$mday."-".$hour.$min.$sec;
		}
	}
	
	#---------------------------------------------------------------------------//
	unless(-e $rdir){
		system("mkdir $rdir");
	}
	
	chdir $rdir;
	unless(-e $ref_dnaseq){
		my $cmd0 = "ln -s ../$ref_dnaseq ./";
		system("$cmd0");
	}
	
	my $logfile = "log_pinfish_".$timestamp.".txt";
	SAVE($logfile, $analysis_log);
	
	unless(-e $qfile){
		my $cmd1 = "ln -s ../$qfile ./";
		system("$cmd1");
	}
	
	my $qprefix = $qfile;
	if($qprefix =~ /\.fasta/){
		$qprefix =~ s/\.fasta//;
	}
	elsif($qprefix =~ /\.fastq/){
		$qprefix =~ s/\.fastq//;
	}
	elsif($qprefix =~ /\.fa/){
		$qprefix =~ s/\.fa//;
	}
	if($qprefix =~ /\.gz/){
		$qprefix =~ s/\.gz//;
	}
	
	my $samheader = "q-".$qprefix."_H.sam";
	my $sample = "q-".$qprefix;
	my $sam = "q-".$qprefix.".sam";
	my $purged = "q-".$qprefix."_purged.sam";
	my $resultinfo = "q-".$qprefix."_info.csv";
	my $multihit = "q-".$qprefix."_multihit.csv";
	
	unless(-e $sam){
		my $cmd1;
		if($splice_align =~ /y/i){
			$cmd1 = "$bin_minimap2 $minimap2_option -t $core $ref_dnaseq $qfile > $sam 2> minimap2.log";
		}
		else{
			$cmd1 = "$bin_minimap2 -a -t $core $ref_dnaseq $qfile > $sam 2> minimap2.log";
		}
		
		print "! cmd=[$cmd1]\n";
		system("$cmd1");
		
		SAMpurse($sam, $mismatch_th, $strict);		#remove sam records that do not contain any sequence (This problem is probably due to bug in minimap2, 2019.1.29)
													#remove secondary aligned reads
	}
#	else{
#		print "! [$sam] already exists. skipping minimap2...\n";
#	}
	
	my $sorted_bam = SAM2BAM_nopicard($sample, "", $core, 1);
	
#		spliced_bam2gff - a tool for converting sorted BAM files containing spliced alignments (generated by minimap2 or GMAP) into GFF2 format. Each read will be represented as a distinct transcript. This tool comes handy when visualizing spliced reads at particular loci and to provide input to the rest of the toolchain.
#		cluster_gff - this tool takes a sorted GFF2 file as input and clusters together reads having similar exon/intron structure and creates a rough consensus of the clusters by taking the median of exon boundaries from all transcripts in the cluster.
#		polish_clusters - this tool takes the cluster definitions generated by cluster_gff and for each cluster creates an error corrected read by mapping all reads on the read with the median length (using minimap2) and polishing it using racon. The polished reads can be mapped to the genome using minimap2 or GMAP.
#		collapse_partials - this tool takes GFFs generated by either cluster_gff or polish_clusters and filters out transcripts which are likely to be based on RNA degradation products from the 5' end. The tool clusters the input transcripts into "loci" by the 3' ends and discards transcripts which have a compatible transcripts in the loci with more exons.
	
	#spliced_bam2gff--------------------------------------------------------//
	my $raw_transcripts_gff = "raw_transcripts_".$sample.".gff";
	unless(-e $raw_transcripts_gff){
		my $cmd_each = "$bin_spliced_bam2gff -M $sorted_bam > $raw_transcripts_gff";
		print "! cmd=[$cmd_each]\n";
		system("$cmd_each");
	}
#	else{
#		print "! [$raw_transcripts_gff] already exists. skipping spliced_bam2gff...\n";
#	}
	
#		Usage of spliced_bam2gff:
#		  -M    Input is from minimap2.
#		  -V    Print out version.
#		  -g    Use strand tag as feature orientation then read strand if not available.
#		  -h    Print out help message.
#		  -s    Use read strand (from BAM flag) as feature orientation.
#		  -t int
#		        Number of cores to use. (default 4)
	
	#spliced_bam2gff--------------------------------------------------------//
	my $clustered_transcripts_gff = "clustered_transcripts_".$sample."_cs-".$cs.".gff";
	my $clusters_tsv = "clusters_".$sample."_cs-".$cs.".tsv";
	unless(-e $clustered_transcripts_gff){
		my $hrawgff = Split_bySeq($raw_transcripts_gff);
		my $SID = $hrawgff->{SID};
		my $num_SID = @{$SID};
		my $d = int($num_SID / $core) + 1;
		
		print "! start cluster_gff in [$num_SID] files using [$core] threads...\n";
		my @ClustGff;
		my @ClustTsv;
		for(my $i = 0; $i < $d; $i++){
			my $p0 = $i * $core;
			my $p1 = ($i + 1) * $core;
			
			my $thrs = [];
			for(my $j = $p0; $j < $p1; $j++){
				if($SID->[$j]){
					my $sid = $SID->[$j];
					my $each_clustered_transcripts_gff = "_".$sid."_clustered_transcripts_".$sample."_cs-".$cs.".gff";
					my $each_clusters_tsv = "_".$sid."_clusters_".$sample."_cs-".$cs.".tsv";
					my $each_sh = "_".$sid."_".$sample."_cs-".$cs.".sh";
					
					push(@ClustGff, $each_clustered_transcripts_gff);
					push(@ClustTsv, $each_clusters_tsv);
					
					unless($hrawgff->{data}{$sid}){
						print "! missing split data for [$sid]\n";
						die;
					}
					
					my $cmd_each = "$bin_cluster_gff -c $cs -e 30 -d 10 -a $each_clusters_tsv $hrawgff->{data}{$sid} > $each_clustered_transcripts_gff";
					my $thr = threads->new(\&Batch_exe, $each_sh, $cmd_each, $sid, $j, $hrawgff->{data}{$sid});
					push(@{$thrs}, $thr);
				}
			}
			
			foreach my $thr (@{$thrs}){
				$thr->join();
			}
		}
		
		CombineFiles($clustered_transcripts_gff, \@ClustGff);
		CombineFiles($clusters_tsv, \@ClustTsv);
		
#			my $cmd_each = "cluster_gff -c 5 -e 30 -d 10 -a $clusters_tsv $raw_transcripts_gff > $clustered_transcripts_gff"; 	#.1
#			my $cmd_each = "cluster_gff -c 3 -e 30 -d 5 -a $clusters_tsv $raw_transcripts_gff > $clustered_transcripts_gff";	#.2 > best
#			my $cmd_each = "cluster_gff -c 3 -e 30 -d 10 -a $clusters_tsv $raw_transcripts_gff > $clustered_transcripts_gff";	#.3
#			my $cmd_each = "cluster_gff -c 2 -e 30 -d 10 -a $clusters_tsv $raw_transcripts_gff > $clustered_transcripts_gff";	#.4
#			my $cmd_each = "cluster_gff -c 1 -e 30 -d 10 -a $clusters_tsv $raw_transcripts_gff > $clustered_transcripts_gff"; 	#.5
#			my $cmd_each = "cluster_gff -c 5 -e 30 -d 30 -a $clusters_tsv $raw_transcripts_gff > $clustered_transcripts_gff"; 	#.6
#		my $cmd_each = "$bin_cluster_gff -c $cs -e 30 -d 10 -a $clusters_tsv $raw_transcripts_gff > $clustered_transcripts_gff";
#		print "! cmd=[$cmd_each]\n";
#		system("$cmd_each");
	}
#	else{
#		print "! [$clustered_transcripts_gff] already exists. skipping cluster_gff...\n";
#	}
	
	my $IDlist = Check_uniqueness_of_input($clusters_tsv);		#make list of relationship between original seq ID and newly attached ID
	
#		Usage of ./cluster_gff:
#		  -V    Print out version.
#		  -a string
#		        Write clusters in tabular format in this file.
#		  -c int
#		        Minimum cluster size. (default 10)
#		  -d int
#		        Exon boundary tolerance. (default 10)
#		  -e int
#		        Terminal exons boundary tolerance. (default 30)
#		  -h    Print out help message.
#		  -p float
#		        Minimum isoform percentage. (default 1)
#		  -prof string
#		        Write out CPU profiling information.
#		  -t int
#		        Number of cores to use. (default 4)		
	
	#collapse_partials--------------------------------------------------------//
	my $collapsed_output_gff = "collapsed_output_".$sample."_cs-".$cs.".gff";
	unless(-e $collapsed_output_gff){
#			my $cmd_each = "collapse_partials -t $core -d 10 -e 35 -f 1000 $clustered_transcripts_gff > $collapsed_output_gff";		#.1,5
#			my $cmd_each = "collapse_partials -t $core -d 5 -e 35 -f 1000 $clustered_transcripts_gff > $collapsed_output_gff";		#.2	> best
#			my $cmd_each = "collapse_partials -t $core -d 10 -e 35 -f 1000 $clustered_transcripts_gff > $collapsed_output_gff";		#.3,4
#			my $cmd_each = "collapse_partials -t $core -d 30 -e 35 -f 1000 $clustered_transcripts_gff > $collapsed_output_gff";		#.6
		my $cmd_each = "$bin_collapse_partials -t $core -d 10 -e 30 -f 5000 $clustered_transcripts_gff > $collapsed_output_gff";
		print "! cmd=[$cmd_each]\n";
		system("$cmd_each");
	}
#	else{
#		print "! [$collapsed_output_gff] already exists. skipping collapse_partials...\n";
#	}
	
#		Usage of ./collapse_partials:
#		  -M    Discard monoexonic transcripts.
#		  -U    Discard transcripts which are not oriented.
#		  -V    Print out version.
#		  -d int
#		        Internal exon boundary tolerance. (default 5)
#		  -e int
#		        Three prime exons boundary tolerance. (default 30)
#		  -f int
#		        Five prime exons boundary tolerance. (default 5000)
#		  -h    Print out help message.
#		  -prof string
#		        Write out CPU profiling information.
#		  -t int
#		        Number of cores to use. (default 4)
	
	#gffread----------------------------------------------------------------//
	my $exons_fasta = "pinfish_exons_".$sample."_cs-".$cs.".fasta";
	unless(-e $exons_fasta){
		my $cmd_each = "$bin_gffread $collapsed_output_gff -g $ref_dnaseq -w $exons_fasta";
		print "! cmd=[$cmd_each]\n";
		system("$cmd_each");
	}
#	else{
#		print "! [$exons_fasta] already exists. skipping gffread...\n";
#	}
	
	my $exons_fasta_oriID = "pinfish_exons_".$sample."_cs-".$cs."_originalID.fasta";
	my $IDsummary = "pinfish_exons_".$sample."_cs-".$cs."_IDconvertlist.tsv";
	ConvertID_to_original($IDlist, $exons_fasta, $exons_fasta_oriID, $IDsummary);
	
	#polish_clusters (optional)---------------------------------------------//
	my $disable = 1;
	if($disable eq '0'){
		my $consensus_transcripts = "consensus_transcripts_".$sample."_cs-".$cs.".fasta";
		unless(-e $consensus_transcripts){
			my $cmd_each = "$bin_polish_clusters -a $clusters_tsv -c $cs -o $consensus_transcripts -t $core $sorted_bam 1> polish.out 2> polish.err";
			print "! cmd=[$cmd_each]\n";
			system("$cmd_each");
		}
#		else{
#			print "! [$consensus_transcripts] already exists. skipping polish_clusters...\n";
#		}
	}
	
#		Usage of ./polish_clusters:
#		  -V    Print out version.
#		  -a string
#		        Read cluster memberships in tabular format.
#		  -c int
#		        Minimum cluster size. (default 1)
#		  -d string
#		        Location of temporary directory.
#		  -h    Print out help message.
#		  -m    Do not load all reads in memory (slower).
#		  -o string
#		        Output fasta file.
#		  -t int
#		        Number of cores to use. (default 4)
#		  -x string
#		        Arguments passed to minimap2.
#		  -y string
#		        Arguments passed to racon.		
	
	#---------------------------------------------------------------------------//
}

END:{
	my $end = 1;
}

################################################################################
#-------------------------------------------------------------------------------
sub CombineFiles{
my $rfile = shift;
my $F = shift;

my $n = @{$F};
for(my $i = 0; $i < $n; $i++){
	if($i == 0){
		system("cat $F->[$i] > $rfile");
	}
	else{
		system("cat $F->[$i] | grep --binary-files=text -v \"\#gff-version\" >> $rfile");
	}
	
	system("rm $F->[$i]");
}

}


#-------------------------------------------------------------------------------
sub Batch_exe{
my $sh = shift;
my $cmd = shift;
my $sid = shift;
my $t = shift;
my $rawgff = shift;

if($cmd){
	open(my $fh, ">", $sh);
	print $fh $cmd;
	close $fh;
	
#	print " thread [$t] : [$sid]...\n";
	system("bash $sh");
	system("rm $sh");
	system("rm $rawgff");
#	print " thread [$t] : completed.\n";
}

}


#-------------------------------------------------------------------------------
sub Split_bySeq{
my $file = shift;

print "! split information by seqeunce queries [$file]...\n";
open(my $fh, "<", $file);
my $hash = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\#/ && $line =~ /gff-version/){
		next;
	}
	
	my @A = split(/\t/, $line);
	$hash->{$A[0]} .= $line."\n";
}
close $fh;

my @SID = keys(%{$hash});
@SID = sort {$a cmp $b} @SID;
my $num = @SID;

#print " [$num] found\n";

my $rh = {};
foreach my $sid (@SID){
	if($hash->{$sid}){
		my $each_file = "_".$sid."_".$file;
		open(my $rfh, ">", $each_file);
		print $rfh $hash->{$sid};
		close $rfh;
		
		$rh->{data}{$sid} = $each_file;
	}
}

$rh->{SID} = \@SID;

return $rh;
}


#-------------------------------------------------------------------------------
sub ConvertID_to_original{
my $IDlist = shift;
my $exons_fasta = shift;
my $exons_fasta_oriID = shift;
my $lfile = shift;

#print "! converting ID...\n";
open(my $fh, "<", $exons_fasta);
my $ID;
my $seq;
my $r;
my $cnt = 0;
my $list;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\>/){
		if($seq){
			if($IDlist->{$ID}){
				$list .= $ID."\t".$IDlist->{$ID}."\n";
				$r .= ">".$IDlist->{$ID}."\n".$seq."\n";
				$cnt++;
			}
		}
		
		$ID = $line;
		$ID =~ s/\>//;
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
		
		$seq = "";
	}
	else{
		$seq .= $line;
	}
}
close $fh;

if($seq){
	if($IDlist->{$ID}){
		$list .= $ID."\t".$IDlist->{$ID}."\n";
		$r .= ">".$IDlist->{$ID}."\n".$seq."\n";
		$cnt++;
	}
}

if($r){
	open(my $rfh, ">", $exons_fasta_oriID);
	print $rfh $r;
	close $rfh;
#	print "! output [$exons_fasta_oriID]\n";
}

if($list){
	$list =~ s/_/,/g;
	open(my $rfh, ">", $lfile);
	print $rfh $list;
	close $rfh;
#	print "! output [$lfile]\n";
}

}


#-----------------------------------------------------------------------------
sub Check_uniqueness_of_input{
my $file = shift;

open(my $fh, "<", $file);
my $hash = {};
my $hnum = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line =~ /Cluster/){
		my @A = split(/\t/, $line);
		
		unless($hash->{$A[1]}){
			$hash->{$A[1]} = $A[0];
			$hnum->{$A[1]} += 1;
		}
		elsif($hash->{$A[1]} ne $A[0]){
			$hash->{$A[1]} .= "_".$A[0];
			$hnum->{$A[1]} += 1;
		}
	}
}
close $fh;

my @ID = keys(%{$hash});
@ID = sort {$a cmp $b} @ID;

my $cnt_multi = 0;
foreach my $id (@ID){
	if($hnum->{$id} && $hnum->{$id} > 1){
		$cnt_multi++;
	}
}

#if($cnt_multi == 0){
#	print "! 1-to-1 relationship between input seq ID and pinfish-attached ID : [$cnt_multi]\n";
#}
#else{
#	print "! NOT 1-to-1 relationship between input seq ID and pinfish-attached ID : [$cnt_multi]\n";
#}

return $hash;
}


#-----------------------------------------------------------------------------
sub SAMpurse{
my $file = shift;
my $mismatch_th = shift;
my $strict = shift;

my $tmp = $file.".tmp";
print "! pursing [$file]...\n";
open(my $fh, "<", $file);
my $rec;
my $cnt = 0;
my $mis = 0;
my $mapped = {};
my $unmapped = {};
my $nrID = {};
my $seqlen = 0;
my $seg = 1000000;
my $add = $seg;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	my @A = split(/\t/, $line);
	my $numA = @A;
	
	if($numA < 8){
		$rec .= $line."\n";
	}
	elsif($A[9] && $A[9] ne '*'){
		if($A[1] eq '4'){
			$unmapped->{$A[0]} = $A[9];
		}
		elsif($A[1] eq '0' || $A[1] eq '16'){		#only primary aligned read
			my $tag;
			foreach my $val (@A){
				if($val =~ /NM:i:/){
					$tag = $val;
					last;
				}
			}
			
			unless($tag){
				next;
#				print "! error : missing NM:i tag in [$line]. abort script.\n";
#				die;
			}
			else{
				$tag =~ s/NM:i://;
			}
			
			my $cigar = $A[5]."0";
			$cigar =~ s/[a-z]/X/gi;
			my @C = split(/X/, $cigar);
			my $n = @C;
			my $soft_clip_5 = $C[0];
			my $soft_clip_3 = $C[$n - 2];
			
			my $lcg = length($A[5]);
			my $l5 = length($soft_clip_5);
			my $c5 = substr($A[5], $l5, 1);
			my $c3 = substr($A[5], $lcg - 1, 1);
			
			unless($c5 =~ /s/i){
				$soft_clip_5 = 0;
			}
			unless($c3 =~ /s/i){
				$soft_clip_3 = 0;
			}
			
			if($strict =~ /y/i){
				if($tag <= $mismatch_th && $A[4] >= 60 && $soft_clip_5 < 100 && $soft_clip_3 < 100){
					$rec .= $line."\n";
					$seqlen += length($A[9]);
					$mapped->{$A[0]} += 1;
				}
				else{
					$unmapped->{$A[0]} = $A[9];
				}
			}
			else{
				if($tag <= $mismatch_th){
					$rec .= $line."\n";
					$seqlen += length($A[9]);
					$mapped->{$A[0]} += 1;
				}
				else{
					$unmapped->{$A[0]} = $A[9];
				}
			}
		}
		elsif($secondary =~ /y/i){		#include secondary alignment
			my $tag;
			foreach my $val (@A){
				if($val =~ /NM:i:/){
					$tag = $val;
					last;
				}
			}
			
			unless($tag){
				print "! error : missing NM:i tag in [$line]. abort script.\n";
				die;
			}
			else{
				$tag =~ s/NM:i://;
			}
			
			my $cigar = $A[5]."0";
			$cigar =~ s/[a-z]/X/gi;
			my @C = split(/X/, $cigar);
			my $n = @C;
			my $soft_clip_5 = $C[0];
			my $soft_clip_3 = $C[$n - 2];
			
			my $lcg = length($A[5]);
			my $l5 = length($soft_clip_5);
			my $c5 = substr($A[5], $l5, 1);
			my $c3 = substr($A[5], $lcg - 1, 1);
			
			unless($c5 =~ /s/i){
				$soft_clip_5 = 0;
			}
			unless($c3 =~ /s/i){
				$soft_clip_3 = 0;
			}
			
			if($strict =~ /y/i){
				if($tag <= $mismatch_th && $A[4] >= 60 && $soft_clip_5 < 100 && $soft_clip_3 < 100){
					$rec .= $line."\n";
					$seqlen += length($A[9]);
					$mapped->{$A[0]} += 1;
				}
				else{
					$unmapped->{$A[0]} = $A[9];
				}
			}
			else{
				if($tag <= $mismatch_th){
					$rec .= $line."\n";
					$seqlen += length($A[9]);
					$mapped->{$A[0]} += 1;
				}
				else{
					$unmapped->{$A[0]} = $A[9];
				}
			}
		}
		$nrID->{$A[0]} = 1;
		$cnt++;
	}
	else{
		$mis++;
	}
	
	if($cnt == $seg){
		open(my $rfh, ">>", $tmp);
		print $rfh $rec;
		close $rfh;
#		print " [$cnt]\n";
		
		$rec = "";
		$seg += $add;
	}
}
close $fh;

if($rec){
	open(my $rfh, ">>", $tmp);
	print $rfh $rec;
	close $rfh;
	print "! total [$cnt] lines filtered, [$mis] do not contain seq info\n";
}

my $backup = $file.".original";
system("mv $file $backup");
system("mv $tmp $file");

my @nrid = keys(%{$nrID});
my @mid = keys(%{$mapped});
my @uid = keys(%{$unmapped});

my $cnt_unique = 0;
my $cnt_multi = 0;
my $cnt_unmapped = @uid;
foreach my $id (@mid){
#	if($mapped->{$id} > 1){
#		$cnt_multi++;
#	}
#	else{
#		$cnt_unique++;
#	}
	$cnt_unique++;
}

@uid = sort {$a cmp $b} @uid;
my $unmapped_fasta;
my $unmapped_list;
foreach my $id (@uid){
	$id =~ s/\@//;
	$unmapped_fasta .= ">".$id."\n".$unmapped->{$id}."\n";
	$unmapped_list .= $id."\n";
}

my $prefix = $file;
$prefix =~ s/\.sam//;
my $ufile0 = $prefix."_unmapped.fasta";
my $ufile1 = $prefix."_unmapped.csv";

if($unmapped_fasta){
	open(my $rfh, ">", $ufile0);
	print $rfh $unmapped_fasta;
	close $rfh;
}

if($unmapped_list){
	open(my $rfh, ">", $ufile1);
	print $rfh $unmapped_list;
	close $rfh;
}

my $total = @nrid;
my $unique_pcnt = sprintf("%.1f", $cnt_unique / $total * 100);
my $multi_pcnt = sprintf("%.1f", $cnt_multi / $total * 100);
my $unmapped_pcnt = sprintf("%.1f", $cnt_unmapped / $total * 100);
$seqlen = sprintf("%.0f", $seqlen / 1000000);

print "! total read      = [$total]\n";
print "! aligned         = [$cnt_unique ($unique_pcnt \%)]\n";
#print "! aligned 1 time  = [$cnt_unique ($unique_pcnt \%)]\n";
#print "! aligned >1 time = [$cnt_multi ($multi_pcnt \%)]\n";
print "! unmapped        = [$cnt_unmapped ($unmapped_pcnt \%)]\n";
print "! total length    = [$seqlen] Mb\n";
#print "! not aligned     = [$nXM ($nXM_pcnt \%)]\n";
print "\n";

}


#-----------------------------------------------------------------------------
sub SAM2BAM_nopicard{
my $sample = shift;
my $str = shift;
my $core = shift;
my $i = shift;

if($str){
	$sample .= $str;
}
#print "[$sample]\n";

if(-e "$sample.sam"){
	unless(-e "$sample.sorted.bam"){
		unless(-e "$sample.bam"){
			print "! [$bin_samtools view -bS -1 $sample.sam > $sample.bam -@ $core]\n";
			system("$bin_samtools view -bS -1 $sample.sam > $sample.bam -@ $core");
		}
#		else{
#			print "! [$sample.bam] already exists.\n";
#		}
		
		print "! [$bin_samtools sort -T $sample -@ $core -o $sample.sorted.bam $sample.bam]\n";
		system("$bin_samtools sort -T $sample -@ $core -o $sample.sorted.bam $sample.bam");

		print "index by samtools [$sample.sorted.bam] ...\n";
		system("$bin_samtools index $sample.sorted.bam");
		print "index [$sample.sorted.bam] completed.\n";
#		system("rm $sample.sam");
	}
#	else{
#		print "! [$sample.sorted.bam] already exists.\n";
#	}
}
else{
	print "! [$sample.sam] is absent.\n";
}

my $result = "$sample.sorted.bam";

return $result;
}


#-------------------------------------------------------------------------------
sub Num2Month{
my $mon = shift;

if($mon == 0){$mon = "Jan";}
elsif($mon == 1){$mon = "Feb";}
elsif($mon == 2){$mon = "Mar";}
elsif($mon == 3){$mon = "Apr";}
elsif($mon == 4){$mon = "May";}
elsif($mon == 5){$mon = "Jun";}
elsif($mon == 6){$mon = "Jul";}
elsif($mon == 7){$mon = "Aug";}
elsif($mon == 8){$mon = "Sep";}
elsif($mon == 9){$mon = "Oct";}
elsif($mon == 10){$mon = "Nov";}
elsif($mon == 11){$mon = "Dec";}

return $mon;
}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;

open(my $fh, ">", $file) or die;
print $fh $str;
close $fh;

}


#----------------------------------------------------------
sub APPEND{
my $file = shift;
my $header = shift;
my $str = shift;

if(-e $file){
	open(my $fh, ">>", $file) or die;
	print $fh $str;
	close $fh;
}
else{
	$str = $header.$str;
	
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
}

}


#----------------------------------------------------------
sub OPEN{
my $file = shift;

open(my $fh, "<", $file) or die;
my $str;
while(my $line = <$fh>){
	$str .= $line;
}
close $fh;

return $str;
}


#----------------------------------------------------------
sub Getseqlength{
my $file = shift;

print "reading fasta [$file]...\n";
open(my $fh, "<", $file) or die;
my $hash = {};
my $ID;
my $seq;
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ />/){
		if($seq){
			$hash->{seq}{$ID} = $seq;
			$hash->{len}{$ID} = length($seq);
			$ID = "";
			$seq = "";
		}
		
		$ID = $line;
		$ID =~ s/>//;
		
		if($ID =~ /\s/){
			my @tmp = split(/\s/, $ID);
			$ID = $tmp[0];
		}
		
		$cnt++;
	}
	else{
		$seq .= $line;
	}
}
close $fh;

if($seq){
	$hash->{seq}{$ID} = $seq;
	$hash->{len}{$ID} = length($seq);
}

print "! [$cnt] sequence\n";

return $hash;
}


#----------------------------------------------------------
sub Getseqlength_fq{
my $file = shift;

print "reading fastq [$file]...\n";
my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
}
else{
	open($fh, "<", $file) or die;
}

my $hash = {};
my $ID;
my $seq;
my $cnt = 0;
my $cntID = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($cnt%4 == 0){
		$ID = $line;
		
		if($ID =~ /\s/){
			my @tmp = split(/\s/, $ID);
			$ID = $tmp[0];
		}
		
		unless($ID){
			print "! missing ID [$line] [$file]\n";
			die;
		}
		if($ID =~ /\@/){
			$ID =~ s/\@//;
		}
		
		$cntID++;
	}
	elsif($cnt%4 == 1){
		$hash->{seq}{$ID} = $line;
		$hash->{len}{$ID} = length($line);
		
		$ID = "";
	}
	$cnt++;
}
close $fh;

print "! [$cntID] sequence\n";

return $hash;
}



