#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;
use lib "$FindBin::Bin";
use Personal_annotg;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "EVM_multithread.pl version 1.01\n";
$version .= "last update: [2019\/2\/6]\n";
$version .= "copyright: ryoichi yano [ryoichiy104\@gmail.com]\n";

#-------------------------------------------------------------------------------

#evidene modelerをマルチスレッドで実行する

my $bin_evm = shift;
my $bin_evm2gff = shift;
my $dbfasta = shift;
my $abinitio = shift;
my $transcript = shift;
my $protein = shift;
my $weight = shift;
my $rgff = shift;
my $core = shift;

my $err = 0;
if(! $bin_evm){
	print "! missing EVM.pl...\n";
	$err++;
}
if(! $bin_evm2gff){
	print "! missing EVM_to_GFF.pl...\n";
	$err++;
}
if(! $dbfasta || ! -e $dbfasta){
	print "! missing dbfasta...\n";
	$err++;
}
if(! $abinitio || ! -e $abinitio){
	print "! missing Gff (abinitio)...\n";
	$err++;
}
if(! $transcript || ! -e $transcript){
	print "! missing Gff (transcript hint)...\n";
	$err++;
}
if(! $protein || ! -e $protein){
	print "! missing Gff (protein hint)...\n";
	$err++;
}
if($err > 0){
	goto END;
}

$bin_evm = Personal_annotg::Comma2space($bin_evm);
$bin_evm2gff = Personal_annotg::Comma2space($bin_evm2gff);

if(! $rgff){
	$rgff = "evm.gff";
}

my $prefix_g = $dbfasta;
if($prefix_g =~ /\.fasta/){
	$prefix_g =~ s/\.fasta//;
}
elsif($prefix_g =~ /\.fa/){
	$prefix_g =~ s/\.fa//;
}

my $tmpdir = "_tmp";
unless(-e $tmpdir){
	system("mkdir $tmpdir");
}

#--------------------------------------------//
print "\n! Splitting fasta into each sequence...\n";
my $hash = Split_genome_byChr($dbfasta, $tmpdir);
my $f = $hash->{f};
my $Chr = $hash->{CHs};
my $numC = @{$Chr};
print "! [$numC] sequence\n";

print "\n! Splitting hints provided as gff...\n";
my $GA = Split_gff_byChr($abinitio, $tmpdir);
my $GT = Split_gff_byChr($transcript, $tmpdir);
my $GP = Split_gff_byChr($protein, $tmpdir);

my $skipsid = {};
foreach my $sid (@{$Chr}){
	if(! $GA->{$sid}){
		print "! missing abinitio information for [$sid], will skip it...\n";
		$skipsid->{$sid} = 1;
	}
	if(! $GT->{$sid}){
		print "! missing transcript hint information for [$sid], will skip it...\n";
		$skipsid->{$sid} = 1;
	}
	if(! $GP->{$sid}){
		print "! missing protein hint information for [$sid], will skip it...\n";
		$skipsid->{$sid} = 1;
	}
}

print "\n! starting EVM...\n";
my $d = int($numC / $core) + 1;
for(my $i = 0; $i < $d; $i++){
	my $p0 = $i * $core;
	my $p1 = ($i + 1) * $core;
	
	my $thrs = [];
	for(my $j = $p0; $j < $p1; $j++){
		if($Chr->[$j] && ! $skipsid->{$Chr->[$j]}){
			my $fasta = $f->{$Chr->[$j]}{seq};
			my $each_result = "./".$tmpdir."/evm-".$Chr->[$j].".out";
			my $each_log = "./".$tmpdir."/log-".$Chr->[$j].".txt";
			
			unless(-e $each_result){
				my $agff = "./".$tmpdir."/abinitio-".$Chr->[$j].".gff";
				my $tgff = "./".$tmpdir."/transcript-".$Chr->[$j].".gff";
				my $pgff = "./".$tmpdir."/protein-".$Chr->[$j].".gff";
				
				SAVE($agff, $GA->{$Chr->[$j]}, 1);
				SAVE($tgff, $GT->{$Chr->[$j]}, 1);
				SAVE($pgff, $GP->{$Chr->[$j]}, 1);
				
				my $cmd = "$bin_evm --genome $fasta --weights ./$weight ";
				$cmd .= "--gene_predictions $agff --protein_alignments $pgff --transcript_alignments $tgff > $each_result 2> $each_log";
				my $sh = "./".$tmpdir."/cmd-".$Chr->[$j].".sh";
				SAVE($sh, $cmd, 1);
				
				my $thr = threads->new(\&Batch_exe, $sh, $j);
				push(@{$thrs}, $thr);
			}
			else{
				print "! [$each_result] already exists, skip scan...\n";
			}
		}
	}
	
	foreach my $thr (@{$thrs}){
		$thr->join();
	}
}

print "\n! EVM_to_GFF3...\n";
my @R;
for(my $j = 0; $j < $numC; $j++){
	if($Chr->[$j] && ! $skipsid->{$Chr->[$j]}){
		my $fasta = $f->{$Chr->[$j]}{seq};
		my $each_result = "./".$tmpdir."/evm-".$Chr->[$j].".out";
		my $each_gff = "./".$tmpdir."/evm-".$Chr->[$j].".gff";
		
		unless(-e $each_gff){
			my $cmd = "$bin_evm2gff $each_result $Chr->[$j] > $each_gff";
			print "! cmd=[$cmd]\n";
			system("$cmd");
		}
		else{
			print "! [$each_gff] already exists, skip scan...\n";
		}
		
		push(@R, $each_gff);
	}
}

my $catcmd = "cat ".join(" ", @R)." > ".$rgff;
print "\n! cmd=[$catcmd]\n";
system("$catcmd");

END:{
	print "\n! End of script.\n\n";
}


################################################################################
#-------------------------------------------------------------------------------
sub Split_gff_byChr{
my $file = shift;

print "! reading [$file]...\n";
open(my $fh, "<", $file) or die;
my $hash = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	unless($line){
		print "! missing line\n";
		next;
	}
	
	$hash->{$A[0]} .= $line."\n";
}
close $fh;

return $hash;
}


#-------------------------------------------------------------------------------
sub Convert2gff{
my $file = shift;
my $gnum = shift;

open(my $fh, "<", $file) or die;
my $r;
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$cnt++;
	
	if($cnt <= 3){
		next;
	}
	
	my @A = split(/\t/, $line);
#	foreach my $val (@A){
#		$val =~ s/\s//g;
#		print "[$val]\t";
#	}
#	print "\n";
#	sleep(1);
	
	unless($A[6] == 0){
		next;
	}
	elsif($A[9]){
		next;
	}
	
	$gnum++;
	my $gid = "tRNA".$gnum;
	my $tid = "tRNA".$gnum.".t1";
	
	if($A[2] < $A[3]){
		$r .= $A[0]."\tUT_naro\tgene\t".$A[2]."\t".$A[3]."\t.\t+\t.\tID\=".$gid."\;Note\=tRNA-".$A[4]."\n";
		$r .= $A[0]."\tUT_naro\ttRNA\t".$A[2]."\t".$A[3]."\t.\t+\t.\tID\=".$tid."\;Parent\=".$gid."\n";
	}
	else{
		$r .= $A[0]."\tUT_naro\tgene\t".$A[3]."\t".$A[2]."\t.\t-\t.\tID\=".$gid."\;Note\=tRNA-".$A[4]."\n";
		$r .= $A[0]."\tUT_naro\ttRNA\t".$A[3]."\t".$A[2]."\t.\t-\t.\tID\=".$tid."\;Parent\=".$gid."\n";
	}
}
close $fh;

my $rh = {};
$rh->{gnum} = $gnum;
$rh->{rgff} = $r;

return $rh;
}


#-------------------------------------------------------------------------------
sub Batch_exe{
my $file = shift;
my $num = shift;

print "! thread [$num] : starting ...\n";
system("bash $file");
print "! thread [$num] completed.\n";

}


#-------------------------------------------------------------------------------
sub Split_genome_byChr{
my $fasta = shift;
my $tmpdir = shift;

open(my $fh, "<", $fasta) or die;
my $hash = {};
my $ID;
my $seq;
my $cnt = 0;
my @CHs;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		if($ID && $seq){
			$hash->{$ID} = ">".$ID."\n".$seq."\n";
#			print " [$cnt] $ID\n";
			$cnt++;
		}
		
		$ID = $line;
		$ID =~ s/\>//;
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
		push(@CHs, $ID);
		$seq = "";
	}
	else{
		if($ID){
			$seq .= $line;
		}
	}
}
close $fh;

if($ID && $seq){
	$hash->{$ID} = ">".$ID."\n".$seq."\n";
#	print " [$cnt] $ID\n";
	$cnt++;
}

my $f = {};
foreach my $ch (@CHs){
	my $each_fasta = "./".$tmpdir."/".$ch.".fasta";
	
	if($hash->{$ch}){
		open(my $rfh, ">", $each_fasta);
		print $rfh $hash->{$ch};
		close $rfh;
		
		$f->{$ch}{seq} = $each_fasta;
		
		if($ch =~ /chloroplast/ || $ch =~ /mitochondria/){
			$f->{$ch}{type} = "org";
		}
		else{
			$f->{$ch}{type} = "nuc";
		}
	}
}

my $rh = {};
$rh->{CHs} = \@CHs;
$rh->{f} = $f;

return $rh;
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
my $v = shift;

open(my $fh, ">", $file) or die;
print $fh $str;
close $fh;

if($v && $v eq '2'){
	print "! output [$file]\n";
}

}


#----------------------------------------------------------
sub File_select{
my $keyword = shift;
my $str = shift;
my $akw = shift;

my @files2;
my $q1;

unless($keyword){
	print "\nEnter keyword for file search: ";
	$keyword = <STDIN>;
	$keyword =~ s/\n//;
	$keyword =~ s/\r//;
}

my @files = glob("*");

foreach my $file (@files){
	if($file =~ /$keyword/){
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/ || $file =~ /\.fastq/){
			if($akw){
				unless($file =~ /$akw/i){
					push(@files2, $file);
				}
			}
			else{
				push(@files2, $file);
			}
		}
	}
}

print "\n---------------------------------------------------------------------\n";
my $cnt0 = 0;
foreach my $file (@files2){
	print "[$cnt0] $file\n";
	$cnt0++;
}
print "---------------------------------------------------------------------\n";

unless($q1){
	print "Select $str: ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}

if($files2[$q1] && -e $files2[$q1]){
	print "[$files2[$q1]]\n";
}

return $files2[$q1];
}


