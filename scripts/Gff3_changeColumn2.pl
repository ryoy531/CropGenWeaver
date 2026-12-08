#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Gff3_changeColumn2.pl version 1.01\n";
$version .= "last update: [2019\/3\/11]\n";
$version .= "copyright: Ryoichi Yano\n";

#print $version;

#-------------------------------------------------------------------------------

my $gff3 = shift;
my $char = shift;
my $q = shift;

unless($q){
	print $version;
}

#--------------------------------------------------------------//
my $wpath = getcwd();
my $script_log = "";
unless($script_log){
	$script_log = "/media/hdd0/script_logs";
	unless(-e $script_log){
		$script_log = getcwd();
	}
}
#--------------------------------------------------------------//

unless($gff3){
	$gff3 = File_select_multi(".gff", "gff3");
}

REDO:{
	my $redo = 1;
}

unless($char){
	print "\n! Enter character for column2 of gff: ";
	$char = <STDIN>;
	$char =~ s/\n//;
	$char =~ s/\r//;
	unless($char){
		print "! no input, enter character again\n";
		goto REDO;
	}
	print "! [$char]\n";
}

unless($q){
	print "\nOK? (Y/n): ";
	$q = <STDIN>;
	$q =~ s/\n//;
	$q =~ s/\r//;
	unless($q){
		$q = "y";
	}
}

if($q =~ /y/i || $q =~ /pipe/i){
	print "\n";
	if($q =~ /y/i){
		my $gff3_0 = $gff3.".original";
		my $cp = "cp $gff3 $gff3_0";
		print "! cmd=[$cp]\n";
		system("$cp");
	}
	Change_column2_gff($gff3, $char);
}

END:{
	unless($q =~ /pipe/i){
		print "\n! End of script.\n\n";
	}
}



################################################################################
#-------------------------------------------------------------------------------
sub Change_column2_gff{
my $gff3 = shift;
my $char = shift;

print "! reading gff3...\n";
open(my $fh, "<", $gff3) or die;
my $r = "##gff-version 3\n";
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
	elsif($A[2] eq 'internal' || $A[2] eq 'intron' || $A[2] eq 'initial' || $A[2] eq 'terminal'){
		next;
	}
	elsif($A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
		my @tag = split(/\;/, $A[8]);
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		$A[8] = "ID\=".$tid.".".$A[2]."\;Parent\=".$tid;
	}
	
	$A[1] = $char;
	$r .= join("\t", @A)."\n";
}
close $fh;

open(my $rfh, ">", $gff3) or die;
print $rfh $r;
close $rfh;
print "! overwrite [$gff3]\n";

}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;

open(my $fh, ">", $file) or die;
print $fh $str;
close $fh;

print "! output [$file]\n";

}


#----------------------------------------------------------
sub File_select{
my $keyword = shift;
my $str = shift;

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
	if($file =~ /$keyword/ || $file =~ /\.pep/){
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/){
			push(@files2, $file);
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


#----------------------------------------------------------
sub File_select_multi{
my $str = shift;

my @files2;
my $q1;
my @files = glob("*");

foreach my $file (@files){
	if($file =~ /$str/){
		unless($file =~ /\.pl/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../){
			push(@files2, $file);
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
	print "Select gff3 file to be combined (0,1,4 or all): ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}

my $file_str = "";
if($q1 =~ /a/i){
	print "[all]\n";
	$file_str = join(",", @files2);
}
else{
	my @nums = split(/,/, $q1);
	my @tmp;
	foreach my $n (@nums){
		print "[$files2[$n]]\n";
		push(@tmp, $files2[$n]);
	}
	$file_str = join(",", @tmp);
}

return $file_str;
}


