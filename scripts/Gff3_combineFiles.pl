#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Gff3_combineFiles.pl version 1.01\n";
$version .= "last update: [2019\/3\/11]\n";
$version .= "copyright: Ryoichi Yano\n";

#print $version;

#-------------------------------------------------------------------------------

my $gff_str = shift;
my $q = shift;
my $rfile = shift;
my $mode = shift;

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

unless($gff_str){
	$gff_str = File_select_multi(".gff", "gff3");
}
my @GFF = split(/,/, $gff_str);

unless($mode){
	print "\n! Use native ID [n] or revised unique ID [u] (N/u): ";
	$mode = <STDIN>;
	$mode =~ s/\n//;
	$mode =~ s/\r//;
	unless($mode){
		$mode = "n";
	}
	unless($mode =~ /n/i || $mode =~ /u/i){
		$mode = "n";
	}
	
	if($mode =~ /n/i){
		$mode = "native";
	}
	elsif($mode =~ /u/i){
		$mode = "uniqueID";
	}
	print "! [$mode]\n";
}
else{
	if($mode =~ /n/i){
		$mode = "native";
	}
	elsif($mode =~ /u/i){
		$mode = "uniqueID";
	}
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
	unless($q =~ /pipe/i){
		print "\n";
	}
	
	my $ngff = @GFF;
	my $hgff = {};
	my $i = 0;
	foreach my $gf (@GFF){
		$hgff = Open_gff($gf, $hgff, $i, $mode);
		$i++;
	}
	
	my $huid = $hgff->{gff};
	my @UID = keys(%{$huid});
	my $AoD = [];
	my $chstrcnt = 0;
	my $chstrtype = 0;
	
	foreach my $uid (@UID){
		my $Chr = $hgff->{gff}{$uid}{Chr};
		my $pos0 = $hgff->{gff}{$uid}{pos0};
		
#		print "! $uid $Chr $pos0\n";
#		sleep(1);
		unless($Chr || $pos0){
			print "! missing Chr or position info for [$uid]\n";
			goto END;
		}
		
		my @D;
		push(@D, $Chr);
		
		if($Chr =~ /chr/i){
			$chstrcnt++;
			$Chr =~ s/Chr0//i;
			$Chr =~ s/Chr//i;
			if($Chr =~ /_/){
				my @tmp = split(/_/, $Chr);
				my $ntmp = @tmp;
				$Chr = $tmp[$ntmp - 1];
			}
			if($Chr =~ /\D/){
				print "! non-numeric char [$Chr] from [$hgff->{gff}{$uid}{Chr}]...\n";
				$chstrtype++;
			}
			push(@D, $Chr);
		}
		elsif($Chr =~ /unanchored/){
			push(@D, 100);
		}
		elsif($Chr =~ /chloroplast/){
			push(@D, 200);
		}
		elsif($Chr =~ /mitochondria/){
			push(@D, 300);
		}
		else{
			push(@D, 400);
		}
		
		push(@D, $pos0);
		push(@D, $hgff->{gff}{$uid}{data});
		
		if($hgff->{numCDS}{$uid}){
			push(@D, $hgff->{numCDS}{$uid});
		}
		else{
			push(@D, 0);
		}
		
		push(@{$AoD}, \@D);
	}
	
	@{$AoD} = sort {$a->[2] <=> $b->[2]} @{$AoD};
	
	if($chstrcnt > 0 && $chstrtype == 0){
		@{$AoD} = sort {$a->[1] <=> $b->[1]} @{$AoD};
	}
	else{
		@{$AoD} = sort {$a->[0] cmp $b->[0]} @{$AoD};
	}
	
	my $rgff = "##gff-version 3\n";
	foreach my $D (@{$AoD}){
		if($D->[4] == 0){
			my @L = split(/\n/, $D->[3]);
			my $nline;
			foreach my $l (@L){
				my @A = split(/\t/, $l);
#				$A[8] .= "\;Note=putative_ncRNA";
				$nline .= join("\t", @A)."\n";
			}
			$rgff .= $nline;
		}
		else{
			my @L = split(/\n/, $D->[3]);
			my $nline;
			foreach my $l (@L){
				my @A = split(/\t/, $l);
				$nline .= join("\t", @A)."\n";
			}
			$rgff .= $nline;
		}
	}
	
	unless($rfile){
		$rfile = "combined_".$ngff."-files.gff3";
	}
	SAVE($rfile, $rgff);
	
	if($hgff->{gid_list} =~ /duplicated_gid/){
		print "\n------------------------------------------------------------\n";
		print "! caution: duplicated gid found in the input gff3\n";
		SAVE("error_duplicated_gid.txt", "list_gid.txt contains duplicated gid");
		print "------------------------------------------------------------\n";
	}
	SAVE("list_gid.txt", $hgff->{gid_list});
}

END:{
	unless($q =~ /pipe/i){
		print "\n! End of script.\n\n";
	}
}



################################################################################
#-------------------------------------------------------------------------------
sub Open_gff{
my $gff3 = shift;
my $hash = shift;
my $i = shift;
my $mode = shift;

print "! reading gff3...";
open(my $fh, "<", $gff3) or die;
my $t2u = {};
my $gcnt = 0;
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
	
	my @tag = split(/\;/, $A[8]);
	
#	if($A[2] eq 'gene' || $A[2] eq 'tRNA' || $A[2] eq 'snoRNA' || $A[2] eq 'rRNA' || $A[2] eq 'SRP_RNA' || $A[2] eq 'snRNA' || $A[2] eq 'microRNA'){
	if($A[2] eq 'gene'){
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$gid = $val;
				$gid =~ s/ID\=//;
			}
		}
		$gcnt++;
		
		my $uid;
		if($mode eq 'uniqueID'){
			$uid = $i."_".$gid;
		}
		elsif($mode eq 'native'){
			$uid = $gid;
		}
		else{
			$uid = $i."_".$gid;
		}
		
		$A[8] = "ID\=".$uid;
		shift(@tag);
		if(@tag){
			$A[8] .= "\;".join("\;", @tag);
		}
		
		unless($gid){
			print "! missing gid in line [$line], abort script...\n";
			die;
		}
		elsif($hash->{gff}{$uid}){
			print "! duplicated gid [$uid]...\n";
			$hash->{gid_list} .= "duplicated_gid=$uid\n";
		}
		else{
			$hash->{gid_list} .= $uid."\n";
		}
		
		$hash->{gff}{$uid}{data} .= join("\t", @A)."\n";
		$hash->{gff}{$uid}{Chr} = $A[0];
		$hash->{gff}{$uid}{pos0} = $A[3];
	}
#	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA' || $A[2] eq 'tRNA' || $A[2] eq 'snoRNA' || $A[2] eq 'rRNA' || $A[2] eq 'SRP_RNA' || $A[2] eq 'snRNA' || $A[2] eq 'microRNA'){
		my $tid;
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/ && $val !~ /geneID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
			}
			elsif($val =~ /Parent\=/){
				$gid = $val;
				$gid =~ s/Parent\=//;
			}
		}
		
		my $uid;
		if($mode eq 'uniqueID'){
			$uid = $i."_".$gid;
		}
		elsif($mode eq 'native'){
			$uid = $gid;
		}
		else{
			$uid = $i."_".$gid;
		}
		
		my $utid;
		if($mode eq 'uniqueID'){
			$utid = $i."_".$tid;
			$A[8] = "ID\=".$utid."\;Parent\=".$uid;
		}
		elsif($mode eq 'native'){
			$utid = $tid;
		}
		else{
			$utid = $i."_".$tid;
			$A[8] = "ID\=".$utid."\;Parent\=".$uid;
		}
		
		$t2u->{$tid}{g} = $uid;
		$t2u->{$tid}{t} = $utid;
		
		$hash->{gff}{$uid}{data} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'exon' || $A[2] eq 'CDS' || $A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		if(! $t2u->{$tid}{g}){
			print "! missing uid for [$tid] at line:\n$line\n";
			die;
		}
		
		my $uid = $t2u->{$tid}{g};
		my $utid = $t2u->{$tid}{t};
		
		$A[8] =~ s/$tid/$utid/g;
		
		if($A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
			unless($A[8] =~ /ID\=/){
				$A[8] = "ID\=".$utid.".".$A[2]."\;".$A[8];
			}
		}
		
		$hash->{gff}{$uid}{data} .= join("\t", @A)."\n";
		
		if($A[2] eq 'CDS'){
			$hash->{numCDS}{$uid} += 1;
		}
	}
}
close $fh;

print " [$gcnt] genes\n";

return $hash;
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


