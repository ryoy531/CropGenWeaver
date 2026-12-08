#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Gff3_fixconflictingPos.pl version 1.01\n";
$version .= "last update: [2022\/5\/19]\n";
$version .= "copyright: Ryoichi Yano\n";

#print $version;

#-------------------------------------------------------------------------------

my $gff3 = shift;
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
	$gff3 = File_select(".gff", "gff3");
}

#unless($genome){
#	$genome = File_select(".fasta", "genome");
#}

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
	my $hgff = Get_hash_from_gff($gff3);
	my $hdata = $hgff->{gff};
	
	print "\n! reading again gff3...\n";
	open(my $fh, "<", $gff3) or die;
	my $r = "##gff-version 3\n";
	my $cnt = 0;
	my $cnt_fix = 0;
	my $cnt_remove = 0;
	my $cnt_skip = 0;
	my $cnt_nonCDS = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if(! $line || $line =~ /\#/){
			next;
		}
		
		my @A = split(/\t/, $line);
		if($A[4] < $A[3]){
			if($A[2] eq 'CDS'){
				my @tag = split(/\;/, $A[8]);
				my $tid;
				foreach my $val (@tag){
					if($val =~ /Parent\=/){
						$tid = $val;
						$tid =~ s/Parent\=//;
					}
				}
				
				my ($numCDS, $order) = CheckCDSorder($hdata->{$tid}{CDS}, $A[3], $A[4]);
				
				my $judge = CheckExon($hdata->{$tid}{exon}, $A[3], $A[4]);
				if($judge eq 'true'){
					print "! [$tid] CDS : conflicting position $A[3] > $A[4] but it is included in exon.\n";
					my $p0 = $A[4];
					my $p1 = $A[3];
					$A[3] = $p0;
					$A[4] = $p1;
					$r .= join("\t", @A)."\n";
					$cnt_fix++;
				}
				else{
					if($numCDS == $order){
	#					print "! [$tid] CDS : conflicting position $A[3] > $A[4]\n";
						my $p0 = $A[4];
						my $p1 = $A[3];
						$A[3] = $p0;
						$A[4] = $p1;
	#					$r .= join("\t", @A)."\n";
						$cnt_remove++;
					}
					else{
						print "! [$tid] CDS : conflicting position $A[3] > $A[4] but it is NOT the last CDS (please check by yourself)\n";
						$cnt_skip++;
					}
				}
			}
			else{
				print "! conflicting position at non-CDS\n";
				$cnt_nonCDS++;
			}
		}
		else{
			$r .= $line."\n";
		}
		$cnt++;
	}
	close $fh;
	
	print "! total [$cnt] lines\n";
	
	my $rfile = $gff3;
	$rfile =~ s/\.gff3//;
	$rfile =~ s/\.gff//;
	$rfile .= "_fixconflictPos.gff3";
	
#	if($cnt_fix > 0 || $cnt_remove > 0){
		print "! [$cnt_fix] conflicting CDS lines that are included in exon (fixed)\n";
		print "! [$cnt_skip] conflicting CDS lines that are NOT the last CDS. (skipped)\n";
		print "! [$cnt_remove] conflicting CDS lines (the last CDS) and NOT included in exon (removed)\n";
		print "! [$cnt_nonCDS] conflicting non-CDS lines (skipped)\n";
		SAVE($rfile, $r);
#	}
#	else{
#		print "! no conflicting position\n";
#		system("cp $gff3 $rfile");
#	}
}

END:{
	unless($q =~ /pipe/i){
		print "\n! End of script.\n\n";
	}
}



################################################################################
#-------------------------------------------------------------------------------
sub CheckCDSorder{
my $lcds = shift;
my $p0 = shift;
my $p1 = shift;

my @L = split(/\n/, $lcds);
my $judge = "false";
my $AoA = [];
foreach my $l (@L){
	my @A = split(/\t/, $l);
	push(@{$AoA}, \@A);
}

@{$AoA} = sort {$a->[3] <=> $b->[3]} @{$AoA};
my $numCDS = @{$AoA};

my $i = 0;
foreach my $A (@{$AoA}){
	if($A->[3] <= $p0 && $p1 <= $A->[4] && $A->[3] <= $p1 && $p0 <= $A->[4]){
		last;
	}
	$i++;
}

return ($numCDS, $i);
}


#-------------------------------------------------------------------------------
sub CheckExon{
my $lexon = shift;
my $p0 = shift;
my $p1 = shift;

my @L = split(/\n/, $lexon);
my $judge = "false";
foreach my $l (@L){
	my @A = split(/\t/, $l);
	if($A[3] <= $p0 && $p1 <= $A[4] && $A[3] <= $p1 && $p0 <= $A[4]){
		$judge = "true";
	}
}

return $judge;
}


#-------------------------------------------------------------------------------
sub Get_hash_from_gff{
my $gff3 = shift;

print "! reading gff3...\n";
open(my $fh, "<", $gff3) or die;
my $hash = {};
my $g2t = {};
my @GID;
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\#/){
		next;
	}
	$cnt++;
	
	my @A = split(/\t/, $line);
	unless($line){
#		print "! missing line at [$cnt]\n";
		next;
	}
	
	my @tag = split(/\;/, $A[8]);
	
	if($A[2] eq 'gene'){
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/ && $val !~ /ALT_ID/i){
				$gid = $val;
				$gid =~ s/ID\=//;
				last;
			}
		}
		
		push(@GID, $gid);
		$hash->{$gid}{gene} = join("\t", @A)."\n";
		$hash->{$gid}{gidchr} = $A[0];
		$hash->{$gid}{gidpos0} = $A[3];
		$hash->{$gid}{gidpos1} = $A[4];
	}
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA' || $A[2] eq 'lncRNA'){
		my $tid;
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
			}
			elsif($val =~ /Parent\=/){
				$gid = $val;
				$gid =~ s/Parent\=//;
				last;
			}
		}
		
		if($hash->{$gid}{gidchr} && $hash->{$gid}{gidchr} ne $A[0]){
			print "! conflicting chr (transcript)\n  $gid = $hash->{$gid}{gidchr} $hash->{$gid}{gidpos0} $hash->{$gid}{gidpos1}\n  $tid = $A[0] $A[3] $A[4]\n";
			$hash->{$gid}{gidchr} = $A[0];
			
			$hash->{$gid}{gene} =~ s/\n//;
			my @B = split(/\t/, $hash->{$gid}{gene});
			$B[0] = $A[0];
			$hash->{$gid}{gene} = join("\t", @B)."\n";
		}
		
		$g2t->{$gid} .= $tid."\n";
		$hash->{$tid}{gid} = $gid;
		$hash->{$tid}{strand} = $A[6];
		$hash->{$tid}{transcript} .= join("\t", @A)."\n";
		$hash->{$tid}{tidchr} = $A[0];
	}
	elsif($A[2] eq 'microRNA' || $A[2] eq 'rRNA' || $A[2] eq 'snoRNA' || $A[2] eq 'snRNA' || $A[2] eq 'SRP_RNA' || $A[2] eq 'tRNA'){
		my $tid;
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
			}
			elsif($val =~ /Parent\=/){
				$gid = $val;
				$gid =~ s/Parent\=//;
				last;
			}
		}
		
		if($hash->{$gid}{gidchr} && $hash->{$gid}{gidchr} ne $A[0]){
			print "! conflicting chr (snRNA)\n $gid = $hash->{$gid}{gidchr} $hash->{$gid}{gidpos0} $hash->{$gid}{gidpos1}\n $tid = $A[0] $A[3] $A[4]\n";
			$hash->{$gid}{gidchr} = $A[0];
		}
		
		$g2t->{$gid} .= $tid."\n";
		$hash->{$tid}{gid} = $gid;
		$hash->{$tid}{strand} = $A[6];
		$hash->{$tid}{otherRNA} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'exon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		my $gid = $hash->{$tid}{gid};
		
		if($hash->{$gid}{gidchr} && $hash->{$gid}{gidchr} ne $A[0]){
			print "! conflicting chr (exon)\n $gid = $hash->{$gid}{gidchr} $hash->{$gid}{gidpos0} $hash->{$gid}{gidpos1}\n $tid = $A[0] $A[3] $A[4]\n";
			$hash->{$gid}{gidchr} = $A[0];
		}
		
		$hash->{$tid}{exon} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'CDS'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		my $gid = $hash->{$tid}{gid};
		
		if($hash->{$gid}{gidchr} && $hash->{$gid}{gidchr} ne $A[0]){
			print "! conflicting chr (CDS)\n $gid = $hash->{$gid}{gidchr} $hash->{$gid}{gidpos0} $hash->{$gid}{gidpos1}\n $tid = $A[0] $A[3] $A[4]\n";
			$hash->{$gid}{gidchr} = $A[0];
		}
		
		$hash->{$tid}{CDS} .= join("\t", @A)."\n";
	}
	else{
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		my $gid = $hash->{$tid}{gid};
		
		if($hash->{$gid}{gidchr} && $hash->{$gid}{gidchr} ne $A[0]){
			print "! conflicting chr (other)\n $gid = $hash->{$gid}{gidchr} $hash->{$gid}{gidpos0} $hash->{$gid}{gidpos1}\n $tid = $A[0] $A[3] $A[4]\n";
			$hash->{$gid}{gidchr} = $A[0];
		}
		
		$hash->{$tid}{other} .= join("\t", @A)."\n";
	}
}
close $fh;

print "! [$cnt] lines in [$gff3]\n";

my @TID = keys(%{$hash});
@TID = sort {$a cmp $b} @TID;
my $num = @TID;

print "! [$num] transcripts in [$gff3]\n";

my $rhash = {};
$rhash->{gff} = $hash;
$rhash->{g2t} = $g2t;
$rhash->{GID} = \@GID;
$rhash->{TID} = \@TID;

return $rhash;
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

