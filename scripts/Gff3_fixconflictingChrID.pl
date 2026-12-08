#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Gff3_fixconflictingChrID.pl version 1.01\n";
$version .= "last update: [2022\/5\/19]\n";
$version .= "copyright: Ryoichi Yano\n";

#print $version;

#-------------------------------------------------------------------------------

# gene, transcriptその他でChrIDが矛盾する場合を解決する。基本的にtranscript, exon, CDSに合わせる形でgeneのChrを修正する。
# 137行目あたりでgene IDの書き換えが入るので、GFFの書式に注意!!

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

#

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
	print "\n";
	my $hgff = Get_hash_from_gff($gff3);
	my $hash = $hgff->{gff};
	my $GID = $hgff->{GID};
	my $g2t = $hgff->{g2t};
	
#	$GID = sortGID($GID, $hash);
	
	print "\n! preparing revised GFF...\n";
	my $r = "##gff-version 3\n";
	my $list_removed = "";
	my $cnt_utr = 0;
	my $nrgid = {};
	foreach my $gid (@{$GID}){
		unless($g2t->{$gid}){
			print "! missing tid info for [$gid]\n";
			next;
		}
		
		my @TID = split(/\n/, $g2t->{$gid});
		my $num_TID = @TID;
		my $num_conflict = 0;
		my $hseqid = {};
		foreach my $tid (@TID){
			if($hash->{$tid}{conflict}){
				$list_removed .= "$tid\tpart of transcript\n";
				$num_conflict++;
			}
			
			my $seqid = $hash->{$tid}{tidchr};
			$hseqid->{$seqid} += 1;
		}
		
		if($num_TID == $num_conflict){
			print "! [$gid], remove all transcript (a)\n";
			$list_removed .= "$gid\tall transcript\n";
		}
		elsif($num_conflict > 0){
			my @SID = keys(%{$hseqid});
			my $AoS = [];
			foreach my $sid (@SID){
				my @tmp;
				push(@tmp, $sid);
				push(@tmp, $hseqid->{$sid});
				push(@{$AoS}, \@tmp);
			}
			@{$AoS} = sort {$b->[1] <=> $a->[1]} @{$AoS};
			
			if(! $AoS->[1][1] || $AoS->[0][1] == 1 || $AoS->[0][1] == $AoS->[1][1]){
				print "! [$gid], remove all transcript (b)\n";
				$list_removed .= "$gid\tall transcript\n";
				next;
			}
			
			my $keepsid = $AoS->[0][0];
			my @TIDr;
			my @POS;
			my $num_keep = 0;
			my $num_remove = 0;
			foreach my $tid (@TID){
				if($hash->{$tid}{tidchr} eq $keepsid){
					push(@TIDr, $tid);
					push(@POS, $hash->{$tid}{tidpos0});
					push(@POS, $hash->{$tid}{tidpos1});
					$num_keep++;
				}
				else{
					$num_remove++;
				}
			}
			print "! [$gid], keep $num_keep on $keepsid, remove $num_remove conflicting transcript\n";
			
			@POS = sort {$a <=> $b} @POS;
			my $min_pos = $POS[0];
			@POS = sort {$b <=> $a} @POS;
			my $max_pos = $POS[0];
			
			my @GI = split(/\t/, $hash->{$gid}{gene});
			my $revgid = $gid;
			if($GI[0] ne $keepsid){
				#--------------------------------------------//
				my $orisid = $GI[0];
				$orisid =~ s/chr//i;
				$orisid =~ s/gm//i;
				my $keepsidr = $keepsid;
				$keepsidr =~ s/chr//i;
				$keepsidr =~ s/gm//i;
				
				$revgid =~ s/$orisid/$keepsidr/;
				if($g2t->{$revgid}){
					$revgid =~ s/G0/G1/;
				}
				print " - change gene ID from [$gid] to [$revgid]\n";
				#--------------------------------------------//
			}
			
			$GI[0] = $keepsid;
			$GI[3] = $min_pos;
			$GI[4] = $max_pos;
			$GI[8] =~ s/$gid/$revgid/;
			$r .= join("\t", @GI)."\n";
			
			my $i = 1;
			foreach my $tid (@TIDr){
				my @tmp = split(/$gid/, $tid);
				my $trn = $tmp[1];		#e.g. ".t1" ".t2"
				
		#		print " $tid | $trn | $gid\n";
		#		sleep(1);
				
				my $ntid = $tid;
				if($trn =~ /\.t/){
					$ntid = $revgid.".t".$i;
				}
				elsif($trn =~ /T/){
					$ntid = $revgid."T".$i;
				}
				else{
					$ntid = $revgid.".".$i;
				}
				
				my @TL = split(/\n/, $hash->{$tid}{transcript});
				foreach my $line (@TL){
					my @A = split(/\t/, $line);
					$A[0] = $keepsid;
					$A[8] =~ s/$tid/$ntid/g;
					$A[8] =~ s/$gid/$revgid/g;
					$r .= join("\t", @A)."\n";
				}
				$i++;
			}
		}
		else{
			$r .= $hash->{$gid}{gene}."\n";
			
			foreach my $tid (@TID){
				$r .= $hash->{$tid}{transcript};
			}
		}
	}
	
	my $rfile = $gff3;
	$rfile =~ s/\.gff3//;
	$rfile =~ s/\.gff//;
	$rfile .= "_fixconflictChr.gff3";
	
	SAVE($rfile, $r);
	SAVE("remove_conflicting_annotation.tsv", $list_removed);
}

END:{
	unless($q =~ /pipe/i){
		print "\n! end of script.\n\n";
	}
}



################################################################################
#-------------------------------------------------------------------------------
sub sortGID{
my $GID = shift;
my $hash = shift;

my $AoA = [];
my $AoB = [];
foreach my $gid (@{$GID}){
	my @tmp;
	push(@tmp, $gid);
	push(@tmp, $hash->{$gid}{gidchr});
	push(@tmp, $hash->{$gid}{gidpos0});
	
	unless($hash->{$gid}{gidchr} =~ /mitochon/ || $hash->{$gid}{gidchr} =~ /chloro/){
		push(@{$AoA}, \@tmp);
	}
	else{
		push(@{$AoB}, \@tmp);
	}
}

@{$AoA} = sort {$a->[2] <=> $b->[2]} @{$AoA};
@{$AoA} = sort {$a->[1] cmp $b->[1]} @{$AoA};
@{$AoB} = sort {$a->[2] <=> $b->[2]} @{$AoB};
@{$AoB} = sort {$a->[1] cmp $b->[1]} @{$AoB};

my @GID2;
foreach my $tmp (@{$AoA}){
	push(@GID2, $tmp->[0]);
}
foreach my $tmp (@{$AoB}){
	push(@GID2, $tmp->[0]);
}

return \@GID2;
}


#-------------------------------------------------------------------------------
sub Sorting_GFF{
my $lines = shift;

my @L = split(/\n/, $lines);
my $AoA = [];
foreach my $l (@L){
	if($l){
		my @A = split(/\t/, $l);
		push(@{$AoA}, \@A);
	}
}
@{$AoA} = sort {$a->[2] cmp $b->[2]} @{$AoA};
@{$AoA} = sort {$a->[3] <=> $b->[3]} @{$AoA};

my $nl;
foreach my $A (@{$AoA}){
	$nl .= join("\t", @{$A})."\n";
}

return $nl;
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
		$hash->{$gid}{gene} = $line;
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
			$hash->{$tid}{conflict} = 1;
		}
		
		$g2t->{$gid} .= $tid."\n";
		$hash->{$tid}{gid} = $gid;
		$hash->{$tid}{strand} = $A[6];
		$hash->{$tid}{transcript} .= $line."\n";
		$hash->{$tid}{tidchr} = $A[0];
		$hash->{$tid}{tidpos0} = $A[3];
		$hash->{$tid}{tidpos1} = $A[4];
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
			$hash->{$tid}{conflict} = 1;
		}
		
		$g2t->{$gid} .= $tid."\n";
		$hash->{$tid}{gid} = $gid;
		$hash->{$tid}{strand} = $A[6];
		$hash->{$tid}{otherRNA} .= $line."\n";
		$hash->{$tid}{transcript} .= $line."\n";
		$hash->{$tid}{tidchr} = $A[0];
		$hash->{$tid}{tidpos0} = $A[3];
		$hash->{$tid}{tidpos1} = $A[4];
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
			$hash->{$tid}{conflict} = 1;
		}
		
		$hash->{$tid}{exon} .= $line."\n";
		$hash->{$tid}{transcript} .= $line."\n";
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
			$hash->{$tid}{conflict} = 1;
		}
		
		$hash->{$tid}{CDS} .= $line."\n";
		$hash->{$tid}{transcript} .= $line."\n";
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
			$hash->{$tid}{conflict} = 1;
		}
		
		$hash->{$tid}{other} .= $line."\n";
		$hash->{$tid}{transcript} .= $line."\n";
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

