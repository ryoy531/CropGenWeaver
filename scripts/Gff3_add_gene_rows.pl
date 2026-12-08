#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Gff3_add_gene_rows.pl version 1.01\n";
$version .= "last update: [2020\/12\/24]\n";

#-------------------------------------------------------------------------------

#Gffのフォーマットを修正する。下記のように、geneラインが無く、mRNAラインのParentタグも無い場合を想定（stringtieが失敗する）

#Scaffold1       GLEAN   mRNA    1259717 1260937 1       -       .       ID=8521606007327_GLEAN_10009920;
#Scaffold1       GLEAN   CDS     1260860 1260937 .       -       0       Parent=8521606007327_GLEAN_10009920;
#Scaffold1       GLEAN   CDS     1260572 1260734 .       -       0       Parent=8521606007327_GLEAN_10009920;
#Scaffold1       GLEAN   CDS     1260288 1260495 .       -       2       Parent=8521606007327_GLEAN_10009920;
#Scaffold1       GLEAN   CDS     1259717 1260215 .       -       1       Parent=8521606007327_GLEAN_10009920;

#"gene"ラインを追加
#"mRNA"ラインに"Parent="タグが無いのを修正
#"CDS"ラインに"ID="タグが無いのを修正

my $gff = shift;
my $rgff = shift;
my $q = shift;

if(! $q || $q !~ /pipe/i){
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

unless($gff){
	$gff = File_select(".gff", "gff3");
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
	if($q =~ /y/i){
		print "\n";
	}
	
	my ($r, $r_wotr) = Gff_read_as_hash($gff);
	SAVE($rgff, $r);
}

END:{
	unless($q =~ /pipe/i){
		print "\n! end of script.\n\n";
	}
}



################################################################################
#-------------------------------------------------------------------------------
sub Gff_read_as_hash{
my $gff3 = shift;

print "! reading information from [$gff3]...\n";
open(my $fh, "<", $gff3) or die;
my @GID;
my $gh = {};
my $th = {};
my $t2g = {};
my $cnt_gid = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
		next;
	}
	elsif($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	my $tid;
	my $gid;
	
	if($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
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
		
		unless($gid){
			$gid = $tid.".gene";
		}
		
		if($gid && ! $gh->{$gid}){
			push(@GID, $gid);
			$cnt_gid++;
		}
		
		if($th->{$tid}{str}){
			print "! format error : duplicated lines for transcript | [$tid] | $th->{$tid}{str}\n";
			die;
		}
		
		$gh->{$gid}{TID} .= $tid."\n";
		$gh->{$gid}{numTID} += 1;
		$th->{$tid}{header} = join("\t", @A);
		$th->{$tid}{seqid} = $A[0];
		$th->{$tid}{annot} = $A[1];
		$th->{$tid}{pos0} = $A[3];
		$th->{$tid}{pos1} = $A[4];
		$th->{$tid}{strand} = $A[6];
		$t2g->{$tid} = $gid;
	}
	else{
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		unless($tid){
			print "! format error : unable to obtain transcript ID info\n";
			die;
		}
		
		if($A[2] eq 'CDS'){
			$th->{$tid}{CDS} .= $line."\n";
		}
		elsif($A[2] eq 'exon'){
			$th->{$tid}{exon} .= $line."\n";
		}
		elsif($A[2] eq 'other'){
			$th->{$tid}{other} .= $line."\n";
		}
	}
}
close $fh;

print "! [$cnt_gid] gene ID found in [$gff3]\n";

my $r = "##gff-version 3\n";
my $hselect = {};
foreach my $gid (@GID){
	if($gh->{$gid}{numTID} > 0){
		my @TID = split(/\n/, $gh->{$gid}{TID});
		my @TPOS;
		my $each_r;
		my $seqid;
		my $annot;
		
		foreach my $tid (@TID){
			unless($hselect->{$tid}){
				my @T = split(/\t/, $th->{$tid}{header});
				
				if($T[8] !~ /Parent\=/){
					my @tag0 = split(/\;/, $T[8]);
					my $IDstr = "Parent=".$t2g->{$tid};
					unshift(@tag0, $IDstr);
					$T[8] = join("\;", @tag0);
				}
				
				$each_r .= join("\t", @T)."\n";
				
				$seqid = $th->{$tid}{seqid};
				$annot = $th->{$tid}{annot};
				push(@TPOS, $th->{$tid}{pos0});
				push(@TPOS, $th->{$tid}{pos1});
				
				my $AoT = [];
				if($th->{$tid}{CDS}){
					my @CDS = split(/\n/, $th->{$tid}{CDS});
					my $AoA = [];
					my $IDtag = 0;
					foreach my $line (@CDS){
						my @A = split(/\t/, $line);
						push(@{$AoA}, \@A);
						
						if($A[8] =~ /ID\=/){
							$IDtag++;
						}
						
						if($th->{$tid}{strand} eq '-'){
							@{$AoA} = sort {$b->[3] <=> $a->[3]} @{$AoA};
						}
						else{
							@{$AoA} = sort {$a->[3] <=> $b->[3]} @{$AoA};
						}
					}
					
					my $i = 0;
					foreach my $A (@{$AoA}){
						my @tag = split(/\;/, $A->[8]);
						$i++;
						
						if($IDtag == 0){
							my $IDstr = "ID=".$tid.".CDS".$i;
							unshift(@tag, $IDstr);
						}
						
						$A->[8] = join("\;", @tag);
						push(@{$AoT}, $A);
					}
				}
				
				if($th->{$tid}{exon}){
					my @exon = split(/\n/, $th->{$tid}{exon});
					my $AoA = [];
					my $IDtag = 0;
					foreach my $line (@exon){
						my @A = split(/\t/, $line);
						push(@{$AoA}, \@A);
						
						if($A[8] =~ /ID\=/){
							$IDtag++;
						}
						
						if($th->{$tid}{strand} eq '-'){
							@{$AoA} = sort {$b->[3] <=> $a->[3]} @{$AoA};
						}
						else{
							@{$AoA} = sort {$a->[3] <=> $b->[3]} @{$AoA};
						}
					}
					
					my $i = 0;
					foreach my $A (@{$AoA}){
						my @tag = split(/\;/, $A->[8]);
						$i++;
						
						if($IDtag == 0){
							my $IDstr = "ID=".$tid.".exon".$i;
							unshift(@tag, $IDstr);
						}
						
						$A->[8] = join("\;", @tag);
						push(@{$AoT}, $A);
					}
				}
				
				if($th->{$tid}{other}){
					my @other = split(/\n/, $th->{$tid}{other});
					my $AoA = [];
					my $IDtag = 0;
					foreach my $line (@other){
						my @A = split(/\t/, $line);
						push(@{$AoA}, \@A);
						
						if($A[8] =~ /ID\=/){
							$IDtag++;
						}
						
						if($th->{$tid}{strand} eq '-'){
							@{$AoA} = sort {$b->[3] <=> $a->[3]} @{$AoA};
						}
						else{
							@{$AoA} = sort {$a->[3] <=> $b->[3]} @{$AoA};
						}
					}
					
					my $i = 0;
					foreach my $A (@{$AoA}){
						my @tag = split(/\;/, $A->[8]);
						$i++;
						
						if($IDtag == 0){
#							my $IDstr = "ID=".$tid.".other".$i;
							my $IDstr = "ID=".$tid.".".$i;
							unshift(@tag, $IDstr);
						}
						
						$A->[8] = join("\;", @tag);
						push(@{$AoT}, $A);
					}
				}
				
				@{$AoT} = sort {$a->[3] <=> $b->[3]} @{$AoT};
				foreach my $A (@{$AoT}){
					$each_r .= join("\t", @{$A})."\n";
				}
				
				$hselect->{$tid} = 1;
			}
		}
		
		@TPOS = sort {$a <=> $b} @TPOS;
		my $nTOPS = @TPOS;
		my $pos_min = $TPOS[0];
		my $pos_max = $TPOS[$nTOPS - 1];
		
		$r .= "$seqid\t$annot\tgene\t$pos_min\t$pos_max\t.\t-\t.\tID\=$gid\n";
		$r .= $each_r;
	}
}

return $r;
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
	if($file =~ /$keyword/){
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/ || $file =~ /_BLK/){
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

