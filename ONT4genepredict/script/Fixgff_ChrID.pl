#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Gff3_fixconflictingChrID.pl version 1.01\n";
$version .= "last update: [2022\/5\/19]\n";
$version .= "copyright: ryoichi yano\n";

#print $version;

#-------------------------------------------------------------------------------

# Gff3_fixconflictingChrID.pl + Gff3_fixconflictingPos.pl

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

my $list_removed = "\n----------------------------------------------------------------------\n";

if($q =~ /y/i || $q =~ /pipe/i){
	my $rfile = $gff3;
	$rfile =~ s/\.gff3//;
	$rfile =~ s/\.gff//;
	$rfile .= ".gff3.beforefix1";
	
	$list_removed .= "#Gff3_fixconflictingChrID.pl\n";
	if(! -e $rfile){
		print "\n! [1] fix conflictingChrID\n";
		my $hgff = Get_hash_from_gff1($gff3);
		my $hash = $hgff->{gff};
		my $GID = $hgff->{GID};
		my $g2t = $hgff->{g2t};
		
	#	$GID = sortGID($GID, $hash);
		
		my $r = "##gff-version 3\n";
		my $cnt_utr = 0;
		my $cnt_remove = 0;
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
					$list_removed .= "$tid\tpart of transcript\tconflicting_ChrID\n";
					$num_conflict++;
					$cnt_remove++;
				}
				
				my $seqid = $hash->{$tid}{tidchr};
				$hseqid->{$seqid} += 1;
			}
			
			if($num_TID == $num_conflict){
				print "! [$gid], remove all transcript (a)\n";
				$list_removed .= "$gid\tall transcript\tconflicting_ChrID\n";
				$cnt_remove++;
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
					$list_removed .= "$gid\tall transcript\tconflicting_ChrID\n";
					$cnt_remove++;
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
		
		if($cnt_remove > 0){
			system("mv $gff3 $rfile");
			SAVE($gff3, $r);
		}
		else{
			print "! no conflicting ChrID\n";
			$list_removed .= "! no conflicting ChrID\n";
		}
	}
	else{
		$list_removed .= "-> already done. skipped\n";
	}
}
if($q =~ /y/i || $q =~ /pipe/i){
	my $rfile = $gff3;
	$rfile =~ s/\.gff3//;
	$rfile =~ s/\.gff//;
	$rfile .= ".gff3.beforefix2";
	
	$list_removed .= "#Gff3_fixconflictingPos.pl\n";
	if(! -e $rfile){
		print "\n! [2] fix conflictingPos\n";
		my $hgff = Get_hash_from_gff2($gff3);
		my $hdata = $hgff->{gff};
		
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
						$list_removed .= "$tid\ttranscript\tconflicting_position (fixed)\n";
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
							$list_removed .= "$tid\ttranscript\tconflicting_position (removed)\n";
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
		
		if($cnt_fix > 0 || $cnt_remove > 0){
			print "! [$cnt_fix] conflicting CDS lines that are included in exon (fixed)\n";
			print "! [$cnt_skip] conflicting CDS lines that are NOT the last CDS. (skipped)\n";
			print "! [$cnt_remove] conflicting CDS lines (the last CDS) and NOT included in exon (removed)\n";
			print "! [$cnt_nonCDS] conflicting non-CDS lines (skipped)\n";
			
			system("mv $gff3 $rfile");
			SAVE($gff3, $r);
		}
		else{
			print "! no conflicting position\n";
			$list_removed .= "! no conflicting position\n";
		}
	}
	else{
		$list_removed .= "-> already done. skipped\n";
	}
}

ADD("remove_conflicting_annotation.tsv", $list_removed);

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
sub Get_hash_from_gff1{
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


#-------------------------------------------------------------------------------
sub Get_hash_from_gff2{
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

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	print "! output [$file]\n";
}

}


#----------------------------------------------------------
sub ADD{
my $file = shift;
my $str = shift;

if($str){
	open(my $fh, ">>", $file) or die;
	print $fh $str;
	close $fh;
	print "! output [$file]\n";
}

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

