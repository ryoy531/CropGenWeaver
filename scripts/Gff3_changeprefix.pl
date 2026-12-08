#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Gff3_changeprefix.pl version 1.01\n";
$version .= "last update: [2019\/3\/11]\n";
$version .= "copyright: Ryoichi Yano\n";

#print $version;

#-------------------------------------------------------------------------------

my $gff3 = shift;
#my $genome = shift;
my $prefix = shift;
my $attachChrID = shift;
my $digit = shift;
my $annover = shift;
my $type = shift;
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

R:{
	my $R = 1;
}

unless($prefix){
	print "\nEnter new prefix for gene ID [e.g. \'NEWPREF\'xxxxx]: ";
	$prefix = <STDIN>;
	$prefix =~ s/\n//;
	$prefix =~ s/\r//;
	unless($prefix){
		goto R;
	}
	print "! [$prefix]\n";
}
if($prefix eq 'g' || $prefix eq 'evm'){
	$digit = "NULL";
}

unless(defined $attachChrID){
	print "\nAttach Chr number + 'G' to gene ID [e.g. NREPREF\'01G\'xxxxx] (default y): ";
	$attachChrID = <STDIN>;
	$attachChrID =~ s/\n//;
	$attachChrID =~ s/\r//;
	unless($attachChrID){
		$attachChrID = "y";
	}
	if($attachChrID !~ /y/i && $attachChrID !~ /n/i){
		$attachChrID = "y";
	}
	print "! [$attachChrID]\n";
}

unless(defined $digit){
	print "\nEnter digit for gene ID numbering [e.g. NREPREF01G\'01234\'] (either 5/6/7): ";
	$digit = <STDIN>;
	$digit =~ s/\n//;
	$digit =~ s/\r//;
	unless($digit){
		$digit = 5;
	}
	if($digit =~ /\D/ || $digit < 5 || $digit > 7){
		$digit = 5;
	}
	print "! [$digit]\n";
}

unless(defined $annover){
	print "\nEnter annotation version string if required [e.g. NREPREFxxGxxxxx\'.1\'] (default null): ";
	$annover = <STDIN>;
	$annover =~ s/\n//;
	$annover =~ s/\r//;
	unless($annover){
		$annover = "null";
	}
	print "! [$annover]\n";
}

unless(defined $type){
	print "\n------------------------------------------------------------------\n";
	print "[0] not_specify         (not attach number, default)\n";
	print "[1] protein-coding gene (numering like \'0\'01234)\n";
	print "[2] non-coding gene     (numering like \'3\'01234)\n";
	print "[3] small RNA           (numering like \'9\'01234)\n";
	print "------------------------------------------------------------------\n";
	print "Select numbering rule: ";
	$type = <STDIN>;
	$type =~ s/\n//;
	$type =~ s/\r//;
	unless($type){
		$type = 0;
	}
	if($type ne '0' && $type ne '1' && $type ne '2' && $type ne '3'){
		$type = 0;
	}
	print "! [$type]\n";
}

print "\n! cmd=[Gff3_changeprefix.pl $gff3 $prefix $attachChrID $digit $annover $type y]\n";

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
	my $ht = $hgff->{gff};
	my $hg = $hgff->{gff_gene};
	my $hpos = $hgff->{hpos};
	my $g2t = $hgff->{g2t};
#	$hash->{$tid}{gid} = $gid;
#	$hash->{$tid}{num_full} = $num_hint_obeyed;
#	$hash->{$tid}{num_incomp} = $num_hint_incompatible;
#	$hash->{$tid}{hint_full} = \@HO;
#	$hash->{$tid}{hint_incomp} = \@HI;
#	$hash->{$tid}{strand} = $A[6];
#	$hash->{$tid}{allgffstring} .= join("\t", @A)."\n";
#	$hash->{$tid}{exon} = $AoA;
#	$hash->{$tid}{num_exon} = $cnt;
#	$hash->{$tid}{minpos_exon} = $AllV[0];
#	$hash->{$tid}{maxpos_exon} = $AllV[$numV - 1];
	
	my $TID = $hgff->{TID};
	my @GID = keys(%{$hg});
	@GID = sort {$a cmp $b} @GID;
	my $chstrcnt = 0;
	my $chstrtype = 0;
	
	my $AoID = [];
	foreach my $gid (@GID){
		my @D;
		push(@D, $gid);
		push(@D, $hpos->{$gid}{Chr});
		push(@D, $hpos->{$gid}{pos0});
		
		my $Chr = $hpos->{$gid}{Chr};
		if($Chr =~ /chr/i){
			$chstrcnt++;
			$Chr =~ s/Chr0//i;
			$Chr =~ s/Chr//i;
			if($Chr =~ /_/){
				my @stmp = split(/_/, $Chr);
				my $ntmp = @stmp;
				if(defined $stmp[$ntmp - 1]){
					$Chr = $stmp[$ntmp - 1];
					$Chr =~ s/\D//g;
				}
				if($Chr =~ /\D/){
					print "! non-numeric char [$Chr]...\n";
					$chstrtype++;
				}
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
		
		push(@{$AoID}, \@D);
	}
	
	@{$AoID} = sort {$a->[2] <=> $b->[2]} @{$AoID};
	@{$AoID} = sort {$a->[1] cmp $b->[1]} @{$AoID};
	
	if($chstrcnt > 0 && $chstrtype == 0){
		@{$AoID} = sort {$a->[3] <=> $b->[3]} @{$AoID};
	}
	else{
		@{$AoID} = sort {$a->[3] cmp $b->[3]} @{$AoID};
	}
	
	my $r = "##gff-version 3\n";
	my $l = "new ID\tprevious ID\tprevious transcript\tstatus\n";
	my $cnt = 0;
	my $cnt_sep = 0;
	my $hcnt = {};
	foreach my $D (@{$AoID}){
		my $gid = $D->[0];
		unless($g2t->{$gid}){
			print "! missing tid for [$gid]\n";
			next;
		}
		
		my @eachTID = split(/\n/, $g2t->{$gid});
		@eachTID = sort {$a cmp $b} @eachTID;
		
		$cnt++;
		
		my $num_sep = 0;
		foreach my $tid1 (@eachTID){
			foreach my $tid2 (@eachTID){
				unless($tid1 eq $tid2){
					if($ht->{$tid1}{strand} eq '+'){
						if($ht->{$tid1}{maxpos_exon} <= $ht->{$tid2}{minpos_exon}){
							$num_sep++;
						}
					}
					elsif($ht->{$tid1}{strand} eq '-'){
						if($ht->{$tid1}{minpos_exon} >= $ht->{$tid2}{maxpos_exon}){
							$num_sep++;
						}
					}
				}
			}
		}
		
		$num_sep = 0;	#disable split function
		
		if($num_sep > 0){
#			print "! transcripts in [$gid] will be separated to different gene\n";
			$cnt_sep++;
			
			my $hgrp = {};
			my $grpnum = 0;
			my $selected = {};
			my $sepID = {};
			foreach my $tid1 (@eachTID){
				if($selected->{$tid1}){
					next;
				}
				
				my $cnt_sub = 0;
				foreach my $tid2 (@eachTID){
					unless($tid1 eq $tid2){
						if(! $selected->{$tid1} && ! $selected->{$tid2}){
							my $AoLC1 = $ht->{$tid1}{CDS};
							my $AoLC2 = $ht->{$tid2}{CDS};
							my $compdata = Compare_exon_structure_v2($tid1, $tid2, $AoLC1, $AoLC2, $ht->{$tid1}{strand}, $ht->{$tid2}{strand}, 100, 500, 0.9);
							
							if($compdata->{judge} eq 'false'){
								$sepID->{$tid1}{$tid2} = "sepaprated";
							}
							elsif(! $sepID->{$tid2}{$tid1}){
								$hgrp->{$grpnum}{$tid1} = 1;
								$hgrp->{$grpnum}{$tid2} = 1;
								$selected->{$tid1} = 1;
								$selected->{$tid2} = 1;
								$cnt_sub++;
							}
						}
					}
				}
				
				if($cnt_sub == 0){
					$hgrp->{$grpnum}{$tid1} = 1;
					$selected->{$tid1} = 1;
				}
				$grpnum++;
			}
			
			my $G = $hg->{$gid};
			
			for(my $g = 0; $g < $grpnum; $g++){
				my $ch = $G->[0];
				if($ch =~ /chr/i && $ch !~ /chloroplast/ && $ch !~ /mitochondria/ && $ch !~ /unanchored/ && $ch !~ /chr00/){
					$ch =~ s/Chr0//i;
					$ch =~ s/Chr//i;
					if($ch =~ /_/){
						my @stmp = split(/_/, $ch);
						my $ntmp = @stmp;
						if(defined $stmp[$ntmp - 1]){
							$ch = $stmp[$ntmp - 1];
							$ch =~ s/\D//g;
						}
					}
				}
				elsif($ch =~ /chloroplast/){
					$ch = 70;
				}
				elsif($ch =~ /mitochondria/){
					$ch = 80;
				}
				elsif($ch =~ /unanchored/ || $ch =~ /chr00/){
					$ch = 90;
				}
				$hcnt->{Chr}{$ch} += 1;
				$hcnt->{all} += 1;
				
				my $subh = $hgrp->{$g};
				my @subID = keys(%{$subh});
				@subID = sort {$a cmp $b} @subID;
				
				my $gnum;
				if($prefix eq 'g' || $prefix eq 'evm'){
					$gnum = Cnt2gnum($ch, $hcnt, "num", $digit, $type);
				}
				else{
					$gnum = Cnt2gnum($ch, $hcnt, "all", $digit, $type);
				}
				
				my $ngid = $prefix.$gnum;
				if($attachChrID =~ /y/i){
					if($ch !~ /\D/ && $ch < 70){
						my $tmpch = $ch;
						if($tmpch < 10){
							$tmpch = "0".$tmpch;
						}
						$ngid = $prefix.$tmpch."G".$gnum;
					}
					else{
						$ngid = $prefix."Un".$gnum;
					}
				}
				if($annover ne 'null'){
					$ngid .= ".$annover";
				}
				
				my $eachgff_t;
				my @subPos;
				my $numt = 1;
				foreach my $tid (@subID){
					my $ntid = $ngid.".t".$numt;
					
					my @Ltmp = split(/\n/, $ht->{$tid}{allgffstring});
					$ht->{$tid}{allgffstring} = "";
					foreach my $tmpline (@Ltmp){
						my @Atmp = split(/\t/, $tmpline);
						$Atmp[8] =~ s/$tid/$ntid/g;
						$ht->{$tid}{allgffstring} .= join("\t", @Atmp)."\n";
					}
					
					$eachgff_t .= $ht->{$tid}{allgffstring};
					$numt++;
					
					push(@subPos, $ht->{$tid}{minpos_exon});
					push(@subPos, $ht->{$tid}{maxpos_exon});
				}
				
				@subPos = sort {$a <=> $b} @subPos;
				my $numPos = @subPos;
				
				my $eachgff = $G->[0]."\t".$G->[1]."\t".$G->[2]."\t".$subPos[0]."\t".$subPos[$numPos - 1]."\t.\t".$G->[6]."\t.\tID=".$ngid."\n";
				$eachgff .= $eachgff_t;
				
				$l .= $ngid."\t".$gid."\t".join(",", @subID)."\tseparated\n";
				$r .= $eachgff;
				$cnt++;
			}
		}
		else{
			my $G = $hg->{$gid};
			
			my $ch = $G->[0];
			if($ch =~ /chr/i && $ch !~ /chloroplast/ && $ch !~ /mitochondria/ && $ch !~ /unanchored/ && $ch !~ /chr00/){
				$ch =~ s/Chr0//i;
				$ch =~ s/Chr//i;
				if($ch =~ /_/){
					my @stmp = split(/_/, $ch);
					my $ntmp = @stmp;
					if(defined $stmp[$ntmp - 1]){
						$ch = $stmp[$ntmp - 1];
						$ch =~ s/\D//g;
					}
				}
			}
			elsif($ch =~ /chloroplast/){
				$ch = 70;
			}
			elsif($ch =~ /mitochondria/){
				$ch = 80;
			}
			elsif($ch =~ /unanchored/ || $ch =~ /chr00/){
				$ch = 90;
			}
			$hcnt->{Chr}{$ch} += 1;
			$hcnt->{all} += 1;
			
			my $gnum;
			if($prefix eq 'g' || $prefix eq 'evm'){
				$gnum = Cnt2gnum($ch, $hcnt, "num", $digit, $type);
			}
			else{
				$gnum = Cnt2gnum($ch, $hcnt, "all", $digit, $type);
			}
			
			unless($gnum){
				print "missing gnum [$cnt]\n";
				die;
			}
			my $ngid = $prefix.$gnum;
			if($attachChrID =~ /y/i){
				if($ch !~ /\D/ && $ch < 70){
					my $tmpch = $ch;
					if($tmpch < 10){
						$tmpch = "0".$tmpch;
					}
					$ngid = $prefix.$tmpch."G".$gnum;
				}
				else{
					$ngid = $prefix."Un".$gnum;
				}
			}
			if($annover ne 'null'){
				$ngid .= ".$annover";
			}
			
#			$eachgff =~ s/$gid/$ngid/g;		# may cause error
			$G->[8] =~ s/$gid/$ngid/g;
			my $eachgff = join("\t", @{$G})."\n";
			
			my $tnum = 1;
			foreach my $tid (@eachTID){
				if($ht->{$tid}{allgffstring} =~ /putative_ncRNA/){
					my @L = split(/\n/, $ht->{$tid}{allgffstring});
					my $nline;
					foreach my $l (@L){
						my @A = split(/\t/, $l);
						
						if($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
							$A[8] = "ID\=".$ngid.".t1\;Parent\=".$ngid."\;INFO=putative_ncRNA";
							$nline .= join("\t", @A)."\n";
						}
						elsif($A[2] eq 'exon'){
							$A[8] = "ID\=".$ngid.".t1.exon\;Parent\=".$ngid.".t1\;INFO=putative_ncRNA";
							$nline .= join("\t", @A)."\n";
						}
					}
					$eachgff .= $nline;
					last;
				}
				else{
					my $ntid = $ngid.".t".$tnum;
					
#					$ht->{$tid}{allgffstring} =~ s/$gid/$ngid/g;		# may cause error
#					$ht->{$tid}{allgffstring} =~ s/$tid/$ntid/g;		# may cause error
					
					my @Ltmp = split(/\n/, $ht->{$tid}{allgffstring});
					$ht->{$tid}{allgffstring} = "";
					foreach my $tmpline (@Ltmp){
						my @Atmp = split(/\t/, $tmpline);
						$Atmp[8] =~ s/$gid/$ngid/g;
						$Atmp[8] =~ s/$tid/$ntid/g;
						$ht->{$tid}{allgffstring} .= join("\t", @Atmp)."\n";
					}
					
					$eachgff .= $ht->{$tid}{allgffstring};
					$tnum++;
				}
			}
			
			$l .= $ngid."\t".$gid."\t".join(",", @eachTID)."\tkeep\n";
			$r .= $eachgff;
		}
	}
	print "! transcripts of [$cnt_sep] genes are separated to distinct gene ID\n";
	
	my $tmph = $hcnt->{Chr};
	my @C = keys(%{$tmph});
	$chstrtype = 0;
	foreach my $cid (@C){
		if($cid =~ /\D/){
			$chstrtype++;
		}
	}
	if($chstrtype > 0){
		@C = sort {$a cmp $b} @C;
	}
	else{
		@C = sort {$a <=> $b} @C;
	}
	
	print "\n! gene count in each sequence\n";
	my $summary_count = "Chr,count\n";
	foreach my $cid (@C){
		print "! [$cid] = [$hcnt->{Chr}{$cid}] genes\n";
			$summary_count .= "$cid,$hcnt->{Chr}{$cid}\n";
	}
	print "\n";
	
	my $rprefix = $gff3;
	$rprefix =~ s/\.gff3//;
	$rprefix =~ s/\.gff//;
	
	my $rfile0 = $rprefix."_rev.gff";
	my $rfile1 = $rprefix."_rev_renamelist.tsv";
	my $rfile2 = $rprefix."_rev_genecount.csv";
	SAVE($rfile0, $r);
	SAVE($rfile1, $l);
	SAVE($rfile2, $summary_count);
	
#	my $selected_predict_rna = $rprefix."_rev_exon.fasta";
#	my $selected_predict_pep = $rprefix."_rev_protein.fasta";
	
#	print "\n! converting gff to sequence [$rfile0]...\n";
#	my $bin = "/usr/local/bin/cufflinks-2.2.1.Linux_x86_64/gffread";
#	my $cmdgff1 = "$bin $rfile0 -g $genome -w $selected_predict_rna -y $selected_predict_pep";
#	print "! cmd=[$cmdgff1]\n";
#	system("$cmdgff1");
}

END:{
	unless($q =~ /pipe/i){
		print "\n! End of script.\n\n";
	}
}



################################################################################
#-------------------------------------------------------------------------------
sub Compare_exon_structure_v2{
my $tid = shift;
my $grp = shift;
my $Aot = shift;
my $Aoh = shift;
my $tid_strand = shift;
my $grp_strand = shift;
my $ew = shift;
my $uw = shift;
my $rth = shift;
my $prnt = shift;

my $numt = @{$Aot};
my $numh = @{$Aoh};

my $pos_t0 = $Aot->[0][0];
my $pos_t1 = $Aot->[$numt - 1][1];
my $pos_h0 = $Aoh->[0][0];
my $pos_h1 = $Aoh->[$numh - 1][1];

@{$Aot} = sort {$a->[0] <=> $b->[0]} @{$Aot};
@{$Aoh} = sort {$a->[0] <=> $b->[0]} @{$Aoh};

if($tid_strand eq '-'){
	@{$Aot} = sort {$b->[0] <=> $a->[0]} @{$Aot};
}
if($grp_strand eq '-'){
	@{$Aoh} = sort {$b->[0] <=> $a->[0]} @{$Aoh};
}

my $r;
my $num_hit = 0;
my $point = 0;
my $mt = {};
my $mh = {};
my @Hpos;
for(my $i = 0; $i < $numt; $i++){
	my $val_t0 = $Aot->[$i][0];
	my $val_t1 = $Aot->[$i][1];
	
	if($mt->{$i}){
		next;
	}
	
	for(my $j = 0; $j < $numh; $j++){
		unless($Aoh->[$j][0] || $Aoh->[$j][1]){
			print "! missing value for [$grp] [$j] [$numh] when analyzing [$tid]\n";
			sleep(1);
			next;
		}
		unless($tid_strand eq $grp_strand){
			next;
		}
		
		my $val_h0 = $Aoh->[$j][0];
		my $val_h1 = $Aoh->[$j][1];
		
		my $d0 = abs($val_t0 - $val_h0);
		my $d1 = abs($val_t1 - $val_h1);
		
		my $th0;
		my $th1;
		if($i == 0 || $j == 0){
			if($numt == 1){
				if($numh == 1){
					$th0 = $uw;
					$th1 = $uw;
				}
				else{
					if($j == 0){
						$th0 = $uw;
						$th1 = $ew;
					}
					elsif($j == $numh - 1){
						$th0 = $ew;
						$th1 = $uw;
					}
					else{
						$th0 = $ew;
						$th1 = $ew;
					}
				}
			}
			else{
				$th0 = $uw;
				$th1 = $ew;
			}
		}
		elsif($i == $numt - 1 || $j == $numh - 1){
			$th0 = $ew;
			$th1 = $uw;
		}
		else{
			$th0 = $ew;
			$th1 = $ew;
		}
		
#		if($d0 <= $th0 && $d1 <= $th1){
		if($d0 <= $th0 || $d1 <= $th1){
			unless($mh->{$j}){
				$r .= "match   | T0=[$val_t0] H0=[$val_h0] d0=[$d0] th=[$th0] | T1=[$val_t1] H1=[$val_h1] d1=[$d1] th=[$th1]\n";
				
				my $subpt0 = 0;
				if($d0 == 0){
					$subpt0 = 1.5;
				}
				else{
					$subpt0 = 1 / $d0;
				}
				
				my $subpt1 = 0;
				if($d1 == 0){
					$subpt1 = 1.5;
				}
				else{
					$subpt1 = 1 / $d1;
				}
				
				$point += $subpt0 + $subpt1;
				$num_hit++;
				$mt->{$i} = 1;
				$mh->{$j} = 1;
				
				push(@Hpos, $val_t0);
				push(@Hpos, $val_t1);
				
				last;
			}
		}
		else{
			unless($mh->{$j}){
				$r .= "unmatch | T0=[$val_t0] H0=[$val_h0] d0=[$d0] th=[$th0] | T1=[$val_t1] H1=[$val_h1] d1=[$d1] th=[$th1]\n";
			}
		}
	}
}

my $judge = "false";
my $scoret = ($num_hit / $numt);
my $scoreh = ($num_hit / $numh);

#if($scoret >= $rth && $scoreh >= $rth){
if($scoret >= $rth || $scoreh >= $rth){
	$judge = "true";
}

my $hpos_max = 0;
my $hpos_min = 0;
foreach my $hpos (@Hpos){
	unless($hpos_max){
		$hpos_max = $hpos;
	}
	elsif($hpos_max < $hpos){
		$hpos_max = $hpos;
	}
	
	unless($hpos_min){
		$hpos_min = $hpos;
	}
	elsif($hpos_min > $hpos){
		$hpos_min = $hpos;
	}
}

$r .= "! num_exon : T=[$numt] H=[$numh] match=[$num_hit] | hpos0=[$hpos_min] hpos1=[$hpos_max] | judge=[$judge] | [$tid] vs [$grp]\n";

#if($prnt){
#	print "$r";
#}

my $rhash = {};
$rhash->{judge} = $judge;
$rhash->{score} = $scoret + $scoreh;
$rhash->{point} = $point;
$rhash->{scoret} = $scoret;
$rhash->{scoreh} = $scoreh;
$rhash->{rth} = $rth;
$rhash->{str} = $tid."\t".$grp."\t".$numt."\t".$numh."\t".$num_hit."\t".$judge."\n";
$rhash->{min} = $hpos_min;
$rhash->{max} = $hpos_max;

return $rhash;
}


#-------------------------------------------------------------------------------
sub Cnt2gnum{
my $ch = shift;
my $hcnt = shift;
my $mode = shift;
my $digit = shift;
my $type = shift;

my $gnum;
if($mode eq 'all'){
	if($digit eq '5'){
		if($hcnt->{all} >= 10000){
			$gnum .= $hcnt->{all};
		}
		elsif($hcnt->{all} >= 1000){
			$gnum .= "0".$hcnt->{all};
		}
		elsif($hcnt->{all} >= 100){
			$gnum .= "00".$hcnt->{all};
		}
		elsif($hcnt->{all} >= 10){
			$gnum .= "000".$hcnt->{all};
		}
		elsif($hcnt->{all} > 0){
			$gnum .= "0000".$hcnt->{all};
		}
	}
	elsif($digit eq '6'){
		if($hcnt->{all} >= 100000){
			$gnum .= $hcnt->{all};
		}
		elsif($hcnt->{all} >= 10000){
			$gnum .= "0".$hcnt->{all};
		}
		elsif($hcnt->{all} >= 1000){
			$gnum .= "00".$hcnt->{all};
		}
		elsif($hcnt->{all} >= 100){
			$gnum .= "000".$hcnt->{all};
		}
		elsif($hcnt->{all} >= 10){
			$gnum .= "0000".$hcnt->{all};
		}
		elsif($hcnt->{all} > 0){
			$gnum .= "00000".$hcnt->{all};
		}
	}
	elsif($digit eq '7'){
		if($hcnt->{all} >= 1000000){
			$gnum .= $hcnt->{all};
		}
		elsif($hcnt->{all} >= 100000){
			$gnum .= "0".$hcnt->{all};
		}
		elsif($hcnt->{all} >= 10000){
			$gnum .= "00".$hcnt->{all};
		}
		elsif($hcnt->{all} >= 1000){
			$gnum .= "000".$hcnt->{all};
		}
		elsif($hcnt->{all} >= 100){
			$gnum .= "0000".$hcnt->{all};
		}
		elsif($hcnt->{all} >= 10){
			$gnum .= "00000".$hcnt->{all};
		}
		elsif($hcnt->{all} > 0){
			$gnum .= "000000".$hcnt->{all};
		}
	}
}
elsif($mode eq 'num'){
	$gnum .= $hcnt->{all};
}
elsif($mode eq 'chr'){
	$gnum = $ch;
	if($hcnt->{Chr}{$ch} >= 1000){
		$gnum .= $hcnt->{Chr}{$ch}."0";
	}
	elsif($hcnt->{Chr}{$ch} >= 100){
		$gnum .= "0".$hcnt->{Chr}{$ch}."0";
	}
	elsif($hcnt->{Chr}{$ch} >= 10){
		$gnum .= "00".$hcnt->{Chr}{$ch}."0";
	}
	elsif($hcnt->{Chr}{$ch} > 0){
		$gnum .= "000".$hcnt->{Chr}{$ch}."0";
	}
}

if($type ne '0'){
	if($type eq '1'){
		$gnum = "0".$gnum;
	}
	elsif($type eq '2'){
		$gnum = "3".$gnum;
	}
	elsif($type eq '3'){
		$gnum = "9".$gnum;
	}
}

return $gnum;
}


#-------------------------------------------------------------------------------
sub Tid2hash{
my $TID = shift;

my $hash = {};
foreach my $tid (@{$TID}){
	my @tmp = split(/\./, $tid);
	$hash->{$tmp[0]} .= $tid."\n";
}

return $hash;
}


#-------------------------------------------------------------------------------
sub Tid2Gid{
my $TID = shift;

my $hash = {};
foreach my $tid (@{$TID}){
	my @tmp = split(/\./, $tid);
	$hash->{$tid} = $tmp[0];
}

return $hash;
}


#-------------------------------------------------------------------------------
sub Get_hash_from_gff{
my $gff3 = shift;

print "! reading gff3...\n";
open(my $fh, "<", $gff3) or die;
my $hash = {};
my $hpos = {};
my $gene = {};
my $g2t = {};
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
			if($val =~ /ID\=/){
				$gid = $val;
				$gid =~ s/ID\=//;
			}
		}
		
		$gene->{$gid} = \@A;
		$hpos->{$gid}{Chr} = $A[0];
		$hpos->{$gid}{pos0} = $A[3];
	}
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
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
			}
		}
		
		if($A[8] =~ /num_hint_obeyed/){
			$A[8] = $tag[0]."\;".$tag[1];
		}
		
		$g2t->{$gid} .= $tid."\n";
		$hash->{$tid}{gid} = $gid;
		$hash->{$tid}{strand} = $A[6];
		$hash->{$tid}{allgffstring} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'tRNA' || $A[2] eq 'rRNA' || $A[2] eq 'snRNA' || $A[2] eq 'snoRNA' || $A[2] eq 'microRNA' || $A[2] eq 'SRP_RNA'){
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
			}
		}
		
		if($A[8] =~ /num_hint_obeyed/){
			$A[8] = $tag[0]."\;".$tag[1];
		}
		
		$g2t->{$gid} .= $tid."\n";
		$hash->{$tid}{gid} = $gid;
		$hash->{$tid}{strand} = $A[6];
		$hash->{$tid}{allgffstring} .= join("\t", @A)."\n";
		$A[2] = "exon";
		$hash->{$tid}{exon} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'exon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$hash->{$tid}{exon} .= join("\t", @A)."\n";
		$hash->{$tid}{allgffstring} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'CDS'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$hash->{$tid}{CDS} .= join("\t", @A)."\n";
		$hash->{$tid}{allgffstring} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'start_codon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$hash->{$tid}{start_codon} .= join("\t", @A)."\n";
		$hash->{$tid}{allgffstring} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'stop_codon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$hash->{$tid}{stop_codon} .= join("\t", @A)."\n";
		$hash->{$tid}{allgffstring} .= join("\t", @A)."\n";
	}
}
close $fh;

print "! [$cnt] lines in [$gff3]\n";

my @TID = keys(%{$hash});
@TID = sort {$a cmp $b} @TID;
my $num = @TID;

print "! [$num] transcripts in [$gff3]\n";

foreach my $tid (@TID){
	$hash->{$tid}{exon_str} = $hash->{$tid}{exon};
	
	my @L = split(/\n/, $hash->{$tid}{exon});
	
	my $AoA = [];
	my $cntexon = 0;
	my @AllV;
	foreach my $line (@L){
		my @A = split(/\t/, $line);
		my @V;
		push(@V, $A[3]);
		push(@V, $A[4]);
		push(@AllV, $A[3]);
		push(@AllV, $A[4]);
		
		push(@{$AoA}, \@V);
		$cntexon++;
	}
	
	@{$AoA} = sort {$a->[0] <=> $b->[0]} @{$AoA};
	@AllV = sort {$a <=> $b} @AllV;
	my $numV = @AllV;
	
	$hash->{$tid}{exon} = $AoA;
	$hash->{$tid}{num_exon} = $cntexon;
	$hash->{$tid}{minpos_exon} = $AllV[0];
	$hash->{$tid}{maxpos_exon} = $AllV[$numV - 1];
	
	if($hash->{$tid}{CDS}){
		my @C = split(/\n/, $hash->{$tid}{CDS});
		
		my $AoC = [];
		my $cntCDS = 0;
		my @AllC;
		foreach my $line (@C){
			my @A = split(/\t/, $line);
			my @V;
			push(@V, $A[3]);
			push(@V, $A[4]);
			push(@AllC, $A[3]);
			push(@AllC, $A[4]);
			
			push(@{$AoC}, \@V);
			$cntCDS++;
		}
		
		@{$AoC} = sort {$a->[0] <=> $b->[0]} @{$AoC};
		@AllC = sort {$a <=> $b} @AllC;
		my $numC = @AllC;
		
		$hash->{$tid}{CDS} = $AoC;
		$hash->{$tid}{num_CDS} = $cntCDS;
		$hash->{$tid}{minpos_CDS} = $AllC[0];
		$hash->{$tid}{maxpos_CDS} = $AllC[$numC - 1];
	}
}

my $rhash = {};
$rhash->{gff} = $hash;
$rhash->{gff_gene} = $gene;
$rhash->{hpos} = $hpos;
$rhash->{g2t} = $g2t;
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

