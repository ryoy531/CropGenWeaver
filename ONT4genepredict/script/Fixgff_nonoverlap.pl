#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

my $gff = shift;
my $q = shift;

unless($q){
	print "\nOK? (Y/n): ";
	$q = <STDIN>;
	$q =~ s/\n//;
	$q =~ s/\r//;
	unless($q){
		print "! missing input | abort script.\n";
		goto END;
	}
}

if($q =~ /y/i || $q =~ /pipe/i){
	my $rh = Gff_read_as_hash($gff);
	
	my $rgff3 = $gff;
	$rgff3 =~ s/\.gff3//;
	$rgff3 =~ s/\.gff//;
	my $split_rgff3 = $rgff3;
	my $split_list_file = $rgff3;
	my $glist = $rgff3;
	
	$rgff3 .= "_fixnonoverlap.gff3";
	$split_rgff3 .= "_fixnonoverlap_splitgenes.gff3";
	$split_list_file .= "_fixnonoverlap_splitlist.tsv";
	$glist .= "_fixnonoverlap_genelist.txt";
	
	SAVE($rgff3, $rh->{r});
	SAVE($split_rgff3, $rh->{split_r});
	SAVE($split_list_file, $rh->{split_list});
	SAVE($glist, $rh->{list});
}

END:{
	my $end = 1;
}



################################################################################
#-------------------------------------------------------------------------------
sub Gff_read_as_hash{
my $gff3 = shift;

#print "! reading information from [$gff3]...\n";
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
	
#	if($A[2] eq 'gene' || $A[2] eq 'tRNA' || $A[2] eq 'snoRNA' || $A[2] eq 'rRNA' || $A[2] eq 'SRP_RNA' || $A[2] eq 'snRNA' || $A[2] eq 'microRNA'){
	if($A[2] eq 'gene'){
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$gid = $val;
				$gid =~ s/ID\=//;
			}
		}
		
		if($gh->{$gid}{str}){
			print "! format error : duplicated lines for gene | [$gid] | $gh->{$gid}{str}\n";
			die;
		}
		
		push(@GID, $gid);
		$gh->{$gid}{native_all} = $line."\n";
		$gh->{$gid}{str} = $line;
		$gh->{$gid}{pos0} = $A[3];
		$gh->{$gid}{pos1} = $A[4];
		$gh->{$gid}{numTID} = 0;
		$cnt_gid++;
	}
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA' || $A[2] eq 'tRNA' || $A[2] eq 'snoRNA' || $A[2] eq 'rRNA' || $A[2] eq 'SRP_RNA' || $A[2] eq 'snRNA' || $A[2] eq 'microRNA'){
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
		
		if($th->{$tid}{str}){
			print "! format error : duplicated lines for transcript | [$tid] | $th->{$tid}{str}\n";
			die;
		}
		
		$gh->{$gid}{native_all} .= $line."\n";
		$gh->{$gid}{TID} .= $tid."\n";
		$gh->{$gid}{numTID} += 1;
		$th->{$tid}{str} = $line."\n";
		$th->{$tid}{pos0} = $A[3];
		$th->{$tid}{pos1} = $A[4];
		$t2g->{$tid} = $gid;
	}
	else{
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$gid = $t2g->{$tid};
		$gh->{$gid}{native_all} .= $line."\n";
		$th->{$tid}{str} .= $line."\n";
	}
}
close $fh;

#print "! [$cnt_gid] gene ID found in [$gff3]\n";

my $r = "##gff-version 3\n";
my $split_r = $r;
my $split_list;
my $cnt_unchange = 0;
my $cnt_change = 0;
foreach my $gid (@GID){
	if($gh->{$gid}{numTID} == 1){
		$r .= $gh->{$gid}{native_all};
		$cnt_unchange++;
	}
	else{
		my @TID = split(/\n/, $gh->{$gid}{TID});
		my $group = {};
		my $SEP = {};
		foreach my $tid1 (@TID){
			my $num_overlap = 0;
			foreach my $tid2 (@TID){
				if($tid1 eq $tid2){
					next;
				}
				
				my $judge = "FALSE";
				if($th->{$tid1}{pos0} <= $th->{$tid2}{pos0} && $th->{$tid2}{pos0} <= $th->{$tid1}{pos1}){
					$judge = "TRUE";
				}
				elsif($th->{$tid1}{pos0} <= $th->{$tid2}{pos1} && $th->{$tid2}{pos1} <= $th->{$tid1}{pos1}){
					$judge = "TRUE";
				}
				elsif($th->{$tid2}{pos0} <= $th->{$tid1}{pos0} && $th->{$tid1}{pos0} <= $th->{$tid2}{pos1}){
					$judge = "TRUE";
				}
				elsif($th->{$tid2}{pos0} <= $th->{$tid1}{pos1} && $th->{$tid1}{pos1} <= $th->{$tid2}{pos1}){
					$judge = "TRUE";
				}
				
#				if($gid eq 'g8304'){
#					print "1 $tid1 $tid2 | $judge | $th->{$tid1}{pos0} $th->{$tid1}{pos1} | $th->{$tid2}{pos0} $th->{$tid2}{pos1}\n";
#				}
				
				if($judge eq 'TRUE'){
					$group->{$tid1}{$tid2} = 1;
					$num_overlap++;
				}
			}
			
			if($num_overlap == 0){
				$SEP->{$tid1} = 1;
			}
		}
		
		my $selected = {};
		my $G = {};
		my $g = 1;
		foreach my $tid1 (@TID){
			if($selected->{$tid1}){
				next;
			}
			
			if($group->{$tid1}){
				my @QID;
				push(@QID, $tid1);
				my $tested = {};
				
				for(my $k = 0; $k < 100; $k++){
					my $nums = 0;
					foreach my $qid (@QID){
						if($tested->{$qid}){
							$nums++;
							next;
						}
						
						$selected->{$qid} = $g;
						$G->{$g}{$qid} = 1;
						
						my $tmp1 = $group->{$qid};
						my @T2 = keys(%{$tmp1});
						@T2 = sort {$a cmp $b} @T2;
						
						foreach my $tid2 (@T2){
							$selected->{$tid2} = $g;
							$G->{$g}{$tid2} = 1;
							
							unless($tested->{$tid2}){
								push(@QID, $tid2);
							}
						}
						
						$tested->{$qid} = 1;
					}
					
					my $numQ = @QID;
					if($numQ == $nums){
						last;
					}
					
#					if($gid eq 'g2571'){
#						print "! $gid | $g = [@QID]\n";
#						sleep(1);
#					}
				}
				
				$g++;
			}
		}
		
		foreach my $tid1 (@TID){
			unless($group->{$tid1}){
				$G->{$g}{$tid1} = 1;
				$g++;
			}
		}
		
		my @nrG = keys(%{$G});
		@nrG = sort {$a <=> $b} @nrG;
		my $numG = @nrG;
		
#		if($gid eq 'g8304'){
#			print "$gid = group [$numG]\n";
#			sleep(1);
#		}
		
		if($numG == 1){
			$r .= $gh->{$gid}{native_all};
			$cnt_unchange++;
		}
		else{
#			print "! $gid = $numG\n";
			
			for(my $i = 1; $i <= $numG; $i++){
				my $ngid = "split".$i."_".$gid;
				
				my $tmp = $G->{$i};
				my @nrTID = keys(%{$tmp});
				my $nrTID_str = join("\n", @nrTID);
				my $num_nrTID = @nrTID;
				
				$split_list .= $gid."\t".$ngid."\t".$num_nrTID."\t".$numG."\n";
				
#				print "[group $i]\n";
#				print "$nrTID_str\n";
				
				my @POS;
				foreach my $tid (@nrTID){
					push(@POS, $th->{$tid}{pos0});
					push(@POS, $th->{$tid}{pos1});
				}
				
				@POS = sort {$a <=> $b} @POS;
				my $minpos = $POS[0];
				
				@POS = sort {$b <=> $a} @POS;
				my $maxpos = $POS[0];
				
				#chr05   UT_NARO gene   		 26460063        26478122        .       -       .       ID=MELO.jh011370.1
				#chr05   UT_NARO transcript      26460063        26464175        .       -       .       ID=MELO.jh011370.1.t1;Parent=MELO.jh011370.1
				
				my @A = split(/\t/, $gh->{$gid}{str});
				$A[8] =~ s/$gid/$ngid/g;
				$A[3] = $minpos;
				$A[4] = $maxpos;
				
				my $each_r = join("\t", @A)."\n";
				foreach my $tid (@nrTID){
					my @TL = split(/\n/, $th->{$tid}{str});
					foreach my $tl (@TL){
						my @B = split(/\t/, $tl);
						$B[8] =~ s/$gid/$ngid/g;
						$each_r .= join("\t", @B)."\n";
					}
				}
				
				$r .= $each_r;
				$split_r .= $each_r;
			}
			
#			sleep(1);
			$cnt_change++;
		}
	}
}

print "! gene unchanged = [$cnt_unchange]\n";
print "! gene splitted  = [$cnt_change]\n";

my @RL = split(/\n/, $r);
my $gene_list;
foreach my $l (@RL){
	my @A = split(/\t/, $l);
	
	if($A[2] && $A[2] eq 'gene'){
		my @tag = split(/\;/, $A[8]);
		
		foreach my $str (@tag){
			if($str =~ /ID\=/){
				$str =~ s/ID\=//;
				$gene_list .= $str."\n";
				last;
			}
		}
	}
}

my $rh = {};
$rh->{r} = $r;
$rh->{list} = $gene_list;
$rh->{split_r} = $split_r;
$rh->{split_list} = $split_list;

return $rh;
}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	
#	print "! output [$file]\n";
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

