#!/usr/bin/perl -w
use strict;
use warnings;

my $sample_tsv = shift;
my $file_readstat = shift;
my $file_alnstat = shift;

my $help =<<"EOS";
! usage : checkaln.pl [sample list tsv] [read stat] [alignment stat]
  e.g. list tsv  = template_fastq_list.tsv
       read stat = Stats_fastq_xxx.csv
       aln  stat = log_alignment_stats.csv
EOS

if(! $sample_tsv || ! -e $sample_tsv){
	print "\n! missing sample info tsv\n";
	print $help;
	goto END;
}
if(! $file_readstat || ! -e $file_readstat){
	print "\n! missing read stat file\n";
	print $help;
	goto END;
}
if(! $file_alnstat || ! -e $file_alnstat){
	print "\n! missing alignment stat file\n";
	print $help;
	goto END;
}

print "\n";
my $hfqID = Check_fastq($sample_tsv, "-");
my @allID = keys(%{$hfqID});
@allID = sort {$a cmp $b} @allID;

print "\n! reading [$file_readstat]...\n";
my $hstat = {};
my $cnt_mis = 0;
if(-e $file_readstat){
	open(my $fh, "<", $file_readstat);
	my $cnt = 0;
	my $i = -1;
	while(my $l = <$fh>){
		$l =~ s/\n//;
		$l =~ s/\r//;
		
		unless($l){
			next;
		}
		
		my @A;
		if($l =~ /\t/){
			@A = split(/\t/, $l);
		}
		elsif($l =~ /,/){
			@A = split(/,/, $l);
		}
		
		if($cnt == 0){
			my $j = 0;
			foreach my $val (@A){
				if($val =~ /read count/i || $val =~ /read_count/i){
					$i = $j;
				}
				$j++;
			}
		}
		else{
			if($i < 0){
				print "! unable to find column for 'read count', abort script...\n";
				goto END;
			}
			
			my @B;
			if($A[0] =~ /_R1/){
				@B = split(/_R1/, $A[0]);
			}
			elsif($A[0] =~ /_R2/){
				@B = split(/_R2/, $A[0]);
			}
			elsif($A[0] =~ /_1/){
				@B = split(/_1/, $A[0]);
			}
			elsif($A[0] =~ /_1/){
				@B = split(/_1/, $A[0]);
			}
			else{
				$B[0] = $A[0];
			}
			$B[0] =~ s/\.fastq\.gz//;
			$B[0] =~ s/\.fq\.gz//;
			$B[0] =~ s/\.fastq//;
			$B[0] =~ s/\.fq//;
			
			unless($hfqID->{$B[0]}{ID}){
				print "! missing sample ID for [$B[0]], skip...\n";
				$cnt_mis++;
				next;
			}
			my $id = $hfqID->{$B[0]}{ID};
			
			$hstat->{$id} += $A[$i];
			print " [$B[0]] > [$id] : read_count=[$hstat->{$id}] (line.$cnt)\n";
		}
		$cnt++;
	}
	close $fh;
}

print "\n! reading [$file_alnstat]...\n";
if(-e $file_alnstat){
	open(my $fh, "<", $file_alnstat);
	my $nr = {};
	my $cnt = 0;
	my $cnt_comp = 0;
	my $cnt_ok = 0;
	my $cnt_fail = 0;
	my $i = -1;
	my @Fail;
	while(my $l = <$fh>){
		$l =~ s/\n//;
		$l =~ s/\r//;
		
		unless($l){
			next;
		}
		
		my @A;
		if($l =~ /\t/){
			@A = split(/\t/, $l);
		}
		elsif($l =~ /,/){
			@A = split(/,/, $l);
		}
		
		if($cnt == 0){
			my $j = 0;
			foreach my $val (@A){
				if($val =~ /read count/i || $val =~ /read_count/i || $val =~ /total reads/i || $val =~ /total_reads/i){
					$i = $j;
				}
				$j++;
			}
		}
		else{
			if($i < 0){
				print "! unable to find column for 'read count', abort script...\n";
				goto END;
			}
			
			my @B;
			if($A[0] =~ /_R1/){
				@B = split(/_R1/, $A[0]);
			}
			elsif($A[0] =~ /_R2/){
				@B = split(/_R2/, $A[0]);
			}
			elsif($A[0] =~ /_1/){
				@B = split(/_1/, $A[0]);
			}
			elsif($A[0] =~ /_1/){
				@B = split(/_1/, $A[0]);
			}
			else{
				$B[0] = $A[0];
			}
			$B[0] =~ s/\.fastq\.gz//;
			$B[0] =~ s/\.fq\.gz//;
			$B[0] =~ s/\.fastq//;
			$B[0] =~ s/\.fq//;
			
			if($nr->{$B[0]}){
				next;
			}
			$nr->{$B[0]} = 1;
			
			if($hstat->{$B[0]}){
				if($A[$i] == $hstat->{$B[0]}){
					print " [$B[0]] : aln_stat=[$A[$i]] eq read_count=[$hstat->{$B[0]}] <OK>\n";
					$cnt_ok++;
				}
				else{
					print " [$B[0]] : aln_stat=[$A[$i]] ne read_count=[$hstat->{$B[0]}] <alignment might fail>\n";
					push(@Fail, $B[0]);
					$cnt_fail++;
				}
				
				$hfqID->{$B[0]}{judge} = 1;
				$cnt_comp++;
			}
		}
		$cnt++;
	}
	close $fh;
	
	my $num_sample = @allID;
	my $cnt_absent = 0;
	my @notyet;
	foreach my $id (@allID){
		unless($hfqID->{$id}{judge}){
			push(@notyet, $id);
			$cnt_absent++;
		}
	}
	
	print "\n";
	print "- [$num_sample] = sample count in [$sample_tsv]\n";
	print "- [$cnt_comp] = with comparable data\n";
	print "- [$cnt_ok] = all reads aligned and recorded in log file <pass>\n";
	if(@Fail){
		print "\n- [$cnt_fail] = alignment might fail (check log)\n";
		print "     [@Fail]\n";
	}
	if(@notyet){
		print "\n- [$cnt_absent] = not aligned yet\n";
		print "     [@notyet]\n";
	}
	
	if(@Fail || @notyet){
		my $cnt_rev = $cnt_fail + $cnt_absent;
		print "\n! Press ENTER to output a list file for failed/not-yet [$cnt_rev] samples: ";
		my $q = <STDIN>;
		my $rfile = $sample_tsv;
		$rfile =~ s/\.tsv//;
		$rfile .= "_fail-".$cnt_rev."-samples.tsv";
		
		my $hrev = {};
		if(@Fail){
			foreach my $id (@Fail){
				$hrev->{$id} = 1;
			}
		}
		if(@notyet){
			foreach my $id (@notyet){
				$hrev->{$id} = 1;
			}
		}
		Make_revlist($sample_tsv, $hrev, $rfile);
	}
}


END:{
	print "\n";
}


######################################################################
#---------------------------------------------------------------------
sub Make_revlist{
my $file = shift;
my $hrev = shift;
my $rfile = shift;

open(my $fh, "<", $file);
my $cnt = 0;
my $cnt_rev = 0;
my $r;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	unless($line){
		next;
	}
	if($cnt == 0){
		$r .= $line."\n";
	}
	else{
		my @A = split(/\t/, $line);
		if($hrev->{$A[0]}){
			$r .= $line."\n";
			$cnt_rev++;
		}
	}
	$cnt++;

}
close $fh;

if($cnt_rev > 0){
	open(my $rfh, ">", $rfile);
	print $rfh $r;
	close $rfh;
	print "! output [$rfile]\n";
}

}


#---------------------------------------------------------------------
sub Check_fastq{
my $file = shift;
my $host = shift;

#print "! checking sample fastq...\n";
open(my $fh, "<", $file);
my $hash = {};
my $hfqID = {};
my $nrID = {};
my $cnt = 1;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if(! $line){
		next;
	}
	elsif($line =~ /ID/ && $line =~ /directory/){
		next;
	}
	elsif($line =~ /R1\tR2/){
		next;
	}
	
	my @Char = split(//, $line);
	if($Char[0] eq '#'){
		next;
	}
	
	my @A = split(/\t/, $line);
	if(! $A[0]){
		#print "\n! error : missing sample ID at line [$cnt]\n";
		$hash->{status} = "fail";
		last;
	}
	else{
		$A[0] =~ s/\s//g;
		if($nrID->{$A[0]}){
			#print "\n! error : duplicated sample ID [$A[0]] at line [$nrID->{$A[0]}] [$cnt]\n";
			#print "! modify [$file] to avoid overlap sample ID\n";
			$hash->{status} = "fail";
			last;
		}
	}
	if(! $A[1]){
		#print "\n! error : missing directory information for sample [$A[0]]\n";
		$hash->{status} = "fail";
		last;
	}
	else{
		$A[1] =~ s/\s//g;
	}
	if(! $A[2] && ! $A[3]){
		#print "\n! error : missing fastq string for sample [$A[0]]\n";
		$hash->{status} = "fail";
		last;
	}
	else{
		$A[2] =~ s/\s//g;
		$A[3] =~ s/\s//g;
	}
	
	my @Char1 = split(//, $A[1]);
	if(! -e $A[1]){
		#print "\n! error : missing directory [$A[1]] for sample [$A[0]]\n";
		$hash->{status} = "fail";
		last;
	}
	elsif($Char1[0] ne '/'){
		#print "\n! error : fastq directory must be FULL path : [$A[1]] for sample [$A[0]]\n";
		$hash->{status} = "fail";
		last;
	}
	
	$nrID->{$A[0]} = $cnt;
	
	if($host eq 'cluster1' && $A[1] =~ /\/lustre\/home/){
		$A[1] =~ s/\/lustre\/home/\/prm\/scratch\/home/;
	}
	
	my $data_type = "NA";
	if($A[4]){
		$data_type = $A[4];
	}
	
	if($A[2] && $A[3]){
		my @F;
		if($A[1] eq './' || $A[1] eq '.'){
			@F = glob("*");
		}
		else{
			@F = glob("$A[1]/*");
		}
		
		my $nr = {};
		my @R1;
		my @R2;
		if($A[2] =~ /\*/){
			my $pref = $A[2];
			$pref =~ s/\*//;
			foreach my $cand (@F){
				my @FD = split(/\//, $cand);
				my $numFD = @FD;
				if($FD[$numFD - 1] =~ /$pref/){
					unless($nr->{$cand}){
						push(@R1, $cand);
						$nr->{$cand} = 1;
					}
				}
			}
		}
		elsif($A[2] =~ /,/){
			my $htmp = {};
			my @LFq = split(/,/, $A[2]);
			foreach my $lf (@LFq){
				if($lf){
					$htmp->{$lf} = 1;
				}
			}
			
			foreach my $cand (@F){
				my @FD = split(/\//, $cand);
				my $numFD = @FD;
				if($htmp->{$FD[$numFD - 1]}){
					unless($nr->{$cand}){
						push(@R1, $cand);
						$nr->{$cand} = 1;
					}
				}
			}
		}
		else{
			my $pref = $A[2];
			foreach my $cand (@F){
				my @FD = split(/\//, $cand);
				my $numFD = @FD;
				if($FD[$numFD - 1] eq $pref){
					unless($nr->{$cand}){
						push(@R1, $cand);
						$nr->{$cand} = 1;
					}
				}
			}
		}
		
		if($A[3] =~ /\*/){
			my $pref = $A[3];
			$pref =~ s/\*//;
			foreach my $cand (@F){
				my @FD = split(/\//, $cand);
				my $numFD = @FD;
				if($FD[$numFD - 1] =~ /$pref/){
					unless($nr->{$cand}){
						push(@R2, $cand);
						$nr->{$cand} = 1;
					}
				}
			}
		}
		elsif($A[3] =~ /,/){
			my $htmp = {};
			my @LFq = split(/,/, $A[3]);
			foreach my $lf (@LFq){
				if($lf){
					$htmp->{$lf} = 1;
				}
			}
			
			foreach my $cand (@F){
				my @FD = split(/\//, $cand);
				my $numFD = @FD;
				if($htmp->{$FD[$numFD - 1]}){
					unless($nr->{$cand}){
						push(@R2, $cand);
						$nr->{$cand} = 1;
					}
				}
			}
		}
		else{
			my $pref = $A[3];
			foreach my $cand (@F){
				my @FD = split(/\//, $cand);
				my $numFD = @FD;
				if($FD[$numFD - 1] eq $pref){
					unless($nr->{$cand}){
						push(@R2, $cand);
						$nr->{$cand} = 1;
					}
				}
			}
		}
		
		@R1 = sort {$a cmp $b} @R1;
		@R2 = sort {$a cmp $b} @R2;
		my $numR1 = @R1;
		my $numR2 = @R2;
		my $str_R1 = join(",", @R1);
		my $str_R2 = join(",", @R2);
		
		$hash->{data}{$cnt}{ID} = $A[0];
		if($numR1 == 0 || $numR2 == 0){
			#print " [$A[0]] = R1/2 files not present (!!!!!!!! error !!!!!!!!)\n";
			#print " [$A[1]] = target directory\n";
			$hash->{data}{$cnt}{status} = "fail";
			$hash->{status} = "fail";
		}
		elsif($numR1 != $numR2){
			#print " [$A[0]] = R1/2 files not paired (!!!!!!!! error !!!!!!!!)\n";
			$hash->{data}{$cnt}{status} = "fail";
			$hash->{status} = "fail";
		}
		elsif($numR1 == $numR2){
			#print " [$A[0]] = paired-end, $data_type\n";
			$hash->{data}{$cnt}{status} = "PE";
			$hash->{data}{$cnt}{R1} = $str_R1;
			$hash->{data}{$cnt}{R2} = $str_R2;
			$hash->{data}{$cnt}{data_type} = $data_type;
		}
		
		my $i = 0;
		foreach my $fq1 (@R1){
			$i++;
			my @FD = split(/\//, $fq1);
			my $numFD = @FD;
			$fq1 = $FD[$numFD - 1];
			#print "  R1 [$i/$numR1] : [$fq1]\n";
			
			$fq1 =~ s/_trimmo//;
			$fq1 =~ s/_R1\.fastq\.gz//;
			$fq1 =~ s/_R1\.fq\.gz//;
			$fq1 =~ s/_R1\.fastq//;
			$fq1 =~ s/_R1\.fq//;
			$fq1 =~ s/_1\.fastq\.gz//;
			$fq1 =~ s/_1\.fq\.gz//;
			$fq1 =~ s/_1\.fastq//;
			$fq1 =~ s/_1\.fq//;
			$hfqID->{$fq1}{ID} = $A[0];
		}
		$i = 0;
		foreach my $fq2 (@R2){
			$i++;
			my @FD = split(/\//, $fq2);
			my $numFD = @FD;
			$fq2 = $FD[$numFD - 1];
			#print "  R2 [$i/$numR2] : [$fq2]\n";
			
			$fq2 =~ s/_trimmo//;
			$fq2 =~ s/_R2\.fastq\.gz//;
			$fq2 =~ s/_R2\.fq\.gz//;
			$fq2 =~ s/_R2\.fastq//;
			$fq2 =~ s/_R2\.fq//;
			$fq2 =~ s/_2\.fastq\.gz//;
			$fq2 =~ s/_2\.fq\.gz//;
			$fq2 =~ s/_2\.fastq//;
			$fq2 =~ s/_2\.fq//;
			$hfqID->{$fq2}{ID} = $A[0];
		}
		
		if($hash->{status} && $hash->{status} eq 'fail'){
			last;
		}
	}
	elsif($A[2] && ! $A[3]){
		my @F;
		if($A[1] eq './' || $A[1] eq '.'){
			@F = glob("*");
		}
		else{
			@F = glob("$A[1]/*");
		}
		
		my $nr = {};
		my @R1;
		if($A[2] =~ /\*/){
			my $pref = $A[2];
			$pref =~ s/\*//;
			foreach my $cand (@F){
				my @FD = split(/\//, $cand);
				my $numFD = @FD;
				if($FD[$numFD - 1] =~ /$pref/){
					unless($nr->{$cand}){
						push(@R1, $cand);
						$nr->{$cand} = 1;
					}
				}
			}
		}
		else{
			my $pref = $A[2];
			foreach my $cand (@F){
				my @FD = split(/\//, $cand);
				my $numFD = @FD;
				if($FD[$numFD - 1] eq $pref){
					unless($nr->{$cand}){
						push(@R1, $cand);
						$nr->{$cand} = 1;
					}
				}
			}
		}
		
		@R1 = sort {$a cmp $b} @R1;
		my $numR1 = @R1;
		my $str_R1 = join(",", @R1);
		
		$hash->{data}{$cnt}{ID} = $A[0];
		if($numR1){
			#print " [$A[0]] = single-end, $data_type\n";
			$hash->{data}{$cnt}{status} = "SE";
			$hash->{data}{$cnt}{R1} = $str_R1;
			$hash->{data}{$cnt}{data_type} = $data_type;
		}
		
		my $i = 0;
		foreach my $fq1 (@R1){
			$i++;
			my @FD = split(/\//, $fq1);
			my $numFD = @FD;
			$fq1 = $FD[$numFD - 1];
			#print "  R1 [$i/$numR1] : [$fq1]\n";
			
			$fq1 =~ s/_trimmo//;
			$fq1 =~ s/_R1\.fastq\.gz//;
			$fq1 =~ s/_R1\.fq\.gz//;
			$fq1 =~ s/_R1\.fastq//;
			$fq1 =~ s/_R1\.fq//;
			$fq1 =~ s/_1\.fastq\.gz//;
			$fq1 =~ s/_1\.fq\.gz//;
			$fq1 =~ s/_1\.fastq//;
			$fq1 =~ s/_1\.fq//;
			$hfqID->{$fq1}{ID} = $A[0];
		}
	}
	$cnt++;
}
close $fh;

return $hfqID;
}
