#!/usr/bin/perl -w
use strict;
use warnings;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Bt2sub_classifySAM.pl version 1.31\n";
$version .= "last update: [2016\/12\/27]\n";
$version .= "copyright: ryoichi yano [ryoichiy104\@gmail.com]\n";

#print "$version";

#-------------------------------------------------------------------------------

my $w_path = shift;
my $sample = shift;
my $option = shift;
my $read_option = shift;
my $saving_ram = shift;
my $maxins = shift;
my $sam_categorize = shift;
my $namefile = shift;
my $analysis_option = shift;
my $save_file = shift;
my $log_alignment_stats = shift;
my $parent_option = shift;

unless($log_alignment_stats){
	$log_alignment_stats = "log_alignment_stats.csv";
}
if(! $parent_option){
	goto END;
}

print "\n";
my $extended_maxins = 2000;
my $add = 10000000;
my $mode = "pipe";

#print "[$w_path [$sample [$option [$read_option [$saving_ram [$maxins [$sam_categorize [$namefile [$analysis_option [$save_file\n";

if($w_path){
	chdir $w_path;
}

unless($analysis_option){
	$analysis_option = "-";
}

unless($maxins){
	$maxins = 500;
}
elsif($maxins eq '-'){
	$maxins = 500;
}

unless($save_file){
	$save_file = "y";
}
$saving_ram = "y";

unless($sample){
	print "$version";
	$sample = File_select1();
	$sample =~ s/\n//;
	$sample =~ s/\r//;
	$sample =~ s/\.sam\.gz//;
	$sample =~ s/\.sam//;
	$sample =~ s/\.gz//;
	if(! -e "$sample.sam" && ! -e "$sample.sam.gz"){
		print "! error: no file for [$sample.sam] or [$sample.sam.gz]\n";
		goto END;
	}
	else{
		print "! sample prefix = [$sample]\n";
	}
}

unless($read_option){
	print "\n--------------------------------------------------------------------------\n";
	print "input read type:  [1] single read\n";
	print "                  [2] paired end/mate pair (default)\n";
	print "--------------------------------------------------------------------------\n";
	print "option: ";
	$read_option = <STDIN>;
	$read_option =~ s/\n//;
	$read_option =~ s/\r//;
	unless($read_option){
		$read_option = 2;
	}
	if($read_option =~ /[a-z]/i){
		print "\n! Entered non-numerous value: aborting script.\n";
		goto END;
	}
	elsif($read_option == 1 || $read_option == 2){
		my $fake = 1;		#this is fake (no usage)
	}
	else{
		print "\n! Entered non-selective value: aborting script.\n";
		goto END;
	}
	print "! selected [$read_option]\n";
}

if($read_option == 2){
	unless($maxins){
		print "\nEnter the maxins value (default: 500 bp): ";
		$maxins = <STDIN>;
		$maxins =~ s/\n//;
		$maxins =~ s/\r//;
		unless($maxins){
			$maxins = 500;
		}
		print "! [$maxins]\n";
	}
}
else{
	$maxins = 500;
}

unless($saving_ram){
	print "\nSaving RAM mode ? (Y/n): ";
	$saving_ram = <STDIN>;
	$saving_ram =~ s/\n//;
	$saving_ram =~ s/\r//;
	unless($saving_ram =~ /y/i || $saving_ram =~ /n/i){
		$saving_ram = "y";
	}
	print "! [$saving_ram]\n";
}

unless($sam_categorize){
	print "\n--------------------------------------------------------------------------\n";
	print "sam categorize option:  categorize reads to\n";
	if($read_option == 1){
		print "                        [1] mapped/unique/multi\n";
		print "                        [2] mapped/unique\n";
		print "                        [3] mapped\n";
		print "                        [4] only stats (default)\n";
	}
	elsif($read_option == 2){
		print "                        [1] mapped/unique/multi x paired/1mate\n";
		print "                        [2] mapped/unique x paired\n";
		print "                        [3] mapped x paired\n";
		print "                        [4] only stats (default)\n";
		print "                        [5] unique x paired/1mate\n";
		print "                        [6] seperate unmapped\n";
	}
	print "                        [9] not categorize\n";
	print "--------------------------------------------------------------------------\n";
	print "option: ";
	$sam_categorize = <STDIN>;
	$sam_categorize =~ s/\n//;
	$sam_categorize =~ s/\r//;
	unless($sam_categorize){
		$sam_categorize = 4;
	}
	print "! [$sam_categorize]\n";
	$option = 0;
	$namefile = "samplefilename.csv";
	$mode = "local";
}

if($mode eq 'local'){
	if($read_option == 2){
		print "\nBt2sub_classifySAM.pl\n--------------------------------------------------------------------------\n";
		print "sample:                   [$sample]\n";
		print "read type (1 SE, 2 PE):   [$read_option]\n";
		print "option:                   [$analysis_option]\n";
#		print "maxins value:             [$maxins]\n";
#		print "saving RAM mode:          [$saving_ram]\n";
		print "save classified SAM:      [$sam_categorize]\n";
		print "--------------------------------------------------------------------------\n";
	}
	elsif($read_option == 1){
		print "\nBt2sub_classifySAM.pl\n--------------------------------------------------------------------------\n";
		print "sample:                   [$sample]\n";
		print "read type (1 SE, 2 PE):   [$read_option]\n";
		print "option:                   [$analysis_option]\n";
#		print "saving RAM mode:          [$saving_ram]\n";
		print "save classified SAM:      [$sam_categorize]\n";
		print "--------------------------------------------------------------------------\n";
	}
	
	my $question;
	unless($question){
		print "\nOK? (Y/n): ";
		$question = <STDIN>;
		$question =~ s/\n//;
		$question =~ s/\r//;
		unless($question =~ /y/i){
			$question = "y";
		}
	}
	
	unless($question =~ /y/i){
		goto END;
	}
}

my $file = $sample.".sam";
my $mfile = $sample.".mapped.sam";
my $ufile = $sample.".unique.sam";
my $cfile = $sample.".multi.sam";

my $mfile0 = $sample.".mapped_paired.sam";
my $ufile0 = $sample.".unique_paired.sam";
my $cfile0 = $sample.".multi_paired.sam";

my $mfile1 = $sample.".mapped_ex.sam";
my $ufile1 = $sample.".unique_ex.sam";
my $cfile1 = $sample.".multi_ex.sam";

my $mfile2 = $sample.".mapped_1mate.sam";
my $ufile2 = $sample.".unique_1mate.sam";
my $cfile2 = $sample.".multi_1mate.sam";

my $unfile = $sample.".unmapped.sam";
my $dsfile = $sample.".discordant_unmapped.sam";
my $egfile = $sample.".extendedgap_above".$extended_maxins."bp.sam";
my $dcfile = $sample.".diffcontig.sam";

my $samfile = $file;
unless(-e $samfile){
	$samfile .= ".gz";
}
unless(-e $samfile){
#	print "! error : missing sam file for [$sample]\n";
	goto END;
}

my $acheck = "notyet";
if(-e $log_alignment_stats){
	if($analysis_option eq 'op_s1'){
		system("mv $log_alignment_stats log_alignment_stats.old.csv");
	}
	else{
		open(my $lcsv, "<", $log_alignment_stats);
		while(my $l = <$lcsv>){
			$l =~ s/\n//;
			$l =~ s/\r//;
			my @A = split(/,/, $l);
			if($A[0] eq $sample){
				print "! Bt2subclassifySAM.pl | [$sample] already analyzed. skipping... $analysis_option\n";
				$acheck = "done";
				last;
			}
		}
		close $lcsv;
	}
}

if(-e $samfile && $acheck eq "notyet"){
	my $namestr = "";
	if($option == 0){
		$namestr .= $sample."\n";
	}
	
	if($sam_categorize == 1 && $read_option == 2){
		$namestr .= $sample.".mapped\n";
		$namestr .= $sample.".mapped_paired\n";
		$namestr .= $sample.".mapped_1mate\n";
		$namestr .= $sample.".mapped_ex\n";
		$namestr .= $sample.".unique\n";
		$namestr .= $sample.".unique_paired\n";
		$namestr .= $sample.".unique_1mate\n";
		$namestr .= $sample.".unique_ex\n";
		$namestr .= $sample.".multi\n";
		$namestr .= $sample.".multi_paired\n";
		$namestr .= $sample.".multi_1mate\n";
		$namestr .= $sample.".multi_ex\n";
		$namestr .= $sample."\n";
	}
	elsif($sam_categorize == 2 && $read_option == 2){
#		$namestr .= $sample.".mapped\n";
#		$namestr .= $sample.".mapped_paired\n";
#		$namestr .= $sample.".unique\n";
#		$namestr .= $sample.".unique_paired\n";
		$namestr .= $sample."\n";
	}
	elsif($sam_categorize == 3 && $read_option == 2){
#		$namestr .= $sample.".mapped\n";
		$namestr .= $sample."\n";
	}
	elsif($sam_categorize == 4 && $read_option == 2){
#		$namestr .= $sample.".mapped\n";
		$namestr .= $sample."\n";
	}
	elsif($sam_categorize == 5 && $read_option == 2){
		$namestr .= $sample.".unique\n";
		$namestr .= $sample."\n";
	}
	elsif($sam_categorize == 6 && $read_option == 2){
		$namestr .= $sample."\n";
	}
	elsif($sam_categorize == 1 && $read_option == 1){
		$namestr .= $sample.".mapped\n";
		$namestr .= $sample.".unique\n";
		$namestr .= $sample.".multi\n";
		$namestr .= $sample."\n";
	}
	elsif($sam_categorize == 2 && $read_option == 1){
#		$namestr .= $sample.".mapped\n";
#		$namestr .= $sample.".unique\n";
		$namestr .= $sample."\n";
	}
	elsif($sam_categorize == 3 && $read_option == 1){
#		$namestr .= $sample.".mapped\n";
		$namestr .= $sample."\n";
	}
	elsif($sam_categorize == 4 && $read_option == 1){
#		$namestr .= $sample.".mapped\n";
		$namestr .= $sample."\n";
	}
	
	if($save_file =~ /y/i){
		open(my $namefh, ">>", $namefile) or die;
		print $namefh $namestr;
		close $namefh;
		
		Erase_file($mfile);		#mapped
		Erase_file($mfile0);	#mapped_paired
		Erase_file($mfile1);	#mapped_ex
		Erase_file($mfile2);	#mapped_1mate
		Erase_file($ufile);		#unique
		Erase_file($ufile0);	#unique_paired
		Erase_file($ufile1);	#unique_ex
		Erase_file($ufile2);	#unique_1mate
		Erase_file($cfile);		#multi
		Erase_file($cfile0);	#multi_paired
		Erase_file($cfile1);	#multi_ex
		Erase_file($cfile2);	#multi_1mate
		Erase_file($unfile);	#unmapped
		Erase_file($dsfile);	#unmapped+discordantly mapped
		Erase_file($egfile);	#discordantly mapped with extended gap
		Erase_file($dcfile);	#discordantly mapped with different contig
	}
	
	if($mode eq 'pipe' && $save_file =~ /y/i){
		if($read_option == 2){
			print "\nBt2sub_classifySAM.pl\n-----------------------------------------------------------------------\n";
			print "sample:                   [$sample]\n";
			print "read type (1 SE, 2 PE):   [$read_option]\n";
			print "option:                   [$analysis_option]\n";
			print "maxins value:             [$maxins]\n";
			print "saving RAM mode:          [$saving_ram]\n";
			print "save classified SAM:      [$sam_categorize]\n";
			print "-----------------------------------------------------------------------\n\n";
		}
		elsif($read_option == 1){
			print "\nBt2sub_classifySAM.pl\n-----------------------------------------------------------------------\n";
			print "sample:                   [$sample]\n";
			print "read type (1 SE, 2 PE):   [$read_option]\n";
			print "option:                   [$analysis_option]\n";
			print "saving RAM mode:          [$saving_ram]\n";
			print "save classified SAM:      [$sam_categorize]\n";
			print "-----------------------------------------------------------------------\n\n";
		}
	}
	
	print "! analyzing [$samfile] ...\n";

# [under testing]
#	if($read_option == 2){
#		Check_format_PE($samfile);
#	}
	
	my $num_retry = 0;
	my $status_log = "log_status.txt";
	REDO:{
		if($num_retry == 99){
			print "! data structure collapsed [$samfile]... | [$num_retry]\n";
			LogStatus($status_log, $samfile, $num_retry, "collapse");
			goto END;
		}
		elsif($num_retry > 3){
			print "! give up analyzing [$samfile]... | [$num_retry]\n";
			LogStatus($status_log, $samfile, $num_retry, "abondaned");
			goto END;
		}
		elsif($num_retry > 0){
			print "! retry analyzing [$samfile]... | [$num_retry]\n";
			LogStatus($status_log, $samfile, $num_retry, "retry");
		}
	}
	
	my $fh;
	if($samfile =~ /\.gz/){
		open($fh, "gzip -dc $samfile |") or die;
	}
	else{
		open($fh, "<", $samfile) or die;
	}
	
	my $nall = 0;
	my $nall_P = 0;
	my $nall_S = 0;

	#count parameters
	my @vals0;
	for(my $i = 0; $i < 28; $i++){
		$vals0[$i] = 0;
	}

	my @vals1;
	for(my $i = 0; $i < 28; $i++){
		$vals1[$i] = 0;
	}

	my @vals2;
	for(my $i = 0; $i < 28; $i++){
		$vals2[$i] = 0;
	}

	#flag0 + flag2
	my $result_mapped = "";
	my $result_unique = "";
	my $result_multi = "";	

	#flag0
	my $result_mapped0 = "";
	my $result_unique0 = "";
	my $result_multi0 = "";	

	#flag1
	my $result_mapped1 = "";
	my $result_unique1 = "";
	my $result_multi1 = "";	

	#flag2
	my $result_mapped2 = "";
	my $result_unique2 = "";
	my $result_multi2 = "";	

	my $result_unmapped = "";		#unmapped
	my $result_dsmapped = "";		#not cordantly mapped
	my $result_extendedgap = "";	#mapped but extended gap > 10kb
	my $result_diffcontig = "";		#mapped but different contig

	#SAM FLAGs for mapped read
	my @good_flags0 = (0, 16, 83, 163, 99, 147);									#properly aligned
	my @good_flags1 = (65, 129, 81, 161, 97, 145, 113, 177, 67, 131, 115, 179);		#discordantly aligned (wrong insert size, wrong orientation)
	my @good_flags2 = (73, 133, 89, 121, 165, 181, 101, 117, 153, 185, 69, 137);	#one mate aligned or different contig 133,69 = non-mapped read (score < threashold)

	##########################################################################
	#properly aligned---------------------------------------------------------
	#83, 163, 99, 147

	#discordantly aligned-----------------------------------------------------
	#65, 129, 81, 161, 97, 145, 113, 177		wrong insert size
	#67, 131, 115, 179							wrong orientation

	#one mate aligned---------------------------------------------------------
	#73, 89, 117, 137, 153, 181
	#69, 133				non-mapped read (score < threashold)

	#unmapped-----------------------------------------------------------------
	#77, 141
	##########################################################################

	my $read1 = "";
	my $chr1 = "";
	my $pos1 = "";
	my $rlen = 0;
	my $line1 = "";
	
	my $dist_hash = {};
	$dist_hash->{"0-50"} = 0;
	$dist_hash->{"50-100"} = 0;
	$dist_hash->{"100-300"} = 0;
	$dist_hash->{"300-600"} = 0;
	$dist_hash->{"600-1000"} = 0;
	$dist_hash->{"1000-3000"} = 0;
	$dist_hash->{"3000-5000"} = 0;
	$dist_hash->{"5000-10000"} = 0;
	$dist_hash->{"10000-15000"} = 0;
	$dist_hash->{"15000-"} = 0;
	
	my $cnt_extendedgap = 0;
	my $cnt_diffcontig = 0;

	my $cnt = 0;
	my $seg = $add;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		my @A = split(/\t/, $line);
		my $numc = @A;
		
		if($numc < 5){
			$result_mapped .= $line."\n";
			$result_mapped0 .= $line."\n";
			$result_mapped1 .= $line."\n";
			$result_mapped2 .= $line."\n";

			$result_unique .= $line."\n";
			$result_unique0 .= $line."\n";
			$result_unique1 .= $line."\n";
			$result_unique2 .= $line."\n";

			$result_multi .= $line."\n";
			$result_multi0 .= $line."\n";
			$result_multi1 .= $line."\n";
			$result_multi2 .= $line."\n";

			$result_unmapped .= $line."\n";
		}
		elsif($numc >= 8){
#			if($A[1] >= 256){
#				next;
#			}
			if($A[1] >= 256){
				$nall_S++;
				next;
			}
			else{
				$nall_P++;
			}
			
			$nall++;
			my $judge0 = 0;
			my $judge1 = 0;
			my $judge2 = 0;

			unless($A[1] =~ /[a-z]/){
				if($A[1] >= 256){
					$A[1] -= 256;
				}
				
				if($read_option == 1){
					if($A[1] != 4){
						$judge0 = 1;
					}
				}
				elsif($read_option == 2){
					foreach my $fl (@good_flags0){
						if($A[1] == $fl){
							$judge0 = 1;
						}
					}

					foreach my $fl (@good_flags1){
						if($A[1] == $fl){
							$judge1 = 1;
						}
					}

					foreach my $fl (@good_flags2){
						if($A[1] == $fl){
							$judge2 = 1;
						}
					}
				}
			}
			else{
				print "! collapsed data : line $cnt in [$samfile]\n";
				print "! flag = [$A[1]] <- strange\n";
				print "! [$line]\n";
				$num_retry = 99;		#collapsed
				goto REDO;
			}
			if($judge0 == 1 || $judge1 == 1 || $judge2 == 1){
				if($A[3] =~ /\D/){
					print "! collapsed data : line $cnt in [$samfile]\n";
					print "! flag = [$A[3]] <- strange\n";
					print "! [$line]\n";
					$num_retry = 99;		#collapsed
					goto REDO;
				}
				elsif($A[4] =~ /\D/){
					print "! collapsed data : line $cnt in [$samfile]\n";
					print "! flag = [$A[4]] <- strange\n";
					print "! [$line]\n";
					$num_retry = 99;		#collapsed
					goto REDO;
				}
			}
			
			if($judge0 == 1){
				if($read_option == 1){
					my $each_data = Analyze_Tag($line, $analysis_option);

					if($each_data->[0] == 1 || $each_data->[1] == 1){
						$result_mapped .= $line."\n";
					}
					else{
						$result_unmapped .= $line."\n";
					}

					if($sam_categorize == 1 || $sam_categorize == 2 || $sam_categorize == 3){
						if($each_data->[0] == 1){
							$result_unique .= $line."\n";
						}
						if($each_data->[1] == 1){
							$result_multi .= $line."\n";
						}
					}

					for(my $i = 0; $i < 23; $i++){
						$vals0[$i] += $each_data->[$i];
					}
				}
				elsif($read_option == 2){
					if($A[1] < 128){
						if($read1){
							print "! error: successive 1st read IDs [$read1] and [$A[0]]\n";
							die;
						}
						else{
							$read1 = $A[0];
							$chr1 = $A[2];
							$pos1 = $A[3];
							$rlen = length($A[9]);
							$line1 = $line;
						}
					}
					else{
						unless($read1){
							print "! error: 1st read ID is missing for 2nd ID = [$A[0]]\n";
							die;
						}
						elsif($read1 ne $A[0]){
							print "! 1st and 2nd read IDs are not matched [$read1] [$A[0]] at $cnt (a) [$samfile]\n";
							$num_retry++;
							goto REDO;
						}
						elsif($pos1 =~ /\D/ || $A[3] =~ /\D/){
							print "! position contains non-numeric value(s) at $cnt (a) [$samfile]\n";
							$num_retry++;
							goto REDO;
						}
						else{
							my $dist = sqrt(($pos1 - $A[3]) * ($pos1 - $A[3])) - $rlen;
							
							if($chr1 ne 'chr0'){
								if($dist <= 50){
									$dist_hash->{"0-50"} += 1;
								}
								elsif($dist <= 100){
									$dist_hash->{"50-100"} += 1;
								}
								elsif($dist <= 300){
									$dist_hash->{"100-300"} += 1;
								}
								elsif($dist <= 600){
									$dist_hash->{"300-600"} += 1;
								}
								elsif($dist <= 1000){
									$dist_hash->{"600-1000"} += 1;
								}
								elsif($dist <= 3000){
									$dist_hash->{"1000-3000"} += 1;
								}
								elsif($dist <= 5000){
									$dist_hash->{"3000-5000"} += 1;
								}
								elsif($dist <= 10000){
									$dist_hash->{"5000-10000"} += 1;
								}
								elsif($dist <= 15000){
									$dist_hash->{"10000-15000"} += 1;
								}
								else{
									$dist_hash->{"15000-"} += 1;
								}
							}
							
							my $each_data1 = Analyze_Tag($line1, $analysis_option);
							my $each_data2 = Analyze_Tag($line, $analysis_option);

							if($each_data1->[0] == 1 || $each_data1->[1] == 1){
								$result_mapped .= $line1."\n";
								$result_mapped0 .= $line1."\n";

								if($sam_categorize == 1 || $sam_categorize == 2 || $sam_categorize == 3){
									if($each_data1->[0] == 1){
										$result_unique .= $line1."\n";
										$result_unique0 .= $line1."\n";
									}
									elsif($each_data1->[1] == 1){
										$result_multi .= $line1."\n";
										$result_multi0 .= $line1."\n";
									}
								}
								elsif($sam_categorize == 5){
									if($each_data1->[0] == 1){
										$result_unique .= $line1."\n";
									}
								}
							}
							if($each_data2->[0] == 1 || $each_data2->[1] == 1){
								$result_mapped .= $line."\n";
								$result_mapped0 .= $line."\n";

								if($sam_categorize == 1 || $sam_categorize == 2 || $sam_categorize == 3){
									if($each_data2->[0] == 1){
										$result_unique .= $line."\n";
										$result_unique0 .= $line."\n";
									}
									elsif($each_data2->[1] == 1){
										$result_multi .= $line."\n";
										$result_multi0 .= $line."\n";
									}
								}
								elsif($sam_categorize == 5){
									if($each_data2->[0] == 1){
										$result_unique .= $line."\n";
									}
								}
							}

							if($each_data1->[0] == 1 && $each_data2->[0] == 1){
								$vals0[23] += 2;
							}
							if($each_data1->[1] == 1 && $each_data2->[1] == 1){
								$vals0[24] += 2;
							}
							if($each_data1->[2] == 1 && $each_data2->[2] == 1){
								$vals0[25] += 2;
							}
							if($each_data1->[3] == 1 && $each_data2->[3] == 1){
								$vals0[26] += 2;
							}
							if($each_data1->[4] == 1 && $each_data2->[4] == 1){
								$vals0[27] += 2;
							}

							for(my $i = 0; $i < 23; $i++){
								$vals0[$i] += $each_data1->[$i];
							}
							for(my $i = 0; $i < 23; $i++){
								$vals0[$i] += $each_data2->[$i];
							}

							$read1 = "";
							$chr1 = "";
							$pos1 = "";
							$rlen = 0;
							$line1 = "";
						}
					}
				}
			}
			elsif($judge1 == 1){
				if($read_option == 2){
					if($A[1] < 128){
						if($read1){
							print "! error: successive 1st read IDs [$read1] and [$A[0]]\n";
							die;
						}
						else{
							$read1 = $A[0];
							$chr1 = $A[2];
							$pos1 = $A[3];
							$rlen = length($A[9]);
							$line1 = $line;
						}
					}
					else{
						unless($read1){
							print "! error: 1st read ID is missing for 2nd ID = [$A[0]]\n";
							die;
						}
						elsif($read1 ne $A[0]){
							print "! 1st and 2nd read IDs are not matched [$read1] [$A[0]] at $cnt (b) [$samfile]\n";
							$num_retry++;
							goto REDO;
						}
						elsif($pos1 =~ /\D/ || $A[3] =~ /\D/){
							print "! position contains non-numeric value(s) at $cnt (a) [$samfile]\n";
							$num_retry++;
							goto REDO;
						}
						else{
							my $dist = sqrt(($pos1 - $A[3]) * ($pos1 - $A[3])) - $rlen;

							my $each_data1 = Analyze_Tag($line1, $analysis_option);
							my $each_data2 = Analyze_Tag($line, $analysis_option);
							
							my $swmap = 0;
							if($each_data1->[0] == 1 || $each_data1->[1] == 1){
								$swmap++;
								$result_mapped .= $line1."\n";
								$result_mapped1 .= $line1."\n";

								if($sam_categorize == 1 || $sam_categorize == 2 || $sam_categorize == 3){
									if($each_data1->[0] == 1){
										$result_unique .= $line1."\n";
										$result_unique1 .= $line1."\n";
									}
									elsif($each_data1->[1] == 1){
										$result_multi .= $line1."\n";
										$result_multi1 .= $line1."\n";
									}
								}
								elsif($sam_categorize == 5){
									if($each_data1->[0] == 1){
										$result_unique .= $line1."\n";
									}
								}
							}
							if($each_data2->[0] == 1 || $each_data2->[1] == 1){
								$swmap++;
								$result_mapped .= $line."\n";
								$result_mapped1 .= $line."\n";

								if($sam_categorize == 1 || $sam_categorize == 2 || $sam_categorize == 3){
									if($each_data2->[0] == 1){
										$result_unique .= $line."\n";
										$result_unique1 .= $line."\n";
									}
									elsif($each_data2->[1] == 1){
										$result_multi .= $line."\n";
										$result_multi1 .= $line."\n";
									}
								}
								elsif($sam_categorize == 5){
									if($each_data2->[0] == 1){
										$result_unique .= $line."\n";
									}
								}
							}
							
							for(my $i = 0; $i < 23; $i++){
								$vals1[$i] += $each_data1->[$i];
							}
							for(my $i = 0; $i < 23; $i++){
								$vals1[$i] += $each_data2->[$i];
							}
							
							if($chr1 eq $A[2]){
								if($chr1 ne 'chr0'){
									if($dist <= 50){
										$dist_hash->{"0-50"} += 1;
									}
									elsif($dist <= 100){
										$dist_hash->{"50-100"} += 1;
									}
									elsif($dist <= 300){
										$dist_hash->{"100-300"} += 1;
									}
									elsif($dist <= 600){
										$dist_hash->{"300-600"} += 1;
									}
									elsif($dist <= 1000){
										$dist_hash->{"600-1000"} += 1;
									}
									elsif($dist <= 3000){
										$dist_hash->{"1000-3000"} += 1;
									}
									elsif($dist <= 5000){
										$dist_hash->{"3000-5000"} += 1;
									}
									elsif($dist <= 10000){
										$dist_hash->{"5000-10000"} += 1;
									}
									elsif($dist <= 15000){
										$dist_hash->{"10000-15000"} += 1;
									}
									else{
										$dist_hash->{"15000-"} += 1;
									}
								}
								
								#-----------------------------------------------------------//
								#mapped but extended gap
								if($swmap == 2 && $dist > $extended_maxins){
									if($chr1 ne 'chr0'){
										$result_extendedgap .= $line1."\n";
										$result_extendedgap .= $line."\n";
										
										$cnt_extendedgap += 2;
									}
								}
								#-----------------------------------------------------------//

								if($each_data1->[0] == 1 && $each_data2->[0] == 1){
									$vals1[23] += 2;
								}
								if($each_data1->[1] == 1 && $each_data2->[1] == 1){
									$vals1[24] += 2;
								}
								if($each_data1->[2] == 1 && $each_data2->[2] == 1){
									$vals1[25] += 2;
								}
								if($each_data1->[3] == 1 && $each_data2->[3] == 1){
									$vals1[26] += 2;
								}
								if($each_data1->[4] == 1 && $each_data2->[4] == 1){
									$vals1[27] += 2;
								}
							}
							else{
								$result_unmapped .= $line1."\n";
								$result_unmapped .= $line."\n";
							}
#							$result_dsmapped .= $line1."\n";
#							$result_dsmapped .= $line."\n";
							
							$read1 = "";
							$chr1 = "";
							$pos1 = "";
							$rlen = 0;
							$line1 = "";
						}
					}
				}
			}
			elsif($judge2 == 1){
				if($read_option == 2){
					unless($read1){
						$read1 = $A[0];
						if($A[2] ne '*'){
							$chr1 = $A[2];
						}
						else{
							$chr1 = "";
						}
						if($A[3]){
							$pos1 = $A[3];
						}
						$rlen = length($A[9]);
						$line1 = $line;
					}
					elsif($read1 ne $A[0]){
						print "! 1st and 2nd read IDs are not matched [$read1] [$A[0]] at $cnt (c) [$samfile]\n";
						$num_retry++;
						goto REDO;
					}
					else{
						if($A[2] eq '*'){
							$A[2] = "";
						}
						
						my $each_data1 = Analyze_Tag($line1, $analysis_option);
						my $each_data2 = Analyze_Tag($line, $analysis_option);
						
						my $swmap = 0;
						if($each_data1->[0] == 1 || $each_data1->[1] == 1){
							$swmap++;
							$result_mapped .= $line1."\n";
							$result_mapped2 .= $line1."\n";

							if($sam_categorize == 1 || $sam_categorize == 2 || $sam_categorize == 3){
								if($each_data1->[0] == 1){
									$result_unique .= $line1."\n";
									$result_unique2 .= $line1."\n";
								}
								elsif($each_data1->[1] == 1){
									$result_multi .= $line1."\n";
									$result_multi2 .= $line1."\n";
								}
							}
							elsif($sam_categorize == 5){
								if($each_data1->[0] == 1){
									$result_unique .= $line1."\n";
								}
							}
							
							for(my $i = 0; $i < 23; $i++){
								$vals2[$i] += $each_data1->[$i];
							}
						}
						else{
							$result_unmapped .= $line1."\n";
						}

						if($each_data2->[0] == 1 || $each_data2->[1] == 1){
							$swmap++;
							$result_mapped .= $line."\n";
							$result_mapped2 .= $line."\n";

							if($sam_categorize == 1 || $sam_categorize == 2 || $sam_categorize == 3){
								if($each_data2->[0] == 1){
									$result_unique .= $line."\n";
									$result_unique2 .= $line."\n";
								}
								elsif($each_data2->[1] == 1){
									$result_multi .= $line."\n";
									$result_multi2 .= $line."\n";
								}
							}
							elsif($sam_categorize == 5){
								if($each_data2->[0] == 1){
									$result_unique .= $line."\n";
								}
							}
							
							for(my $i = 0; $i < 23; $i++){
								$vals2[$i] += $each_data2->[$i];
							}
						}
						else{
							$result_unmapped .= $line."\n";
						}
						
						if($chr1 && $A[2]){
							#-----------------------------------------------------------//
							#mapped on different contig
							if($chr1 ne $A[2] && $swmap == 2){
								if($chr1 ne 'chr0' && $A[2] ne 'chr0'){
									unless($chr1 =~ /gi_/ && $A[2] =~ /gi_/){
										$result_diffcontig .= $line1."\n";
										$result_diffcontig .= $line."\n";
										
										$cnt_diffcontig += 2;
									}
								}
							}
							#-----------------------------------------------------------//
						}
						
						$result_dsmapped .= $line1."\n";
						$result_dsmapped .= $line."\n";
						
						$read1 = "";
						$chr1 = "";
						$pos1 = "";
						$rlen = 0;
						$line1 = "";
					}
				}
			}
			else{
				$result_unmapped .= $line."\n";
				$result_dsmapped .= $line."\n";
			}
		}
		
		if($cnt == $seg){
			my $datetime = Datetime();
			my $percentX_tmp = sprintf("%.2f", ($vals0[0] + $vals0[1]) / $nall * 100);
			
			my $progress = "[$file] [$cnt] $datetime | [$percentX_tmp \%] = concordantly aligned.\n";
			print $progress;
			Adding_result("Bt2sub_classify_progress_log.txt", $progress);
			$seg += $add;

			if($saving_ram =~ /y/i){
				if($save_file =~ /y/i){
#					print "saving files ...\n";
					if($sam_categorize == 1 && $read_option == 2){
						Adding_result($mfile, $result_mapped);			#mapped
						Adding_result($mfile0, $result_mapped0);		#mapped_paired
						Adding_result($mfile1, $result_mapped1);		#mapped_ex
						Adding_result($mfile2, $result_mapped2);		#mapped_1mate
						Adding_result($ufile, $result_unique);			#unique
						Adding_result($ufile0, $result_unique0);		#unique_paired
						Adding_result($ufile1, $result_unique1);		#unique_ex
						Adding_result($ufile2, $result_unique2);		#unique_1mate
						Adding_result($cfile, $result_multi);			#multi
						Adding_result($cfile0, $result_multi0);			#multi_paired
						Adding_result($cfile1, $result_multi1);			#multi_ex
						Adding_result($cfile2, $result_multi2);			#multi_1mate
						Adding_result($unfile, $result_unmapped);		#unmapped
						Adding_result($dsfile, $result_dsmapped);		#unmapped+discordantly mapped
						Adding_result($egfile, $result_extendedgap);	#mapped but extended gap > 10kb
						Adding_result($dcfile, $result_diffcontig);		#mapped but different contigs
					}
					elsif($sam_categorize == 2 && $read_option == 2){
#						Adding_result($mfile, $result_mapped);			#mapped
						Adding_result($mfile0, $result_mapped0);		#mapped_paired
#						Adding_result($ufile, $result_unique);			#unique
						Adding_result($ufile0, $result_unique0);		#unique_paired
						Adding_result($unfile, $result_unmapped);		#unmapped
						Adding_result($dsfile, $result_dsmapped);		#unmapped+discordantly mapped
						Adding_result($egfile, $result_extendedgap);	#mapped but extended gap > 10kb
						Adding_result($dcfile, $result_diffcontig);		#mapped but different contigs
					}
					elsif($sam_categorize == 3 && $read_option == 2){
						Adding_result($mfile, $result_mapped);			#mapped
						Adding_result($unfile, $result_unmapped);		#unmapped
						Adding_result($dsfile, $result_dsmapped);		#unmapped+discordantly mapped
						Adding_result($egfile, $result_extendedgap);	#mapped but extended gap > 10kb
						Adding_result($dcfile, $result_diffcontig);		#mapped but different contigs
					}
					elsif($sam_categorize == 5 && $read_option == 2){
						Adding_result($ufile, $result_unique);			#unique
					}
					elsif($sam_categorize == 6 && $read_option == 2){
						Adding_result($unfile, $result_unmapped);		#unmapped
						Adding_result($dsfile, $result_dsmapped);		#unmapped+discordantly mapped
					}
					elsif($sam_categorize == 1 && $read_option == 1){
						Adding_result($mfile, $result_mapped);			#mapped
						Adding_result($ufile, $result_unique);			#unique
						Adding_result($cfile, $result_multi);			#multi
						Adding_result($unfile, $result_unmapped);		#unmapped
					}
					elsif($sam_categorize == 2 && $read_option == 1){
						Adding_result($mfile, $result_mapped);			#mapped
						Adding_result($ufile, $result_unique);			#unique
						Adding_result($unfile, $result_unmapped);		#unmapped
					}
					elsif($sam_categorize == 3 && $read_option == 1){
						Adding_result($mfile, $result_mapped);			#mapped
						Adding_result($unfile, $result_unmapped);		#unmapped
					}
				}
				
				$result_mapped = "";
				$result_unique = "";
				$result_multi = "";	
				$result_mapped0 = "";
				$result_unique0 = "";
				$result_multi0 = "";	
				$result_mapped1 = "";
				$result_unique1 = "";
				$result_multi1 = "";	
				$result_mapped2 = "";
				$result_unique2 = "";
				$result_multi2 = "";	
				$result_unmapped = "";		#unmapped
				$result_dsmapped = "";		#unmapped+discordantly mapped
			}

		}
		
		$cnt++;
		
		if($sam_categorize == 4){
			$result_mapped = "";
			$result_unique = "";
			$result_multi = "";	
			$result_mapped0 = "";
			$result_unique0 = "";
			$result_multi0 = "";	
			$result_mapped1 = "";
			$result_unique1 = "";
			$result_multi1 = "";	
			$result_mapped2 = "";
			$result_unique2 = "";
			$result_multi2 = "";	
			$result_unmapped = "";		#unmapped
			$result_dsmapped = "";		#not cordantly mapped
			$result_extendedgap = "";	#mapped but extended gap > 10kb
			$result_diffcontig = "";	#mapped but different contig
		}
	}
	close $fh;
	
	#aligned
	my $nX = $vals0[0] + $vals0[1];
	my $nX1 = $vals1[0] + $vals1[1];
	my $nX2 = $vals2[0] + $vals2[1];
	my $nX0 = $nX + $nX1 + $nX2;

	my $percentX = $nX / $nall * 100;
	my $percentX0 = $nX0 / $nall * 100;
	my $percentX1 = $nX1 / $nall * 100;
	my $percentX2 = $nX2 / $nall * 100;
	my $percentX3 = $cnt_extendedgap / $nall * 100;
	my $percentX4 = $cnt_diffcontig / $nall * 100;
	$percentX = sprintf("%.2f", $percentX);
	$percentX0 = sprintf("%.2f", $percentX0);
	$percentX1 = sprintf("%.2f", $percentX1);
	$percentX2 = sprintf("%.2f", $percentX2);
	$percentX3 = sprintf("%.2f", $percentX3);
	$percentX4 = sprintf("%.2f", $percentX4);

	my @percent0;
	my @percent1;
	my @percent2;

	for(my $i = 0; $i < 28; $i++){
		$percent0[$i] = $vals0[$i] / $nall * 100;
		$percent1[$i] = $vals1[$i] / $nall * 100;
		$percent2[$i] = $vals2[$i] / $nall * 100;
	}

	my $percent_aligned = $percent0[0] + $percent0[1];
	my $percent_aligned1 = $percent1[0] + $percent1[1];
	my $percent_aligned2 = $percent2[0] + $percent2[1];
	$percent_aligned =  sprintf("%.2f", $percent_aligned);
	$percent_aligned1 =  sprintf("%.2f", $percent_aligned1);
	$percent_aligned2 =  sprintf("%.2f", $percent_aligned2);

	for(my $i = 0; $i < 28; $i++){
		$percent0[$i] = sprintf("%.2f", $percent0[$i]);
		$percent1[$i] = sprintf("%.2f", $percent1[$i]);
		$percent2[$i] = sprintf("%.2f", $percent2[$i]);
	}
	
	if($analysis_option eq '-' || $analysis_option eq 'op_bwal'){
		if($read_option == 1){
			print "\n-----------------------------------------------------------------------\n";
			print "[sample]                               $sample\n";
			print "[all reads (including duplicate)]      $nall\n";
			print "[primary alignment]                        $nall_P\n";
			print "[secondary alignment]                      $nall_S\n";
			print "[aligned]                              $nX ($percentX \%)\n";
			print "[aligned 1 time]                       $vals0[0] ($percent0[0] \%)\n";
			print "[aligned >1 time]                      $vals0[1] ($percent0[1] \%)\n";
			print "-----------------------------------------------------------------------\n\n";
		}
		elsif($read_option == 2){
			print "\n-----------------------------------------------------------------------\n";
			print "[sample]                               $sample\n";
			print "[all reads (including duplicate)]      $nall\n";
			print "[primary alignment]                        $nall_P\n";
			print "[secondary alignment]                      $nall_S\n";
			print "[all aligned reads]                    $nX0 ($percentX0 \%)\n";
			print "\n";
			print "[aligned concordantly]                 $nX ($percentX \%)\n";
			print "[aligned discordantly]                 $nX1 ($percentX1 \%)\n";
			print "[aligned (either mate)]                $nX2 ($percentX2 \%)\n";
			print "\n";
			print "[aligned 1 time (concordant)]          $vals0[0] ($percent0[0] \%)\n";
			print "[aligned 1 time (discordant)]          $vals1[0] ($percent1[0] \%)\n";
			print "[aligned 1 time (either mate)]         $vals2[0] ($percent2[0] \%)\n";
			print "\n";
			print "[aligned >1 time (concordant)]         $vals0[1] ($percent0[1] \%)\n";
			print "[aligned >1 time (discordant)]         $vals1[1] ($percent1[1] \%)\n";
			print "[aligned >1 time (either mate)]        $vals2[1] ($percent2[1] \%)\n";
			print "-----------------------------------------------------------------------\n\n";
		}
	}
	else{
		if($read_option == 1){
			print "\n-----------------------------------------------------------------------\n";
			print "[sample]                               $sample\n";
			print "[all reads (including duplicate)]      $nall\n";
			print "[primary alignment]                        $nall_P\n";
			print "[secondary alignment]                      $nall_S\n";
			print "[aligned]                              $nX ($percentX \%)\n";
			print "[complete match]                       $vals0[2] ($percent0[2] \%)\n";
			print "[contain mismatch]                     $vals0[5] ($percent0[5] \%)\n";
			print "[aligned 1 time]                       $vals0[0] ($percent0[0] \%)\n";
			print "[aligned >1 time]                      $vals0[1] ($percent0[1] \%)\n";
			print "-----------------------------------------------------------------------\n\n";
		}
		elsif($read_option == 2){
			print "\n-----------------------------------------------------------------------\n";
			print "[sample]                               $sample\n";
			print "[all reads (including duplicate)]      $nall\n";
			print "[primary alignment]                        $nall_P\n";
			print "[secondary alignment]                      $nall_S\n";
			print "[all aligned reads]                    $nX0 ($percentX0 \%)\n";
			print "\n";
			print "[aligned concordantly]                 $nX ($percentX \%)\n";
			print "[aligned discordantly]                 $nX1 ($percentX1 \%)\n";
			print "[aligned either mate]                  $nX2 ($percentX2 \%)\n";
			print "\n";
			print "[complete match (concordant)]          $vals0[2] ($percent0[2] \%)\n";
			print "[complete match (discordant)]          $vals1[2] ($percent1[2] \%)\n";
			print "[complete match (either mate)]         $vals2[2] ($percent2[2] \%)\n";
			print "\n";
			print "[contain mismatch (concordant)]        $vals0[5] ($percent0[5] \%)\n";
			print "[contain mismatch (discordant)]        $vals1[5] ($percent1[5] \%)\n";
			print "[contain mismatch (either mate)]       $vals2[5] ($percent2[5] \%)\n";
			print "\n";
			print "[aligned 1 time (concordant)]          $vals0[0] ($percent0[0] \%)\n";
			print "[aligned 1 time (discordant)]          $vals1[0] ($percent1[0] \%)\n";
			print "[aligned 1 time (either mate)]         $vals2[0] ($percent2[0] \%)\n";
			print "\n";
			print "[aligned >1 time (concordant)]         $vals0[1] ($percent0[1] \%)\n";
			print "[aligned >1 time (discordant)]         $vals1[1] ($percent1[1] \%)\n";
			print "[aligned >1 time (either mate)]        $vals2[1] ($percent2[1] \%)\n";
			print "-----------------------------------------------------------------------\n\n";
		}
	}
	
	unshift(@vals0, $nX);
	unshift(@vals1, $nX1);
	unshift(@vals2, $nX2);

	unshift(@vals0, $nall_S);
	unshift(@vals1, $nall_S);
	unshift(@vals2, $nall_S);

	unshift(@vals0, $nall_P);
	unshift(@vals1, $nall_P);
	unshift(@vals2, $nall_P);

	unshift(@vals0, $nall);
	unshift(@vals1, $nall);
	unshift(@vals2, $nall);

	if($read_option == 1){
		unshift(@vals0, "single read");
	}
	elsif($read_option == 2){
		unshift(@vals0, "concordantly aligned");
	}
	unshift(@vals1, "discordantly aligned");
	unshift(@vals2, "one mate aligned");

	unshift(@vals0, $sample);
	unshift(@vals1, $sample);
	unshift(@vals2, $sample);

	my @header;
	push(@header, "sample");						#0
	push(@header, "type");
	push(@header, "total reads");
	push(@header, "primary alignment");
	push(@header, "secondary alignment");
	push(@header, "aligned reads");
	push(@header, "unique");
	push(@header, "multi-hit");						#5
	push(@header, "complete match");				#6
	push(@header, "complete match/unique");
	push(@header, "complete match/multi");
	push(@header, "total mis");
	push(@header, "total mis/unique");
	push(@header, "total mis/multi");
	push(@header, "1-mis");
	push(@header, "1-mis/unique");
	push(@header, "1-mis/multi");
	push(@header, "2-mis");
	push(@header, "2-mis/unique");
	push(@header, "2-mis/multi");
	push(@header, "3-mis");
	push(@header, "3-mis/unique");
	push(@header, "3-mis/multi");
	push(@header, "4-mis");
	push(@header, "4-mis/unique");
	push(@header, "4-mis/multi");
	push(@header, "5-mis");
	push(@header, "5-mis/unique");
	push(@header, "5-mis/multi");
	push(@header, "unique (PE)");					#27
	push(@header, "multi (PE)");					#28
	push(@header, "complete match (PE)");
	push(@header, "complete match/unique (PE)");
	push(@header, "complete match/multi (PE)");
	push(@header, "-");
	push(@header, "%aligned");
	push(@header, "%unique");						#0
	push(@header, "%multi-hit");					#1
	push(@header, "%complete match");				#2
	push(@header, "%complete match/unique");		#3
	push(@header, "%complete match/multi");			#4
	push(@header, "%total mis");
	push(@header, "%total mis/unique");
	push(@header, "%total mis/multi");
	push(@header, "%1-mis");
	push(@header, "%1-mis/unique");
	push(@header, "%1-mis/multi");
	push(@header, "%2-mis");
	push(@header, "%2-mis/unique");
	push(@header, "%2-mis/multi");
	push(@header, "%3-mis");
	push(@header, "%3-mis/unique");
	push(@header, "%3-mis/multi");
	push(@header, "%4-mis");
	push(@header, "%4-mis/unique");
	push(@header, "%4-mis/multi");
	push(@header, "%5-mis");
	push(@header, "%5-mis/unique");
	push(@header, "%5-mis/multi");
	push(@header, "%unique (PE)");					#23
	push(@header, "%multi (PE)");					#24
	push(@header, "%complete match (PE)");
	push(@header, "%complete match/unique (PE)");
	push(@header, "%complete match/multi (PE)");
	
	if($analysis_option eq 'op_bwal'){
		for(my $i = 6; $i < 27; $i++){
			$vals0[$i] = "-";
			$vals1[$i] = "-";
			$vals2[$i] = "-";
		}
		for(my $i = 29; $i < 32; $i++){
			$vals0[$i] = "-";
			$vals1[$i] = "-";
			$vals2[$i] = "-";
		}
		for(my $i = 2; $i < 23; $i++){
			$percent0[$i] = "-";
			$percent1[$i] = "-";
			$percent2[$i] = "-";
		}
		for(my $i = 25; $i < 28; $i++){
			$percent0[$i] = "-";
			$percent1[$i] = "-";
			$percent2[$i] = "-";
		}
	}
	
	my $hstr = join(",", @header)."\n";
	my $log = join(",", @vals0).",-,$percent_aligned,".join(",", @percent0)."\n";
	if($read_option == 2){
		$log .= join(",", @vals1).",-,$percent_aligned1,".join(",", @percent1)."\n";
		$log .= join(",", @vals2).",-,$percent_aligned2,".join(",", @percent2)."\n";
	}
	LOG_SAVE($log_alignment_stats, $hstr, $log);
	
	my $gap_stats = "gap length (bp),count\n";
	$gap_stats .= "0-50".",".$dist_hash->{"0-50"}."\n";
	$gap_stats .= "50-100".",".$dist_hash->{"50-100"}."\n";
	$gap_stats .= "100-300".",".$dist_hash->{"100-300"}."\n";
	$gap_stats .= "300-600".",".$dist_hash->{"300-600"}."\n";
	$gap_stats .= "600-1000".",".$dist_hash->{"600-1000"}."\n";
	$gap_stats .= "1000-3000".",".$dist_hash->{"1000-3000"}."\n";
	$gap_stats .= "3000-5000".",".$dist_hash->{"3000-5000"}."\n";
	$gap_stats .= "5000-10000".",".$dist_hash->{"5000-10000"}."\n";
	$gap_stats .= "10000-15000".",".$dist_hash->{"10000-15000"}."\n";
	$gap_stats .= "15000-".",".$dist_hash->{"15000-"}."\n\n";
	
	Adding_result("log_gap_stats.csv", $gap_stats);

	#file saving---------------------------------------------
	if($save_file =~ /y/i){
		if($saving_ram =~ /n/i){
			print "saving files ...\n";
			if($sam_categorize == 1 && $read_option == 2){
				SAVE_result($mfile, $result_mapped);			#mapped
				SAVE_result($mfile0, $result_mapped0);			#mapped_paired
				SAVE_result($mfile1, $result_mapped1);			#mapped_ex
				SAVE_result($mfile2, $result_mapped2);			#mapped_1mate
				SAVE_result($ufile, $result_unique);			#unique
				SAVE_result($ufile0, $result_unique0);			#unique_paired
				SAVE_result($ufile1, $result_unique1);			#unique_ex
				SAVE_result($ufile2, $result_unique2);			#unique_1mate
				SAVE_result($cfile, $result_multi);				#multi
				SAVE_result($cfile0, $result_multi0);			#multi_paired
				SAVE_result($cfile1, $result_multi1);			#multi_ex
				SAVE_result($cfile2, $result_multi2);			#multi_1mate
				SAVE_result($unfile, $result_unmapped);			#unmapped
				SAVE_result($dsfile, $result_dsmapped);			#unmapped+discordantly mapped
				SAVE_result($egfile, $result_extendedgap);		#mapped but extended gap > 10kb
				SAVE_result($dcfile, $result_diffcontig);		#mapped but different contigs
			}
			elsif($sam_categorize == 2 && $read_option == 2){
#				SAVE_result($mfile, $result_mapped);			#mapped
				SAVE_result($mfile0, $result_mapped0);			#mapped_paired
#				SAVE_result($ufile, $result_unique);			#unique
				SAVE_result($ufile0, $result_unique0);			#unique_paired
				SAVE_result($unfile, $result_unmapped);			#unmapped
				SAVE_result($dsfile, $result_dsmapped);			#unmapped+discordantly mapped
				SAVE_result($egfile, $result_extendedgap);		#mapped but extended gap > 10kb
				SAVE_result($dcfile, $result_diffcontig);		#mapped but different contigs
			}
			elsif($sam_categorize == 3 && $read_option == 2){
				SAVE_result($mfile, $result_mapped);			#mapped
				SAVE_result($unfile, $result_unmapped);			#unmapped
				SAVE_result($dsfile, $result_dsmapped);			#unmapped+discordantly mapped
				SAVE_result($egfile, $result_extendedgap);		#mapped but extended gap > 10kb
				SAVE_result($dcfile, $result_diffcontig);		#mapped but different contigs
			}
			elsif($sam_categorize == 5 && $read_option == 2){
				SAVE_result($ufile, $result_unique);			#unique
			}
			elsif($sam_categorize == 6 && $read_option == 2){
				SAVE_result($unfile, $result_unmapped);			#unmapped
				SAVE_result($dsfile, $result_dsmapped);			#unmapped+discordantly mapped
			}
			elsif($sam_categorize == 1 && $read_option == 1){
				SAVE_result($mfile, $result_mapped);			#mapped
				SAVE_result($ufile, $result_unique);			#unique
				SAVE_result($cfile, $result_multi);				#multi
				SAVE_result($unfile, $result_unmapped);			#unmapped
			}
			elsif($sam_categorize == 2 && $read_option == 1){
				SAVE_result($mfile, $result_mapped);			#mapped
				SAVE_result($ufile, $result_unique);			#unique
				SAVE_result($unfile, $result_unmapped);			#unmapped
			}
			elsif($sam_categorize == 3 && $read_option == 1){
				SAVE_result($mfile, $result_mapped);			#mapped
				SAVE_result($unfile, $result_unmapped);			#unmapped
			}
		}
		elsif($saving_ram =~ /y/i){
#			print "saving files ...\n";
			if($sam_categorize == 1 && $read_option == 2){
				Adding_result($mfile, $result_mapped);			#mapped
				Adding_result($mfile0, $result_mapped0);		#mapped_paired
				Adding_result($mfile1, $result_mapped1);		#mapped_ex
				Adding_result($mfile2, $result_mapped2);		#mapped_1mate
				Adding_result($ufile, $result_unique);			#unique
				Adding_result($ufile0, $result_unique0);		#unique_paired
				Adding_result($ufile1, $result_unique1);		#unique_ex
				Adding_result($ufile2, $result_unique2);		#unique_1mate
				Adding_result($cfile, $result_multi);			#multi
				Adding_result($cfile0, $result_multi0);			#multi_paired
				Adding_result($cfile1, $result_multi1);			#multi_ex
				Adding_result($cfile2, $result_multi2);			#multi_1mate
				Adding_result($unfile, $result_unmapped);		#unmapped
				Adding_result($dsfile, $result_dsmapped);		#unmapped+discordantly mapped
				Adding_result($egfile, $result_extendedgap);	#mapped but extended gap > 10kb
				Adding_result($dcfile, $result_diffcontig);		#mapped but different contigs
			}
			elsif($sam_categorize == 2 && $read_option == 2){
#				Adding_result($mfile, $result_mapped);			#mapped
				Adding_result($mfile0, $result_mapped0);		#mapped_paired
#				Adding_result($ufile, $result_unique);			#unique
				Adding_result($ufile0, $result_unique0);		#unique_paired
				Adding_result($unfile, $result_unmapped);		#unmapped
				Adding_result($dsfile, $result_dsmapped);		#unmapped+discordantly mapped
				Adding_result($egfile, $result_extendedgap);	#mapped but extended gap > 10kb
				Adding_result($dcfile, $result_diffcontig);		#mapped but different contigs
			}
			elsif($sam_categorize == 3 && $read_option == 2){
				Adding_result($mfile, $result_mapped);			#mapped
				Adding_result($unfile, $result_unmapped);		#unmapped
				Adding_result($dsfile, $result_dsmapped);		#unmapped+discordantly mapped
				Adding_result($egfile, $result_extendedgap);	#mapped but extended gap > 10kb
				Adding_result($dcfile, $result_diffcontig);		#mapped but different contigs
			}
			elsif($sam_categorize == 5 && $read_option == 2){
				Adding_result($ufile, $result_unique);			#unique
			}
			elsif($sam_categorize == 6 && $read_option == 2){
				Adding_result($unfile, $result_unmapped);		#unmapped
				Adding_result($dsfile, $result_dsmapped);		#unmapped+discordantly mapped
			}
			elsif($sam_categorize == 1 && $read_option == 1){
				Adding_result($mfile, $result_mapped);			#mapped
				Adding_result($ufile, $result_unique);			#unique
				Adding_result($cfile, $result_multi);			#multi
				Adding_result($unfile, $result_unmapped);		#unmapped
			}
			elsif($sam_categorize == 2 && $read_option == 1){
				Adding_result($mfile, $result_mapped);			#mapped
				Adding_result($ufile, $result_unique);			#unique
				Adding_result($unfile, $result_unmapped);		#unmapped
			}
			elsif($sam_categorize == 3 && $read_option == 1){
				Adding_result($mfile, $result_mapped);			#mapped
				Adding_result($unfile, $result_unmapped);		#unmapped
			}
		}
	}
	
	LogStatus($status_log, $samfile, $num_retry, "pass");
}

END:{
	my $END = 1;
}

############################################################################################
#-------------------------------------------------------------------------------------------
sub LogStatus{
my ($status_log, $q, $num_repeat, $str) = @_;

if($q){
	my($sec, $min, $hour, $day, $month, $year) = localtime;
	$month = $month +1;
	$year = $year + 1900;
	my $datetime = sprintf("[%04s/%02s/%02s] %02s:%02s:%02s", $year, $month, $day, $hour, $min, $sec);
	
	$str = "$datetime | [sam stat] : [$q] n=[$num_repeat] status=[$str]\n";
	open(my $rfh, ">>", $status_log);
	print $rfh $str;
	close $rfh;
}

}


#--------------------------------------------------------------------
sub Datetime{
my($sec, $min, $hour, $day, $month, $year) = localtime;
$month = $month +1;
$year = $year + 1900;
$year = sprintf("%04s", $year);
$month = sprintf("%02s", $month);
$day = sprintf("%02s", $day);
$hour = sprintf("%02s", $hour);
$min = sprintf("%02s", $min);
$sec = sprintf("%02s", $sec);

my $datetime = "$year\/$month\/$day $hour\:$min\:$sec";

return $datetime;
}


#Analyze_Tag-------------------------------------------------------
sub Analyze_Tag{
my $line = shift;
my $analysis_option = shift;

my $nXS = 0;
my $nXN = 0;
my $nXM = 0;
my $nXM01 = 0;
my $nXM02 = 0;

#contain any mismatch
my $nXMN0 = 0;
my $nXMN01 = 0;
my $nXMN02 = 0;

#contain 1 mismatch
my $nXMN1 = 0;
my $nXMN11 = 0;
my $nXMN12 = 0;

#contain 2 mismatch
my $nXMN2 = 0;
my $nXMN21 = 0;
my $nXMN22 = 0;

#contain 3 mismatch
my $nXMN3 = 0;
my $nXMN31 = 0;
my $nXMN32 = 0;

#contain 4 mismatch
my $nXMN4 = 0;
my $nXMN41 = 0;
my $nXMN42 = 0;

#contain >= 5 mismatch
my $nXMN5 = 0;
my $nXMN51 = 0;
my $nXMN52 = 0;

my @A = split(/\t/, $line);
my $xs = 99;
my $xn = 99;
my $xm = 99;
my $xo = 99;
my $xg = 99;
my $xa = 99;
my $nh = 99;
my $sz = 99;
my $tpa = 99;
my $nni = 99;
my $numA = @A;
for(my $b = 5; $b < $numA; $b++){
	my $item = $A[$b];
	if($item =~ /XS:i:/){
		$xs = $b;
	}
	elsif($item =~ /XN:i:/){
		$xn = $b;
	}
	elsif($item =~ /XM:i:/){
		$xm = $b;
	}
	elsif($item =~ /XO:i:/){
		$xo = $b;
	}
	elsif($item =~ /XG:i:/){
		$xg = $b;
	}
	elsif($item =~ /XA:Z/){
		$xa = $b;
	}
	elsif($item =~ /NH:i/){
		$nh = $b;
	}
	elsif($item =~ /SA:Z:/){
		$sz = $b;
	}
	elsif($item =~ /tp:A:/){
		$tpa = $b;
	}
	elsif($item =~ /nn:i:/){
		$nni = $b;
	}
}

if($analysis_option eq '-'){
	if($xa != 99){
		$analysis_option = "op_bwal";
	}
	elsif($nh != 99){
		$analysis_option = "op_ht2aln";
	}
	elsif($sz != 99){
		$analysis_option = "op_mmap";
	}
	elsif($tpa != 99 && $nni != 99){
		$analysis_option = "op_mmap";
	}
	else{
		$analysis_option = "op_algn";
	}
}

if($analysis_option eq 'op_bwal'){
	if($A[$xa] && $A[$xa] =~ /XA:Z/){		#bwa alignment
		$A[$xa] =~ s/XA:Z://;
		my @tags = split(/\;/, $A[$xa]);
		my $num_tag = @tags;
		
		if($num_tag == 1){
			$nXN++;
		}
		else{
			$nXS++;
		}
	}
	else{
		$nXN++;
	}
}
elsif($analysis_option eq 'op_mmap'){
#	if($A[4] >= 20){							#mapq >= 20
		if($A[$tpa] && $A[$tpa] =~ /tp:A:/){		#minimap2 alignment
			$A[$tpa] =~ s/tp:A://;
			my @tags = split(/\;/, $A[$tpa]);
			my $num_tag = @tags;
			
			if($A[$tpa] =~ /P/){
				$nXN++;
			}
			elsif($A[$tpa] =~ /S/){
				$nXS++;
			}
		}
#	}
}
elsif($analysis_option eq 'op_ht2aln'){		#hisat2 alignment
	my $nmis_XN = 0;
	my $nmis_XM = 0;
	my $nmis_XO = 0;
	my $nmis_XG = 0;
	my $n_NH = 0;
	if($A[$xn]){$nmis_XN = $A[$xn];}
	if($A[$xm]){$nmis_XM = $A[$xm];}
	if($A[$xo]){$nmis_XO = $A[$xo];}
	if($A[$xg]){$nmis_XG = $A[$xg];}
	if($A[$nh]){$n_NH = $A[$nh];}

	$nmis_XN =~ s/XN:i://;
	$nmis_XM =~ s/XM:i://;
	$nmis_XO =~ s/XO:i://;
	$nmis_XG =~ s/XG:i://;
	$n_NH =~ s/NH:i://;
	
	my $nmis = $nmis_XN + $nmis_XM + $nmis_XO + $nmis_XG;
	if($nmis == 0){				#complete match in terms of SNP/gap/extention
		$nXM++;
		if($n_NH > 1){									#aligned >1 times
			$nXM02++;
		}
		elsif($n_NH == 1){								#aligned exactly 1 time
			$nXM01++;
		}
	}
	elsif($nmis == 1){			#contain mismatch
		$nXMN0++;
		$nXMN1++;
		if($n_NH > 1){									#aligned >1 times
			$nXMN02++;
			$nXMN12++;
		}
		elsif($n_NH == 1){								#aligned exactly 1 time
			$nXMN01++;
			$nXMN11++;
		}
	}
	elsif($nmis == 2){			#contain mismatch
		$nXMN0++;
		$nXMN2++;
		if($n_NH > 1){									#aligned >1 times
			$nXMN02++;
			$nXMN22++;
		}
		elsif($n_NH == 1){								#aligned exactly 1 time
			$nXMN01++;
			$nXMN21++;
		}
	}
	elsif($nmis == 3){			#contain mismatch
		$nXMN0++;
		$nXMN3++;
		if($n_NH > 1){									#aligned >1 times
			$nXMN02++;
			$nXMN32++;
		}
		elsif($n_NH == 1){								#aligned exactly 1 time
			$nXMN01++;
			$nXMN31++;
		}
	}
	elsif($nmis == 4){			#contain mismatch
		$nXMN0++;
		$nXMN4++;
		if($n_NH > 1){									#aligned >1 times
			$nXMN02++;
			$nXMN42++;
		}
		elsif($n_NH == 1){								#aligned exactly 1 time
			$nXMN01++;
			$nXMN41++;
		}
	}
	elsif($nmis >= 5){			#contain mismatch
		$nXMN0++;
		$nXMN5++;
		if($n_NH > 1){									#aligned >1 times
			$nXMN02++;
			$nXMN52++;
		}
		elsif($n_NH == 1){								#aligned exactly 1 time
			$nXMN01++;
			$nXMN51++;
		}
	}
	
	if($n_NH > 1){										#aligned >1 times
		$nXS++;
	}
	elsif($n_NH == 1){									#aligned exactly 1 time
		$nXN++;
	}
}
elsif($analysis_option eq 'op_algn'){		#bowtie2 alignment
	my $nmis_XN = 0;
	my $nmis_XM = 0;
	my $nmis_XO = 0;
	my $nmis_XG = 0;
	if($A[$xn]){$nmis_XN = $A[$xn];}
	if($A[$xm]){$nmis_XM = $A[$xm];}
	if($A[$xo]){$nmis_XO = $A[$xo];}
	if($A[$xg]){$nmis_XG = $A[$xg];}

	$nmis_XN =~ s/XN:i://;
	$nmis_XM =~ s/XM:i://;
	$nmis_XO =~ s/XO:i://;
	$nmis_XG =~ s/XG:i://;
	
	my $nmis = $nmis_XN + $nmis_XM + $nmis_XO + $nmis_XG;
	if($nmis == 0){				#complete match in terms of SNP/gap/extention
		$nXM++;
		if($A[$xs] && $A[$xs] =~ /XS/){					#aligned >1 times
			$nXM02++;
		}
		elsif($A[$xn] && $A[$xn] =~ /XN/){				#aligned exactly 1 time
			$nXM01++;
		}
	}
	elsif($nmis == 1){			#contain mismatch
		$nXMN0++;
		$nXMN1++;
		if($A[$xs] && $A[$xs] =~ /XS/){					#aligned >1 times
			$nXMN02++;
			$nXMN12++;
		}
		elsif($A[$xn] && $A[$xn] =~ /XN/){				#aligned exactly 1 time
			$nXMN01++;
			$nXMN11++;
		}
	}
	elsif($nmis == 2){			#contain mismatch
		$nXMN0++;
		$nXMN2++;
		if($A[$xs] && $A[$xs] =~ /XS/){					#aligned >1 times
			$nXMN02++;
			$nXMN22++;
		}
		elsif($A[$xn] && $A[$xn] =~ /XN/){				#aligned exactly 1 time
			$nXMN01++;
			$nXMN21++;
		}
	}
	elsif($nmis == 3){			#contain mismatch
		$nXMN0++;
		$nXMN3++;
		if($A[$xs] && $A[$xs] =~ /XS/){					#aligned >1 times
			$nXMN02++;
			$nXMN32++;
		}
		elsif($A[$xn] && $A[$xn] =~ /XN/){				#aligned exactly 1 time
			$nXMN01++;
			$nXMN31++;
		}
	}
	elsif($nmis == 4){			#contain mismatch
		$nXMN0++;
		$nXMN4++;
		if($A[$xs] && $A[$xs] =~ /XS/){					#aligned >1 times
			$nXMN02++;
			$nXMN42++;
		}
		elsif($A[$xn] && $A[$xn] =~ /XN/){				#aligned exactly 1 time
			$nXMN01++;
			$nXMN41++;
		}
	}
	elsif($nmis >= 5){			#contain mismatch
		$nXMN0++;
		$nXMN5++;
		if($A[$xs] && $A[$xs] =~ /XS/){					#aligned >1 times
			$nXMN02++;
			$nXMN52++;
		}
		elsif($A[$xn] && $A[$xn] =~ /XN/){				#aligned exactly 1 time
			$nXMN01++;
			$nXMN51++;
		}
	}
	
	if($A[$xs] && $A[$xs] =~ /XS/){						#aligned >1 times
		$nXS++;
	}
	elsif($A[$xn] && $A[$xn] =~ /XN/){					#aligned exactly 1 time
		$nXN++;
	}
}

my $data = [];
push(@{$data}, $nXN);
push(@{$data}, $nXS);
push(@{$data}, $nXM);
push(@{$data}, $nXM01);
push(@{$data}, $nXM02);
push(@{$data}, $nXMN0);
push(@{$data}, $nXMN01);
push(@{$data}, $nXMN02);
push(@{$data}, $nXMN1);
push(@{$data}, $nXMN11);
push(@{$data}, $nXMN12);
push(@{$data}, $nXMN2);
push(@{$data}, $nXMN21);
push(@{$data}, $nXMN22);
push(@{$data}, $nXMN3);
push(@{$data}, $nXMN31);
push(@{$data}, $nXMN32);
push(@{$data}, $nXMN4);
push(@{$data}, $nXMN41);
push(@{$data}, $nXMN42);
push(@{$data}, $nXMN5);
push(@{$data}, $nXMN51);
push(@{$data}, $nXMN52);

return $data;
}


#Log save-------------------------------------------------------
sub LOG_SAVE{
my $log_file = shift;
my $h = shift;
my $log = shift;

if(-e $log_file){
	open(my $lfh, ">>", $log_file) or die;
	print $lfh $log;
	close $lfh;
}
else{
	$log = $h.$log;
	open(my $lfh, ">", $log_file) or die;
	print $lfh $log;
	close $lfh;
}

}

#Result save-------------------------------------------------------
sub SAVE_result{
my $file = shift;
my $result = shift;

unless(-e $file){
	open(my $rfh, ">", $file) or die;
	print $rfh $result;
	close $rfh;
	print "! output file [$file]\n";
}

}

#Result adding-------------------------------------------------------
sub Adding_result{
my $file = shift;
my $result = shift;

if(-e $file){
	open(my $rfh, ">>", $file) or die;
	print $rfh $result;
	close $rfh;
#	print "! added results [$file]\n";
}
else{
	open(my $rfh, ">", $file) or die;
	print $rfh $result;
	close $rfh;
#	print "! added results [$file]\n";
}

}

#format file-------------------------------------------------------
sub Erase_file{
my $file = shift;

if(-e $file){
	system("rm $file");
}

}


#----------------------------------------------------------
sub File_select1{

my @files2;
my $q1;

my @files = glob("*");

foreach my $file (@files){
	if($file =~ /\.sam/){
		unless($file =~ /\.pl/ || $file =~ /\~/){
			push(@files2, $file);
		}
	}
}

print "\n--------------------------------------------------------------------------\n";
my $cnt0 = 0;
foreach my $file (@files2){
	print "[$cnt0] $file\n";
	$cnt0++;
}
print "--------------------------------------------------------------------------\n";

unless($q1){
	print "Select sam file: ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}
print "! [$files2[$q1]]\n";

$files2[$q1] =~ s/\.sam//;

return $files2[$q1];
}


#----------------------------------------------------------
sub Check_format_PE{
my $samfile = shift;

my $fh0;
if($samfile =~ /\.gz/){
	open($fh0, "gzip -dc $samfile |") or die;
}
else{
	open($fh0, "<", $samfile) or die;
}

my $read1;
my $cnt = 0;
my $abnormal = "FALSE";

#print "! cheking sam data format...\n";
while(my $line = <$fh0>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	my @A = split(/\t/, $line);
	my $numc = @A;
	
	if($numc >= 8){
		if($A[1] >= 256){
			next;
		}
		
		if($cnt%2 == 0){
			$read1 = $A[0];
		}
		else{
			if($read1 ne $A[0]){
				print "! unmatched read ID found : 1=[$read1], 2=[$A[0]]\n";
				$abnormal = "TRUE";
				last;
			}
		}
		
		$cnt++;
	}
}
close $fh0;

if($abnormal eq 'TRUE'){
	my $fh1;
	if($samfile =~ /\.gz/){
		open($fh1, "gzip -dc $samfile |") or die;
	}
	else{
		open($fh1, "<", $samfile) or die;
	}
	
	my $hash = {};
	my $seg = 10000000;
	my $add = $seg;
	$cnt = 0;
	my $cnt_2nd = 0;
	my $rev_sam;
	my $tmpfile = "_tmp_".$samfile;
	
	print "! reading [$samfile] ...\n";
	while(my $line = <$fh1>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		my @A = split(/\t/, $line);
		my $numc = @A;
		
		if($numc >= 8){
			$hash->{$A[0]}{ID} = 1;
			
			if($A[1] >= 256){
				$hash->{$A[0]}{secondary} .= $line."\n";
				$cnt_2nd++;
			}
		}
		else{
			$rev_sam .= $line."\n";
		}
		$cnt++;
	}
	close $fh1;
	
	if($rev_sam){
		open(my $rfh, ">", $tmpfile) or die;
		print $rfh $rev_sam;
		close $rfh;
	}
	
	my @IDs = keys(%{$hash});
	my $num_ID = @IDs;
	print "! [$cnt] lines, [$num_ID] reads, [$cnt_2nd] are secondary alignment\n";
	$cnt = 0;
	
	my $fh2;
	if($samfile =~ /\.gz/){
		open($fh2, "gzip -dc $samfile |") or die;
	}
	else{
		open($fh2, "<", $samfile) or die;
	}
	
	print "! correcting format...\n";
	my $cnt_done = 0;
	my $cnt_done2 = 0;
	my $pickup_rev_sam;
	while(my $line = <$fh2>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		my @A = split(/\t/, $line);
		my $numc = @A;
		
		if($numc >= 8){
			if($A[1] < 128){
				unless($hash->{$A[0]}{primary1}){
					$hash->{$A[0]}{primary1} = $line;
				}
				else{
					print "! error : duplicated primary alignment for [$A[0]] (1)\n";
					die;
				}
			}
			else{
				unless($hash->{$A[0]}{primary2}){
					$hash->{$A[0]}{primary2} = $line;
				}
				else{
					print "! error : duplicated primary alignment for [$A[0]] (2)\n";
					die;
				}
			}
			$cnt++;
		}
		
		if($cnt == $seg){
			my @nIDs;
			foreach my $id (@IDs){
				if($hash->{$id}{ID} == 1){
					if($hash->{$id}{primary1} && $hash->{$id}{primary2}){
						$pickup_rev_sam .= $hash->{$id}{primary1}."\n";
						$pickup_rev_sam .= $hash->{$id}{primary2}."\n";
						
						if($hash->{$id}{secondary}){
							$pickup_rev_sam .= $hash->{$id}{secondary};
						}
						
						$hash->{$id}{primary1} = "";
						$hash->{$id}{primary2} = "";
						$hash->{$id}{secondary} = "";
						$hash->{$id}{ID} = 2;
						$cnt_done++;
					}
					else{
						push(@nIDs, $id);
					}
				}
			}
			
			if($pickup_rev_sam){
				open(my $rfh, ">>", $tmpfile);
				print $rfh $pickup_rev_sam;
				close $rfh;
				
				$pickup_rev_sam = "";
				@IDs = @nIDs;
			}
			
			print " [$cnt_done] reads\n";
			$seg += $add;
		}
	}
	close $fh2;

	foreach my $id (@IDs){
		if($hash->{$id}{ID} == 1){
			if($hash->{$id}{primary1} && $hash->{$id}{primary2}){
				$pickup_rev_sam .= $hash->{$id}{primary1}."\n";
				$pickup_rev_sam .= $hash->{$id}{primary2}."\n";
				
				if($hash->{$id}{secondary}){
					$pickup_rev_sam .= $hash->{$id}{secondary};
				}
				
				$hash->{$id}{primary1} = "";
				$hash->{$id}{primary2} = "";
				$hash->{$id}{secondary} = "";
				$hash->{$id}{ID} = 2;
				$cnt_done++;
			}
		}
	}
	
	my $ignore_unpaired_reads = 1;
	if($ignore_unpaired_reads == 0){
		foreach my $id (@IDs){
			if($hash->{$id}{ID} == 1){
				if($hash->{$id}{primary1}){
					$pickup_rev_sam .= $hash->{$id}{primary1}."\n";
				}
				if($hash->{$id}{primary2}){
					$pickup_rev_sam .= $hash->{$id}{primary2}."\n";
				}
				if($hash->{$id}{secondary}){
					$pickup_rev_sam .= $hash->{$id}{secondary};
				}
				
				$hash->{$id}{ID} = 2;
				$cnt_done2++;
			}
		}
	}
	
	if($pickup_rev_sam){
		open(my $rfh, ">>", $tmpfile);
		print $rfh $pickup_rev_sam;
		close $rfh;
	}
	
	print "! total [$cnt_done] paired reads\n";
	
#	if(-e $tmpfile){
#		system("rm $samfile");
#		system("mv $tmpfile $samfile");
#	}
}

}

