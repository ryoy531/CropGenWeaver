#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;
use lib "$FindBin::Bin";
use Personal_annotg;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Gff3_merge2refs.pl version 1.10\n";
$version .= "last update: [2024\/1\/16]\n";
$version .= "copyright: Ryoichi Yano\n";

#print "$version\n";

#-------------------------------------------------------------------------------

my $sif = shift;
my $bin_iprscan_batch = shift;
my $bin_interproscan = shift;
my $bin_bdh = shift;
my $bin_makeblastdb = shift;
my $bin_blastn = shift;
my $bin_blastp = shift;
my $bin_gffread = shift;
my $lineage = shift;
my $genome = shift;
my $gff_base = shift;
my $gff_add = shift;
my $tpm_add = shift;
my $tpm_th = shift;
my $core = shift;
my $rfile2 = shift;
my $addsupple = shift;

my $script_path = $FindBin::Bin;
my $iprscan_add = "prep";

my $err = 0;
if(! $sif || ! -e $sif){
	print "! missing singularity container...\n";
	$err++;
}
if(! $bin_iprscan_batch){
	print "! missing Iprscan_batch...\n";
	$err++;
}
if(! $bin_interproscan){
	print "! missing interproscan.sh ...\n";
	$err++;
}
if(! $bin_bdh){
	print "! missing Blast_BDH.pl...\n";
	$err++;
}
if(! $bin_makeblastdb){
	print "! missing makeblastdb...\n";
	$err++;
}
if(! $bin_blastn){
	print "! missing blastn...\n";
	$err++;
}
if(! $bin_blastp){
	print "! missing blastp...\n";
	$err++;
}
if(! $bin_gffread){
	print "! missing gffread...\n";
	$err++;
}
if(! $lineage || ! -d $lineage){
	print "! missing busco lineage dir...\n";
	$err++;
}
if(! $genome || ! -e $genome){
	print "! missing genome fasta...\n";
	$err++;
}
if(! $gff_base || ! -e $gff_base){
	print "! missing gff_base...\n";
	$err++;
}
if(! $gff_add || ! -e $gff_add){
	print "! missing gff_add...\n";
	$err++;
}
if(! $tpm_add || ! -e $tpm_add){
	print "! missing TPM count table...\n";
	$err++;
}
if(! $rfile2){
	print "! missing result GFF name...\n";
	$err++;
}
if($err > 0){
	goto END;
}

if(! $addsupple){
	$addsupple = "false";
}
else{
	$addsupple = "true";
}
if(! $tpm_th || $tpm_th =~ /\D/){
	$tpm_th = 0.1;
}
if(! $core || $core =~ /\D/ || $core > 128){
	$core = 128;
}

$bin_gffread = Personal_annotg::Comma2space($bin_gffread);
my @ODB = split(/\//, $lineage);
my $dir_odb0 = $ODB[0]."/";
if($ODB[1]){
	$dir_odb0 .= $ODB[1];
}

my $pcnt_th = 80;
my $pcov_th = 1;
my $eval_th = 1e-30;

my $hmm_eval_th = 1e-3;
my $iprscan_th = 1e-20;

my $pcnt_th2 = 80;
my $pcov_th2 = 1;
my $eval_th2 = 1e-30;

my $wpath = getcwd();

my $analysis_log = "";
$analysis_log .= "\n------------------------------------------------------------------------------------\n";
$analysis_log .= "genome fasta           [$genome]\n";
$analysis_log .= "base gff3              [$gff_base]\n";
$analysis_log .= "additional gff3        [$gff_add] (*)\n";
$analysis_log .= "FPKM/TPM data for (*)  [$tpm_add]\n";
$analysis_log .= "FPKM/TPM threshold     [$tpm_th]\n";
$analysis_log .= "CPU thread             [$core]\n";
$analysis_log .= "------------------------------------------------------------------------------------\n\n";

print $analysis_log;

if($err == 0){
	my $prefix1 = $gff_base;
	if($prefix1 =~ /\.gff3/){
		$prefix1 =~ s/\.gff3//;
	}
	elsif($prefix1 =~ /\.gff/){
		$prefix1 =~ s/\.gff//;
	}
	
	my $prefix2 = $gff_add;
	if($prefix2 =~ /\.gff3/){
		$prefix2 =~ s/\.gff3//;
	}
	elsif($prefix2 =~ /\.gff/){
		$prefix2 =~ s/\.gff//;
	}
	
	#---------------------------------------------------------------------------//
	my $base_pep = $prefix1."_protein.fasta";
	my $base_rna = $prefix1."_exon.fasta";
	my $add_pep = $prefix2."_protein.fasta";
	my $add_rna = $prefix2."_exon.fasta";
	
	if(-e $tpm_add){
		Extract_valid_entry($gff_add, $tpm_add, $tpm_th);
	}
	
	unless(-e $base_pep && -e $base_rna){
		print "! converting gff to sequence [$gff_base]...\n";
		my $cmdgff = "$bin_gffread $gff_base -g $genome -w $base_rna -y $base_pep";
		print "! cmd=[$cmdgff]\n";
		if(system("$cmdgff") != 0){
			print "! failed.\n";
			die;
		}
	}
	else{
		print "\n! [$base_pep] [$base_rna] already exists. skip gffread...\n";
	}
	
	unless(-e $add_pep && -e $add_rna){
		print "! converting gff to sequence [$gff_add]...\n";
		my $cmdgff = "$bin_gffread $gff_add -g $genome -w $add_rna -y $add_pep";
		print "! cmd=[$cmdgff]\n";
		if(system("$cmdgff") != 0){
			print "! failed.\n";
			die;
		}
	}
	else{
		print "! [$add_pep] [$add_rna] already exists. skip gffread...\n";
	}
	
	Fasta_nameclean($base_pep);
	Fasta_nameclean($add_pep);
	
	my $gfrh_base = Gff_to_hash($gff_base);
	my $gfrh_add = Gff_to_hash($gff_add);
	
	my $hexon_base = $gfrh_base->{hexon};
	my $hexon_add = $gfrh_add->{hexon};
	
	$iprscan_add = "./iprscan5_batch/iprscan_result_all.txt";
	if(! -e $iprscan_add){
		my $cpu_iprscan = $core;
		if($cpu_iprscan > 64){
			$cpu_iprscan = 64;
		}
		my $cmd_iprscan = "$bin_iprscan_batch $bin_interproscan $add_pep $cpu_iprscan y > log_iprscan.txt 2>&1";		# 2 = Interproscan 5
		print "! start InterProscan... (may take a while)\n";
		print "! cmd=[$cmd_iprscan]\n";
		if(system($cmd_iprscan) != 0){
			print "! interproscan failed, stop script...\n";
			goto END;
		}
		else{
			print "! done.\n";
		}
	}
	
	my @GBi = glob("./iprscan5_batch/temp");
	if(@GBi){
		system("rm -R ./iprscan5_batch/temp > /dev/null 2>&1");
	}
	if(-e "./iprscan5_batch/input.fa"){
		system("rm ./iprscan5_batch/input.fa");
	}
	
	#--------------------------------------------//
	my $blst_prefix0 = PREFIX($base_pep);
	my $blst_prefix_t0 = PREFIX($base_rna);
	my $blst_prefix1 = PREFIX($add_pep);
	my $blst_prefix_t1 = PREFIX($add_rna);
	
	my $bcore = $core;
	if($bcore > 8){
		$bcore = 8;
	}
	
	my $BDcHp = "./Blast_BDH_".$blst_prefix1."_".$blst_prefix0."/BDconfidenthit_".$blst_prefix1."_pcnt-".$pcnt_th."_pcov-".$pcov_th."_Eval-".$eval_th.".csv";
	my $BDcHt = "./Blast_BDH_".$blst_prefix_t1."_".$blst_prefix_t0."/BDconfidenthit_".$blst_prefix_t1."_pcnt-".$pcnt_th2."_pcov-".$pcov_th2."_Eval-".$eval_th2.".csv";
	Blast_BDH_pipe($bin_bdh, $bin_makeblastdb, $bin_blastn, $bin_blastp, $BDcHp, $add_pep, $base_pep, $base_pep, "2 10 $pcnt_th $pcov_th $eval_th $core y pipe n");
	Blast_BDH_pipe($bin_bdh, $bin_makeblastdb, $bin_blastn, $bin_blastp, $BDcHt, $add_rna, $base_rna, $base_rna, "1 10 $pcnt_th2 $pcov_th2 $eval_th2 $bcore y pipe n");
	
	my $confidentP = {};
	my $confidentT = {};
	$confidentP = Makehash($BDcHp, $confidentP);
	$confidentT = Makehash($BDcHt, $confidentT);
	
	my @GBFs = glob("./Blast_BDH_*/*.fasta*");
	if(@GBFs){
		system("rm -R ./Blast_BDH_*/*.fasta* > /dev/null 2>&1");
	}
	
	#--------------------------------------------//
	my $busco_dir0 = $prefix2."_prot";
	my $busco_dir = "run_".$busco_dir0;
	my $busco_result = $busco_dir."/full_table_".$busco_dir0.".tsv";
	my $busco_result_base = "";
	
	my $hmm_version = 1;
	my $hmmsearch_result = "hmmsearch_busco_".$prefix2."_".$hmm_version.".txt";
	if($hmm_version eq '1'){
		my $hmm_lineage = $lineage."/hmms";
		my $prhmmsearch_dir = "hmmsearch_".$prefix2;
		
		my $core_hmm = $core;
		if($core > 32){
			$core_hmm = 32;
		}
		
		my @HMM = glob("$hmm_lineage/*");
		my $numHMM = @HMM;
		my $d = int($numHMM / $core_hmm) + 1;
		
		unless(-e $hmmsearch_result){
			unless(-e $prhmmsearch_dir){
				system("mkdir $prhmmsearch_dir");
			}
			
			print "\n! running hmmsearch for predicted protein sequences... (may take a while)\n";
			my $thrs = [];
			for(my $i = 0; $i < $core_hmm; $i++){
				my $t0 = $d * $i;
				my $t1 = $d * ($i + 1);
				
				my $cmd;
				my $subcnt = 0;
				for(my $j = $t0; $j < $t1; $j++){
					if($HMM[$j]){
						my @tmp = split(/\//, $HMM[$j]);
						my $ntmp = @tmp;
						$tmp[$ntmp - 1] =~ s/\.hmm//;
						my $hmmout = "$prhmmsearch_dir/$tmp[$ntmp - 1]".".out";
						my $hmmlog = "$prhmmsearch_dir/$tmp[$ntmp - 1]".".log";
						
						unless(-e $hmmout){
							$cmd .= "singularity exec --bind $dir_odb0,$wpath,$script_path $sif hmmsearch -o $hmmlog --domtblout $hmmout $HMM[$j] $add_pep\n";
							$subcnt++;
						}
					}
				}
				
				if($cmd){
					my $tmpsh = "_hmmsearch_$i.sh";
					SAVE($tmpsh, $cmd, "silent");
					my $thr = threads->new(\&CmdExe, $tmpsh, $i, $subcnt);
					push(@{$thrs}, $thr);
				}
			}
			
			foreach my $thr (@{$thrs}){
				$thr->join();
			}
			
			print "! collecting hmmsearch results...\n";
			my @OUTs = glob("./$prhmmsearch_dir/*.out");
			
			my $hmmr;
			foreach my $out (@OUTs){
				my $eachr = Purse($out);
				
				if($eachr){
					$hmmr .= $eachr;
				}
		#			else{
		#				print "! empty data : [$out]\n";
		#			}
			}
			
			SAVE($hmmsearch_result, $hmmr);
		}
		else{
			print "! [$hmmsearch_result] already exits, hmmsearch already done.\n";
		}
		
		$busco_result = "./analysis_add_pep/run_embryophyta_odb12/full_table.tsv";
		unless(-e $busco_result){
			my $cmd_busco = "singularity exec --bind $dir_odb0,$wpath,$script_path $sif busco -c $core -i $add_pep -o analysis_add_pep -l $lineage -m protein --offline --config /usr/config/config.ini > log_busco5.txt 2>&1";
			print "! running busco5 for additional protein sequences... (may take a while)\n";
			system($cmd_busco);
			
			unless(-e $busco_result){
				print "! error : missing busco5 output [$busco_result], abort script...\n";
				goto END;
			}
		}
		else{
			print "! [$busco_result] already exits, busco5 already done.\n";
		}
		
		$busco_result_base = "./analysis_base_pep/run_embryophyta_odb12/full_table.tsv";
		unless(-e $busco_result_base){
			my $cmd_busco = "singularity exec --bind $dir_odb0,$wpath,$script_path $sif busco -c $core -i $base_pep -o analysis_base_pep -l $lineage -m protein --offline --config /usr/config/config.ini >> log_busco5.txt 2>&1";
			print "! running busco5 for base protein sequences... (may take a while)\n";
			system($cmd_busco);
			
			unless(-e $busco_result_base){
				print "! error : missing busco5 output [$busco_result_base], abort script...\n";
				goto END;
			}
		}
		else{
			print "! [$busco_result_base] already exits, busco5 already done.\n";
		}
	}
	
	my $confidentH = Makehash_hmm($hmmsearch_result, $hmm_eval_th);
	my $confidentB = Makehash_busco($busco_result, $hmm_version);
	my $confidentI = Makehash_iprscan($iprscan_add, $iprscan_th);
#	my $confidentF = Makehash_fpkm_ctab($tpm_add, $tpm_th);
	my $confidentF = Makehash_fpkm($tpm_add, $tpm_th);
	my $hbusco_base = Makehash_busco($busco_result_base, $hmm_version);
	
	#--------------------------------------------//
	print "\n! searching for genes that are absent in [$gff_base]...\n";
	my $hT_add = $gfrh_add->{transcript};
	my $t2g_add = $gfrh_add->{t2g};
	my $g2t_add = $gfrh_add->{g2t};
	my @TID_add = keys(%{$hT_add});
	@TID_add = sort {$a cmp $b} @TID_add;
	
	my $t2g_base = $gfrh_base->{t2g};
	my $g2t_base = $gfrh_base->{g2t};
	
	my $cnt_total = 0;
	my $cnt_hmm = 0;
	my $cnt_absent = 0;
	my $cnt_lowFPKM = 0;
	my $cnt_replace = 0;
	my $cnt_fragmented = 0;
	my $cnt_add = 0;
	my $cnt_remove = 0;
	my $hsgid = {};
	my $hstid = {};
	my $hexmod = {};
	my $hrm_base = {};
	my $gid_supple = "";
	foreach my $tid_add (@TID_add){
		$cnt_total++;
		
		my $gid_add = $t2g_add->{$tid_add};
		unless($confidentF->{$gid_add}){
			$cnt_lowFPKM++;
			next;
		}
#		if($confidentB->{F}{$tid_add}){		#Fragmented
#			$cnt_fragmented++;
#			next;
#		}
		
		unless($confidentI->{$tid_add}{num}){
			$confidentI->{$tid_add}{num} = 0;
		}
		
#		if($confidentH->{$tid_add} || $confidentB->{pass}{$tid_add}){			#only look for transcripts with known protein domain
		if($confidentH->{$tid_add} || $confidentI->{$tid_add}{num} >= 1){		#only look for transcripts with known protein domain and/or InterPro domain
			
			$cnt_hmm++;
#			my $judge1 = Find_overlapping_position($confidentP->{$tid_add}, $tid_add, $gfrh_add, $gfrh_base, "P");		#return 'TRUE' if positions of homologues overlap
#			my $judge2 = Find_overlapping_position($confidentT->{$tid_add}, $tid_add, $gfrh_add, $gfrh_base, "T");		#return 'TRUE' if positions of homologues overlap
			
			my $cnt_true = 0;
			if($confidentP->{$tid_add}){
				my $AoLE1 = $hexon_add->{$tid_add};
				
				my @L = split(/\n/, $confidentP->{$tid_add});
				
#		1=[additional_protein]	2=[base_protein]	[1] length	[2] length	[1] alignment length	[2] alignment length	[1] %identity	[2] %identity	[1] %coverage	[2] %coverage	[1] score	[2] score	[1] Eval	[2] Eval	k	l
#		evm10.t1	g8.t1	553	571	552	552	100	100	99.82	96.67	1140	1140	0	0	0	0
#		evm100.t1	NA	-	-	-	-	-	-	-	-	-	-				
				
				my $htmp_base = {};
				foreach my $l (@L){
					my @A = split(/\t/, $l);
					my $tid_base = $A[1];
					my $gid_base = $t2g_base->{$A[1]};
					my $AoLE2 = $hexon_base->{$A[1]};
					
					if($AoLE1->[0][4] eq $AoLE2->[0][4] && $AoLE1->[0][3] eq $AoLE2->[0][3]){		#if both chromosome and strand are identical...
						my $compdata = Compare_exon_structure($tid_add, $A[1], $AoLE1, $AoLE2, $AoLE1->[0][3], $AoLE2->[0][3], 400, 500, 0.1);
						
						if($compdata->{judge} eq 'true'){
							$htmp_base->{$gid_base} .= $l."\n";
							$cnt_true++;
						}
					}
				}
				
				if($cnt_true > 0){
					my @GIDbase = keys(%{$htmp_base});
					my $AoGIDin = [];
					my $hincluded = {};
					my $cnt_included = 0;
					foreach my $gid_base (@GIDbase){
						my @eachL = split(/\n/, $htmp_base->{$gid_base});
						my $cntsub_total = 0;
						my $cntsub_included = 0;
						my $priority_score = 0;
						foreach my $l (@eachL){
							my @A = split(/\t/, $l);
							my $identity_add = $A[6];
							my $identity_base = $A[7];
							my $coverage_add = $A[8];
							my $coverage_base = $A[9];
							my $tid_base = $A[1];
							my $gid_base = $t2g_base->{$A[1]};
							my $gid_add = $t2g_add->{$tid_add};
							
							if(! $hbusco_base->{pass}{$tid_base} && $identity_base >= 95 && $identity_add >= 95){
								if($hbusco_base->{F}{$tid_base} && $confidentB->{pass}{$tid_add}){
									$priority_score += 10 / $coverage_base;
									$cntsub_included++;
								}
#								elsif($coverage_add < 80 && $coverage_base >= 99){
#									$priority_score += 1 / $coverage_base;
#									$cntsub_included++;
#								}
							}
							$cntsub_total++;
						}
						
						if($cntsub_total == $cntsub_included){			# all tid_base are included within the tid_add
							my @tmpin0;
							push(@tmpin0, $gid_base);
							push(@tmpin0, $priority_score);
							push(@{$AoGIDin}, \@tmpin0);
							
							$hincluded->{$gid_base} = 1;
							$cnt_included++;
						}
					}
					
					my @GIDadditive;
					my $cnt_additive = 0;
					foreach my $gid_base (@GIDbase){
						my @eachL = split(/\n/, $htmp_base->{$gid_base});
						my $cntsub_match = 0;
						foreach my $l (@eachL){
							my @A = split(/\t/, $l);
							my $identity_add = $A[6];
							my $identity_base = $A[7];
							my $coverage_add = $A[8];
							my $coverage_base = $A[9];
							my $tid_base = $A[1];
							my $gid_base = $t2g_base->{$A[1]};
							my $gid_add = $t2g_add->{$tid_add};
							
							if(! $hincluded->{$gid_base} && $identity_base >= 95 && $identity_add >= 95 && $coverage_add < 80){
								$cntsub_match++;
							}
						}
						
						if($cntsub_match > 0){							# tid_add is matched with some tid_base
							push(@GIDadditive, $gid_base);
							$cnt_additive++;
						}
					}
					
					if($cnt_additive == 0 && $cnt_included > 0){
						@{$AoGIDin} = sort {$b->[1] <=> $a->[1]} @{$AoGIDin};
						
						for(my $i = 0; $i < $cnt_included; $i++){
							my $gid_base = $AoGIDin->[$i][0];
							
							if($i == 0){
								$hexmod->{replace}{$gid_base} .= $tid_add."\n";
								$cnt_replace++;
								
								# [example]
								#  base ------------------------------>
								#       |||||||||||||||||||||||| |||| |
								#  add  ------------------------------------------------------------->
							}
							else{
								unless($hrm_base->{$gid_base}){
									$hrm_base->{$gid_base} = 1;			# removed from base.gff
									$cnt_remove++;
								}
							}
						}
					}
					elsif($cnt_additive == 1 && $cnt_included > 0){
						foreach my $tmpin0 (@{$AoGIDin}){
							my $gid_base = $tmpin0->[0];
							unless($hrm_base->{$gid_base}){
								$hrm_base->{$gid_base} = 1;				# removed from base.gff
								$cnt_remove++;
							}
						}
						
						my $gid_base = $GIDadditive[0];
						$hexmod->{addvariant}{$gid_base} .= $tid_add."\n";
						$cnt_add++;
						
						# [example]
						#  base ------------------------------>
						#          ||||||||||||
						#  add  ------------------------------------------------------------->
					}
					elsif($cnt_additive == 1 && $cnt_included == 0){
						my $gid_base = $GIDadditive[0];
						$hexmod->{addvariant}{$gid_base} .= $tid_add."\n";
						$cnt_add++;
						
						# [example]
						#  base ------------------------------>
						#          ||||||||||||
						#  add  ------------------------------------------------------------->
					}
					else{
						if($addsupple eq 'true' && $t2g_add->{$tid_add}){
							if($cnt_additive > 0){
								my $gid_base = $GIDadditive[0];
								$hexmod->{addvariant}{$gid_base} .= $tid_add."\n";		# change to add
								$cnt_add++;
		#						$cnt_true = 0;		# change to add
							}
							elsif($cnt_included > 0){
		#						foreach my $tmpin0 (@{$AoGIDin}){
		#							my $gid_base = $tmpin0->[0];
		#							unless($hrm_base->{$gid_base}){
		#								$hrm_base->{$gid_base} = 1;				# change to removed from base.gff
		#								$cnt_remove++;
		#							}
		#						}
								
								my $gid_base = $GIDadditive[0];
								$hexmod->{addvariant}{$gid_base} .= $tid_add."\n";
								$cnt_add++;
							}
							else{
								$cnt_true = 0;		# change to add
							}
						}
					}
				}
			}
			
			my $disableT = 1;
			if($confidentT->{$tid_add} && $cnt_true == 0 && $disableT == 0){
				my $AoLE1 = $hexon_add->{$tid_add};
				
				my @L = split(/\n/, $confidentT->{$tid_add});
				foreach my $l (@L){
					my @A = split(/\t/, $l);
					my $AoLE2 = $hexon_base->{$A[1]};
					
					if($AoLE1->[0][4] eq $AoLE2->[0][4] && $AoLE1->[0][3] eq $AoLE2->[0][3]){		#if both chromosome and strand are identical...
						my $compdata = Compare_exon_structure($tid_add, $A[1], $AoLE1, $AoLE2, $AoLE1->[0][3], $AoLE2->[0][3], 400, 500, 0.1);
						
						if($compdata->{judge} eq 'true'){
							$cnt_true++;
							last;
						}
					}
				}
			}
			
#			if($judge1 eq 'false' && $judge2 eq 'false'){
#			if($cnt_true == 0 && $judge1 eq 'false' && $judge2 eq 'false'){
			if($cnt_true == 0){
				$cnt_absent++;
				
				my $gid_add = $t2g_add->{$tid_add};
				$hsgid->{$gid_add} = 1;
				$hstid->{$tid_add} = 1;
			}
		}
	}
	
	my $retroTE_add;
	my $cnt_retroTE_add1 = 0;
	my $cnt_retroTE_add2 = 0;
	foreach my $tid_add (@TID_add){
		if($confidentI->{$tid_add}{retroTE}){
			if(! $hstid->{$tid_add}){
				$retroTE_add .= $confidentI->{$tid_add}{retroTE};
				$cnt_retroTE_add1++;
			}
			else{
				$cnt_retroTE_add2++;
			}
		}
	}
	
	print "! [$cnt_total] transcripts in [$gff_add]\n";
	print "! [$cnt_lowFPKM] skipped due to low FPKM\n";
	print "! [$cnt_fragmented] skipped because hint transcript is Fragmented\n";
	print "! [$cnt_hmm] have known protein domain(s)\n";
	print "! [$cnt_absent] are absent in [$gff_base]\n";
	print "! [$cnt_replace] replace gene in [$gff_base]\n";
	print "! [$cnt_remove] removed because included within hint transcript\n";
	print "! [$cnt_add] transcript add to gene in [$gff_base]\n";
	print "! [$cnt_retroTE_add2] carry retroTE-related domain (absent from base, added)\n";
	print "! [$cnt_retroTE_add1] carry retroTE-related domain (present in base, NOT added)\n";
	
#	SAVE("retroTE_NOTadd_iprscan.txt", $retroTE_add);
	
	#--------------------------------------------//
	print "\n! integrating gff data...\n";
#	$hash->{gene}{$gid} = join("\t", @A);
#	$hash->{SID}{$gid} = $A[0];
#	$hash->{transcript}{$tid} = join("\t", @A);
#	$hash->{t2g}{$tid} = $gid;
#	$hash->{g2t}{$gid} .= $tid."\n";
#	$hash->{SID}{$tid} = $A[0];
#	$hash->{other}{$tid} .= join("\t", @A)."\n";
#	$hash->{CDSlen}{$tid} += abs($A[4] - $A[3]);
#	$hash->{trpos0}{$tid} = $A[3];
#	$hash->{trpos1}{$tid} = $A[4];
#	$hash->{gpos0}{$gid} = $A[3];
#	$hash->{gpos1}{$gid} = $A[4];
	
#	chr01	UT_naro	gene		27291	51861	.	+	.	ID=g1
#	chr01	UT_naro	transcript	27291	51861	.	+	.	ID=g1.t1;Parent=g1
#	chr01	UT_naro	exon		27291	27492	.	+	.	ID=g1.t1.exon;Parent=g1.t1
#	chr01	UT_naro	start_codon	27433	27435	.	+	0	Parent=g1.t1
#	chr01	UT_naro	CDS			27433	27492	.	+	0	ID=g1.t1.cds;Parent=g1.t1
#	chr01	UT_naro	exon		27669	27991	.	+	.	ID=g1.t1.exon;Parent=g1.t1
#	chr01	UT_naro	CDS			27669	27991	.	+	0	ID=g1.t1.cds;Parent=g1.t1
#	chr01	UT_naro	exon		28622	28725	.	+	.	ID=g1.t1.exon;Parent=g1.t1
#	chr01	UT_naro	CDS			28622	28725	.	+	1	ID=g1.t1.cds;Parent=g1.t1
	
	my @GID_add = keys(%{$hsgid});
	@GID_add = sort {$a cmp $b} @GID_add;
	
	my $gfrh_mod = {};
	my $mod_history = "gid_base,modification,tid_add,ntid\n";
	
	my $selected_gff_add;
	foreach my $gid (@GID_add){
		my @eachTID = split(/\n/, $g2t_add->{$gid});
		my $AoTA = [];
		my $max_pos = 0;
		my $min_pos = 100000000000;
		foreach my $tid_add (@eachTID){
			if($hstid->{$tid_add}){
				my $prot_len = int($gfrh_add->{CDSlen}{$tid_add} / 3);
				if($prot_len >= 10){
					my @tmpA;
					push(@tmpA, $tid_add);
					push(@tmpA, $prot_len);
					push(@{$AoTA}, \@tmpA);
					
					if($gfrh_add->{trpos0}{$tid_add} < $min_pos){
						$min_pos = $gfrh_add->{trpos0}{$tid_add};
					}
					if($gfrh_add->{trpos1}{$tid_add} > $max_pos){
						$max_pos = $gfrh_add->{trpos1}{$tid_add};
					}
				}
			}
		}
		
		if(@{$AoTA}){
			my @GB0 = split(/\t/, $gfrh_add->{gene}{$gid});
			$GB0[3] = $min_pos;
			$GB0[4] = $max_pos;
			$gfrh_mod->{gene}{$gid} = join("\t", @GB0);
			$gfrh_mod->{gpos0}{$gid} = $min_pos;
			$gfrh_mod->{gpos1}{$gid} = $max_pos;
			$gfrh_mod->{SID}{$gid} = $gfrh_add->{SID}{$gid};
			
			$selected_gff_add .= $gfrh_add->{gene}{$gid}."\n";
			
			@{$AoTA} = sort {$b->[1] <=> $a->[1]} @{$AoTA};
			my $variant_num = 1;
			foreach my $tmpA (@{$AoTA}){
				my $tid_add = $tmpA->[0];
				my $ntid = $gid.".t".$variant_num;
				$mod_history .= "$gid,add,$tid_add,$ntid\n";
				
				$gfrh_mod->{transcript}{$ntid} = Replace_Gff_column($gfrh_add->{transcript}{$tid_add}, 8, $tid_add, $ntid, $gid, "transcript");
				$gfrh_mod->{other}{$ntid} = Replace_Gff_column($gfrh_add->{other}{$tid_add}, 8, $tid_add, $ntid, $gid, "other");
				$gfrh_mod->{g2t}{$gid} .= $ntid."\n";
				$gfrh_mod->{t2g}{$ntid} .= $gid;
				$variant_num++;
			}
		}
	}
	
	my $rfile1 = "selected_present_in-".$prefix2."_absent_in-".$prefix1.".gff3";
	SAVE($rfile1, $selected_gff_add);
	
	my $gfrh_base_gene = $gfrh_base->{gene};
	my @GID_base = keys(%{$gfrh_base_gene});
	@GID_base = sort {$a cmp $b} @GID_base;
	
	foreach my $gid (@GID_base){
		if($hexmod->{replace}{$gid}){
			my @TA = split(/\n/, $hexmod->{replace}{$gid});
			my $AoTA = [];
			my $max_pos = 0;
			my $min_pos = 100000000000;
			my $annot_method;
			foreach my $tid_add (@TA){
				my $prot_len = int($gfrh_add->{CDSlen}{$tid_add} / 3);
				if($prot_len >= 10){
					my @tmpA;
					push(@tmpA, $tid_add);
					push(@tmpA, $prot_len);
					push(@{$AoTA}, \@tmpA);
					
					if($gfrh_add->{trpos0}{$tid_add} < $min_pos){
						$min_pos = $gfrh_add->{trpos0}{$tid_add};
					}
					if($gfrh_add->{trpos1}{$tid_add} > $max_pos){
						$max_pos = $gfrh_add->{trpos1}{$tid_add};
					}
					
					my $gid_add = $gfrh_add->{t2g}{$tid_add};
					$annot_method = $gfrh_add->{annot}{$gid_add}
				}
			}
			
			unless(@{$AoTA}){
				$gfrh_mod->{gene}{$gid} = $gfrh_base->{gene}{$gid};
				$gfrh_mod->{gpos0}{$gid} = $gfrh_base->{gpos0}{$gid};
				$gfrh_mod->{gpos1}{$gid} = $gfrh_base->{gpos1}{$gid};
				$gfrh_mod->{SID}{$gid} = $gfrh_base->{SID}{$gid};
				
				my @TID = split(/\n/, $g2t_base->{$gid});
				foreach my $tid (@TID){
					$gfrh_mod->{transcript}{$tid} = $gfrh_base->{transcript}{$tid};
					$gfrh_mod->{other}{$tid} = $gfrh_base->{other}{$tid};
					$gfrh_mod->{g2t}{$gid} .= $tid."\n";
					$gfrh_mod->{t2g}{$tid} .= $gid;
				}
				next;
			}
			
			my @GB0 = split(/\t/, $gfrh_base->{gene}{$gid});
#			$GB0[1] .= "_".$annot_method;
			$GB0[3] = $min_pos;
			$GB0[4] = $max_pos;
			$gfrh_mod->{gene}{$gid} = join("\t", @GB0);
			$gfrh_mod->{gpos0}{$gid} = $min_pos;
			$gfrh_mod->{gpos1}{$gid} = $max_pos;
			$gfrh_mod->{SID}{$gid} = $gfrh_base->{SID}{$gid};
			
			@{$AoTA} = sort {$b->[1] <=> $a->[1]} @{$AoTA};
			my $variant_num = 1;
			foreach my $tmpA (@{$AoTA}){
				my $tid_add = $tmpA->[0];
				my $ntid = $gid.".t".$variant_num;
				$mod_history .= "$gid,replace,$tid_add,$ntid\n";
				
				$gfrh_mod->{transcript}{$ntid} = Replace_Gff_column($gfrh_add->{transcript}{$tid_add}, 8, $tid_add, $ntid, $gid, "transcript");
				$gfrh_mod->{other}{$ntid} = Replace_Gff_column($gfrh_add->{other}{$tid_add}, 8, $tid_add, $ntid, $gid, "other");
				$gfrh_mod->{g2t}{$gid} .= $ntid."\n";
				$gfrh_mod->{t2g}{$ntid} .= $gid;
				$variant_num++;
			}
		}
		else{
			if($hexmod->{addvariant}{$gid}){
				my @TA = split(/\n/, $hexmod->{addvariant}{$gid});
				my $AoTA = [];
				my $max_pos = 0;
				my $min_pos = 100000000000;
				foreach my $tid_add (@TA){
					my $prot_len = int($gfrh_add->{CDSlen}{$tid_add} / 3);
					if($prot_len >= 10){
						my @tmpA;
						push(@tmpA, $tid_add);
						push(@tmpA, $prot_len);
						push(@tmpA, "add");
						push(@{$AoTA}, \@tmpA);
						
						if($gfrh_add->{trpos0}{$tid_add} < $min_pos){
							$min_pos = $gfrh_add->{trpos0}{$tid_add};
						}
						if($gfrh_add->{trpos1}{$tid_add} > $max_pos){
							$max_pos = $gfrh_add->{trpos1}{$tid_add};
						}
					}
				}
				
				my @TID = split(/\n/, $g2t_base->{$gid});
				foreach my $tid (@TID){
					my $prot_len = int($gfrh_base->{CDSlen}{$tid} / 3);
					my @tmpA;
					push(@tmpA, $tid);
					push(@tmpA, $prot_len);
					push(@tmpA, "original");
					push(@{$AoTA}, \@tmpA);
					
					if($gfrh_base->{trpos0}{$tid} < $min_pos){
						$min_pos = $gfrh_base->{trpos0}{$tid};
					}
					if($gfrh_base->{trpos1}{$tid} > $max_pos){
						$max_pos = $gfrh_base->{trpos1}{$tid};
					}
				}
				
				my @GB0 = split(/\t/, $gfrh_base->{gene}{$gid});
				$GB0[3] = $min_pos;
				$GB0[4] = $max_pos;
				$gfrh_mod->{gene}{$gid} = join("\t", @GB0);
				$gfrh_mod->{gpos0}{$gid} = $min_pos;
				$gfrh_mod->{gpos1}{$gid} = $max_pos;
				$gfrh_mod->{SID}{$gid} = $gfrh_base->{SID}{$gid};
				
				@{$AoTA} = sort {$b->[1] <=> $a->[1]} @{$AoTA};
				my $variant_num = 1;
				foreach my $tmpA (@{$AoTA}){
					my $ntid = $gid.".t".$variant_num;
					$gfrh_mod->{g2t}{$gid} .= $ntid."\n";
					$gfrh_mod->{t2g}{$ntid} .= $gid;
					
					if($tmpA->[2] eq 'add'){
						my $tid_add = $tmpA->[0];
						$mod_history .= "$gid,add_variant,$tid_add,$ntid\n";
						
						$gfrh_mod->{transcript}{$ntid} = Replace_Gff_column($gfrh_add->{transcript}{$tid_add}, 8, $tid_add, $ntid, $gid, "transcript");
						$gfrh_mod->{other}{$ntid} = Replace_Gff_column($gfrh_add->{other}{$tid_add}, 8, $tid_add, $ntid, $gid, "other");
					}
					else{
						my $tid = $tmpA->[0];
						$mod_history .= "$gid,$tmpA->[2],$tid,$ntid\n";
						
						$gfrh_mod->{transcript}{$ntid} = Replace_Gff_column($gfrh_base->{transcript}{$tid}, 8, $tid, $ntid, $gid, "transcript");
						$gfrh_mod->{other}{$ntid} = Replace_Gff_column($gfrh_base->{other}{$tid}, 8, $tid, $ntid, $gid, "other");
					}
					$variant_num++;
				}
			}
			else{
				$gfrh_mod->{gene}{$gid} = $gfrh_base->{gene}{$gid};
				$gfrh_mod->{gpos0}{$gid} = $gfrh_base->{gpos0}{$gid};
				$gfrh_mod->{gpos1}{$gid} = $gfrh_base->{gpos1}{$gid};
				$gfrh_mod->{SID}{$gid} = $gfrh_base->{SID}{$gid};
				
				my @TID = split(/\n/, $g2t_base->{$gid});
				foreach my $tid (@TID){
					$gfrh_mod->{transcript}{$tid} = $gfrh_base->{transcript}{$tid};
					$gfrh_mod->{other}{$tid} = $gfrh_base->{other}{$tid};
					$gfrh_mod->{g2t}{$gid} .= $tid."\n";
					$gfrh_mod->{t2g}{$tid} .= $gid;
				}
			}
		}
	}
	
	SAVE("modified_gff_history.csv", $mod_history);
	
	my $gfrh_mod_gene = $gfrh_mod->{gene};
	my @MGID = keys(%{$gfrh_mod_gene});
	@MGID = sort {$a cmp $b} @MGID;
	
	my $AoMG = [];
	foreach my $gid (@MGID){
		my @tmpG;
		push(@tmpG, $gid);
		push(@tmpG, $gfrh_mod->{SID}{$gid});
		push(@tmpG, $gfrh_mod->{gpos0}{$gid});
		push(@{$AoMG}, \@tmpG);
	}
	
	@{$AoMG} = sort {$a->[2] <=> $b->[2]} @{$AoMG};
	@{$AoMG} = sort {$a->[1] cmp $b->[1]} @{$AoMG};
	
	my $cnt_final_gene = 0;
	my $cnt_final_transcript = 0;
	my $mgff_Chr;
	my $mgff_uns;
	my $mgff_chl;
	my $mgff_mit;
	my $mgff_other;
	foreach my $tmpG (@{$AoMG}){
		my $gid = $tmpG->[0];
		if($hrm_base->{$gid}){
			next;
		}
		
		my @TID = split(/\n/, $gfrh_mod->{g2t}{$gid});
		$cnt_final_gene++;
		
		if($tmpG->[1] =~ /chr/i){
			$mgff_Chr .= $gfrh_mod->{gene}{$gid}."\n";
			
			foreach my $tid (@TID){
				$mgff_Chr .= $gfrh_mod->{transcript}{$tid}."\n";
				$mgff_Chr .= $gfrh_mod->{other}{$tid};
				$cnt_final_transcript++;
			}
		}
		elsif($tmpG->[1] =~ /unanchored/i){
			$mgff_uns .= $gfrh_mod->{gene}{$gid}."\n";
			
			foreach my $tid (@TID){
				$mgff_uns .= $gfrh_mod->{transcript}{$tid}."\n";
				$mgff_uns .= $gfrh_mod->{other}{$tid};
				$cnt_final_transcript++;
			}
		}
		elsif($tmpG->[1] =~ /chloro/i){
			$mgff_chl .= $gfrh_mod->{gene}{$gid}."\n";
			
			foreach my $tid (@TID){
				$mgff_chl .= $gfrh_mod->{transcript}{$tid}."\n";
				$mgff_chl .= $gfrh_mod->{other}{$tid};
				$cnt_final_transcript++;
			}
		}
		elsif($tmpG->[1] =~ /mito/i){
			$mgff_mit .= $gfrh_mod->{gene}{$gid}."\n";
			
			foreach my $tid (@TID){
				$mgff_mit .= $gfrh_mod->{transcript}{$tid}."\n";
				$mgff_mit .= $gfrh_mod->{other}{$tid};
				$cnt_final_transcript++;
			}
		}
		else{
			$mgff_other .= $gfrh_mod->{gene}{$gid}."\n";
			
			foreach my $tid (@TID){
				$mgff_other .= $gfrh_mod->{transcript}{$tid}."\n";
				$mgff_other .= $gfrh_mod->{other}{$tid};
				$cnt_final_transcript++;
			}
		}
	}
	
	my $modified_gff_base = "##gff-version 3\n";
	if($mgff_Chr){
		$modified_gff_base .= $mgff_Chr;
	}
	if($mgff_uns){
		$modified_gff_base .= $mgff_uns;
	}
	if($mgff_chl){
		$modified_gff_base .= $mgff_chl;
	}
	if($mgff_mit){
		$modified_gff_base .= $mgff_mit;
	}
	if($mgff_other){
		$modified_gff_base .= $mgff_other;
	}
	
	SAVE($rfile2, $modified_gff_base);
	print "! [$cnt_final_gene] gene\n";
	print "! [$cnt_final_transcript] transcript\n";
	
	#gffread----------------------------------------------------------------//
	my $rpref2 = Personal_annotg::Path2name($rfile2);
	$rpref2 = Personal_annotg::File2prefix($rpref2);
	my $exon_fasta0 = $rpref2."_exon.fasta";
	my $cds_fasta0 = $rpref2."_cds.fasta";
	my $protein_fasta0 = $rpref2."_protein.fasta";

	if(-e $rfile2){
		print "\n! converting gff to sequence...\n";
		my $cmd = "$bin_gffread $rfile2 -g $genome -w $exon_fasta0 -x $cds_fasta0 -y $protein_fasta0";
		print "! cmd=[$cmd]\n";
		if(system("$cmd") != 0){
			print "! failed.\n";
		}
	}
	else{
		print "! missing some gff3, skip gffread...\n";
	}

	if(-e $protein_fasta0){
		print "\n! fixing protein sequences...\n";
		Fix_proteinseq($protein_fasta0);	#remove "." at the end of protein sequence which is attached by gffread
	}
	#---------------------------------------------------------------------------//
}

END:{
	print "\n! End of script.\n\n";
}


################################################################################
#-------------------------------------------------------------------------------
sub Fix_proteinseq{
my $fasta = shift;

#print "! reading [$fasta]...\n";
open(my $fh, "<", $fasta);
my $ID;
my $seq;
my $r;
my $nr = {};
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\>/){
		if($seq){
			$r .= ">".$ID."\n".$seq;
		}
		
		$ID = $line;						#transcript ID
		$ID =~ s/\>//;
		$seq = "";
		
		if($ID =~ /\.t/){
			my @tmp = split(/\.t/, $ID);	#gene ID
			$nr->{$tmp[0]} = 1;
		}
		$cnt++;
	}
	else{
		$line =~ s/\.//g;
		if($line){
			$seq .= $line."\n";
		}
	}
}
close $fh;

if($seq){
	$r .= ">".$ID."\n".$seq;
}

my @NR = keys(%{$nr});
my $numNR = @NR;

print "! [$fasta] | [$cnt] sequences with [$numNR] genes found.\n";

open(my $rfh, ">", $fasta);
print $rfh $r;
close $rfh;

}


#-------------------------------------------------------------------------------
sub Extract_valid_entry{
my ($gff3, $tpm_add, $tpm_th) = @_;

my $hexpg = {};
if(-e $tpm_add && $tpm_add =~ /\.csv/){
	print "! [$tpm_add] = true\n";
	my $cnt = 0;
	open(my $fh, "<", $tpm_add) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
#		[*assume input is FPKM matrix in csv format like below]
#		gene_id	calli_3w	dryseed	1d_imbibed_seed	3d_imbibed_seed_2nd	7d_seedling_cotyledon
#		evm.TU.chr01.1	63.610584	19.038095	46.697235	31.358873	21.580469
#		evm.TU.chr01.2	6.156193	18.817335	13.362534	21.717905	63.439598
#		evm.TU.chr01.3	10.687659	8.408202	10.784989	13.796416	23.023493
#		evm.TU.chr01.4	53.529938	26.506964	35.866589	70.880997	185.033569
		
		if($line =~ /gene_id/){
			next;
		}
		
		my @A = split(/,/, $line);
		my $cnt_fpkm = 0;
		foreach my $val (@A){
			if($val !~ /[a-z]/i && $val >= $tpm_th){
				$cnt_fpkm = 1;
			}
		}
		
		if($cnt_fpkm > 0){
			$hexpg->{$A[0]} = 1;
			$cnt++;
		}
	}
	close $fh;
	print "! [$cnt] with FPKM >= $tpm_th at least in 1 sample\n";
}
elsif(-e $tpm_add && $tpm_add =~ /\.tsv/){
	print "! [$tpm_add] = true\n";
	my $cnt = 0;
	open(my $fh, "<", $tpm_add) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
#		[*assume input is stringtie's native output]
#		Gene ID	Gene Name	Reference	Strand	Start	End	Coverage	FPKM	TPM
#		evm.TU.chr01.1	-	***	+	49611	50340	0	0	0
#		evm.TU.chr01.5	-	***	-	84162	84728	14.737213	0.047715	0.058237
#		evm.TU.chr01.2	-	***	-	72212	77988	1132.640625	3.667197	4.475815
#		evm.TU.chr01.3	-	***	+	78928	79392	20.898924	0.067665	0.082586
		
		if($line =~ /Gene/ && $line =~ /FPKM/){
			next;
		}
		
		my @A = split(/\t/, $line);
		my $cnt_fpkm = 0;
		if(defined $A[7] && $A[7] !~ /[a-z]/i && $A[7] >= $tpm_th){
			$cnt_fpkm = 1;
		}
		
		if($cnt_fpkm > 0){
			$hexpg->{$A[0]} = 1;
			$cnt++;
		}
	}
	close $fh;
	print "! [$cnt] with FPKM >= $tpm_th at least in 1 sample\n";
}

my $hgff = {};
my $cnt_gene = 0;
my @GID;
if(-e $gff3){
	print "! reading information from [$gff3]...\n";
	open(my $fh, "<", $gff3) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		$line =~ s/\"//g;
		
		if($line =~ /\#/ || ! $line){
			next;
		}
		
		my @A = split(/\t/, $line);
		my @tag = split(/\;/, $A[8]);
		my $gid;
		my $tid;
		my $name_evm;
		
		unless($A[2]){
			print "! missing col [$gff3] : $line\n";
			die;
		}
		
		if($A[2] eq 'gene'){
			foreach my $val (@tag){
				if($val =~ /ID\=/){
					$gid = $val;
					$gid =~ s/ID\=//;
				}
				elsif($val =~ /Name\=EVM/){
					$name_evm = $val;
					$name_evm =~ s/Name\=EVM//;
				}
			}
			
	#		if($name_evm){
	#			$A[8] = "ID\=".$gid.";Note\=EVM";
	#		}
	#		else{
				$A[8] = "ID\=".$gid;
	#		}
			$hgff->{gff}{$gid} .= join("\t", @A)."\n";
			push(@GID, $gid);
			$cnt_gene++;
		}
		elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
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
			
			$A[2] = "transcript";
			$A[8] = "ID\=".$tid.";Parent\=".$gid;
			
			$hgff->{gff}{$gid} .= join("\t", @A)."\n";
			$hgff->{tid}{$gid}{$tid} = 1;
			$hgff->{g2t}{$gid} .= $tid."\n";
			$hgff->{t2g}{$tid} = $gid;
		}
		else{
			foreach my $val (@tag){
				if($val =~ /Parent\=/){
					$tid = $val;
					$tid =~ s/Parent\=//;
					last;
				}
			}
			
			unless($tid){
				foreach my $val (@tag){
					if($val =~ /grp\=/){
						$tid = $val;
						$tid =~ s/grp\=//;
					}
				}
			}
			
			if($hgff->{t2g}{$tid}){
				my $gid = $hgff->{t2g}{$tid};
				$hgff->{gff}{$gid} .= join("\t", @A)."\n";
			}
		}
	}
	close $fh;
}

my $selected = "";
my $cnt_pass = 0;
foreach my $gid (@GID){
	if($hexpg->{$gid}){
		$selected .= $hgff->{gff}{$gid};
		$cnt_pass++;
	}
	else{
		if($hgff->{g2t}{$gid}){
			my @TID = split(/\n/, $hgff->{g2t}{$gid});
			foreach my $tid (@TID){
				if($hexpg->{$tid}){
					$selected .= $hgff->{gff}{$gid};
					$cnt_pass++;
					last;
				}
			}
		}
	}
}

print "! [$cnt_gene] genes in Gff\n";

if($cnt_pass > 0){
	print "! [$cnt_pass] passed (FPKM/TPM of at least one gene >= $tpm_th)\n";
}
else{
	print "! [$cnt_pass] passed (FPKM/TPM of at least one gene >= $tpm_th)\n";
	print "! error: no gene passed threshold (something wrong...)\n";
	die;
}

if($selected){
	my $gff3_ori = $gff3.".original";
	if(! -e $gff3_ori){
		system("cp $gff3 $gff3_ori");
	}
	
	open(my $rfh, ">", $gff3);
	print $rfh $selected;
	close $rfh;
	print "! replaced [$gff3]\n";
}

}


#-------------------------------------------------------------------------------
sub Replace_Gff_column{
my $lines = shift;
my $tcol = shift;
my $tid = shift;
my $ntid = shift;
my $gid = shift;
my $type = shift;

my @L = split(/\n/, $lines);
my $nlines;
foreach my $l (@L){
	if($l){
		my @A = split(/\t/, $l);
		
		if($type eq 'transcript'){
			$A[$tcol] = "ID=$ntid;Parent=$gid";
			$nlines .= join("\t", @A);
		}
		elsif($type eq 'other'){
			$A[$tcol] =~ s/$tid/$ntid/g;
			$nlines .= join("\t", @A);
			$nlines .= "\n";
		}
	}
}

return $nlines;
}


#-------------------------------------------------------------------------------
sub CmdExe{
my $sh = shift;
my $j = shift;
my $cnt = shift;

if(-e $sh){
	print "! thread [$j] start... | [$cnt] profiles\n";
	system("bash $sh");
	system("rm $sh");
}

}


#-------------------------------------------------------------------------------
sub Find_overlapping_position{
my $hitinfo = shift;
my $tid_add = shift;
my $gfrh_add = shift;
my $gfrh_base = shift;
my $str = shift;

my $judge = "false";

if($hitinfo){
	my @L = split(/\n/, $hitinfo);
	foreach my $l (@L){
		my @A = split(/\t/, $l);
		
#		if($tid_add =~ /evm18009/){
#			print "! $str | $l\n";
#			sleep(1);
#		}
		
		if($gfrh_base->{transcript}{$A[1]} && $gfrh_add->{transcript}{$tid_add}){
			my @Gb = split(/\t/, $gfrh_base->{transcript}{$A[1]});
			my @Ga = split(/\t/, $gfrh_add->{transcript}{$tid_add});
			
#			if($tid_add =~ /evm18009/){
#				print "! $str | $A[1] | $gfrh_base->{transcript}{$A[1]}\n";
#				print "! $str | $tid_add | $gfrh_add->{transcript}{$tid_add}\n";
#				sleep(1);
#			}
			
			if($Ga[3] >= $Gb[3] && $Ga[3] <= $Gb[4]){
				$judge = "true";
				last;
			}
			elsif($Ga[4] >= $Gb[3] && $Ga[4] <= $Gb[4]){
				$judge = "true";
				last;
			}
			elsif($Gb[3] >= $Ga[3] && $Gb[3] <= $Ga[4]){
				$judge = "true";
				last;
			}
			elsif($Gb[4] >= $Ga[3] && $Gb[4] <= $Ga[4]){
				$judge = "true";
				last;
			}
		}
		else{
			print "! missing annotation info for [$tid_add] or [$A[1]], abort script...\n";
			die;
		}
	}
}

return $judge;
}


#-------------------------------------------------------------------------------
sub Compare_exon_structure{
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

if($scoret >= $rth && $scoreh >= $rth){
	$judge = "true";
}
elsif($scoreh >= 0.95){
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

#if($tid =~ /MELO.efh000269/){
#	print "$r";
#}

my $rhash = {};
$rhash->{judge} = $judge;
$rhash->{score} = sprintf("%.2f", $scoret + $scoreh);
$rhash->{point} = $point;
$rhash->{scoret} = sprintf("%.2f", $scoret);
$rhash->{scoreh} = sprintf("%.2f", $scoreh);
$rhash->{rth} = $rth;
$rhash->{str} = $tid."\t".$grp."\t".$numt."\t".$numh."\t".$num_hit."\t".$judge."\n";
$rhash->{min} = $hpos_min;
$rhash->{max} = $hpos_max;
$rhash->{num_hit} = $num_hit;
$rhash->{numt} = $numt;
$rhash->{numh} = $numh;

my $f = 0;
my $e = $numt - 1;
if($mt->{$f} && $mt->{$e}){
	$rhash->{end_exon_match} = 11;
}
elsif($mt->{$f}){
	$rhash->{end_exon_match} = 10;
}
elsif($mt->{$e}){
	$rhash->{end_exon_match} = 1;
}
else{
	$rhash->{end_exon_match} = 0;
}

return $rhash;
}


#-------------------------------------------------------------------------------
sub Purse{
my $file = shift;

open(my $fh, "<", $file);
my $cnt = 0;
my $skip = 0;
#my $r = "target_name\taccession\ttlen\tquery_name\taccession\tqlen\tE-value\tscore\tbias\tnum\tof\tc-Evalue\ti-Evalue\tscore\tbias\tfrom\tto\tfrom\tto\tfrom\tto\tacc\tdescription_of_target\n";
my $r;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($cnt >= 3){
		unless($line =~ /\#/){
			unless($line =~ /\t/){
				my @A = split(/\s/, $line);
				my @B;
				my $cnt = 0;
				foreach my $a (@A){
					my $ta = $a."t";
					if($ta ne 't'){
						push(@B, $a);
						$cnt++;
					}
				}
				
				if($cnt < 22){
					$cnt = 22;
				}
				
				my @C;
				my @D;
				for(my $i = 0; $i < $cnt; $i++){
					if($i <= 6){
						push(@C, $B[$i]);
					}
					elsif($i <= 21){
						if($B[$i]){
							push(@C, $B[$i]);
						}
						else{
							push(@C, "-");
						}
					}
					else{
						if($B[$i]){
							push(@D, $B[$i]);
						}
					}
				}
				$C[22] = join(" ", @D);
				
				$r .= join("\t", @C)."\n";
			}
			else{
				$r .= $line."\n";
			}
		}
		else{
			$skip++;
		}
	}
	$cnt++;
}
close $fh;

#open(my $rfh, ">", $file);
#print $rfh $r;
#close $rfh;

return $r;
}


#-------------------------------------------------------------------------------
sub Gff_to_hash{
my $gff3 = shift;

print "! reading information from [$gff3]...\n";
open(my $fh, "<", $gff3) or die;
my $hash = {};
my $hstr_exon = {};
my $numGID = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$line =~ s/\"//g;
	
	if($line =~ /\#/ || ! $line){
		next;
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	my $gid;
	my $tid;
	my $name_evm;
	
	unless($A[2]){
		print "! missing col [$gff3] : $line\n";
		die;
	}
	
	if($A[2] eq 'gene'){
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$gid = $val;
				$gid =~ s/ID\=//;
			}
			elsif($val =~ /Name\=EVM/){
				$name_evm = $val;
				$name_evm =~ s/Name\=EVM//;
			}
		}
		
#		if($name_evm){
#			$A[8] = "ID\=".$gid.";Note\=EVM";
#		}
#		else{
			$A[8] = "ID\=".$gid;
#		}
		$hash->{gene}{$gid} = join("\t", @A);
		$hash->{SID}{$gid} = $A[0];
		$hash->{annot}{$gid} = $A[1];
		$hash->{gpos0}{$gid} = $A[3];
		$hash->{gpos1}{$gid} = $A[4];
		$numGID++;
	}
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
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
		
		$A[2] = "transcript";
		$A[8] = "ID\=".$tid.";Parent\=".$gid;
		
		$hash->{transcript}{$tid} = join("\t", @A);
		$hash->{trpos0}{$tid} = $A[3];
		$hash->{trpos1}{$tid} = $A[4];
		$hash->{t2g}{$tid} = $gid;
		$hash->{g2t}{$gid} .= $tid."\n";
		$hash->{SID}{$tid} = $A[0];
	}
	else{
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
				last;
			}
		}
		
		unless($tid){
			foreach my $val (@tag){
				if($val =~ /grp\=/){
					$tid = $val;
					$tid =~ s/grp\=//;
				}
			}
		}
		
		$hash->{other}{$tid} .= join("\t", @A)."\n";
		
		if($A[2] eq 'exon'){
			$hstr_exon->{$tid}{exon} .= $line."\n";
		}
		if($A[2] eq 'CDS'){
			$hash->{CDSlen}{$tid} += abs($A[4] - $A[3] + 1);
		}
	}
}
close $fh;

my @TID = keys(%{$hstr_exon});
my $numTID = @TID;
my $hexon = {};
foreach my $tid (@TID){
	my @tmp = split(/\./, $tid);
	my $gid = $tmp[0];
	
	my @LE = split(/\n/, $hstr_exon->{$tid}{exon});
	
	my $AoLE = [];
	foreach my $line (@LE){
		my @A = split(/\t/, $line);
		my @B;
		$B[0] = $A[3];
		$B[1] = $A[4];
		$B[2] = $tid;
		$B[3] = $A[6];		#strand
		$B[4] = $A[0];		#chromosome
		push(@{$AoLE}, \@B);
	}
	@{$AoLE} = sort {$a->[0] <=> $b->[0]} @{$AoLE};
#	$hexon->{$gid}{$tid} = $AoLE;
	$hexon->{$tid} = $AoLE;
}

print "! [$numGID] genes, [$numTID] transcripts with exon\n";

$hash->{hexon} = $hexon;

return $hash;
}


#-------------------------------------------------------------------------------
sub Blast_BDH_pipe{
my $bin_bdh = shift;
my $bin_makeblastdb = shift;
my $bin_blastn = shift;
my $bin_blastp = shift;
my $result = shift;
my $base_pep = shift;
my $original = shift;
my $dbseq = shift;
my $option = shift;

unless(-e $result){
	unless(-e $dbseq){
		system("cp $original $dbseq");
	}
	
	#-------------------------------------------//
	open(my $fh, "<", $dbseq) or die;
	my $nfasta = "";
	my $IDinfo = "";
	my $ID;
	my $ID0;
	my $seq;
	my $cnt = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line =~ />/){
			unless($cnt == 0){
				$seq =~ tr/acgtn/ACGTN/;
				$nfasta .= ">".$ID."\n".$seq."\n";
				$IDinfo .= $ID.",".$ID0."\n";
			}
			
			$ID0 = $line;
			$ID0 =~ s/\>//;
			$seq = "";
			
			$ID = $ID0;
			my @tmp = split(/\s/, $ID);
			$ID = $tmp[0];
			
			$cnt++;
		}
		else{
			$line =~ s/\.//g;
			$seq .= $line;
		}
	}
	close $fh;
	
	if($seq){
		$seq =~ tr/acgtn/ACGTN/;
		$nfasta .= ">".$ID."\n".$seq."\n";
		$IDinfo .= $ID.",".$ID0."\n";
	}
	
	if($nfasta){
		system("rm $dbseq");
		
		open(my $rfh, ">", $dbseq) or die;
		print $rfh $nfasta;
		close $rfh;
	}
	#-------------------------------------------//
	
	my $cmd = "$bin_bdh $bin_makeblastdb $bin_blastn $bin_blastp $base_pep $dbseq $option";
	print "\n! cmd=[$cmd]\n";
	system("$cmd");
}
else{
	print "! [$result] already exists. skip blast...\n";
}

}


#-------------------------------------------------------------------------------
sub PREFIX{
my $str = shift;

if($str =~ /\.fasta/){
	$str =~ s/\.fasta//;
}
elsif($str =~ /\.fa/){
	$str =~ s/\.fa//;
}
elsif($str =~ /\.pep/){
	$str =~ s/\.pep//;
}

return $str;
}


#----------------------------------------------------------
sub Fasta_nameclean{
my $query = shift;

#print "! parsing query ...\n";
open(my $fh, "<", $query) or die;
my $nfasta = "";
my $IDinfo = "";
my $ID;
my $ID0;
my $seq;
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		unless($cnt == 0){
			$seq =~ tr/acgtn/ACGTN/;
			$nfasta .= ">".$ID."\n".$seq."\n";
			$IDinfo .= $ID.",".$ID0."\n";
		}
		
		$ID0 = $line;
		$ID0 =~ s/\>//;
		$seq = "";
		
		$ID = $ID0;
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
		
		$cnt++;
	}
	else{
		$line =~ s/\.//g;
		
		if($line){
			$seq .= $line;
		}
	}
}
close $fh;

if($seq){
	$seq =~ tr/acgtn/ACGTN/;
	$nfasta .= ">".$ID."\n".$seq."\n";
	$IDinfo .= $ID.",".$ID0."\n";
}

#print "! [$cnt0] entries\n";

if($nfasta){
	system("rm $query");
	
	open(my $rfh, ">", $query) or die;
	print $rfh $nfasta;
	close $rfh;
}
#print "! output [$rfile0]\n";

}


#----------------------------------------------------------
sub Makehash_fpkm{
my $file = shift;
my $tpm_th = shift;

my $hash = {};
if(-e $file && $file =~ /\.csv/){
	print "! [$file] = true\n";
	my $cnt = 0;
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
#		[*assume input is FPKM matrix in csv format like below]
#		gene_id	calli_3w	dryseed	1d_imbibed_seed	3d_imbibed_seed_2nd	7d_seedling_cotyledon
#		evm.TU.chr01.1	63.610584	19.038095	46.697235	31.358873	21.580469
#		evm.TU.chr01.2	6.156193	18.817335	13.362534	21.717905	63.439598
#		evm.TU.chr01.3	10.687659	8.408202	10.784989	13.796416	23.023493
#		evm.TU.chr01.4	53.529938	26.506964	35.866589	70.880997	185.033569
		
		if($line =~ /gene_id/){
			next;
		}
		
		my @A = split(/,/, $line);
		my $cnt_fpkm = 0;
		foreach my $val (@A){
			if($val !~ /[a-z]/i && $val >= $tpm_th){
				$cnt_fpkm = 1;
			}
		}
		
		if($cnt_fpkm > 0){
			$hash->{$A[0]} = 1;
			$cnt++;
		}
	}
	close $fh;
	print "! [$cnt] with FPKM >= $tpm_th at least in 1 sample\n";
}
elsif(-e $file && $file =~ /\.tsv/){
	print "! [$file] = true\n";
	my $cnt = 0;
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
#		[*assume input is stringtie's native output]
#		Gene ID	Gene Name	Reference	Strand	Start	End	Coverage	FPKM	TPM
#		evm.TU.chr01.1	-	***	+	49611	50340	0	0	0
#		evm.TU.chr01.5	-	***	-	84162	84728	14.737213	0.047715	0.058237
#		evm.TU.chr01.2	-	***	-	72212	77988	1132.640625	3.667197	4.475815
#		evm.TU.chr01.3	-	***	+	78928	79392	20.898924	0.067665	0.082586
		
		if($line =~ /Gene/ && $line =~ /FPKM/){
			next;
		}
		
		my @A = split(/\t/, $line);
		my $cnt_fpkm = 0;
		if(defined $A[7] && $A[7] !~ /[a-z]/i && $A[7] >= $tpm_th){
			$cnt_fpkm = 1;
		}
		
		if($cnt_fpkm > 0){
			$hash->{$A[0]} = 1;
			$cnt++;
		}
	}
	close $fh;
	print "! [$cnt] with FPKM >= $tpm_th at least in 1 sample\n";
}

return $hash;
}


#----------------------------------------------------------
sub Makehash_fpkm_ctab{
my $file = shift;
my $tpm_th = shift;

my $hash = {};
if(-e $file){
	print "! [$file] = true\n";
	my $cnt = 0;
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line =~ /\#/){
			next;
		}
		
		my @A = split(/\t/, $line);
		
		if($A[11] && $A[11] ne 'FPKM' && $A[11] > $tpm_th){
			$hash->{$A[5]} = 1;
			$cnt++;
		}
	}
	close $fh;
	print "! [$cnt] with TPM >= $tpm_th\n";
}

return $hash;
}


#----------------------------------------------------------
sub Makehash_iprscan{
my $file = shift;
my $iprscan_th = shift;

my $hash = {};
if(-e $file){
	print "! [$file] = true\n";
	my $cnt = 0;
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line =~ /\#/){
			next;
		}
		
		my @A = split(/\t/, $line);
		
		if($A[11] && $A[11] =~ /IPR/ && $A[8]){
			$A[8] =~ s/NA//g;
			my $test = $A[8];
			$test =~ s/E-//i;
			$test =~ s/\.//;
			if($test !~ /\D/ && $A[8] <= $iprscan_th){
				$hash->{$A[0]}{num} += 1;
				$cnt++;
				
				#for retrotransposon-related gene
				if($A[11] =~ /IPR025724/ || $A[11] =~ /IPR005162/){
					$hash->{$A[0]}{retroTE} .= $line."\n";
				}
			}
		}
	}
	close $fh;
	print "! [$cnt] with IPRID\n";
}

return $hash;
}


#----------------------------------------------------------
sub Makehash_busco{
my $file = shift;
my $hmm_version = shift;
my $eval_th = shift;

my $hash = {};
if($file && -e $file){
	print "! [$file] = true\n";
	if($hmm_version eq '0'){
		open(my $fh, "<", $file) or die;
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			
			if($line =~ /\#/){
				next;
			}
			
			my @A = split(/\t/, $line);
			
			if($A[1] eq 'Complete' || $A[1] eq 'Duplicated'){
				$hash->{pass}{$A[2]} = 1;
			}
			elsif($A[1] eq 'Fragmented'){
				$hash->{F}{$A[2]} = 1;
			}
		}
		close $fh;
	}
	elsif($hmm_version eq '1'){
#		11471at3193     Fragmented      g17371.t1       935.4   503     https://www.orthodb.org/v10?query=11471at3193   ATP-dependent DNA helicase homolog RECG, chloroplastic isoform X1
#		99358at3193     Fragmented      g35957.t1       307.7   186     https://www.orthodb.org/v10?query=99358at3193   Oxidoreductase, N-terminal
#		115592at3193    Fragmented      g14511.t1       610.6   479     https://www.orthodb.org/v10?query=115592at3193  HEAT repeat-containing protein 6 isoform X1
		
		open(my $fh, "<", $file) or die;
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			
			if($line =~ /\#/){
				next;
			}
			
			my @A = split(/\t/, $line);
			
			if($A[1] eq 'Complete' || $A[1] eq 'Duplicated'){
				$hash->{pass}{$A[2]} = 1;
			}
			elsif($A[1] eq 'Fragmented'){
				$hash->{F}{$A[2]} = 1;
			}
		}
		close $fh;
	}
}

return $hash;
}


#----------------------------------------------------------
sub Makehash_hmm{
my $file = shift;
my $eval_th = shift;

my $hash = {};
if(-e $file){
	print "! [$file] = true\n";
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line =~ /E-value/ && $line =~ /target_name/){
			next;
		}
		
		my @A = split(/\t/, $line);
		my $tid = $A[0];
		my $Eval = $A[6];
		my $score = $A[7];
		
		unless($A[3] eq 'NA'){
			if($Eval < $eval_th){
				$hash->{$tid} .= join("\t", @A)."\n";
			}
		}
	}
	close $fh;
}

my @TID = keys(%{$hash});
@TID = sort {$a cmp $b} @TID;
my $numTID = @TID;

print "! [$numTID] transcripts have some protein domain in hmmsearch\n";

return $hash;
}


#----------------------------------------------------------
sub Makehash{
my $file = shift;
my $hash = shift;

if(-e $file){
	print "! [$file] = true\n";
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
#		1=[additional_protein]	2=[base_protein]	[1] length	[2] length	[1] alignment length	[2] alignment length	[1] %identity	[2] %identity	[1] %coverage	[2] %coverage	[1] score	[2] score	[1] Eval	[2] Eval	k	l
#		evm10.t1	g8.t1	553	571	552	552	100	100	99.82	96.67	1140	1140	0	0	0	0
#		evm100.t1	NA	-	-	-	-	-	-	-	-	-	-				
		
		my @A = split(/,/, $line);
		unless($A[1] eq 'NA'){
			$hash->{$A[0]} .= join("\t", @A)."\n";
		}
	}
	close $fh;
}

return $hash;
}


#-------------------------------------------------------------------------------
sub Num2Month{
my $mon = shift;

if($mon == 0){$mon = "Jan";}
elsif($mon == 1){$mon = "Feb";}
elsif($mon == 2){$mon = "Mar";}
elsif($mon == 3){$mon = "Apr";}
elsif($mon == 4){$mon = "May";}
elsif($mon == 5){$mon = "Jun";}
elsif($mon == 6){$mon = "Jul";}
elsif($mon == 7){$mon = "Aug";}
elsif($mon == 8){$mon = "Sep";}
elsif($mon == 9){$mon = "Oct";}
elsif($mon == 10){$mon = "Nov";}
elsif($mon == 11){$mon = "Dec";}

return $mon;
}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;
my $mode = shift;

open(my $fh, ">", $file) or die;
print $fh $str;
close $fh;

unless($mode && $mode eq 'silent'){
	print "! output [$file]\n";
}

}


#----------------------------------------------------------
sub File_select_gff{
my $keyword = shift;
my $str = shift;
my $sfile = shift;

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
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/){
			if($sfile){
				unless($file eq $sfile){
					push(@files2, $file);
				}
			}
			else{
				push(@files2, $file);
			}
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
sub File_select_tcsv{
my $str = shift;

my @files2;
my $q1;
my @files = glob("*");

foreach my $file (@files){
	if($file =~ /\.csv/ || $file =~ /\.tsv/){
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../){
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
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../){
			push(@files2, $file);
		}
	}
}

print "---------------------------------------------------------------------\n";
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


