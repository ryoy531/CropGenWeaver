#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;
use lib "$FindBin::Bin";
use Personal_common;

my $script_path = shift;
my $protein_dbseq = shift;
my $transcript_dbseq = shift;
my $lineage = shift;
my $bin_hmmsearch = shift;
my $bin_gffread = shift;
my $bin_blastn = shift;
my $bin_blastp = shift;
my $bin_makedb = shift;
my $dir = shift;
my $input_gff = shift;
my $genome = shift;
my $wdir = shift;
my $core = shift;
my $q = shift;
my $estgffhint = shift;

if(! $input_gff){
	print "! missing gff...\n";
	goto END;
}
elsif(! -e $input_gff){
	print "! missing [$input_gff]...\n";
	goto END;
}

$bin_hmmsearch = Personal_common::Comma2space($bin_hmmsearch);
$bin_gffread = Personal_common::Comma2space($bin_gffread);

if($bin_hmmsearch =~ /singularity/){
	my @BHM = split(/--bind/, $bin_hmmsearch);
#	my $bind_path = $script_path;		# /usr/local/pipeline/annotGenome-pipeline_v1.01/ONT4genepredict/script
#	$bind_path =~ s/\/script//;
	$bin_hmmsearch = $BHM[0]." --bind".$BHM[1];
	print "! hmmsearch -> [$bin_hmmsearch]\n";
}

my $pcnt_th = 30;
my $pcov_th = 1;
my $eval_th = 1e-30;

my $hmm_eval_th = 1e-30;

my $pcnt_th2 = 80;
my $pcov_th2 = 30;
my $eval_th2 = 1e-100;

my $dbset = 1;
my $paramset = 1;
my $proteinhint_only = "n";
my $include_canonicalORF = "y";

#--------------------------------------------------------------//
my $local_protein_dbseq = GetFilename($protein_dbseq);
my $local_transcript_dbseq = GetFilename($transcript_dbseq);

my $wpath = getcwd();

#	print "\n---------------------------------------------------------------------\n";
#	print "[1] low stringent conditions\n";
#	print "    blastp    : pcnt >= 30\%, pcov >= 1\%, E-value <= 1e-30\n";
#	print "    blastn    : pcnt >= 80\%, pcov >= 30\%, E-value <= 1e-100\n";
#	print "    hmmsearch : E-value <= 1e-30\n";
#	print "[2] high stringent conditions (for training dataset)\n";
#	print "    blastp    : pcnt >= 70\%, pcov >= 95\%, E-value <= 1e-100\n";
#	print "    blastn    : not use\n";
#	print "    hmmsearch : not use\n";
#	print "---------------------------------------------------------------------\n";

if($paramset eq '1'){
	$pcnt_th = 30;
	$pcov_th = 1;
	$eval_th = 1e-30;
	
	$hmm_eval_th = 1e-30;
	
	$pcnt_th2 = 80;
	$pcov_th2 = 30;
	$eval_th2 = 1e-100;
}
elsif($paramset eq '2'){
	$pcnt_th = 70;
	$pcov_th = 95;
	$eval_th = 1e-100;
}

unless($proteinhint_only){
	print "\nPick up gene only when it has known protein domain/homology? (y/N): ";
	$proteinhint_only = <STDIN>;
	$proteinhint_only =~ s/\n//;
	$proteinhint_only =~ s/\r//;
	unless($proteinhint_only){
		$proteinhint_only = "n";
	}
	unless($proteinhint_only =~ /y/i || $proteinhint_only =~ /n/i){
		print "! error: abmormal input [$proteinhint_only]\n";
		goto END;
	}
	print "! [$proteinhint_only]\n";
}

if($proteinhint_only =~ /n/i){
	unless($include_canonicalORF){
		print "\nPick up gene that has canonical ORF (length > 10 aa) but no known protein domain/homology? (Y/n): ";
		$include_canonicalORF = <STDIN>;
		$include_canonicalORF =~ s/\n//;
		$include_canonicalORF =~ s/\r//;
		unless($include_canonicalORF){
			$include_canonicalORF = "y";
		}
		unless($include_canonicalORF =~ /y/i || $include_canonicalORF =~ /n/i){
			print "! error: abmormal input [$include_canonicalORF]\n";
			goto END;
		}
		print "! [$include_canonicalORF]\n";
	}
}
else{
	$include_canonicalORF = "n";
}

my $analysis_log = "";
$analysis_log .= "\n------------------------------------------------------------------------------------\n";
$analysis_log .= "gff3 annotation                          [$input_gff]\n";
$analysis_log .= "genome fasta                             [$genome]\n";
$analysis_log .= "BDH blast dataset                        [$dbset]\n";
$analysis_log .= "stringency                               [$paramset]\n";
$analysis_log .= "only when known protein domain/homology  [$proteinhint_only]\n";
$analysis_log .= "ORF without known domain/homology        [$include_canonicalORF]\n";
$analysis_log .= "CPU thread                               [$core]\n";
$analysis_log .= "------------------------------------------------------------------------------------\n";

#print $analysis_log;

unless($q){
	print "\nOK? (Y/n): ";
	$q = <STDIN>;
	$q =~ s/\n//;
	$q =~ s/\r//;
	
	my $tmp = $q."t";
	if($tmp eq 't'){
		print "\n! abort script to prevent non-intentional exection...\n";
		goto END;
	}
}

if($q =~ /y/i){
	my $prefix1 = $input_gff;
	if($prefix1 =~ /\.gff3/){
		$prefix1 =~ s/\.gff3//;
	}
	elsif($prefix1 =~ /\.gff/){
		$prefix1 =~ s/\.gff//;
	}
	
	#---------------------------------------------------------------------------//
	unless(-e $dir){
		system("mkdir $dir");
	}
	chdir $dir;
	
	if(-e $input_gff){
		system("rm $input_gff");
	}
	system("cp ../$input_gff ./");
	
	if(-e $protein_dbseq){
		system("rm $protein_dbseq");
	}
	system("cp ../$protein_dbseq ./");
	
	if(-e $transcript_dbseq){
		system("rm $transcript_dbseq");
	}
	system("cp ../$transcript_dbseq ./");
	
	if($estgffhint && -e $estgffhint){
		system("rm $estgffhint");
	}
	if($estgffhint && $estgffhint ne '-' && ! -e $estgffhint){
		system("cp ../$estgffhint ./");
	}
	
	if(-e $genome){
		system("rm $genome");
	}
	system("cp ../$genome ./");
	
	my $predict_pep = $prefix1."_protein.fasta";
	my $predict_rna = $prefix1."_exon.fasta";
	
	unless(-e $predict_pep && -e $predict_rna){
		print "! converting gff to sequence [$input_gff]...\n";
		my $cmdgff = "$bin_gffread $input_gff -g $genome -w $predict_rna -y $predict_pep";
		print "! cmd=[$cmdgff]\n";
		system("$cmdgff");
	}
	else{
		print "! [$predict_pep] [$predict_rna] already exists. skip gffread...\n";
	}
	
	print "! preparing information...\n";
	Fasta_nameclean($predict_pep);
	my $sdata = Getseqinfo($predict_pep);
	my $qcnt = $sdata->{cnt};
	my $hash_pseq = $sdata->{data};
	my $Mstart = $sdata->{Mstart};
	
	my @TID = keys(%{$hash_pseq});
	@TID = sort {$a cmp $b} @TID;
	my $num_tid = @TID;
	
	my $g2t = Tid2hash(\@TID);		#hash of gid -> tid
	my $t2g = Tid2Gid(\@TID);		#hash of tid -> gid
	
	my @GID = keys(%{$g2t});
	@GID = sort {$a cmp $b} @GID;
	my $cnt_gid = @GID;
	
	my @numGID;
	my $gid_prefix = $GID[0];
	$gid_prefix =~ s/[0-9]//g;
	
	foreach my $gid (@GID){
		$gid =~ s/$gid_prefix//;			#assumes gid is like 'g2381'
		
		if($gid =~ /[a-z]/i){
			print "! gene ID error : [$gid]\n";
			goto END;
		}
		
		push(@numGID, $gid);
	}
	@numGID = sort {$a <=> $b} @numGID;
	
	my @sortedGID;
	foreach my $numgid (@numGID){
		my $ngid = $gid_prefix.$numgid;
		push(@sortedGID, $ngid);
	}
	
	my $ndata = Getseqinfo($predict_rna);
	my $hash_seq = $ndata->{data};
	
	my $gfrh = Gff_to_hash($input_gff);
	my $hash_exon = $gfrh->{hexon};
	my $hash_CDS = $gfrh->{hCDS};
	my $hash_hint = $gfrh->{hhint};			#information of obeyed/incompatible mRNA/EST hints
	my $hash_t2sid = $gfrh->{hsid};
	my $hash_startcodon = $gfrh->{hstart};
	
	my $blst_prefix0 = PREFIX($predict_pep);
	my $blst_prefix1 = PREFIX($local_protein_dbseq);
	my $blst_prefix_t0 = PREFIX($predict_rna);
	my $blst_prefix_t1 = PREFIX($local_transcript_dbseq);
	my $BDcHp_dbseq = "./Blast_BDH_".$blst_prefix0."_".$blst_prefix1."/BDconfidenthit_".$blst_prefix0."_pcnt-".$pcnt_th."_pcov-".$pcov_th."_Eval-".$eval_th.".csv";
	my $BDcHt_dbseq = "./Blast_BDH_".$blst_prefix_t0."_".$blst_prefix_t1."/BDconfidenthit_".$blst_prefix_t0."_pcnt-".$pcnt_th2."_pcov-".$pcov_th2."_Eval-".$eval_th2.".csv";
	
	Blast_BDH_pipe($script_path, $bin_blastp, $bin_makedb, $BDcHp_dbseq, $predict_pep, $protein_dbseq, $local_protein_dbseq, "2 10 $pcnt_th $pcov_th $eval_th $core y pipe n");
	
	#---------------------------------------------------------------//
	# Find functional protein domains and/or homology information agaist known sequence dataset
	my $pprefix = $prefix1."_prot";
	my $hmmsearch_dir = "hmmsearch_".$pprefix;
	my $hmmsearch_result = $hmmsearch_dir."/full_table.tsv";
	
	my $core_hmm = $core;
	if($core_hmm > 16){
		$core_hmm = 16;
	}
	
	my @HMM = glob("$lineage/*");
	my $numHMM = @HMM;
	my $d = int($numHMM / $core_hmm) + 1;
	
	if($paramset eq '1'){
		Blast_BDH_pipe($script_path, $bin_blastn, $bin_makedb, $BDcHt_dbseq, $predict_rna, $transcript_dbseq, $local_transcript_dbseq, "1 10 $pcnt_th2 $pcov_th2 $eval_th2 $core y pipe n");
		
		unless(-e $hmmsearch_result){
			unless(-e $hmmsearch_dir){
				system("mkdir $hmmsearch_dir");
			}
			
			print "\n! running hmmsearch for predicted protein sequences... (may take a while)\n";
			my $thrs = [];
			for(my $i = 0; $i < $core_hmm; $i++){
				my $t0 = $d * $i;
				my $t1 = $d * ($i + 1);
				
				my $cmds;
				my $neach = 0;
				for(my $j = $t0; $j < $t1; $j++){
					if($HMM[$j]){
						my @tmp = split(/\//, $HMM[$j]);
						my $ntmp = @tmp;
						$tmp[$ntmp - 1] =~ s/\.hmm//;
						my $hmmout = "$hmmsearch_dir/$tmp[$ntmp - 1]".".out";
						my $hmmlog = "$hmmsearch_dir/$tmp[$ntmp - 1]".".log";
						$cmds .= "$bin_hmmsearch -o $hmmlog --domtblout $hmmout $HMM[$j] $predict_pep\n";
						$neach++;
					}
				}
				if($cmds){
					my $sh = "_batch_hmmsearch_".$i.".sh";
					my $logf = "_log_hmmsearch_".$i.".txt";
					SAVE($sh, $cmds, "silent");
					my $thr = threads->new(\&Batchrun, $sh, $logf, $i, $neach);
					push(@{$thrs}, $thr);
				}
			}
			if(@{$thrs}){
				foreach my $thr (@{$thrs}){
					$thr->join();
				}
			}
			
			print "! collecting hmmsearch results...\n";
			my @OUTs = glob("./$hmmsearch_dir/*.out");
			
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
	}
	
	print "\n";
	my $confidentP = Makehash($BDcHp_dbseq);
	my $confidentT = Makehash($BDcHt_dbseq);
	my $confidentH = Makehash_hmm($hmmsearch_result, $hmm_eval_th);
	
	#---------------------------------------------------------------//
	# Discard transcripts with incomplete (partial) length; keeping only reliable ones
	my $blastp_confident = "1=[".$prefix1."],2=[DB],[1] length,[2] length,[1] alignment length,[2] alignment length,[1] \%identity,[2] \%identity,[1] \%coverage,[2] \%coverage,[1] score,[2] score,[1] Eval,[2] Eval\n";
	
	my $summary_toptids;
	my $cnt_ghit = 0;
	my $cnt_thit = 0;
	my $cnt_ghit0 = 0;
	my $cnt_thit0 = 0;
	my $cnt_ghit1 = 0;
	my $cnt_thit1 = 0;
	my $cnt_ghit2 = 0;
	my $cnt_thit2 = 0;
	my $cnt_ghit3 = 0;
	my $cnt_thit3 = 0;
	my $cnt_ghit4 = 0;
	my $cnt_thit4 = 0;
	my $cnt_ghit5 = 0;
	my $cnt_thit5 = 0;
	
	my $cnt_bl_ghit = 0;
	my $cnt_bl_thit = 0;
	my $cnt_bl_ughit = 0;
	my $cnt_bl_uthit = 0;
	my $cnt_pf_ghit = 0;
	my $cnt_pf_thit = 0;
	my $cnt_pf_ughit = 0;
	my $cnt_pf_uthit = 0;
	my $cnt_bn_ghit = 0;
	my $cnt_bn_thit = 0;
	my $cnt_bn_ughit = 0;
	my $cnt_bn_uthit = 0;
	my $cnt_he_ghit = 0;
	my $cnt_he_thit = 0;
	my $cnt_he_ughit = 0;
	my $cnt_he_uthit = 0;
	my $cnt_orf_ghit = 0;
	my $cnt_orf_thit = 0;
	
	my $G = {};
	my $T = {};
	
	foreach my $gid (@sortedGID){
		unless($g2t->{$gid}){
			print "! missing tid info for [$gid], abort script...\n";
			goto END;
		}
		
		my @eachTID = split(/\n/, $g2t->{$gid});
		my $num_tr = @eachTID;
		
		#---------------------------------------//
		my $rscore_th = 1;				#decreasing this value may increase the number of transcript variants
		my $rscore_th_second = 0.9;		#threshold for secondary comparison
		
		my $AoA = [];
		my $AoT = [];
		my $AoH = [];
		my $AoE = [];
		foreach my $tid (@eachTID){
			my $blastp_score = 0;
			my $blastn_score = 0;
			my $hmm_score = 0;
			my $Mstart_score = 1;
			my $esthint_score = 0;
			
			if($confidentP->{$tid}){
				$blastp_confident .= $confidentP->{$tid};
				
				my @H = split(/\n/, $confidentP->{$tid});
				foreach my $h (@H){
					my @A = split(/\t/, $h);
					
					unless($A[1] eq 'NA'){
						$blastp_score += $A[10];
					}
				}
			}
			if($confidentT->{$tid}){
				my @H = split(/\n/, $confidentT->{$tid});
				foreach my $h (@H){
					my @A = split(/\t/, $h);
					
					unless($A[1] eq 'NA'){
						$blastn_score += $A[10];
					}
				}
			}
			if($confidentH->{$tid}){
				my @H = split(/\n/, $confidentH->{$tid});
				foreach my $h (@H){
					my @A = split(/\t/, $h);
					$hmm_score += $A[7];
				}
			}
			if($Mstart->{$tid}){
				$Mstart_score = 2;
			}
			if($hash_hint->{$tid}){
				$esthint_score = $hash_hint->{$tid}{num_hint_obeyed} + $hash_hint->{$tid}{num_hint_incompatible} * 0.1;
				
#				#If MELO3Cxxxxx is used as hint in augustus prediction, 1000 is added to the score
#				if($hash_hint->{$tid}{hint_obeyed} =~ /MELO3C/ || $hash_hint->{$tid}{hint_incompatible} =~ /MELO3C/){
#					$esthint_score += 1000;
#				}
			}
			
			my $ratio_exon2CDS = Ratio_exon2CDS($hash_exon->{$tid}, $hash_CDS->{$tid});		#num_CDS / num_exon, should be <= 1.0
#			$ratio_exon2CDS = $ratio_exon2CDS * $ratio_exon2CDS;
			
			if($blastp_score > 0){
				my @tmp;
				$tmp[0] = $tid;
#				$tmp[1] = ($blastp_score + $blastn_score) * 1 + $hash_seq->{$tid}{len};
				$tmp[1] = ($blastp_score + $blastn_score + $hmm_score) * 1 + $hash_seq->{$tid}{len};
				$tmp[2] = 1;
				$tmp[3] = $hash_exon->{$tid};
				$tmp[4] = $hash_CDS->{$tid};
				push(@{$AoA}, \@tmp);
			}
			if($blastn_score > 0){
				my @tmp;
				$tmp[0] = $tid;
#				$tmp[1] = $blastn_score * 1 + $hash_seq->{$tid}{len};
				$tmp[1] = ($blastp_score + $blastn_score + $hmm_score) * 1 + $hash_seq->{$tid}{len};
				$tmp[2] = 1;
				$tmp[3] = $hash_exon->{$tid};
				$tmp[4] = $hash_CDS->{$tid};
				push(@{$AoT}, \@tmp);
			}
			if($hmm_score > 0){
				my @tmp;
				$tmp[0] = $tid;
#				$tmp[1] = $hmm_score * 1 + $hash_seq->{$tid}{len};
				$tmp[1] = ($blastp_score + $blastn_score + $hmm_score) * 1 + $hash_seq->{$tid}{len};
				$tmp[2] = 1;
				$tmp[3] = $hash_exon->{$tid};
				$tmp[4] = $hash_CDS->{$tid};
				push(@{$AoH}, \@tmp);
			}
			if($esthint_score > 0){
				my @tmp;
				$tmp[0] = $tid;
				$tmp[1] = $esthint_score * 1 + $hash_seq->{$tid}{len};
				$tmp[2] = 1;
				$tmp[3] = $hash_exon->{$tid};
				$tmp[4] = $hash_CDS->{$tid};
				push(@{$AoE}, \@tmp);
			}
		}
		
		if(@{$AoA}){
			@{$AoA} = sort {$b->[1] <=> $a->[1]} @{$AoA};
#			my $AoLE_tophit = $AoA->[0][3];					#array of array for exon structure from gff
#			my $tid_tophit = $AoA->[0][0];
			
			my $AoPP = [];
			$G->{$gid} = 1;
			$cnt_ghit++;
			$cnt_ghit1++;
			
			my $cnt_sub = 0;
			my $cnt_true = 1;
			foreach my $A (@{$AoA}){
				my $rscore = $A->[1] / $AoA->[0][1];		#relative score vs top_score
				my $AoLE_target = $A->[3];
				my $AoLC_target = $A->[4];
				
				if($cnt_sub == 0){
					$rscore += 1;
				}
				$cnt_sub++;
				
				#compare gene structures to pick up transcript variants with DIFFERENT exon structures
				my $same_structure = "false";
				foreach my $passed (@{$AoPP}){
#					my $compdata = Compare_exon_structure($tid_tophit, $A->[0], $AoLE_tophit, $AoLE_target, $AoLE_tophit->[0][3], $AoLE_target->[0][3], 100, 500, 0.99);
					my $AoLE_passed = $passed->[1];		#exon
					my $AoLC_passed = $passed->[2];		#CDS
					my $compdata1 = Compare_exon_structure($passed->[0], $A->[0], $AoLE_passed, $AoLE_target, $AoLE_passed->[0][3], $AoLE_target->[0][3], 10, 200, 0.99);
					my $compdata2 = Compare_exon_structure($passed->[0], $A->[0], $AoLC_passed, $AoLC_target, $AoLC_passed->[0][3], $AoLC_target->[0][3], 10, 200, 0.99);
					my $same_num_exonCDS = Compare_exon2CDS($AoLE_target, $AoLC_target, $AoLE_passed, $AoLC_passed);
					
					if($compdata1->{judge} eq 'true'){
						$same_structure = "true";
					}
					elsif($compdata2->{judge} eq 'true' && $same_num_exonCDS eq 'true'){
						$same_structure = "true";
					}
				}
				
				my $judge = "false";
				if($cnt_sub == 1){
					if($A->[2] > 1){
						$judge = "true";
					}
					elsif($rscore > $rscore_th){
						$judge = "true";
					}
				}
				elsif($same_structure eq 'false'){
					if($A->[2] > 1){
						$judge = "true";
					}
					elsif($rscore >= $rscore_th_second){
						$judge = "true";
					}
				}
				
	#			if($A->[0] =~ /g26853/){
	#				print "A $A->[0] | $rscore | $same_structure | $judge\n";
	#				sleep(1);
	#			}
				
				if($judge eq 'true'){
					$T->{$A->[0]} = $gid.".t".$cnt_true;
					$cnt_true++;
					
					$summary_toptids .= $A->[0]."\tblastp\t".$gid."\t".$num_tr."\n";
					$cnt_thit++;
					$cnt_thit1++;
					
					if($paramset eq '2'){
						last;								#select only best hit when $paraset is set to '2'
					}
					elsif($cnt_true == 4){
						last;
					}
					
					my @pass_cand;
					$pass_cand[0] = $A->[0];
					$pass_cand[1] = $A->[3];		#$AoLE_target (exon)
					$pass_cand[2] = $A->[4];		#$AoLC_target (CDS)
					push(@{$AoPP}, \@pass_cand);
				}
			}
		}
		elsif(@{$AoH}){
			@{$AoH} = sort {$b->[1] <=> $a->[1]} @{$AoH};
#			my $AoLE_tophit = $AoH->[0][3];					#array of array for exon structure from gff
#			my $tid_tophit = $AoH->[0][0];
			
			my $AoPP = [];
			$G->{$gid} = 1;
			$cnt_ghit++;
			$cnt_ghit2++;
			
			my $cnt_sub = 0;
			my $cnt_true = 1;
			foreach my $A (@{$AoH}){
				my $rscore = $A->[1] / $AoH->[0][1];		#relative score vs top_score
				my $AoLE_target = $A->[3];
				my $AoLC_target = $A->[4];
				
				if($cnt_sub == 0){
					$rscore += 1;
				}
				$cnt_sub++;
				
				#compare gene structures to pick up transcript variants with DIFFERENT exon structures
				my $same_structure = "false";
				foreach my $passed (@{$AoPP}){
#					my $compdata = Compare_exon_structure($tid_tophit, $A->[0], $AoLE_tophit, $AoLE_target, $AoLE_tophit->[0][3], $AoLE_target->[0][3], 100, 500, 0.99);
					my $AoLE_passed = $passed->[1];		#exon
					my $AoLC_passed = $passed->[2];		#CDS
					my $compdata1 = Compare_exon_structure($passed->[0], $A->[0], $AoLE_passed, $AoLE_target, $AoLE_passed->[0][3], $AoLE_target->[0][3], 10, 200, 0.99);
					my $compdata2 = Compare_exon_structure($passed->[0], $A->[0], $AoLC_passed, $AoLC_target, $AoLC_passed->[0][3], $AoLC_target->[0][3], 10, 200, 0.99);
					my $same_num_exonCDS = Compare_exon2CDS($AoLE_target, $AoLC_target, $AoLE_passed, $AoLC_passed);
					
					if($compdata1->{judge} eq 'true'){
						$same_structure = "true";
					}
					elsif($compdata2->{judge} eq 'true' && $same_num_exonCDS eq 'true'){
						$same_structure = "true";
					}
				}
				
				my $judge = "false";
				if($cnt_sub == 1){
					if($A->[2] > 1){
						$judge = "true";
					}
					elsif($rscore > $rscore_th){
						$judge = "true";
					}
				}
				elsif($same_structure eq 'false'){
					if($A->[2] > 1){
						$judge = "true";
					}
					elsif($rscore >= $rscore_th_second){
						$judge = "true";
					}
				}
				
	#			if($A->[0] =~ /g26853/){
	#				print "H $A->[0] | $rscore | $same_structure | $judge\n";
	#				sleep(1);
	#			}
				
				if($judge eq 'true'){
					$T->{$A->[0]} = $gid.".t".$cnt_true;
					$cnt_true++;
					
					$summary_toptids .= $A->[0]."\thmmsearch\t".$gid."\t".$num_tr."\n";
					$cnt_thit++;
					$cnt_thit2++;
					
					if($paramset eq '2'){
						last;								#select only best hit when $paraset is set to '2'
					}
					elsif($cnt_true == 4){
						last;
					}
					
					my @pass_cand;
					$pass_cand[0] = $A->[0];
					$pass_cand[1] = $A->[3];		#$AoLE_target (exon)
					$pass_cand[2] = $A->[4];		#$AoLC_target (CDS)
					push(@{$AoPP}, \@pass_cand);
				}
			}
		}
		elsif($proteinhint_only =~ /n/){
			if(@{$AoT}){
				@{$AoT} = sort {$b->[1] <=> $a->[1]} @{$AoT};
	#			my $AoLE_tophit = $AoT->[0][3];					#array of array for exon structure from gff
	#			my $tid_tophit = $AoT->[0][0];
				
				my $AoPP = [];
				$G->{$gid} = 1;
				$cnt_ghit++;
				$cnt_ghit3++;
				
				my $cnt_sub = 0;
				my $cnt_true = 1;
				foreach my $A (@{$AoT}){
					my $rscore = $A->[1] / $AoT->[0][1];		#relative score vs top_score
					my $AoLE_target = $A->[3];
					my $AoLC_target = $A->[4];
					
					if($cnt_sub == 0){
						$rscore += 1;
					}
					$cnt_sub++;
					
					#compare gene structures to pick up transcript variants with DIFFERENT exon structures
					my $same_structure = "false";
					foreach my $passed (@{$AoPP}){
	#					my $compdata = Compare_exon_structure($tid_tophit, $A->[0], $AoLE_tophit, $AoLE_target, $AoLE_tophit->[0][3], $AoLE_target->[0][3], 100, 500, 0.99);
						my $AoLE_passed = $passed->[1];		#exon
						my $AoLC_passed = $passed->[2];		#CDS
						my $compdata1 = Compare_exon_structure($passed->[0], $A->[0], $AoLE_passed, $AoLE_target, $AoLE_passed->[0][3], $AoLE_target->[0][3], 10, 200, 0.99);
						my $compdata2 = Compare_exon_structure($passed->[0], $A->[0], $AoLC_passed, $AoLC_target, $AoLC_passed->[0][3], $AoLC_target->[0][3], 10, 200, 0.99);
						my $same_num_exonCDS = Compare_exon2CDS($AoLE_target, $AoLC_target, $AoLE_passed, $AoLC_passed);
						
						if($compdata1->{judge} eq 'true'){
							$same_structure = "true";
						}
						elsif($compdata2->{judge} eq 'true' && $same_num_exonCDS eq 'true'){
							$same_structure = "true";
						}
					}
					
					my $judge = "false";
					if($cnt_sub == 1){
						if($A->[2] > 1){
							$judge = "true";
						}
						elsif($rscore > $rscore_th){
							$judge = "true";
						}
					}
					elsif($same_structure eq 'false'){
						if($A->[2] > 1){
							$judge = "true";
						}
						elsif($rscore >= $rscore_th_second){
							$judge = "true";
						}
					}
					
	#				if($A->[0] =~ /g26853/){
	#					print "T $A->[0] | $rscore | $same_structure | $judge\n";
	#					sleep(1);
	#				}
					
					if($judge eq 'true'){
						$T->{$A->[0]} = $gid.".t".$cnt_true;
						$cnt_true++;
						
						$summary_toptids .= $A->[0]."\tblastn\t".$gid."\t".$num_tr."\n";
						$cnt_thit++;
						$cnt_thit3++;
						
						if($paramset eq '2'){
							last;								#select only best hit when $paraset is set to '2'
						}
						elsif($cnt_true == 4){
							last;
						}
						
						my @pass_cand;
						$pass_cand[0] = $A->[0];
						$pass_cand[1] = $A->[3];		#$AoLE_target (exon)
						$pass_cand[2] = $A->[4];		#$AoLC_target (CDS)
						push(@{$AoPP}, \@pass_cand);
					}
				}
			}
			elsif(@{$AoE} && $paramset eq '99'){
				@{$AoE} = sort {$b->[1] <=> $a->[1]} @{$AoE};
	#			my $AoLE_tophit = $AoE->[0][3];					#array of array for exon structure from gff
	#			my $tid_tophit = $AoE->[0][0];
				
				my $AoPP = [];
				$G->{$gid} = 1;
				$cnt_ghit++;
				$cnt_ghit4++;
				
				my $cnt_sub = 0;
				my $cnt_true = 1;
				foreach my $A (@{$AoE}){
					my $rscore = $A->[1] / $AoE->[0][1];		#relative score vs top_score
					my $AoLE_target = $A->[3];
					my $AoLC_target = $A->[4];
					
					if($cnt_sub == 0){
						$rscore += 1;
					}
					$cnt_sub++;
					
					#compare gene structures to pick up transcript variants with DIFFERENT exon structures
					my $same_structure = "false";
					foreach my $passed (@{$AoPP}){
	#					my $compdata = Compare_exon_structure($tid_tophit, $A->[0], $AoLE_tophit, $AoLE_target, $AoLE_tophit->[0][3], $AoLE_target->[0][3], 100, 500, 0.99);
						my $AoLE_passed = $passed->[1];		#exon
						my $AoLC_passed = $passed->[2];		#CDS
						my $compdata1 = Compare_exon_structure($passed->[0], $A->[0], $AoLE_passed, $AoLE_target, $AoLE_passed->[0][3], $AoLE_target->[0][3], 10, 200, 0.99);
						my $compdata2 = Compare_exon_structure($passed->[0], $A->[0], $AoLC_passed, $AoLC_target, $AoLC_passed->[0][3], $AoLC_target->[0][3], 10, 200, 0.99);
						my $same_num_exonCDS = Compare_exon2CDS($AoLE_target, $AoLC_target, $AoLE_passed, $AoLC_passed);
						
						if($compdata1->{judge} eq 'true'){
							$same_structure = "true";
						}
						elsif($compdata2->{judge} eq 'true' && $same_num_exonCDS eq 'true'){
							$same_structure = "true";
						}
					}
					
					my $judge = "false";
					if($cnt_sub == 1){
						if($A->[2] > 1){
							$judge = "true";
						}
						elsif($rscore > $rscore_th){
							$judge = "true";
						}
					}
					elsif($same_structure eq 'false'){
						if($A->[2] > 1){
							$judge = "true";
						}
						elsif($rscore >= $rscore_th_second){
							$judge = "true";
						}
					}
					
	#				if($A->[0] =~ /g26853/){
	#					print "E $A->[0] | $rscore | $same_structure | $judge\n";
	#					sleep(1);
	#				}
					
					if($judge eq 'true'){
						$T->{$A->[0]} = $gid.".t".$cnt_true;
						$cnt_true++;
						
						$summary_toptids .= $A->[0]."\tESThint\t".$gid."\t".$num_tr."\n";
						$cnt_thit++;
						$cnt_thit4++;
						
						if($paramset eq '2'){
							last;								#select only best hit when $paraset is set to '2'
						}
						elsif($cnt_true == 4){
							last;
						}
						
						my @pass_cand;
						$pass_cand[0] = $A->[0];
						$pass_cand[1] = $A->[3];		#$AoLE_target (exon)
						$pass_cand[2] = $A->[4];		#$AoLC_target (CDS)
						push(@{$AoPP}, \@pass_cand);
					}
				}
			}
			elsif($include_canonicalORF =~ /y/i){
				my $cnt_true = 1;
				
				my @eachTID_selected;
				my $num_TID = @eachTID;
				if($num_TID == 1){
					@eachTID_selected = @eachTID;
				}
				else{
					my $num_nexon_start_05 = 0;
					foreach my $tid (@eachTID){
						unless($hash_startcodon->{$tid}{nexon_start}){
							$hash_startcodon->{$tid}{nexon_start} = 0;
						}
						my $ratio_nexon_start = $hash_startcodon->{$tid}{nexon_start} / $hash_startcodon->{$tid}{num_exon};
						
						if($ratio_nexon_start < 0.5){
							$num_nexon_start_05++;
						}
					}
					
					my $th_num_nexon_start = 1;
					if($num_nexon_start_05 > 0){			#set threshold to omit transcript whose start_codon is located on the latter part of exon
						$th_num_nexon_start = 0.5;
					}
					
					my $htmp_combine = {};
					foreach my $tid (@eachTID){
						my $pseqlen = $hash_pseq->{$tid}{len};
						my $num_exon = $hash_startcodon->{$tid}{num_exon};
						my $num_CDS = $hash_startcodon->{$tid}{num_CDS};
						my $ratio_nexon_start = $hash_startcodon->{$tid}{nexon_start} / $hash_startcodon->{$tid}{num_exon};
						my $sum_exonCDS = $num_exon + $num_CDS;
						
						if($ratio_nexon_start <= $th_num_nexon_start){			#omit transcript whose start_codon is located on the latter part of exon
							unless($htmp_combine->{$sum_exonCDS}{$pseqlen}){
								$htmp_combine->{$sum_exonCDS}{$pseqlen} = $tid;
							}
						}
					}
					
					my @SECDS = keys(%{$htmp_combine});
					@SECDS = sort {$b <=> $a} @SECDS;
					
					foreach my $sum_exonCDS (@SECDS){
						my $htmp_prot = $htmp_combine->{$sum_exonCDS};
						my @LnProt = keys(%{$htmp_prot});
						@LnProt = sort {$b <=> $a} @LnProt;
						
						foreach my $pseqlen (@LnProt){
							push(@eachTID_selected, $htmp_combine->{$sum_exonCDS}{$pseqlen});
						}
					}
				}
				
				foreach my $tid (@eachTID_selected){
	#				print "$Mstart->{$tid}\n$hash_seq->{$tid}{seq}\n$hash_pseq->{$tid}{seq}\n\n";
	#				sleep(1);
					
					if($Mstart->{$tid}){
						my $judge_ORF = Judge_strictORF($hash_seq->{$tid}{seq}, $hash_pseq->{$tid}{seq});
						
						if($judge_ORF eq 'true'){
							$G->{$gid} = 1;
							$T->{$tid} = $gid.".t".$cnt_true;
							$cnt_true++;
							
							$summary_toptids .= $tid."\tORF (M to stop)\t".$gid."\t".$num_tr."\n";
							$cnt_ghit++;
							$cnt_ghit5++;
							$cnt_thit++;
							$cnt_thit5++;
							$cnt_orf_ghit++;
							$cnt_orf_thit++;
#							last;
						}
					}
				}
			}
		}
		
		if(@{$AoA}){
			my @O;
			foreach my $A (@{$AoA}){
				push(@O, $A->[0]);
			}
			$cnt_bl_thit += @O;
			$cnt_bl_ghit++;
		}
		else{
			$cnt_bl_uthit += @eachTID;
			$cnt_bl_ughit++;
		}
		
		if(@{$AoH}){
			my @O;
			foreach my $A (@{$AoH}){
				push(@O, $A->[0]);
			}
			$cnt_pf_thit += @O;
			$cnt_pf_ghit++;
		}
		else{
			$cnt_pf_uthit += @eachTID;
			$cnt_pf_ughit++;
		}
		
		if(@{$AoT}){
			my @O;
			foreach my $A (@{$AoT}){
				push(@O, $A->[0]);
			}
			$cnt_bn_thit += @O;
			$cnt_bn_ghit++;
		}
		else{
			$cnt_bn_uthit += @eachTID;
			$cnt_bn_ughit++;
		}
		
		if(@{$AoE}){
			my @O;
			foreach my $A (@{$AoE}){
				push(@O, $A->[0]);
			}
			$cnt_he_thit += @O;
			$cnt_he_ghit++;
		}
		else{
			$cnt_he_uthit += @eachTID;
			$cnt_he_ughit++;
		}
	}
	
	my $stats;
	$stats .= "\nResult summary\n";
	$stats .= "! total      : [$cnt_gid] genes with [$num_tid] transcripts\n";
	$stats .= "! blastp     : [$cnt_bl_ghit] genes with [$cnt_bl_thit] transcripts have some hit\n";
	$stats .= "! blastp     : [$cnt_bl_ughit] genes with [$cnt_bl_uthit] transcripts do NOT have any hit\n";
	
	if($paramset eq '1'){
		$stats .= "! hmmsearch  : [$cnt_pf_ghit] genes with [$cnt_pf_thit] transcripts have some hit\n";
		$stats .= "! hmmsearch  : [$cnt_pf_ughit] genes with [$cnt_pf_uthit] transcripts do NOT have any hit\n";
		$stats .= "! bnastn     : [$cnt_bn_ghit] genes with [$cnt_bn_thit] transcripts have some hit\n";
		$stats .= "! bnastn     : [$cnt_bn_ughit] genes with [$cnt_bn_uthit] transcripts do NOT have any hit\n";
#		$stats .= "! EST hint   : [$cnt_he_ghit] genes with [$cnt_he_thit] transcripts have some hint\n";
#		$stats .= "! EST hint   : [$cnt_he_ughit] genes with [$cnt_he_uthit] transcripts do NOT have any hint\n";
		
		if($include_canonicalORF =~ /y/i){
			$stats .= "! ORF        : [$cnt_orf_ghit] genes with [$cnt_orf_thit] transcripts have canonical ORF (start to stop codon)\n";
		}
	}
	
	$stats .= "\n";
	$stats .= "! tophit  : [$cnt_ghit] genes with [$cnt_thit] transcripts are selected as tophit\n";
	
#	if($paramset eq '1'){
#		$stats .= "            [$cnt_ghit0] genes with [$cnt_thit0] transcripts (blastp and hmmsearch)\n";
#	}
	
	$stats .= "            [$cnt_ghit1] genes with [$cnt_thit1] transcripts (blastp)\n";
	
	if($paramset eq '1'){
		$stats .= "            [$cnt_ghit2] genes with [$cnt_thit2] transcripts (hmmsearch)\n";
		$stats .= "            [$cnt_ghit3] genes with [$cnt_thit3] transcripts (blastn)\n";
#		$stats .= "            [$cnt_ghit4] genes with [$cnt_thit4] transcripts (EST hint)\n";
	}
	
	print $stats,"\n";
	my $srfile0 = "summary_stats.txt";
	my $srfile1 = "selected_transcripts.tsv";
	my $srfile2 = "list_confident_blastp.tsv";
	SAVE($srfile0, $stats);
	SAVE($srfile1, $summary_toptids);
	SAVE($srfile2, $blastp_confident);
	
#	Extract_seq($predict_pep, $T, "confident_protein.fasta");
#	Extract_seq($predict_rna, $T, "confident_transcript.fasta");
	
	#---------------------------------------------------------------//
	# Find overlapping transcripts with opposite directions; keeping the best possible one (discard another)
	print "! fixing transcripts locating at the same genome position with opposite directions...\n";
	my $eval_th3 = 1e-30;
	my $maxhit3 = 10;
	my $bprefix1 = "bN_self_blastn_exon";
	my $self_blastn = "self_blastn_result.txt";
	
	$bin_blastn = Personal_common::Comma2space($bin_blastn);
	$bin_blastp = Personal_common::Comma2space($bin_blastp);
	$bin_makedb = Personal_common::Comma2space($bin_makedb);
	MakeBlastDB($bin_makedb, $predict_rna, 1);
	
	my $btmp = "scripts";
	unless(-e $btmp){
		system("mkdir $btmp");
	}
	
	#--------------------------------------//
	print "! self-blastn q=[$predict_rna]...\n";
	if(-e $self_blastn){
		system("rm $self_blastn");
	}
	
	unless(-e $self_blastn){
		my $splits = Split_query($predict_rna, 8, $bprefix1, "n");
		my $j = @{$splits};
		
		my $thrs = [];
		my @eachRs;
		my @SHs;
		for(my $k = 0; $k < $j; $k++){
			my $sh_file = $bprefix1.".$k.sh";
			my $each_result = $bprefix1.".$k.txt";
			my $sh = "$bin_blastn -db $predict_rna -query $splits->[$k] -num_threads 1 -out $each_result -outfmt 6 -evalue $eval_th3 -max_target_seqs $maxhit3\n";
			
			unless(-e $each_result){
				open(my $shfh, ">", $sh_file) or die;
				print $shfh $sh;
				close $shfh;
				
#				print "! thread [$k] starting ...\n";
				
				my $thr = threads->new(\&Bash_exe, $sh_file, $k, "n");
				push(@{$thrs}, $thr);
				push(@eachRs, $each_result);
				push(@SHs, $sh_file);
			}
#			else{
#				print "! [$each_result] already exists. skipping...\n";
#			}
		}
		
		foreach my $thr (@{$thrs}){
			$thr->join();
		}
		
		my $cmd = "cat ".join(" ", @eachRs)." > $self_blastn";
		system("$cmd");
		
		foreach my $each_result (@eachRs){
			system("mv $each_result $btmp");
		}
		foreach my $sh_file (@SHs){
			system("mv $sh_file $btmp");
		}
		foreach my $each_fasta (@{$splits}){
			system("mv $each_fasta $btmp");
		}
	}
#	else{
#		print "! [$self_blastn] already exists. skipping blast...\n";
#	}
	
	my $hbnhits = Find_matches_with_opposite_directions($self_blastn, $t2g, $T, $hash_seq, 97, 50, 1e-30);
	my $hdiscard = {};
	my $hkeep = {};
	my $hash_g2sid = {};
	
	foreach my $gid (@sortedGID){
		if($hbnhits->{$gid}){
			my @hbn_each = split(/\n/, $hbnhits->{$gid});
			my $hrev = {};
			
			foreach my $line (@hbn_each){
				#QUERY	HIT	PERCENT_IDENTITY	ALIGNMENT_LENGTH	MISMATCH_COUNT	GAP_OPEN_COUNT	QUERY_START	QUERY_END	HIT_START	HIT_END	E-VALUE	SCORE	hgid
				
				my @A = split(/\t/, $line);
				my $tid = $A[0];
				my $hit = $A[1];
				my $hgid = $A[12];
				
				if($hash_t2sid->{$tid} && $hash_t2sid->{$hit} && $hash_t2sid->{$tid} eq $hash_t2sid->{$hit}){
					$hash_g2sid->{$gid} = $hash_t2sid->{$tid};
					$hash_g2sid->{$hgid} = $hash_t2sid->{$hit};
					
					my $AoLE_id1 = $hash_exon->{$tid};
					my $AoLE_hit1 = $hash_exon->{$hit};
	#				my $compdata = Compare_exon_structure_reverse($tid, $hit, $AoLE_id1, $AoLE_hit1, $AoLE_id1->[0][3], $AoLE_hit1->[0][3], 100, 1000, 0.1, 0.9);
					my $compdata = Compare_exon_structure_reverse($tid, $hit, $AoLE_id1, $AoLE_hit1, $AoLE_id1->[0][3], $AoLE_hit1->[0][3], 50, 100, 0.5);
					
					if($compdata->{judge} eq 'true'){
						
						# transcripts are overlapping between tid and hit
						#
						#      ==============|----------|============|----------------|=================|------->	tid
						#      |||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
						#     <==============|----------|============|----------------|=================|-------	hit
						#
						# Keep either transcript with functional protein domains and/or homology to known sequences
						
						my $blastp_score_q = 0;
						my $blastn_score_q = 0;
						my $hmm_score_q = 0;
						my $Mstart_score_q = 1;
						
						if($confidentP->{$tid}){
							my @H = split(/\n/, $confidentP->{$tid});
							foreach my $h (@H){
								my @A = split(/\t/, $h);
								
								unless($A[1] eq 'NA'){
									$blastp_score_q += $A[10];
								}
							}
						}
						if($confidentT->{$tid}){
							my @H = split(/\n/, $confidentT->{$tid});
							foreach my $h (@H){
								my @A = split(/\t/, $h);
								
								unless($A[1] eq 'NA'){
									$blastn_score_q += $A[10];
								}
							}
						}
						if($confidentH->{$tid}){
							my @H = split(/\n/, $confidentH->{$tid});
							foreach my $h (@H){
								my @A = split(/\t/, $h);
								$hmm_score_q += $A[7];
							}
						}
						if($Mstart->{$tid}){
							$Mstart_score_q = 1;
						}
						
						my $blastp_score_h = 0;
						my $blastn_score_h = 0;
						my $hmm_score_h = 0;
						my $Mstart_score_h = 1;
						
						if($confidentP->{$hit}){
							my @H = split(/\n/, $confidentP->{$hit});
							foreach my $h (@H){
								my @A = split(/\t/, $h);
								
								unless($A[1] eq 'NA'){
									$blastp_score_h += $A[10];
								}
							}
						}
						if($confidentT->{$hit}){
							my @H = split(/\n/, $confidentT->{$hit});
							foreach my $h (@H){
								my @A = split(/\t/, $h);
								
								unless($A[1] eq 'NA'){
									$blastn_score_h += $A[10];
								}
							}
						}
						if($confidentH->{$hit}){
							my @H = split(/\n/, $confidentH->{$hit});
							foreach my $h (@H){
								my @A = split(/\t/, $h);
								$hmm_score_h += $A[7];
							}
						}
						if($Mstart->{$hit}){
							$Mstart_score_h = 1;
						}
						
						my $total_score_q = ($blastp_score_q + $blastn_score_q + $hmm_score_q) * $Mstart_score_q;
						my $total_score_h = ($blastp_score_h + $blastn_score_h + $hmm_score_h) * $Mstart_score_h;
						
						$hrev->{$hgid}{score_q} += $total_score_q;
						$hrev->{$hgid}{score_h} += $total_score_h;
						$hrev->{$hgid}{blastp_score_q} += $blastp_score_q;
						$hrev->{$hgid}{blastp_score_h} += $blastp_score_h;
						$hrev->{$hgid}{blastn_score_q} += $blastn_score_q;
						$hrev->{$hgid}{blastn_score_h} += $blastn_score_h;
						$hrev->{$hgid}{hmm_score_q} += $hmm_score_q;
						$hrev->{$hgid}{hmm_score_h} += $hmm_score_h;
					}
				}
			}
			
			my @HGID = keys(%{$hrev});
			foreach my $hgid (@HGID){
#				if($gid eq 'g81' || $gid eq 'g80'){
#					print "$gid $hgid | $hrev->{$hgid}{score_q} $hrev->{$hgid}{blastp_score_q} $hrev->{$hgid}{blastn_score_q} $hrev->{$hgid}{hmm_score_q} | $hrev->{$hgid}{score_h} $hrev->{$hgid}{blastp_score_h} $hrev->{$hgid}{blastn_score_h} $hrev->{$hgid}{hmm_score_h}";
#				}
				
				if($hrev->{$hgid}{score_q} > $hrev->{$hgid}{score_h}){
					if($hrev->{$hgid}{blastp_score_h} >= 100 || $hrev->{$hgid}{hmm_score_h} >= 100){				#If score of blastp or hmm >= 100, keep the gene.
						$hkeep->{$hgid} = $hgid.",".$hash_g2sid->{$hgid}.",".$hrev->{$hgid}{score_h}.",".$hrev->{$hgid}{blastp_score_h}.",".$hrev->{$hgid}{blastn_score_h}.",".$hrev->{$hgid}{hmm_score_h};
						$hkeep->{$hgid} .= ",keep,".$gid.",".$hash_g2sid->{$gid}.",".$hrev->{$hgid}{score_q}.",".$hrev->{$hgid}{blastp_score_q}.",".$hrev->{$hgid}{blastn_score_q}.",".$hrev->{$hgid}{hmm_score_q};
					}
					else{
						$hdiscard->{$hgid} = $hgid.",".$hash_g2sid->{$hgid}.",".$hrev->{$hgid}{score_h}.",".$hrev->{$hgid}{blastp_score_h}.",".$hrev->{$hgid}{blastn_score_h}.",".$hrev->{$hgid}{hmm_score_h};
						$hdiscard->{$hgid} .= ",discard,".$gid.",".$hash_g2sid->{$gid}.",".$hrev->{$hgid}{score_q}.",".$hrev->{$hgid}{blastp_score_q}.",".$hrev->{$hgid}{blastn_score_q}.",".$hrev->{$hgid}{hmm_score_q};
					}
				}
				elsif($hrev->{$hgid}{score_q} < $hrev->{$hgid}{score_h}){
					if($hrev->{$hgid}{blastp_score_q} >= 100 && $hrev->{$hgid}{hmm_score_q} >= 100){				#If score of blastp or hmm >= 100, keep the gene.
						$hkeep->{$gid} = $gid.",".$hash_g2sid->{$gid}.",".$hrev->{$hgid}{score_q}.",".$hrev->{$hgid}{blastp_score_q}.",".$hrev->{$hgid}{blastn_score_q}.",".$hrev->{$hgid}{hmm_score_q};
						$hkeep->{$gid} .= ",keep,".$hgid.",".$hash_g2sid->{$hgid}.",".$hrev->{$hgid}{score_h}.",".$hrev->{$hgid}{blastp_score_h}.",".$hrev->{$hgid}{blastn_score_h}.",".$hrev->{$hgid}{hmm_score_h};
					}
					else{
						$hdiscard->{$gid} = $gid.",".$hash_g2sid->{$gid}.",".$hrev->{$hgid}{score_q}.",".$hrev->{$hgid}{blastp_score_q}.",".$hrev->{$hgid}{blastn_score_q}.",".$hrev->{$hgid}{hmm_score_q};
						$hdiscard->{$gid} .= ",discard,".$hgid.",".$hash_g2sid->{$hgid}.",".$hrev->{$hgid}{score_h}.",".$hrev->{$hgid}{blastp_score_h}.",".$hrev->{$hgid}{blastn_score_h}.",".$hrev->{$hgid}{hmm_score_h};
					}
				}
			}
		}
	}
	
	my $G2 = {};
	my $T2 = {};
	
	my @sortedGID2;
	my $cnt_overlap_skip = 0;
	my $cnt_overlap_keep = 0;
	my $log_overlap_status = "ID skipped,seq,sum score,blastp,blastn,hmm,status,ID kept,seq,sum score,blastp,blastn,hmm\n";
	foreach my $gid (@sortedGID){
		if($G->{$gid}){
			if($hdiscard->{$gid}){		#skip
				$log_overlap_status .= $hdiscard->{$gid}."\n";
				$cnt_overlap_skip++;
				next;
			}
			elsif($hdiscard->{$gid}){
				$log_overlap_status .= $hdiscard->{$gid}."\n";
				$cnt_overlap_keep++;
			}
			
			my @eachTID = split(/\n/, $g2t->{$gid});
			my $numT = 0;
			
			foreach my $tid (@eachTID){
				if($T->{$tid}){
					$T2->{$tid} = $T->{$tid};
					$numT++;
				}
			}
			
			if($numT > 0){
				$G2->{$gid} = $G->{$gid};
				push(@sortedGID2, $gid);
			}
		}
	}
	
	SAVE("log_overlap_skip.csv", $log_overlap_status);
	print "! [$cnt_overlap_skip] genes are discard candidates due to overlapping with other gene\n";
	print "! [$cnt_overlap_keep] genes are kept as they encode known protein seq while overlapping with other\n";
	
	print "\n";
	my $selected_gff = "confident_db".$dbset."_pr".$paramset."_".$prefix1.".gff3";
	my $selected_gff_unique = "confident_singletranscript_db".$dbset."_pr".$paramset."_".$input_gff;
	my $selected_gff_noncoding = "candidate_noncoding_db".$dbset."_pr".$paramset."_".$input_gff;
	my $list_IDconvert = Extract_gff($input_gff, $G2, $T2, $selected_gff, $selected_gff_unique, $selected_gff_noncoding, $g2t, $gid_prefix);
	my $rfile3 = "list_IDconvert.tsv";
	SAVE($rfile3, $list_IDconvert);
	
	#-----------------------------------------------------//
	#not in use
	my $fix_duplication_script = "$script_path/Fixgff.pl";
	unless(-e $fix_duplication_script){
		print "! script [$fix_duplication_script] is missing, skip analysis...\n";
	}
	elsif($estgffhint && -e $estgffhint){
		print "\n! Fix overlapping annotation...\n";
		my $cmd = "perl $fix_duplication_script $selected_gff $estgffhint $srfile2 $genome pipe";
		print "! cmd=[$cmd]\n";
		system("$cmd");
	}
	
	#-----------------------------------------------------//
	my $selected_gff_fix = "confident_db".$dbset."_pr".$paramset."_".$prefix1."_fixnonoverlap.gff3";
	my $cmd_fix1 = "perl $script_path/Fixgff_nonoverlap.pl $selected_gff y";
	my $cmd_fix2 = "perl $script_path/Fixgff_ChrID.pl $selected_gff_fix pipe >> ./log_FixGff_ChrPos.txt 2>&1";
	if(-e $selected_gff){
		print "! cmd=[$cmd_fix1]\n";
		system($cmd_fix1);
	}
	if(-e $selected_gff_fix){
		print "! cmd=[$cmd_fix2]\n";
		system($cmd_fix2);
		
		my $selected_predict_pep = "confident_db".$dbset."_pr".$paramset."_".$prefix1."_protein.fasta";
		my $selected_predict_rna = "confident_db".$dbset."_pr".$paramset."_".$prefix1."_exon.fasta";
		
		print "! converting gff to sequence [$selected_gff_fix]...\n";
		my $cmdgff1 = "$bin_gffread $selected_gff_fix -g $genome -w $selected_predict_rna -y $selected_predict_pep";
		print "! cmd=[$cmdgff1]\n";
		system("$cmdgff1");
		
		my $final_gff = $wdir."_predicted_genes.gff3";
		my $final_gff_1tr = $wdir."_predicted_genes_1transcript.gff3";
		my $final_protein = $wdir."_predicted_genes_proteins.fasta";
		my $final_transcript = $wdir."_predicted_genes_transcripts.fasta";
		
		system("cp $selected_gff_fix ../$final_gff");
		system("mv $selected_predict_pep ../$final_protein");
		system("mv $selected_predict_rna ../$final_transcript");
		
		Gff_one_transcript($selected_gff_fix, "../$final_gff_1tr");
		
		print "\n[Final result]\n";
		my $summary = Open_gff("../$final_gff");
		SAVE("summary_predicted_genes.csv", $summary);
		
		print "! gff         = [$final_gff]\n";
		print "! transcript  = [$final_transcript]\n";
		print "! protein     = [$final_protein]\n";
	}
	else{
		print "! missing [$selected_gff_fix]\n";
	}
	
	#---------------------------------------------------------------------------//
}

END:{
	my $end1 = "";
}
END2:{
	my $end2 = "";
}

################################################################################
#-------------------------------------------------------------------------------
sub Batchrun{
my ($sh, $logf, $i, $neach) = @_;

print " thread [$i] : searching [$neach] HMMs...\n";
if(system("bash $sh > $logf 2>&1") != 0){
	print "! thread [$i] : failed.\n";
	die;
}
else{
	print "! thread [$i] : completed.\n";
	system("rm $sh");
	system("rm $logf");
}


}


#-------------------------------------------------------------------------------
sub Gff_one_transcript{
my $file = shift;
my $rfile = shift;

open(my $fh, "<", $file);
my $r = "##gff-version 3\n";
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	my @A = split(/\t/, $line);
	my $numA = @A;
	
	if($numA >= 9){
		if($A[2] eq 'gene'){
			$r .= $line."\n";
		}
		else{
			my @B = split(/\;/, $A[8]);
			
			my $tid;
			foreach my $tag (@B){
				if($tag =~ /Parent\=/){
					$tid = $tag;
					$tid =~ s/Parent\=//;
					last;
				}
			}
			
			if($tid && $tid =~ /\.t1/){
				$r .= $line."\n";
			}
		}
	}
}
close $fh;

open(my $rfh, ">", $rfile);
print $rfh $r;
close $rfh;

}


#-------------------------------------------------------------------------------
sub Find_matches_with_opposite_directions{
my $file = shift;
my $t2g = shift;
my $T = shift;
my $lnh = shift;
my $pcnt_th = shift;
my $pcov_th = shift;
my $eval_th = shift;

print "! reading [$file]...\n";
open(my $fh, "<", $file);
my $hash = {};
my $cnt_opposite = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	#QUERY	HIT	PERCENT_IDENTITY	ALIGNMENT_LENGTH	MISMATCH_COUNT	GAP_OPEN_COUNT	QUERY_START	QUERY_END	HIT_START	HIT_END	E-VALUE	SCORE
	my @A = split(/\t/, $line);
	my $qpos0 = $A[6];
	my $qpos1 = $A[7];
	my $hpos0 = $A[8];
	my $hpos1 = $A[9];
	my $qd = $qpos1 - $qpos0;
	my $hd = $hpos1 - $hpos0;
	
	unless($t2g->{$A[0]}){
		print "! missing gid for [$A[0]]\n";
		die;
	}
	unless($t2g->{$A[1]}){
		print "! missing gid for [$A[1]]\n";
		die;
	}
	unless($lnh->{$A[0]}{len}){
		print "! missing seq length info for [$A[0]]\n";
		die;
	}
	unless($lnh->{$A[1]}{len}){
		print "! missing seq length info for [$A[1]]\n";
		die;
	}
	
	if($T->{$A[0]} && $T->{$A[1]}){
		my $qgid = $t2g->{$A[0]};
		my $hgid = $t2g->{$A[1]};
		my $qlen = $lnh->{$A[0]}{len};
		my $hlen = $lnh->{$A[1]}{len};
		
		my $qcov = abs($qd) / $qlen * 100;
		my $hcov = abs($hd) / $hlen * 100;
		
#		if($qd > 0 && $hd < 0 && $A[2] >= $pcnt_th && $A[10] <= $eval_th && $qcov >= $pcov_th && $hcov >= $pcov_th){
		if($qd > 0 && $hd < 0 && $A[2] >= $pcnt_th && $A[10] <= $eval_th && $qcov >= $pcov_th){
			$hash->{$qgid} .= join("\t", @A)."\t".$hgid."\n";
			$cnt_opposite++;
		}
	}
}
close $fh;

print "! [$cnt_opposite] hits with opposite directions\n";

return $hash;
}


#-------------------------------------------------------------------------------
sub Bash_exe{
my $sh_file = shift;
my $num = shift;
my $nohup = shift;

system("bash $sh_file\n");

#unless($nohup && $nohup eq 'pipe'){
#	print "! thread [$num] completed.\n";
#}

return $num;
}


#-------------------------------------------------------------------------------
sub Split_query{
my $query = shift;
my $core = shift;
my $qstr = shift;
my $nohup = shift;

print "reading [$query]...\n";
my $fh;
if($query =~ /\.gz/){
	open($fh, "gzip -dc $query |") or die;
}
else{
	open($fh, "<", $query) or die;
}
my $cnt = 0;
my $ID;
my $seq;
my @IDs;
my $hash = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		unless($cnt == 0){
			push(@IDs, $ID);
			$hash->{$ID} = $seq;
		}
		$ID = $line;
		$ID =~ s/>//;
		$seq = "";
		$cnt++;
	}
	else{
		$seq .= $line;
	}
}
close $fh;

if($seq){
	push(@IDs, $ID);
	$hash->{$ID} = $seq;
}

print "! [$cnt] sequences\n";

my $d = int($cnt / $core) + 1;

unless($nohup && $nohup eq 'pipe'){
	print "splitting query sequence into [$core] files...\n";
	print "each file will contain [$d] sequences...\n";
}
else{
	print "blast with [$core] partitions...\n";
}

my $seg = $d;
my $tmpfa;
my @rfiles;
my $n = 0;
for(my $i = 0; $i < $cnt; $i++){
	if($i == $seg){
		my $fasta = "$qstr.$n.fa";
		open(my $rfh, ">", $fasta) or die;
		print $rfh $tmpfa;
		close $rfh;
#		print "! [$fasta]\n";
		
		push(@rfiles, $fasta);
		
		$n++;
		$tmpfa = "";
		$seg += $d;
	}
	$tmpfa .= ">$IDs[$i]\n$hash->{$IDs[$i]}\n";
}

if($tmpfa){
	my $fasta = "$qstr.$n.fa";
	open(my $rfh, ">", $fasta) or die;
	print $rfh $tmpfa;
	close $rfh;
#	print "! [$fasta]\n";
	
	push(@rfiles, $fasta);
}
#print "! done\n\n";

return \@rfiles;
}


#-------------------------------------------------------------------------------
sub MakeBlastDB{
my $bin_makedb = shift;
my $fasta = shift;
my $program = shift;

my $blastdb = $fasta;

if($program eq '2'){
	my $db1 = $blastdb."\.phd";
	my $db2 = $blastdb."\.phi";
	my $db3 = $blastdb."\.phr";
	my $db4 = $blastdb."\.pin";
	my $db5 = $blastdb."\.pog";
	my $db6 = $blastdb."\.psd";
	my $db7 = $blastdb."\.psi";
	my $db8 = $blastdb."\.psq";
	unless(-e $db1 && -e $db2 && -e $db3 && -e $db4 && -e $db5 && -e $db6 && -e $db7 && -e $db8){
		print "! making blast db for [$blastdb]...\n";
		system("$bin_makedb -in $blastdb -dbtype prot -hash_index > /dev/null 2>&1");
	}
	else{
		print "! blast db already exists for [$blastdb]\n";
	}
}
elsif($program eq '1'){
	my $db1 = $blastdb."\.nhd";
	my $db2 = $blastdb."\.nhi";
	my $db3 = $blastdb."\.nhr";
	my $db4 = $blastdb."\.nin";
	my $db5 = $blastdb."\.nog";
	my $db6 = $blastdb."\.nsd";
	my $db7 = $blastdb."\.nsi";
	my $db8 = $blastdb."\.nsq";
	unless(-e $db1 && -e $db2 && -e $db3 && -e $db4 && -e $db5 && -e $db6 && -e $db7 && -e $db8){
		print "! making blast db for [$blastdb]...\n";
		system("$bin_makedb -in $blastdb -dbtype nucl -hash_index > /dev/null 2>&1");
	}
	else{
		print "! blast db already exists for [$blastdb]\n";
	}
}

}


#-------------------------------------------------------------------------------
sub Open_gff{
my $gff3 = shift;

#print "! reading gff3...\n";
open(my $fh, "<", $gff3) or die;
my $t2g = {};
my $hash = {};
my @GID;
my $gcnt = 0;
my @L;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	unless($line){
#		print "! missing line\n";
		next;
	}
	
	my @tag = split(/\;/, $A[8]);
	
	if($A[2] eq 'gene'){
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$gid = $val;
				$gid =~ s/ID\=//;
				last;
			}
		}
		$gcnt++;
		
		push(@GID, $gid);
		
		$hash->{$gid}{data} = $gid.",".$A[0].",".$A[3].",".$A[4].",".$A[6];
	}
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA' || $A[2] eq 'tRNA' || $A[2] eq 'snoRNA' || $A[2] eq 'rRNA' || $A[2] eq 'SRP_RNA' || $A[2] eq 'snRNA' || $A[2] eq 'microRNA'){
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
		
		$t2g->{$tid} = $gid;
		$hash->{$gid}{num_variant} += 1;
	}
	
	push(@L, $line);
}
close $fh;

foreach my $line (@L){
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	
#	elsif($A[2] eq 'exon' || $A[2] eq 'CDS' || $A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
	if($A[2] eq 'CDS'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		my @tmp = split(/,/, $tid);
		if($tid =~ /AT/){
			$tid = $tmp[0];
		}
		
		unless($t2g->{$tid}){
			print "! missing gid for [$tid]\n";
			sleep(1);
		}
		
		my $gid = $t2g->{$tid};
		$hash->{$gid}{num_CDS} += 1;
	}
}

#print " [$gcnt] genes\n";

my $r = "gid,chr,pos0,pos1,strand,num_variant,total_num_CDS\n";
my $numpc = 0;
my $numnc = 0;
my $numpc_tr = 0;
my $hcnt = {};
foreach my $gid (@GID){
	unless($hash->{$gid}{num_variant}){
		$hash->{$gid}{num_variant} = 0;
	}
	unless($hash->{$gid}{num_CDS}){
		$hash->{$gid}{num_CDS} = 0;
		$numnc++;
	}
	else{
		$numpc++;
		$numpc_tr += $hash->{$gid}{num_variant};
	}
	
	my $tmp = $hash->{$gid}{data}.",".$hash->{$gid}{num_variant}.",".$hash->{$gid}{num_CDS};
	my @B = split(/,/, $tmp);
	$hcnt->{$B[1]} += 1;
	$r .= $tmp."\n";
}

print "! Finally, [$numpc] protein-coding genes and [$numpc_tr] transcripts\n";
#print " [$numnc] non-coding\n";

my @Chrs = keys(%{$hcnt});
@Chrs = sort {$a cmp $b} @Chrs;

$r .= "\nChr,num gene\n";
foreach my $sid (@Chrs){
	$r .= $sid.",".$hcnt->{$sid}."\n";
}

return $r;
}


#-------------------------------------------------------------------------------
sub CmdExe{
my $cmd = shift;

if($cmd){
	system($cmd);
}

}


#-------------------------------------------------------------------------------
sub GetFilename{
my $path = shift;

my @tmp = split(/\//, $path);
my $ntmp = @tmp;

return $tmp[$ntmp - 1];
}


#-------------------------------------------------------------------------------
sub Judge_strictORF{
my $rna = shift;
my $pep = shift;

my $ln = length($rna);
my $lnp = length($pep);

my @posM;
for(my $i = 0; $i < $ln - 2; $i++){
	my $codon = substr($rna, $i, 3);
	if($codon =~ /atg/i){
		push(@posM, $i);
	}
}

my $judge = "false";
foreach my $m (@posM){
	my $proteinseq;
	my $stop_codon = 0;
	for(my $i = $m; $i < $ln; $i += 3){
		my $codon = substr($rna, $i, 3);
		
		my $aa;
		if($codon){
			if($codon =~ /gct/i || $codon =~ /gcc/i || $codon =~ /gca/i || $codon =~ /gcg/i){$aa = "A";}
			elsif($codon =~ /tta/i || $codon =~ /ttg/i || $codon =~ /ctt/i || $codon =~ /ctc/i || $codon =~ /cta/i || $codon =~ /ctg/i){$aa = "L";}
			elsif($codon =~ /cgt/i || $codon =~ /cgc/i || $codon =~ /cga/i || $codon =~ /cgg/i || $codon =~ /aga/i || $codon =~ /agg/i){$aa = "R";}
			elsif($codon =~ /aaa/i || $codon =~ /aag/i){$aa = "K";}
			elsif($codon =~ /aat/i || $codon =~ /aac/i){$aa = "N";}
			elsif($codon =~ /atg/i){$aa = "M";}
			elsif($codon =~ /gat/i || $codon =~ /gac/i){$aa = "D";}
			elsif($codon =~ /ttt/i || $codon =~ /ttc/i){$aa = "F";}
			elsif($codon =~ /tgt/i || $codon =~ /tgc/i){$aa = "C";}
			elsif($codon =~ /cct/i || $codon =~ /ccc/i || $codon =~ /cca/i || $codon =~ /ccg/i){$aa = "P";}
			elsif($codon =~ /caa/i || $codon =~ /cag/i){$aa = "Q";}
			elsif($codon =~ /tct/i || $codon =~ /tcc/i || $codon =~ /tca/i || $codon =~ /tcg/i || $codon =~ /agt/i || $codon =~ /agc/i){$aa = "S";}
			elsif($codon =~ /gaa/i || $codon =~ /gag/i){$aa = "E";}
			elsif($codon =~ /act/i || $codon =~ /acc/i || $codon =~ /aca/i || $codon =~ /acg/i){$aa = "T";}
			elsif($codon =~ /ggt/i || $codon =~ /ggc/i || $codon =~ /gga/i || $codon =~ /ggg/i){$aa = "G";}
			elsif($codon =~ /tgg/i){$aa = "W";}
			elsif($codon =~ /cat/i || $codon =~ /cac/i){$aa = "H";}
			elsif($codon =~ /tat/i || $codon =~ /tac/i){$aa = "Y";}
			elsif($codon =~ /att/i || $codon =~ /atc/i || $codon =~ /ata/i){$aa = "I";}
			elsif($codon =~ /gtt/i || $codon =~ /gtc/i || $codon =~ /gta/i || $codon =~ /gtg/i){$aa = "V";}
			elsif($codon =~ /tag/i || $codon =~ /tga/i || $codon =~ /taa/i){$aa = "*";}
		}
		
		if($aa){
			if($aa eq '*'){
				$stop_codon = 1;
				last;
			}
			$proteinseq .= $aa;
		}
	}
	
#	print "$proteinseq\n$pep\n\n";
#	sleep(1);
	
	if($proteinseq eq $pep && $stop_codon eq '1' && $lnp > 10){
		$judge = "true";
	}
}

return $judge;
}


#-------------------------------------------------------------------------------
sub Compare_exon2CDS{
my $AoLE1 = shift;
my $AoLC1 = shift;
my $AoLE2 = shift;
my $AoLC2 = shift;

my $num_exon1 = @{$AoLE1};
my $num_CDS1 = @{$AoLC1};
my $num_exon2 = @{$AoLE2};
my $num_CDS2 = @{$AoLC2};

my $r = "false";
if($num_exon1 eq $num_exon2 && $num_CDS1 eq $num_CDS2){
	$r = "true";
}

return $r;
}


#-------------------------------------------------------------------------------
sub Ratio_exon2CDS{
my $AoLE = shift;
my $AoLC = shift;

my $num_exon = @{$AoLE};
my $num_CDS = @{$AoLC};
my $r = $num_CDS / $num_exon;

return $r;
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

my $numt = @{$Aot};
my $numh = @{$Aoh};

my $pos_t0 = $Aot->[0][0];
my $pos_t1 = $Aot->[$numt - 1][1];
my $pos_h0 = $Aoh->[0][0];
my $pos_h1 = $Aoh->[$numh - 1][1];

my $r;
my $num_hit = 0;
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
		
		if($d0 <= $th0 && $d1 <= $th1 && $tid_strand eq $grp_strand){
			unless($mh->{$j}){
				$r .= "match   | T0=[$val_t0] H0=[$val_h0] d0=[$d0] th=[$th0] | T1=[$val_t1] H1=[$val_h1] d1=[$d1] th=[$th1]\n";
				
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

#if($tid =~ /g42\.t/){
#	print "$r";
#}

my $rhash = {};
$rhash->{judge} = $judge;
$rhash->{score} = $scoret + $scoreh;
$rhash->{scoret} = $scoret;
$rhash->{scoreh} = $scoreh;
$rhash->{rth} = $rth;
$rhash->{str} = $tid."\t".$grp."\t".$numt."\t".$numh."\t".$num_hit."\t".$judge."\n";
$rhash->{min} = $hpos_min;
$rhash->{max} = $hpos_max;

return $rhash;
}


#-------------------------------------------------------------------------------
sub Compare_exon_structure_reverse{
my $tid = shift;
my $grp = shift;
my $Aot = shift;
my $Aoh = shift;
my $tid_strand = shift;
my $grp_strand = shift;
my $ew = shift;
my $uw = shift;
my $rth = shift;

my $numt = @{$Aot};
my $numh = @{$Aoh};

my $pos_t0 = $Aot->[0][0];
my $pos_t1 = $Aot->[$numt - 1][1];
my $pos_h0 = $Aoh->[0][0];
my $pos_h1 = $Aoh->[$numh - 1][1];

my $r;
my $num_hit = 0;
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
		
		if($d0 <= $th0 && $d1 <= $th1 && $tid_strand ne $grp_strand){
			unless($mh->{$j}){
				$r .= "match   | T0=[$val_t0] H0=[$val_h0] d0=[$d0] th=[$th0] | T1=[$val_t1] H1=[$val_h1] d1=[$d1] th=[$th1]\n";
				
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

#if($tid =~ /g42\.t/){
#	print "$r";
#}

my $rhash = {};
$rhash->{judge} = $judge;
$rhash->{score} = $scoret + $scoreh;
$rhash->{scoret} = $scoret;
$rhash->{scoreh} = $scoreh;
$rhash->{rth} = $rth;
$rhash->{str} = $tid."\t".$grp."\t".$numt."\t".$numh."\t".$num_hit."\t".$judge."\n";
$rhash->{min} = $hpos_min;
$rhash->{max} = $hpos_max;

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
my $hhint = {};
my $hsid = {};
my $hstart = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$line =~ s/\"//g;
	
	unless($line){
		next;
	}
	elsif($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	my $tid;
	
	if($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
		#ID=g1.t1;Parent=g1;num_hint_obeyed=1;num_hint_incompatible=4;hint_obeyed=08cbd7ea-861c-440c-8f10-f6a605cf8f61;hint_incompatible=MELO3C018404.2.1,a03b5e5f-9689-4bc3-97d2-f9863c136fff,caa1eb1a-9050-47c9-a500-bc66693cbef6,...
		
		my $num_hint_obeyed = 0;
		my $num_hint_incompatible = 0;
		my $hint_obeyed = "NA";
		my $hint_incompatible = "NA";
		
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
			}
			elsif($val =~ /num_hint_obeyed\=/){
				$num_hint_obeyed = $val;
				$num_hint_obeyed =~ s/num_hint_obeyed\=//;
			}
			elsif($val =~ /num_hint_incompatible\=/){
				$num_hint_incompatible = $val;
				$num_hint_incompatible =~ s/num_hint_incompatible\=//;
			}
			elsif($val =~ /hint_obeyed\=/){
				$hint_obeyed = $val;
				$hint_obeyed =~ s/hint_obeyed\=//;
			}
			elsif($val =~ /hint_incompatible\=/){
				$hint_incompatible = $val;
				$hint_incompatible =~ s/hint_incompatible\=//;
			}
		}
		
		$hsid->{$tid} = $A[0];
		
#		print "! [$tid] [$num_hint_obeyed] [$num_hint_incompatible]\n";
#		sleep(1);
		
		$hhint->{$tid}{num_hint_obeyed} = $num_hint_obeyed;
		$hhint->{$tid}{num_hint_incompatible} = $num_hint_incompatible;
		$hhint->{$tid}{hint_obeyed} = $hint_obeyed;
		$hhint->{$tid}{hint_incompatible} = $hint_incompatible;
	}
	elsif($A[2] eq 'exon'){
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
				last;
			}
		}
		$hash->{$tid}{exon} .= $line."\n";
	}
	elsif($A[2] eq 'CDS'){
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
				last;
			}
		}
		$hash->{$tid}{CDS} .= $line."\n";
	}
	elsif($A[2] eq 'start_codon'){
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
				last;
			}
		}
		$hstart->{$tid}{pos0} = $A[3];
		$hstart->{$tid}{pos1} = $A[4];
		$hstart->{$tid}{strand} = $A[6];
	}
}
close $fh;

my @TID = keys(%{$hash});
my $numTID = @TID;
my $hexon = {};
my $hCDS = {};
foreach my $tid (@TID){
	my @LE = split(/\n/, $hash->{$tid}{exon});
	
	my $AoLE = [];
	my $num_exon = 0;
	foreach my $line (@LE){
		my @A = split(/\t/, $line);
		my @B;
		$B[0] = $A[3];
		$B[1] = $A[4];
		$B[2] = $tid;
		$B[3] = $A[6];
		push(@{$AoLE}, \@B);
		$num_exon++;
	}
	@{$AoLE} = sort {$a->[0] <=> $b->[0]} @{$AoLE};
	$hexon->{$tid} = $AoLE;
	
	my $num_CDS = 0;
	if($hash->{$tid}{CDS}){
		my @LC = split(/\n/, $hash->{$tid}{CDS});
		
		my $AoLC = [];
		foreach my $line (@LC){
			my @A = split(/\t/, $line);
			my @B;
			$B[0] = $A[3];
			$B[1] = $A[4];
			$B[2] = $tid;
			$B[3] = $A[6];
			push(@{$AoLC}, \@B);
			$num_CDS++;
		}
		@{$AoLC} = sort {$a->[0] <=> $b->[0]} @{$AoLC};
		$hCDS->{$tid} = $AoLC;
	}
	
	if($hstart->{$tid}){
		my $nexon_start = 0;
		foreach my $B (@{$AoLE}){
			$nexon_start++;
			if($B->[0] <= $hstart->{$tid}{pos0} && $hstart->{$tid}{pos1} <= $B->[1]){
				last;
			}
		}
		if($hstart->{$tid}{strand} && $hstart->{$tid}{strand} eq '-'){
			$nexon_start = $num_exon - $nexon_start + 1;
		}
		$hstart->{$tid}{nexon_start} = $nexon_start;
		$hstart->{$tid}{num_exon} = $num_exon;
		$hstart->{$tid}{num_CDS} = $num_CDS;
	}
}

print "! [$numTID] transcripts with exon\n";

my $rh = {};
$rh->{hexon} = $hexon;
$rh->{hCDS} = $hCDS;
$rh->{hhint} = $hhint;
$rh->{hsid} = $hsid;
$rh->{hstart} = $hstart;

return $rh;
}


#-------------------------------------------------------------------------------
sub Extract_seq{
my $query = shift;
my $hash = shift;
my $rfile = shift;

my $fh;
if($query =~ /\.gz/){
	open($fh, "gzip -dc $query |") or die;
}
else{
	open($fh, "<", $query) or die;
}
my $cnt = 0;
my $ID;
my $seq;
my $r;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		if($seq && $hash->{$ID}){
			$r .= ">".$ID."\n".$seq."\n";
		}
		$ID = $line;
		$ID =~ s/\>//;
		
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
		
		$seq = "";
		$cnt++;
	}
	else{
		$seq .= $line;
	}
}
close $fh;

if($seq && $hash->{$ID}){
	$r .= ">".$ID."\n".$seq."\n";
}

if($r){
	open(my $rfh, ">", $rfile);
	print $rfh $r;
	close $rfh;
	print "! output [$rfile]\n";
}

}


#-------------------------------------------------------------------------------
sub Blast_BDH_pipe{
my $script_path = shift;
my $bin = shift;
my $bin_makedb = shift;
my $result = shift;
my $qseq = shift;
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
	
	my $cmd = "perl $script_path/BDH.pl $bin $bin_makedb $qseq $dbseq $option";
	print "\n! cmd=[$cmd]\n";
	system("$cmd");
}
#else{
#	print "! [$result] already exists. skip blast...\n";
#}

}


#-------------------------------------------------------------------------------
sub Extract_gff{
my $gff3 = shift;
my $G = shift;
my $T = shift;
my $rfile = shift;
my $rufile = shift;
my $rncfile = shift;
my $g2t = shift;
my $gid_prefix = shift;

print "! extracting genome annotation from [$gff3]...\n";
open(my $fh, "<", $gff3) or die;
my $hash = {};
my $hexon = {};
my @L;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$line =~ s/\"//g;
	
	if($line =~ /\#/){
		next;
	}
	
	push(@L, $line);
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	my $tid;
	
	if($A[2] eq 'exon' || $A[2] eq 'CDS' || $A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
				last;
			}
		}
		
		if($tid){
			if($T->{$tid}){
				$hash->{$tid} .= $line."\n";
			}
			elsif($A[2] eq 'exon'){
				$hexon->{$tid} .= $line."\n";
			}
		}
	}
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
				last;
			}
		}
		
		if($tid && ! $T->{$tid}){
			$hexon->{$tid} .= $line."\n";
		}
	}
}
close $fh;

my @TID = keys(%{$hash});
my $tposhash = {};
my $gposhash = {};
foreach my $tid (@TID){
	my @tmp = split(/\./, $tid);
	my $gid = $tmp[0];
	
	my @E = split(/\n/, $hash->{$tid});
	my @Pos;
	foreach my $line (@E){
		my @A = split(/\t/, $line);
		push(@Pos, $A[3]);
		push(@Pos, $A[4]);
	}
	@Pos = sort {$a <=> $b} @Pos;
	my $npos = @Pos;
	
	my $pos0 = $Pos[0];
	my $pos1 = $Pos[$npos - 1];
	$tposhash->{$tid}{pos0} = $pos0;
	$tposhash->{$tid}{pos1} = $pos1;
	
	unless($gposhash->{$gid}{pos0}){
		$gposhash->{$gid}{pos0} = $pos0;
	}
	elsif($gposhash->{$gid}{pos0} > $pos0){
		$gposhash->{$gid}{pos0} = $pos0;
	}
	
	unless($gposhash->{$gid}{pos1}){
		$gposhash->{$gid}{pos1} = $pos1;
	}
	elsif($gposhash->{$gid}{pos1} < $pos1){
		$gposhash->{$gid}{pos1} = $pos1;
	}
}

my $gh = {};
my $th = {};
my $lh = {};
my $noncoding;
foreach my $line (@L){
	if($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	$A[5] = ".";
	my $gid;
	my $tid;
	
	if($A[2] eq 'gene'){
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$gid = $val;
				$gid =~ s/ID\=//;
				last;
			}
		}
		
		if($gposhash->{$gid}{pos0} && $A[3] < $gposhash->{$gid}{pos0}){
			$A[3] = $gposhash->{$gid}{pos0};
		}
		if($gposhash->{$gid}{pos1} && $A[4] > $gposhash->{$gid}{pos1}){
			$A[4] = $gposhash->{$gid}{pos1};
		}
	}
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
				last;
			}
		}
		
		if($tposhash->{$tid}{pos0} && $A[3] < $tposhash->{$tid}{pos0}){
			$A[3] = $tposhash->{$tid}{pos0};
		}
		if($tposhash->{$tid}{pos1} && $A[4] > $tposhash->{$tid}{pos1}){
			$A[4] = $tposhash->{$tid}{pos1};
		}
	}
	elsif($A[2] eq 'exon' || $A[2] eq 'CDS' || $A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
				last;
			}
		}
	}
	
	if($gid){
		if($G->{$gid}){
			my $ng = $gid;
			$ng =~ s/$gid_prefix//;
			$gh->{$ng} = join("\t", @A);
		}
		else{
			if($g2t->{$gid}){
				$noncoding .= join("\t", @A)."\n";
				
				my @eachTID = split(/\n/, $g2t->{$gid});
				foreach my $tid2 (@eachTID){
					$noncoding .= $hexon->{$tid2};
					last;								#describe only 1 transcript
				}
			}
		}
	}
	elsif($tid && $T->{$tid}){
		my $subr = join("\t", @A);
		$subr =~ s/$tid/$T->{$tid}/g;
		
		my @tmp = split(/\./, $T->{$tid});
		my $ng = $tmp[0];
		$ng =~ s/$gid_prefix//;
		my $nt = $tmp[1];
		$nt =~ s/t//;
		$th->{$ng}{$nt} .= $subr."\n";
		
		my $idstr = $A[0]."\t".$ng."\t".$tmp[0]."\t".$nt."\t".$T->{$tid}."\t".$tid;
		$lh->{$idstr} = 1;
	}
}

my @LH = keys(%{$lh});
@LH = sort {$a cmp $b} @LH;
my $list_IDconvert = "chr\tgnum\tgid\ttnum\tnew tid\told tid\n".join("\n", @LH);

my @Gn = keys(%{$gh});
@Gn = sort {$a <=> $b} @Gn;

my $r = "##gff-version 3\n";
my $ru = "##gff-version 3\n";		#1 transcript per 1 gene
foreach my $ng (@Gn){
	my $sth = $th->{$ng};
	my @Tns = keys(%{$sth});
	@Tns = sort {$a <=> $b} @Tns;
	
	my @Pos;
	my @Pos0;
	my $i = 0;
	foreach my $nt (@Tns){
		my @A = split(/\t/, $th->{$ng}{$nt});
		push(@Pos, $A[3]);
		push(@Pos, $A[4]);
		
		if($i == 0){
			push(@Pos0, $A[3]);
			push(@Pos0, $A[4]);
		}
		$i++;
	}
	
	@Pos = sort {$a <=> $b} @Pos;
	my $npos = @Pos;
	
	my @G = split(/\t/, $gh->{$ng});
	$G[3] = $Pos[0];
	$G[4] = $Pos[$npos - 1];
	$r .= join("\t", @G)."\n";
	
	$G[3] = $Pos0[0];
	$G[4] = $Pos0[1];
	$ru .= join("\t", @G)."\n";
	
	$i = 0;
	foreach my $nt (@Tns){
		$r .= $th->{$ng}{$nt};
		
		if($i == 0){
			$ru .= $th->{$ng}{$nt};
		}
		$i++;
	}
}

if($r){
	open(my $rfh, ">", $rfile);
	print $rfh $r;
	close $rfh;
	print "! output [$rfile]\n";
}
if($ru){
	open(my $rfh, ">", $rufile);
	print $rfh $ru;
	close $rfh;
	print "! output [$rufile]\n";
}
if($noncoding){
	open(my $rfh, ">", $rncfile);
	print $rfh $noncoding;
	close $rfh;
	print "! output [$rncfile]\n";
}

return $list_IDconvert;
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
sub Getseqinfo{
my $query = shift;

my $fh;
if($query =~ /\.gz/){
	open($fh, "gzip -dc $query |") or die;
}
else{
	open($fh, "<", $query) or die;
}
my $cnt = 0;
my $ID;
my $seq;
my $hash = {};
my $Mstart = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		if($seq){
			$hash->{$ID}{seq} = $seq;
			$hash->{$ID}{len} = length($seq);
			
			my $aa1 = substr($seq, 0, 1);
			if($aa1 =~ /m/i){
				$Mstart->{$ID} = 1;
			}
		}
		$ID = $line;
		$ID =~ s/\>//;
		
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
		
		$seq = "";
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
	$hash->{$ID}{seq} = $seq;
	$hash->{$ID}{len} = length($seq);
	
	my $aa1 = substr($seq, 0, 1);
	if($aa1 =~ /m/i){
		$Mstart->{$ID} = 1;
	}
}

my $rhash = {};
$rhash->{cnt} = $cnt;
$rhash->{data} = $hash;
$rhash->{Mstart} = $Mstart;

return $rhash;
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

my $hash = {};

if(-e $file){
	print "! [$file] = true\n";
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		my @A = split(/,/, $line);
		unless($A[1] eq 'NA'){
			$hash->{$A[0]} .= join("\t", @A)."\n";
		}
	}
	close $fh;
}

return $hash;
}


#----------------------------------------------------------
sub Search_mRNA{
my $qfile = shift;
my $hash = shift;
my $rfile = shift;

open(my $fh, "<", $qfile) or die;
my $ID;
my $seq;
my $r;
my $cnt = 0;
my $total = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\>/){
		if($seq){
			if($hash->{$ID}){
				$r .= ">".$ID."\n".$seq."\n";
				$cnt++;
			}
		}
		
		$line =~ s/\>//;
		my @tmp = split(/\s/, $line);
		$ID = $tmp[0];
		$seq = "";
		$total++;
	}
	else{
		$seq .= $line;
	}
}
close $fh;

if($seq){
	if($hash->{$ID}){
		$r .= ">".$ID."\n".$seq."\n";
		$cnt++;
	}
}

if($r){
	open(my $rfh, ">", $rfile) or die;
	print $rfh $r;
	close $rfh;
	
	print "! output [$rfile]\n";
}

}


#----------------------------------------------------------
sub Search_confident{
my $qfile = shift;
my $hash = shift;
my $rfile = shift;

open(my $fh, "<", $qfile) or die;
my $ID;
my $seq;
my $r;
my $cnt = 0;
my $total = 0;
my $geneID = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\>/){
		if($seq){
			if($hash->{$ID}){
#				$r .= ">".$ID."\n".$seq."\n";
				$r .= $hash->{$ID};
				$cnt++;
				
				my $p = index($ID, "\.p");
				my $gid = substr($ID, 0, $p);
				$geneID->{$gid} = 1;
			}
		}
		
		$line =~ s/\>//;
		my @tmp = split(/\s/, $line);
		$ID = $tmp[0];
		$seq = "";
		$total++;
	}
	else{
		$seq .= $line;
	}
}
close $fh;

if($seq){
	if($hash->{$ID}){
#		$r .= ">".$ID."\n".$seq."\n";
		$r .= $hash->{$ID};
		$cnt++;
		
		my $p = index($ID, "\.p");
		my $gid = substr($ID, 0, $p);
		$geneID->{$gid} = 1;
	}
}

print "! [$total] sequence in [$qfile] | Of these, [$cnt] found as confident protein sequence\n";

if($r){
	open(my $rfh, ">", $rfile) or die;
	print $rfh $r;
	close $rfh;
	
	print "! output [$rfile]\n";
}

return $geneID;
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

open(my $fh, ">", $file) or die;
print $fh $str;
close $fh;

#print "! output [$file]\n";

}


#----------------------------------------------------------
sub File_select_g{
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
	if($file =~ /$keyword/ || $file =~ /_integrated.gff/){
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/){
			push(@files2, $file);
		}
	}
	elsif($file =~ /\.gff/ && $file =~ /_integrate/){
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
sub File_select_ca{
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
my $tq1 = "t".$q1;
if($tq1 eq 't'){
	$q1 = "-";
	print "[not_specified]\n";
	return $q1;
}
elsif($files2[$q1] && -e $files2[$q1]){
	print "[$files2[$q1]]\n";
}

return $files2[$q1];
}



