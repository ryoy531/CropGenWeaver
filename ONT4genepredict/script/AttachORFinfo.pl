#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;
use lib "$FindBin::Bin";
use Personal_common;

my $script_path = shift;
my $lineage = shift;
my $bin_hmmsearch = shift;
my $bin_gffread = shift;
my $bin_blastn = shift;
my $bin_blastp = shift;
my $bin_makedb = shift;
my $dir = shift;
my $pingff = shift;
my $refseq = shift;
my $core = shift;
my $q = shift;

my $hmm_eval_th = 1e-30;
my $nohup = "n";
my $wpath = getcwd();

unless($dir){
	goto END2;
}

$bin_hmmsearch = Personal_common::Comma2space($bin_hmmsearch);
$bin_gffread = Personal_common::Comma2space($bin_gffread);
$bin_blastn = Personal_common::Comma2space($bin_blastn);
$bin_blastp = Personal_common::Comma2space($bin_blastp);

if($bin_hmmsearch =~ /singularity/){
	my @BHM = split(/--bind/, $bin_hmmsearch);
#	my $bind_path = $script_path;		# /usr/local/pipeline/annotGenome-pipeline_v1.01/ONT4genepredict/script
#	$bind_path =~ s/\/script//;
	$bin_hmmsearch = $BHM[0]." --bind".$BHM[1];
	print "! hmmsearch -> [$bin_hmmsearch]\n";
}

my $analysis_log = "";
$analysis_log .= "\n------------------------------------------------------------------------------------\n";
$analysis_log .= "gff3 annotation      [$pingff]\n";
$analysis_log .= "genome               [$refseq]\n";
$analysis_log .= "CPU thread           [$core]\n";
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
	my $prefix1 = $pingff;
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
	
	my $rgff3 = $prefix1."_plusCDS.gff3";
	my $nexon_fasta = $prefix1."_plusCDS_exon.fasta";
	my $ncds_fasta = $prefix1."_plusCDS_CDS.fasta";
	my $nprotein_fasta = $prefix1."_plusCDS_protein.fasta";
	
	my $rgff3_final = $prefix1."_plusCDSmerged.gff3";
	my $nexon_fasta_final = $prefix1."_plusCDSmerged_exon.fasta";
	my $ncds_fasta_final = $prefix1."_plusCDSmerged_CDS.fasta";
	my $nprotein_fasta_final = $prefix1."_plusCDSmerged_protein.fasta";
	
	if(-e $rgff3_final && -e $nexon_fasta_final && -e $ncds_fasta_final && -e $nprotein_fasta_final){
		print "! [$rgff3_final] already exists, skip...\n";
		goto SWEEP;
	}
	
	if(-e $pingff){
		system("rm $pingff");
	}
	system("cp ../$pingff ./");
	
	if(-e $refseq){
		system("rm $refseq");
	}
	system("cp ../$refseq ./");
	
	my $tmpdir = "_tmp";
	unless(-e $tmpdir){
		system("mkdir $tmpdir");
	}
	
	print "\n";
	my $extracted_gff = "_nonCDSannotation_transcript.gff3";
	my $info = Search_nonCDSannotation_transcript($pingff, $extracted_gff);
	my $hash_gff = $info->{gff};			#all transcripts
	my $g2t = $info->{g2t};
#		$hash->{gene}{$gid} = $line;
#		$hash->{transcript}{$tid} = $line;
#		$hash->{exonCDSstartstop}{$tid} .= $line."\n";
	
	my $sTID = $info->{list};
	my $sGID = $info->{glist};
	my $ihash = $info->{data};
#		$ihash->{$tid}{transcript_start} = $t0;
#		$ihash->{$tid}{transcript_stop} = $t1;
#		$ihash->{$tid}{original_start_codon} = $s0;
#		$ihash->{$tid}{original_stop_codon} = $s1;
#		$ihash->{$tid}{exon_info} = $AoLE;
#		$ihash->{$tid}{Chr} = $Chr;
	
	my $exon_fasta = "test_exon.fasta";
	my $tprefix = "test_protein";
	
	if(-e $extracted_gff){
		unless(-e $exon_fasta){
			print "! converting gff to sequence...\n";
			my $cmd = "$bin_gffread $extracted_gff -g $refseq -w $exon_fasta";
			print "! cmd=[$cmd]\n";
			system("$cmd");
		}
#		else{
#			print "! [$exon_fasta] already exist. skip gffread...\n";
#		}
	}
	else{
		print "! missing [$extracted_gff], abort script...\n";
		goto JUMP;
	}
	
	my $hexon = Getseqinfo($exon_fasta);
	my $hgenome = Getseqinfo($refseq);
	
	#---------------------------------------------------------------//
	my $gff_noncoding_file = "candidate_noncoding_transcripts.gff3";
	my $combined_predict_pep_fasta = "combined_predicted_protein.fasta";
	
	if(! -e $gff_noncoding_file || ! -e $combined_predict_pep_fasta){
		my $num_tid = @{$sTID};
		my $each_d = int($num_tid / $core) + 1;
		my $seg = 1000;
		my $add = $seg;
		print "\n! preparing bash scripts for batch execution : [$core] threads, [$each_d] ID in each...\n";
		for(my $i = 0; $i < $core; $i++){
			my $p0 = $i * $each_d;
			my $p1 = ($i + 1) * $each_d;
			
			my $sub_cnt = 0;
			my $cmds;
			for(my $j = $p0; $j < $p1; $j++){
				if($sTID->[$j]){
					my $tid = $sTID->[$j];
					my $each_proteinseq = $tid."_cand.fasta";
					
					Delete_file_if_null("./$tmpdir/$each_proteinseq");
					
					$cmds .= "$script_path/FindCDS_mRNA.pl $hexon->{$tid}{seq} $tid > ./$tmpdir/$each_proteinseq\n";
					
					$sub_cnt++;
	#				if($sub_cnt == $seg){
	#					$cmds .= "echo ' thread [$i] : [$sub_cnt]'\n";
	#					$seg += $add;
	#				}
				}
			}
			
			my $each_sh = "_batch_FindCDS_mRNA.$i.sh";
			SAVE($each_sh, $cmds, "silent");
		}
		
		print "! searching for candidate coding seq... (may take a while)\n";
		my $thrs0 = [];
		for(my $i = 0; $i < $core; $i++){
			my $each_sh = "_batch_FindCDS_mRNA.$i.sh";
			
			if(-e $each_sh){
		#		print "! thread [$i] started...\n";
				my $thr = threads->new(\&Batch_exe, $each_sh);
				push(@{$thrs0}, $thr);
			}
		}
		
		for(my $i = 0; $i < $core; $i++){
			my $each_sh = "_batch_FindCDS_mRNA.$i.sh";
			
			if(-e $each_sh){
				my $thr = $thrs0->[$i];
				$thr->join();
		#		print "! thread [$i] completed.\n";
				
		#		if(-e $each_sh){
		#			system("rm $each_sh");
		#		}
			}
		}
		
		my $cnt = 0;
		$seg = 1000;
		$add = $seg;
		my $cnt_misseq = 0;
		my @Prots;
		my @sTID2;
		my $predicted_protein_seq;
		my $gff_noncoding;
		foreach my $tid (@{$sTID}){
			my $each_proteinseq = $tid."_cand.fasta";
			my $rh = Check_fasta("./$tmpdir/$each_proteinseq");
			my $cnt_eachseq = $rh->{cnt};
			
			if($cnt_eachseq > 0){
				$predicted_protein_seq .= $rh->{fasta};
				push(@Prots, $each_proteinseq);
				push(@sTID2, $tid);
				$cnt++;
			}
			else{
				my @E = split(/\t/, $hash_gff->{transcript}{$tid});
				my @I = split(/\;/, $E[8]);
				
				my $gid;
				foreach my $tag (@I){
					if($tag =~ /Parent\=/){
						$tag =~ s/Parent\=//;
						$tag =~ s/\n//;
						$gid = $tag;
						last;
					}
				}
				
				if($gid){
					$E[2] = "gene";
					$E[8] = "ID\=".$gid;
					
					$gff_noncoding .= join("\t", @E)."\n";
					$gff_noncoding .= $hash_gff->{transcript}{$tid}."\n";
					$gff_noncoding .= $hash_gff->{exonCDSstartstop}{$tid};
					$cnt_misseq++;
				}
				else{
					print "! missing gene ID for [$tid]\n";
				}
			}
			
	#		if($cnt == $seg){
	#			print "[$cnt]\n";
	#			$seg += $add;
	#		}
		}
		print "! [$cnt] exon sequences, but no ORF in [$cnt_misseq] sequences\n";
		
		SAVE($gff_noncoding_file, $gff_noncoding);
		SAVE($combined_predict_pep_fasta, $predicted_protein_seq);
	}
	else{
		print "! [$gff_noncoding_file] and [$combined_predict_pep_fasta] already present...\n";
	}
	
	#---------------------------------------------------------------//
	my $pprefix = "combined_predicted_protein";
	my $prhmmsearch_dir = "hmmsearch_".$pprefix;
	my $prhmmsearch_result = $prhmmsearch_dir."/full_table.tsv";
	
	my $core_hmm = $core;
	if($core_hmm > 16){
		$core_hmm = 16;
	}
	
	my @HMM = glob("$lineage/*");
	my $numHMM = @HMM;
	my $d = int($numHMM / $core_hmm) + 1;
	
	unless(-e $prhmmsearch_result){
		unless(-e $prhmmsearch_dir){
			system("mkdir $prhmmsearch_dir");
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
					my $hmmout = "$prhmmsearch_dir/$tmp[$ntmp - 1]".".out";
					my $hmmlog = "$prhmmsearch_dir/$tmp[$ntmp - 1]".".log";
					$cmds .= "$bin_hmmsearch -o $hmmlog --domtblout $hmmout $HMM[$j] $combined_predict_pep_fasta\n";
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
		
		SAVE($prhmmsearch_result, $hmmr);
	}
	else{
		print "\n";
	}
	
	my $confidentHr = Makehash_hmm($prhmmsearch_result, $hmm_eval_th);
	
	#---------------------------------------------------------------//
	my @Rs;
	my $rscore_th = 0.95;
	print "! evaluating protein coding frame...\n";
	foreach my $tid (@{$sTID}){
		my $each_proteinseq = "./".$tmpdir."/".$tid."_cand.fasta";
		
		my $prhash_seq = Getseqinfo($each_proteinseq);
		
		my @eachTID = keys(%{$prhash_seq});
		@eachTID = sort {$a cmp $b} @eachTID;
		my $num_tr = @eachTID;
		
		#---------------------------------------//
		my $AoH = [];
		my $AoL = [];
		foreach my $prtid (@eachTID){
			my @STR = split(/_/, $prtid);
			my $start = $STR[1];
			$start =~ s/[a-z]//gi;
			
			my $hmm_score = 0;
			my $hmm_score_adj = 0;
			my $busco_selected = 1;
			my $ln_score = $prhash_seq->{$prtid}{len};
			
			if($confidentHr->{$prtid}){
				my @H = split(/\n/, $confidentHr->{$prtid});
				foreach my $h (@H){
					my @A = split(/\t/, $h);
					$hmm_score += $A[7];
					$hmm_score_adj += $A[7] / $start;
				}
			}
			
			if($hmm_score > 0){
				my @tmp;
				$tmp[0] = $prtid;
				$tmp[1] = $hmm_score;
#				$tmp[2] = $hmm_score_adj * $busco_selected;
#				$tmp[2] = ($hmm_score_adj + $ln_score) * $busco_selected;
				$tmp[2] = ($hmm_score + $ln_score) / $start * $busco_selected;
				$tmp[3] = $busco_selected;
				$tmp[4] = $start;
				$tmp[5] = $prhash_seq->{$prtid}{len};
				push(@{$AoH}, \@tmp);
			}
			if($ln_score > 0){
				my @tmp;
				$tmp[0] = $prtid;
				$tmp[1] = $ln_score;
#				$tmp[2] = $ln_score * $busco_selected;
				$tmp[2] = $ln_score / $start * $busco_selected;
				$tmp[3] = $busco_selected;
				$tmp[4] = $start;
				$tmp[5] = $prhash_seq->{$prtid}{len};
				push(@{$AoL}, \@tmp);
			}
		}
		
		my $summary_toptids;
		if(@{$AoH}){
			@{$AoH} = sort {$b->[2] <=> $a->[2]} @{$AoH};
			
			my $num = 0;
			foreach my $A (@{$AoH}){
				my $rscore = $A->[2] / $AoH->[0][2];		#relative score vs top_score
				
				if($rscore > $rscore_th){
					$num++;
					$summary_toptids .= $A->[0]."\thmmscan\t".$A->[1]."\t".$A->[2]."\t".$A->[3]."\t".$A->[4]."\t".$A->[5]."\t".$tid."\t".$num_tr."\t".$num."\n";
#					last;		#only tophit
				}
			}
		}
		elsif(@{$AoL}){
			@{$AoL} = sort {$b->[1] <=> $a->[1]} @{$AoL};
			
			my $num = 0;
			foreach my $A (@{$AoL}){
				my $rscore = $A->[2] / $AoL->[0][2];		#relative score vs top_score
				
				if($rscore > $rscore_th){
					$num++;
					$summary_toptids .= $A->[0]."\tseqlen\t".$A->[1]."\t".$A->[2]."\t".$A->[3]."\t".$A->[4]."\t".$A->[5]."\t".$tid."\t".$num_tr."\t".$num."\n";
#					last;		#only tophit
				}
			}
		}
		
		if($summary_toptids){
			my $each_result = "./".$tmpdir."/".$tid."_result.txt";
			SAVE($each_result, $summary_toptids, "silent");
			push(@Rs, $each_result);
		}
	}
	
	#---------------------------------------------------------------//
	print "! making CDS annotation...\n";
	my $replace = {};
	my $replaced_fasta;
	my @repID;
	if(@Rs){
		my $summary = "query ID (original ID)\tquery is busco member\tnum subid\thit subid\tidentical to original seq\tstrand\tsubid is busco member\tATG in first exon\treplace\n";
		foreach my $each_result (@Rs){
			my $eh = Read_result($each_result);
			my $hnum = $eh->{num};
			
			my $tid = $eh->{tid}{0};
			my $t0 = $ihash->{$tid}{transcript_start};
			my $t1 = $ihash->{$tid}{transcript_stop};
			my $s0 = $ihash->{$tid}{original_start_codon};
			my $s1 = $ihash->{$tid}{original_stop_codon};
			my $AoLE = $ihash->{$tid}{exon_info};
			my $Chr = $ihash->{$tid}{Chr};
			
			my $strand = $AoLE->[0][6];
			
			my $each_proteinseq = "./".$tmpdir."/".$tid."_cand.fasta";
			my $each_hprot = Getseqinfo($each_proteinseq);
			
			my $original_seq_has_busco = "false";
			
			for(my $i = 0; $i < $hnum; $i++){
				my $subid = $eh->{subid}{$i};
				my $start = $eh->{start}{$i};
				my $busco = $eh->{busco}{$i};
				my $len = $eh->{len}{$i};
				
				my $ATG_in_firstexon = Judge_firstexonATG($AoLE, $t0, $t1, $start);
				
				if($busco && $busco eq '10'){
					$busco = "true";
				}
				else{
					$busco = "false";
				}
				
				if($original_seq_has_busco eq 'true' && $busco eq 'false'){
					next;
				}
				
				my $replace_judge = "replace";
				my $eachr = MakeCDSannotation($AoLE, $t0, $t1, $start, $len, $hexon->{$tid}{seq}, $hgenome->{$Chr}{seq}, $each_hprot->{$subid}{seq}, $tid);
				
				if($eachr->{judge} eq 'true'){
					push(@repID, $tid);
					$replace->{$tid} = $eachr->{annotation};
					$replaced_fasta .= ">".$tid."\n".$eachr->{deduced_seq}."\n";
				}
				
				$summary .= "$tid\t$original_seq_has_busco\t$hnum\t$subid\tfalse\t$strand\t$busco\t$ATG_in_firstexon\t$replace_judge\n";
				last;		#treat only tophit
			}
		}
#		print $summary,"\n";
		SAVE("summary_CDSreplace_transcripts.tsv", $summary);
		SAVE("replaced_seq.fasta", $replaced_fasta);
	}
	
	my $hash_tr = $hash_gff->{transcript};
	my @allTID = keys(%{$hash_tr});
	@allTID = sort {$a cmp $b} @allTID;
	my $num_allTID = @allTID;
	
	my $gff_result = "##gff-version 3\n";
	my $cnt_rep = 0;
	my $cnt_notrep = 0;
	my $cnt_wostopcodon = 0;
	my $num_Gnum = @{$sGID};
	
	my $AoA = [];
	foreach my $gid (@{$sGID}){
		my @A = split(/\t/, $hash_gff->{gene}{$gid});
		push(@A, $gid);
		push(@{$AoA}, \@A);
	}
	@{$AoA} = sort {$a->[3] <=> $b->[3]} @{$AoA};
	@{$AoA} = sort {$a->[0] cmp $b->[0]} @{$AoA};
	
	my $gnum = 1;
	my $htid_no = {};
	foreach my $A (@{$AoA}){
		my $gid = $A->[9];
		my $ngid = "g".$gnum;
		
		my @G = split(/\t/, $hash_gff->{gene}{$gid});
		$G[5] = ".";
		$G[8] = "ID=".$ngid;
		
		$gff_result .= join("\t", @G)."\n";
		
		$gnum++;
		
		my @eachTID = split(/\n/, $g2t->{$gid});
		my $tnum = 1;
		foreach my $tid (@eachTID){
			my $ntid = $ngid.".t".$tnum;
			
			my @T = split(/\t/, $hash_gff->{transcript}{$tid});
			$T[8] = "ID=".$ntid.";Parent=".$ngid;
			
			$gff_result .= join("\t", @T)."\n";
			$htid_no->{$tid} = $ntid;
			
			$tnum++;
			
			if($replace->{$tid}){
				$replace->{$tid} =~ s/$tid/$ntid/g;
				$gff_result .= $replace->{$tid};
				$cnt_rep++;
				
				unless($replace->{$tid} =~ /stop_codon/){
					$cnt_wostopcodon++;
				}
			}
			else{
				$hash_gff->{exon}{$tid} =~ s/$tid/$ntid/g;
				$gff_result .= $hash_gff->{exon}{$tid};
#				$gff_result .= $hash_gff->{exonCDSstartstop}{$tid};
				$cnt_notrep++;
			}
		}
	}
	print "! [$num_Gnum] genes with [$num_allTID] transcripts in [$pingff]\n";
	print "! [$cnt_notrep] transcripts have no valid ORF\n";
	print "! [$cnt_rep] transcripts have valid ORF, [$cnt_wostopcodon] do not have stop_codon feature\n";
	
	#---------------------------------------------------------------//
	if($cnt_rep == 0){
		goto END;
	}
	
	SAVE($rgff3, $gff_result);
	
	print "! converting gff to sequence...\n";
	my $cmd = "$bin_gffread $rgff3 -g $refseq -w $nexon_fasta -x $ncds_fasta -y $nprotein_fasta";
	print "! cmd=[$cmd]\n";
	system("$cmd");
	
	if(-e $nexon_fasta){
		print "! output [$nexon_fasta]\n";
	}
	if(-e $ncds_fasta){
		print "! output [$ncds_fasta]\n";
	}
	if(-e $nprotein_fasta){
		print "! output [$nprotein_fasta]\n";
	}
	
	Fasta_nameclean($nprotein_fasta);
	Fasta_nameclean($nexon_fasta);
	
	print "\n! checking consistency of protein sequences...\n";
	my $hrepseq = Getseqinfo("replaced_seq.fasta");
	my $hrevseq = Getseqinfo($nprotein_fasta);
	
	my $cnt_m = 0;
	my $cnt_un = 0;
	my $unmatch_seq;
	foreach my $tid (@repID){
		if($hrepseq->{$tid} && $hrevseq->{$htid_no->{$tid}}){
			if($hrepseq->{$tid}{seq} =~ /$hrevseq->{$htid_no->{$tid}}{seq}/i || $hrevseq->{$htid_no->{$tid}}{seq} =~ /$hrepseq->{$tid}{seq}/i){
				$cnt_m++;
			}
			else{
				$cnt_un++;
				$unmatch_seq .= ">".$tid." replaced\n".$hrepseq->{$tid}{seq}."\n>".$tid." from_gff\n".$hrevseq->{$htid_no->{$tid}}{seq}."\n\n";
			}
		}
	}
	print "! [$cnt_m] replaced sequences matced\n";
	print "! [$cnt_un] replaced sequences unmatched\n";
	
	if($unmatch_seq){
		SAVE("unmatched_seq.fasta", $unmatch_seq);
	}
	
	#--------------------------------------//
	JUMP:{
		my $jump = 1;
	}
	
	print "\n";
	my $hrgff = Gff_read_as_hash($rgff3);
	my $hrCDS = $hrgff->{hCDS};
	my $hrexon = $hrgff->{hexon};
	my $hrtidall = $hrgff->{htidall};
	my $hrgene = $hrgff->{gene};
	
	#--------------------------------------//
	my $eval_th = 1e-3;
	my $maxhit = 99;
	
	my $bprefix1 = "bN_".$prefix1."_plusCDS_exon";
	my $bprefix2 = "bP_".$prefix1."_plusCDS_prot";
	
	MakeBlastDB($nexon_fasta, 1, $bin_makedb);
	MakeBlastDB($nprotein_fasta, 2, $bin_makedb);
	
	my $lnh1 = Getseqlength($nexon_fasta);
	my $lnh2 = Getseqlength($nprotein_fasta);
	
	my $result1 = "blastn_result.txt";
	my $result2 = "blastp_result.txt";
	
	my $btmp = "scripts";
	unless(-e $btmp){
		system("mkdir $btmp");
	}
	
	#--------------------------------------//
	print "! starting self-blastn q=[$nexon_fasta]...\n";
	unless(-e $result1){
		my $splits = Split_query($nexon_fasta, 8, $bprefix1, $nohup);
		my $j = @{$splits};
		
		my $thrs = [];
		my @eachRs;
		my @SHs;
		for(my $k = 0; $k < $j; $k++){
			my $sh_file = $bprefix1.".$k.sh";
			my $each_result = $bprefix1.".$k.txt";
			my $sh = "$bin_blastn -db $nexon_fasta -query $splits->[$k] -num_threads 1 -out $each_result -outfmt 6 -evalue $eval_th -max_target_seqs $maxhit\n";
			
			unless(-e $each_result){
				open(my $shfh, ">", $sh_file) or die;
				print $shfh $sh;
				close $shfh;
				
#				print "! thread [$k] starting ...\n";
				
				my $thr = threads->new(\&Bash_exe, $sh_file, $k, $nohup);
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
		
		my $cmd = "cat ".join(" ", @eachRs)." > $result1";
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
#		print "! [$result1] already exists. skipping blast...\n";
#	}
	
	#--------------------------------------//
	print "! starting self-blastp q=[$nprotein_fasta]...\n";
	unless(-e $result2){
		my $splits = Split_query($nprotein_fasta, $core, $bprefix2, $nohup);
		my $j = @{$splits};
		
		my $thrs = [];
		my @eachRs;
		my @SHs;
		for(my $k = 0; $k < $j; $k++){
			my $sh_file = $bprefix2.".$k.sh";
			my $each_result = $bprefix2.".$k.txt";
			my $sh = "$bin_blastp -db $nprotein_fasta -query $splits->[$k] -num_threads 1 -out $each_result -outfmt 6 -evalue $eval_th -max_target_seqs $maxhit\n";
			
			unless(-e $each_result){
				open(my $shfh, ">", $sh_file) or die;
				print $shfh $sh;
				close $shfh;
				
#				print "! thread [$k] starting ...\n";
				
				my $thr = threads->new(\&Bash_exe, $sh_file, $k, $nohup);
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
		
		my $cmd = "cat ".join(" ", @eachRs)." > $result2";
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
#		print "! [$result2] already exists. skipping blast...\n";
#	}
	
	my $info1 = IntegrateLines($result1, $lnh1, 70, 1, 1e-3, $bprefix1);		#combine results when >=2 lines are present in blast result for each query
	my $info2 = IntegrateLines($result2, $lnh2, 1, 1, 1, $bprefix2);
	
	my @ID1 = keys(%{$lnh1});
	@ID1 = sort {$a cmp $b} @ID1;
	my $num_ID1 = @ID1;
	
	my $g2tr = Tid2hash(\@ID1);		#hash of gid -> tid
	my $t2gr = Tid2Gid(\@ID1);		#hash of tid -> gid
	
	my @GID = keys(%{$g2tr});
	@GID = sort {$a cmp $b} @GID;
	my $cnt_gid = @GID;
	
	my @numGID;
	foreach my $gid (@GID){
		$gid =~ s/g//;			#assumes gid is like 'g2381'
		
		if($gid =~ /[a-z]/i){
			print "! gene ID error : [$gid]\n";
			goto END;
		}
		
		push(@numGID, $gid);
	}
	@numGID = sort {$a <=> $b} @numGID;
	
	my @sortedGID;
	foreach my $numgid (@numGID){
		my $ngid = "g".$numgid;
		push(@sortedGID, $ngid);
	}
	
	my $cluster = {};
	my $selected_T = {};
	foreach my $gid (@sortedGID){
		my @eachTID = split(/\n/, $g2tr->{$gid});
		
		foreach my $tid (@eachTID){
			unless($info1->{$tid}{num_hit}){
				next;
			}
			
			my $num_hit = $info1->{$tid}{num_hit};
			for(my $k = 0; $k < $num_hit; $k++){
				if($info1->{$tid}{$k}{hit}){
					my $hit1 = $info1->{$tid}{$k}{hit};
					
					my @tmp  = split(/\./, $hit1);
					my $hgid = $tmp[0];
					
					if($info1->{$tid}{hits_str}{$hit1} && $hrexon->{$tid} && $hrexon->{$hit1}){		#if mRNA sequences have homology to each other
#					if($hrexon->{$tid} && $hrexon->{$hit1}){
						my $sw = 0;
						if($info2->{$tid}{hits_str}{$hit1}){
							$sw = 1;
						}
						elsif($k == 0){
							$sw = 2;
						}
						
#						if($tid =~ /g82804/ || $tid =~ /g82805/){
#							print "$tid $hit1 $sw\n";
#							sleep(1);
#						}
						
						if($sw eq '0'){
							next;
						}
						
						my $AoLE_id1 = $hrexon->{$tid};
						my $AoLE_hit1 = $hrexon->{$hit1};
						
						my $compdata = Compare_exon_structure($tid, $hit1, $AoLE_id1, $AoLE_hit1, $AoLE_id1->[0][3], $AoLE_hit1->[0][3], 100, 1000, 0.1, 0.9);
						
#						if($tid =~ /g82804/ || $tid =~ /g82805/){
#							print "$tid $hit1 $sw $compdata->{judge} $compdata->{scoret} $compdata->{scoreh}\n";
#							sleep(10);
#						}
						
						if($compdata->{judge} eq 'true'){
							if($cluster->{$gid} && $cluster->{$gid} =~ /$hgid/){
								next;
							}
							else{
								$cluster = Makecluster($cluster, $gid, $hgid);
								$selected_T->{$tid} = 1;
#								print "pair : $gid $hgid | $cluster->{$gid} $cluster->{$hgid}\n";
#								sleep(1);
							}
						}
					}
				}
			}
		}
	}
	
	foreach my $gid (@sortedGID){
		if($cluster->{$gid}){
			my @G = split(/,/, $cluster->{$gid});
			foreach my $hgid (@G){
				$cluster = Makecluster($cluster, $gid, $hgid);
			}
		}
	}
	
	my $nrc = {};
	foreach my $gid (@sortedGID){
		if($cluster->{$gid}){
			$nrc->{$cluster->{$gid}} = 1;
		}
		else{
			$nrc->{$gid} = 1;		#pick up genes with only one transcript
		}
	}
	
	my @NRC = keys(%{$nrc});
	@NRC = sort {$a cmp $b} @NRC;
	
	my $AoG = [];
	foreach my $cls (@NRC){
#		print "$cls\n";
#		sleep(1);
		
		my @GRP = split(/,/, $cls);
		my $nngid = $GRP[0];
		$nngid =~ s/g//;
		my $numGRP = @GRP;
		
		my @tmpG;
		push(@tmpG, $nngid);
		push(@tmpG, $cls);
		push(@tmpG, $numGRP);
		push(@{$AoG}, \@tmpG);
	}
	@{$AoG} = sort {$b->[2] <=> $a->[2]} @{$AoG};
	@{$AoG} = sort {$a->[0] <=> $b->[0]} @{$AoG};
	
	my $ngnum = 1;
	my $final_gff = "##gff-version 3\n";
	foreach my $tmpG (@{$AoG}){
		my $cls = $tmpG->[1];
		
		my @GRP = split(/,/, $cls);
		my @Pos;
		my $nngid = "g".$ngnum;
		$ngnum++;
		
		my $subA = [];
		foreach my $gid (@GRP){
			my @eachTID = split(/\n/, $g2tr->{$gid});
			
			foreach my $tid (@eachTID){
				unless($hrexon->{$tid}){
					print "$gid $tid\n";
					die;
				}
				
				my $AoLE = $hrexon->{$tid};
				my $numA = @{$AoLE};
				@{$AoLE} = sort {$a->[0] <=> $b->[0]} @{$AoLE};
				
				push(@Pos, $AoLE->[0][0]);
				push(@Pos, $AoLE->[$numA - 1][1]);
				my $dnum = abs($AoLE->[$numA - 1][1] - $AoLE->[0][0]);
				
				my @tmpT;
				push(@tmpT, $dnum);
				push(@tmpT, $hrtidall->{$tid});
				push(@tmpT, $tid);
				push(@{$subA}, \@tmpT);
			}
		}
		
		my @iG = split(/\t/, $hrgene->{$GRP[0]});
		my $nP = @Pos;
		$iG[3] = $Pos[0];
		$iG[4] = $Pos[$nP - 1];
		$iG[8] = "ID\=".$nngid;
		$final_gff .= join("\t", @iG)."\n";
		
		@{$subA} = sort {$b->[0] <=> $a->[0]} @{$subA};
		
		my $ntnum = 1;
		foreach my $tmpT (@{$subA}){
			my $nntid = $nngid.".t".$ntnum;
			
			my @TL = split(/\n/, $tmpT->[1]);
			my $modl;
			foreach my $line (@TL){
				my @E = split(/\t/, $line);
				if($E[2] eq 'transcript'){
					$E[8] = "ID=".$nntid.";Parent=".$nngid;
				}
				else{
					$E[8] =~ s/$tmpT->[2]/$nntid/g;
				}
				$modl .= join("\t", @E)."\n";
			}
			
			$final_gff .= $modl;
			$ntnum++;
		}
	}
	
	SAVE($rgff3_final, $final_gff);
	
	print "! converting gff to sequence...\n";
	$cmd = "$bin_gffread $rgff3_final -g $refseq -w $nexon_fasta_final -x $ncds_fasta_final -y $nprotein_fasta_final";
	print "! cmd=[$cmd]\n";
	system("$cmd");
	
	Fasta_nameclean($nprotein_fasta_final);
	Fasta_nameclean($nexon_fasta_final);
	
	SWEEP:{
		system("rm _batch_FindCDS_* > /dev/null 2>&1");
		system("rm -R _tmp > /dev/null 2>&1");
		system("rm *_plusCDS_protein.fasta.p* > /dev/null 2>&1");
		system("rm *_plusCDS_exon.fasta.n* > /dev/null 2>&1");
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
	system("cat $logf");
	die;
}
else{
	print "! thread [$i] : completed.\n";
	system("rm $sh");
	system("rm $logf");
}

}


#-------------------------------------------------------------------------------
sub CmdExe{
my $cmd = shift;

if($cmd){
	system($cmd);
}

}


#-------------------------------------------------------------------------------
sub Makecluster{
my $cluster = shift;
my $gid = shift;
my $hgid = shift;

my $hash = {};
if($cluster->{$gid}){
	my @C1 = split(/,/, $cluster->{$gid});
	
	foreach my $id (@C1){
		if($id){
			$hash->{$id} = 1;
		}
	}
}

if($cluster->{$hgid}){
	my @C2 = split(/,/, $cluster->{$hgid});
	
	foreach my $id (@C2){
		if($id){
			$hash->{$id} = 1;
		}
	}
}

$hash->{$gid} = 1;
$hash->{$hgid} = 1;

my @nC = keys(%{$hash});
@nC = sort {$a cmp $b} @nC;

$cluster->{$gid} = join(",", @nC);
$cluster->{$hgid} = join(",", @nC);

return $cluster;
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
my $rth2 = shift;
my $prnt = shift;

my $numt = @{$Aot};
my $numh = @{$Aoh};

my $pos_t0 = $Aot->[0][0];
my $pos_t1 = $Aot->[$numt - 1][1];
my $pos_h0 = $Aoh->[0][0];
my $pos_h1 = $Aoh->[$numh - 1][1];

my $r = "\n[$tid]\n";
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
elsif($scoret >= $rth2){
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

#if($tid =~ /g84159/){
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
sub Gff_read_as_hash{
my $gff3 = shift;

print "! reading information from [$gff3]...\n";
open(my $fh, "<", $gff3) or die;
my $hash = {};
my $htidall = {};
my $gene = {};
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
	
	if($A[2] eq 'gene'){
		my $gid = $A[8];
		$gid =~ s/ID\=//;
		$gene->{$gid} = join("\t", @A);
	}
	elsif($A[2] eq 'transcript'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
			}
		}
		
		$htidall->{$tid} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'exon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		unless($tid){
			foreach my $val (@tag){
				if($val =~ /grp\=/){
					$tid = $val;
				}
			}
		}
		
		$hash->{$tid}{exon} .= $line."\n";
		$htidall->{$tid} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'CDS'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$hash->{$tid}{CDS} .= $line."\n";
		$htidall->{$tid} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'start_codon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$htidall->{$tid} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'stop_codon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$htidall->{$tid} .= join("\t", @A)."\n";
	}
}
close $fh;

my @TID = keys(%{$hash});
my $numTID = @TID;
my $hCDS = {};
my $hexon = {};
foreach my $tid (@TID){
	unless($gff3 =~ /\.E\.gff/){
		if($hash->{$tid}{CDS}){
			my @CDS = split(/\n/, $hash->{$tid}{CDS});
			
			my $AoCDS = [];
			foreach my $line (@CDS){
				my @A = split(/\t/, $line);
				my @B;
				$B[0] = $A[3];
				$B[1] = $A[4];
				$B[2] = $tid;
				$B[3] = $A[6];		#strand
				$B[4] = $A[0];		#chromosome
				push(@{$AoCDS}, \@B);
			}
			@{$AoCDS} = sort {$a->[0] <=> $b->[0]} @{$AoCDS};
			$hCDS->{$tid} = $AoCDS;
		}
	}
	
	my @LE = split(/\n/, $hash->{$tid}{exon});
	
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
	$hexon->{$tid} = $AoLE;
}

print "! [$numTID] transcripts with CDS/exon\n";

my $rh = {};
$rh->{hCDS} = $hCDS;
$rh->{hexon} = $hexon;
$rh->{htidall} = $htidall;
$rh->{gene} = $gene;

return $rh;
}


#-------------------------------------------------------------------------------
sub IntegrateLines{
my $file = shift;
my $lnh = shift;
my $pcnt_th = shift;
my $pcov_th = shift;
my $eval_th = shift;
my $prefix = shift;

print "! reading [$file]...\n";
open(my $fh, "<", $file);
my $hash = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	my @A = split(/\t/, $line);
	$hash->{$A[0]} .= join("\t", @A)."\t".$A[1]."\n";
}
close $fh;

my @ID = keys(%{$hash});
@ID = sort {$a cmp $b} @ID;
my $numID = @ID;

print "! summarizing hit in each ID...\n";
my $info = {};
my $cnt_hit = 0;
my $cnt_id = 0;
my $seg = 10000;
my $add = $seg;
foreach my $id (@ID){
#QUERY	HIT	PERCENT_IDENTITY	ALIGNMENT_LENGTH	MISMATCH_COUNT	GAP_OPEN_COUNT	QUERY_START	QUERY_END	HIT_START	HIT_END	E-VALUE	SCORE
	
	my @L = split(/\n/, $hash->{$id});
	my $numL = @L;
	my $AoL = [];
	foreach my $l (@L){
		my @A = split(/\t/, $l);
		push(@{$AoL}, \@A);
	}
	@{$AoL} = sort {$b->[11] <=> $a->[11]} @{$AoL};
	
#	print "$id $numL\n";
	
	my $ihash = {};
	my $oh = {};
	my $order = 0;
	foreach my $A (@{$AoL}){
		my $hit = $A->[1];
		
		if($id ne $hit){		#remove self hit
			$ihash->{$hit} .= join("\t", @{$A})."\n";
			
			unless($oh->{$order}){
				$oh->{$order} = $hit;
				$order++;
			}
		}
	}
	
	$info->{$id}{num_hit} = $order;
	
	for(my $k = 0; $k < $order; $k++){
		unless($oh->{$k}){
			print "! error : missing ID [$k] [$order] [$id]\n";
			die;
		}
		
		my $hit = $oh->{$k};
		my $sum_pcnt = 0;
		my $sum_alen = 0;
		my $sum_mis = 0;
		my $sum_gap = 0;
		my $sum_eval = 0;
		my $sum_score = 0;
		
		my @eL = split(/\n/, $ihash->{$hit});
		
		my $cnt = 0;
		my $qlen = 0;
		foreach my $l (@eL){
			my @A = split(/\t/, $l);
			$sum_pcnt += $A[2];
			$sum_alen += $A[3];
			$sum_mis += $A[4];
			$sum_gap += $A[5];
			$sum_eval += $A[10];
			$sum_score += $A[11];
			$qlen = $lnh->{$A[0]};
			$hit = $A[12];
			$cnt++;
			
			if($cnt == 10){
				last;
			}
		}
		
		unless($qlen){
			next;
		}
		
		my $pcnt = $sum_pcnt / $cnt;
		my $pcov = $sum_alen / $qlen * 100;
		my $Eval = $sum_eval / $cnt;
		
		if($pcnt >= $pcnt_th && $pcov >= $pcov_th && $Eval <= $eval_th){
#			if($id =~ /g82804/){
#				print "true $id $hit $pcnt $pcov $Eval\n";
#			}
			
			$info->{$id}{$k}{hit} = $hit;
			$info->{$id}{$k}{pcnt} = $pcnt;
			$info->{$id}{$k}{pcov} = $pcov;
			$info->{$id}{$k}{Eval} = $Eval;
			$info->{$id}{$k}{score} = $sum_score;
			$info->{$id}{$k}{alen} = $sum_alen;
			$info->{$id}{$k}{misgap} = $sum_mis + $sum_gap;
			$info->{$id}{hits_str}{$hit} = 1;
			$info->{$id}{pcov}{$hit} = $pcov;
			$info->{$id}{pcnt}{$hit} = $pcnt;
			$cnt_hit++;
		}
		else{
#			if($id =~ /g82804/){
#				print "false $id $hit $pcnt $pcov $Eval\n";
#			}
		}
	}
	
	$cnt_id++;
	
	if($cnt_id == $seg){
		print "[$cnt_id] redundant_hit_count = [$cnt_hit]\n";
		$seg += $add;
	}
}

#print "! [$prefix] : numID = [$numID] redundant_hit_count = [$cnt_hit] (\%identity >= $pcnt_th, \%coverage >= $pcov_th, E-value <= $eval_th)\n";
print "! [$prefix] : numID = [$numID] redundant_hit_count = [$cnt_hit]\n";

return $info;
}


#-------------------------------------------------------------------------------
sub Getseqlength{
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
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		if($seq){
			$hash->{$ID} = length($seq);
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

if($seq){
	$hash->{$ID} = length($seq);
}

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
my $fasta = shift;
my $program = shift;
my $makeblastdb = shift;

my $blastdb = $fasta;
$makeblastdb =~ s/,/ /g;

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
		my $cmd = "$makeblastdb -in $blastdb -dbtype prot -hash_index > log_makeblastdb.txt 2>&1";
		print "! cmd=[$cmd]\n";
		if(system($cmd) != 0){
			die;
		}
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
		my $cmd = "$makeblastdb -in $blastdb -dbtype nucl -hash_index > log_makeblastdb.txt 2>&1";
		print "! cmd=[$cmd]\n";
		if(system($cmd) != 0){
			die;
		}
	}
	else{
		print "! blast db already exists for [$blastdb]\n";
	}
}

}


#-------------------------------------------------------------------------------
sub Delete_file_if_null{
my $file = shift;

my $cnt = 0;
my $fasta;
if(-e $file){
	open(my $fh, "<", $file) or die;
	my $ID;
	my $seq;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		unless($line){
			next;
		}
		
		if($line =~ /\>/){
			if($ID && $seq){
				$fasta .= ">".$ID."\n".$seq."\n";
				$cnt++;
			}
			
			$ID = $line;
			$ID =~ s/\>//;
			$seq = "";
		}
		else{
			$seq .= $line;
		}
	}
	close $fh;
	
	if($ID && $seq){
		$fasta .= ">".$ID."\n".$seq."\n";
		$cnt++;
	}
	
	if($cnt == 0){
		system("rm $file");
	}
}

}


#-------------------------------------------------------------------------------
sub Check_fasta{
my $file = shift;

my $cnt = 0;
my $fasta;
if(-e $file){
	open(my $fh, "<", $file) or die;
	my $ID;
	my $seq;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		unless($line){
			next;
		}
		
		if($line =~ /\>/){
			if($ID && $seq){
				$fasta .= ">".$ID."\n".$seq."\n";
				$cnt++;
			}
			
			$ID = $line;
			$ID =~ s/\>//;
			$seq = "";
		}
		else{
			$seq .= $line;
		}
	}
	close $fh;
	
	if($ID && $seq){
		$fasta .= ">".$ID."\n".$seq."\n";
		$cnt++;
	}
}

my $rh = {};
$rh->{fasta} = $fasta;
$rh->{cnt} = $cnt;

return $rh;
}


#-------------------------------------------------------------------------------
sub Tr2gnum{
my $TID = shift;

my $g2t = {};
foreach my $tid (@{$TID}){
	my @tmp = split(/\./, $tid);
	my $gid = $tmp[0];
	$g2t->{$gid} .= $tid."\n";
}

my $r = {};
$r->{g2t} = $g2t;

return $r;
}


#-------------------------------------------------------------------------------
sub MakeCDSannotation{
my $AoLE = shift;
my $t0 = shift;
my $t1 = shift;
my $start = shift;
my $protein_len = shift;
my $exonseq = shift;
my $chrseq = shift;
my $proteinseq = shift;
my $tid = shift;

my $cds_len = $protein_len * 3;
my $stop = $cds_len + $start;

my $strand = $AoLE->[0][6];
my $num = @{$AoLE};

my $deduced_cds;
my $annotation;

#print "\nprotein=$protein_len cds=$cds_len start=$start stop=$stop\n";

if($strand eq '+'){
	my $num_cds = 1;
	my $cum_exonlen = 0;
	my $cum_cdslen = 0;
	my $sw = 0;
	foreach my $A (@{$AoLE}){
		my $d = $A->[4] - $A->[3] + 1;
		
		my $p0_cum = $cum_exonlen + 1;
		my $p1_cum = $cum_exonlen + $d;
		
		my $frame;
		if($cum_cdslen%3 == 0){
			$frame = 0;
		}
		elsif($cum_cdslen%3 == 1){
			$frame = 2;
		}
		elsif($cum_cdslen%3 == 2){
			$frame = 1;
		}
		
		if($sw eq '0'){
			if($start >= $p0_cum && $start <= $p1_cum && $stop >= $p0_cum && $stop <= $p1_cum){
				$sw = 0;
				
				my $mstart = $start - $p0_cum + 1;
				my $each_exonseq = substr($chrseq, $A->[3] - 1, $A->[4] - $A->[3] + 1);
				my $ATG0 = substr($each_exonseq, $mstart - 1, 3);
				my $ATG1 = substr($exonseq, $start - 1, 3);
				
				my $np0_genome = $A->[3] + $mstart - 1;
				my $np1_genome = $A->[3] + $mstart - 1 + 2;
				
				my $mstop = $stop - $p0_cum + 1;
				my $ST0 = substr($each_exonseq, $mstop - 1, 3);
				my $ST1 = substr($exonseq, $stop - 1, 3);
				
				my $stop_codon = "false";
				if($ST0){
					if($ST0 =~ /tag/i || $ST0 =~ /tga/i || $ST0 =~ /taa/i){
						$stop_codon = "true";
					}
				}
				
				my $np2_genome = $A->[3] + $mstop - 1;
				my $np3_genome = $A->[3] + $mstop - 1 + 2;
				if($stop_codon eq 'false'){
					$np2_genome = "NA";
					$np3_genome = $A->[3] + $mstop - 2;
				}
				if($np3_genome > $A->[4]){
					print "! gff conflicting error in [$tid] (+,case0) : [$stop_codon] | $np3_genome > $A->[4]\n";
					die;
				}
				
				unless($ATG0 =~ /ATG/i){
#					print "! start codon error [$ATG0] [$mstart]\n$each_exonseq\n$exonseq\n\n";
					last;
				}
				unless($ATG1 =~ /ATG/i){
#					print "! start codon error [$ATG1] [$mstart]\n$each_exonseq\n$exonseq\n\n";
					last;
				}
				
#				print "CDS.$num_cds | $np0_genome $A->[4] | prev_cdslen=$cum_cdslen (frame=$frame) | (start=$start, mstart=$mstart, $ATG0 $ATG1)\n";
#				print "exon | $A->[3] $A->[4]\n";
				
				$deduced_cds .= substr($chrseq, $np0_genome - 1, $np3_genome - $np0_genome + 1);
				
				$annotation .= join("\t", @{$A})."\n";
				$annotation .= $A->[0]."\t".$A->[1]."\tstart_codon\t".$np0_genome."\t".$np1_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".start_codon;Parent=".$tid."\n";
				$annotation .= $A->[0]."\t".$A->[1]."\tCDS\t".$np0_genome."\t".$np3_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".cds;Parent=".$tid."\n";
				
				if($stop_codon eq 'true'){
					$annotation .= $A->[0]."\t".$A->[1]."\tstop_codon\t".$np2_genome."\t".$np3_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".stop_codon;Parent=".$tid."\n";
				}
				
				$cum_cdslen += $np3_genome - $np0_genome + 1;
				$num_cds++;
			}
			elsif($start >= $p0_cum && $start <= $p1_cum){
				$sw = 1;
				
				my $mstart = $start - $p0_cum + 1;
				my $each_exonseq = substr($chrseq, $A->[3] - 1, $A->[4] - $A->[3] + 1);
				my $ATG0 = substr($each_exonseq, $mstart - 1, 3);
				my $ATG1 = substr($exonseq, $start - 1, 3);
				
				my $np0_genome = $A->[3] + $mstart - 1;
				my $np1_genome = $A->[3] + $mstart - 1 + 2;
				$deduced_cds .= substr($chrseq, $np0_genome - 1, $A->[4] - $np0_genome + 1);
				
				unless($ATG0 =~ /ATG/i){
#					print "! start codon error [$ATG0] [$mstart]\n$each_exonseq\n$exonseq\n\n";
					last;
				}
				unless($ATG1 =~ /ATG/i){
#					print "! start codon error [$ATG1] [$mstart]\n$each_exonseq\n$exonseq\n\n";
					last;
				}
				
#				print "CDS.$num_cds | $np0_genome $A->[4] | prev_cdslen=$cum_cdslen (frame=$frame) | (start=$start, mstart=$mstart, $ATG0 $ATG1)\n";
#				print "exon | $A->[3] $A->[4]\n";
				
				$annotation .= join("\t", @{$A})."\n";
				$annotation .= $A->[0]."\t".$A->[1]."\tstart_codon\t".$np0_genome."\t".$np1_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".start_codon;Parent=".$tid."\n";
				$annotation .= $A->[0]."\t".$A->[1]."\tCDS\t".$np0_genome."\t".$A->[4]."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".cds;Parent=".$tid."\n";
				
				$cum_cdslen += $A->[4] - $np0_genome + 1;
				$num_cds++;
			}
			else{
#				print "exon | $A->[3] $A->[4] | $p0_cum $p1_cum | $d |\n";
				$annotation .= join("\t", @{$A})."\n";
			}
		}
		elsif($sw eq '1'){
			if($stop >= $p0_cum && $stop <= $p1_cum){
				$sw = 0;
				
				my $mstop = $stop - $p0_cum + 1;
				my $each_exonseq = substr($chrseq, $A->[3] - 1, $A->[4] - $A->[3] + 1);
				my $ST0 = substr($each_exonseq, $mstop - 1, 3);
				my $ST1 = substr($exonseq, $stop - 1, 3);
				
				my $stop_codon = "false";
				if($ST0){
					if($ST0 =~ /tag/i || $ST0 =~ /tga/i || $ST0 =~ /taa/i){
						$stop_codon = "true";
					}
				}
				
				my $np0_genome = $A->[3] + $mstop - 1;
				my $np1_genome = $A->[3] + $mstop - 1 + 2;
				if($stop_codon eq 'false'){
					$np0_genome = "NA";
					$np1_genome = $A->[3] + $mstop - 2;
				}
				if($np1_genome > $A->[4]){
					print "! gff conflicting error in [$tid] (+,case1) : [$stop_codon] | $np1_genome > $A->[4]\n";
					die;
				}
				
				$deduced_cds .= substr($chrseq, $A->[3] - 1, $np1_genome - $A->[3] + 1);
				
#				print "CDS.$num_cds | $A->[3] $np1_genome | prev_cdslen=$cum_cdslen (frame=$frame) | (stop=$stop, mtop=$mstop, $ST0 $ST1)\n";
#				print "exon | $A->[3] $A->[4]\n";
				
				$annotation .= join("\t", @{$A})."\n";
				
				if($stop_codon eq 'true'){
					$annotation .= $A->[0]."\t".$A->[1]."\tstop_codon\t".$np0_genome."\t".$np1_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".stop_codon;Parent=".$tid."\n";
				}
				
				$annotation .= $A->[0]."\t".$A->[1]."\tCDS\t".$A->[3]."\t".$np1_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".cds;Parent=".$tid."\n";
				
				$cum_cdslen += $np1_genome - $A->[3] + 1;
				$num_cds++;
			}
			else{
				$deduced_cds .= substr($chrseq, $A->[3] - 1, $A->[4] - $A->[3] + 1);
				
#				print "CDS.$num_cds | $A->[3] $A->[4] | prev_cdslen=$cum_cdslen (frame=$frame) |\n";
				
				$annotation .= join("\t", @{$A})."\n";
				$annotation .= $A->[0]."\t".$A->[1]."\tCDS\t".$A->[3]."\t".$A->[4]."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".cds;Parent=".$tid."\n";
				
				$cum_cdslen += $A->[4] - $A->[3] + 1;
				$num_cds++;
			}
		}
		
		$cum_exonlen += $d;
	}
}
elsif($strand eq '-'){
	my $num_cds = 1;
	my $cum_exonlen = 0;
	my $cum_cdslen = 0;
	my $sw = 0;
	foreach my $A (@{$AoLE}){
		my $d = $A->[4] - $A->[3] + 1;
		
		my $p0_cum = $cum_exonlen + 1;
		my $p1_cum = $cum_exonlen + $d;
		
		my $frame;
		if($cum_cdslen%3 == 0){
			$frame = 0;
		}
		elsif($cum_cdslen%3 == 1){
			$frame = 2;
		}
		elsif($cum_cdslen%3 == 2){
			$frame = 1;
		}
		
		if($sw eq '0'){
			if($start >= $p0_cum && $start <= $p1_cum && $stop >= $p0_cum && $stop <= $p1_cum){
				$sw = 0;
				
				my $mstart = $start - $p0_cum + 1;
				my $each_exonseq = substr($chrseq, $A->[3] - 1, $A->[4] - $A->[3] + 1);
				
				$each_exonseq =~ tr/acgt/ACGT/;
				$each_exonseq =~ tr/ACGT/TGCA/;
				$each_exonseq = reverse($each_exonseq);
				
				my $ATG0 = substr($each_exonseq, $mstart - 1, 3);
				my $ATG1 = substr($exonseq, $start - 1, 3);
				
				my $np0_genome = $A->[4] - $mstart + 1 - 2;
				my $np1_genome = $A->[4] - $mstart + 1;
				
				my $mstop = $stop - $p0_cum + 1;
				my $ST0 = substr($each_exonseq, $mstop - 1, 3);
				my $ST1 = substr($exonseq, $stop - 1, 3);
				
				my $stop_codon = "false";
				if($ST0){
					if($ST0 =~ /tag/i || $ST0 =~ /tga/i || $ST0 =~ /taa/i){
						$stop_codon = "true";
					}
				}
				
				my $np2_genome = $A->[4] - $mstop + 1 - 2;
				my $np3_genome = $A->[4] - $mstop + 1;
				if($stop_codon eq 'false'){
					$np2_genome = $A->[4] - $mstop + 2;
					$np3_genome = "NA";
				}
				if($np2_genome < $A->[3]){
					print "! gff conflicting error in [$tid] (-,case0) : [$stop_codon] | $np2_genome < $A->[3]\n";
					die;
				}
				
				my $each_deduced_cds = substr($chrseq, $np2_genome - 1, $np1_genome - $np2_genome + 1);
				
				$each_deduced_cds =~ tr/acgt/ACGT/;
				$each_deduced_cds =~ tr/ACGT/TGCA/;
				$each_deduced_cds = reverse($each_deduced_cds);
				$deduced_cds .= $each_deduced_cds;
				
				unless($ATG0 =~ /ATG/i){
#					print "! start codon error [$ATG0] [$mstart]\n$each_exonseq\n$exonseq\n\n";
					last;
				}
				unless($ATG1 =~ /ATG/i){
#					print "! start codon error [$ATG1] [$mstart]\n$each_exonseq\n$exonseq\n\n";
					last;
				}
				
#				print "CDS.$num_cds | $A->[3] $np1_genome | prev_cdslen=$cum_cdslen (frame=$frame) | (start=$start, mstart=$mstart, $ATG0 $ATG1)\n";
#				print "exon | $A->[3] $A->[4]\n";
				
				$annotation .= join("\t", @{$A})."\n";
				
				if($stop_codon eq 'true'){
					$annotation .= $A->[0]."\t".$A->[1]."\tstop_codon\t".$np2_genome."\t".$np3_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".stop_codon;Parent=".$tid."\n";
				}
				
				$annotation .= $A->[0]."\t".$A->[1]."\tCDS\t".$np2_genome."\t".$np1_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".cds;Parent=".$tid."\n";
				$annotation .= $A->[0]."\t".$A->[1]."\tstart_codon\t".$np0_genome."\t".$np1_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".start_codon;Parent=".$tid."\n";
				
				$cum_cdslen += $np1_genome - $np2_genome + 1;
				$num_cds++;
			}
			elsif($start >= $p0_cum && $start <= $p1_cum){
				$sw = 1;
				
				my $mstart = $start - $p0_cum + 1;
				my $each_exonseq = substr($chrseq, $A->[3] - 1, $A->[4] - $A->[3] + 1);
				
				$each_exonseq =~ tr/acgt/ACGT/;
				$each_exonseq =~ tr/ACGT/TGCA/;
				$each_exonseq = reverse($each_exonseq);
				
				my $ATG0 = substr($each_exonseq, $mstart - 1, 3);
				my $ATG1 = substr($exonseq, $start - 1, 3);
				
				my $np0_genome = $A->[4] - $mstart + 1 - 2;
				my $np1_genome = $A->[4] - $mstart + 1;
				my $each_deduced_cds = substr($chrseq, $A->[3] - 1, $np1_genome - $A->[3] + 1);
				
				$each_deduced_cds =~ tr/acgt/ACGT/;
				$each_deduced_cds =~ tr/ACGT/TGCA/;
				$each_deduced_cds = reverse($each_deduced_cds);
				$deduced_cds .= $each_deduced_cds;
				
				unless($ATG0 =~ /ATG/i){
#					print "! start codon error [$ATG0] [$mstart]\n$each_exonseq\n$exonseq\n\n";
					last;
				}
				unless($ATG1 =~ /ATG/i){
#					print "! start codon error [$ATG1] [$mstart]\n$each_exonseq\n$exonseq\n\n";
					last;
				}
				
#				print "CDS.$num_cds | $A->[3] $np1_genome | prev_cdslen=$cum_cdslen (frame=$frame) | (start=$start, mstart=$mstart, $ATG0 $ATG1)\n";
#				print "exon | $A->[3] $A->[4]\n";
				
				$annotation .= join("\t", @{$A})."\n";
				$annotation .= $A->[0]."\t".$A->[1]."\tCDS\t".$A->[3]."\t".$np1_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".cds;Parent=".$tid."\n";
				$annotation .= $A->[0]."\t".$A->[1]."\tstart_codon\t".$np0_genome."\t".$np1_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".start_codon;Parent=".$tid."\n";
				
				$cum_cdslen += $np1_genome - $A->[3] + 1;
				$num_cds++;
			}
			else{
#				print "exon | $A->[3] $A->[4] | $p0_cum $p1_cum | $d |\n";
				$annotation .= join("\t", @{$A})."\n";
			}
		}
		elsif($sw eq '1'){
			if($stop >= $p0_cum && $stop <= $p1_cum){
				$sw = 0;
				
				my $mstop = $stop - $p0_cum + 1;
				my $each_exonseq = substr($chrseq, $A->[3] - 1, $A->[4] - $A->[3] + 1);
				
				$each_exonseq =~ tr/acgt/ACGT/;
				$each_exonseq =~ tr/ACGT/TGCA/;
				$each_exonseq = reverse($each_exonseq);
				
				my $ST0 = substr($each_exonseq, $mstop - 1, 3);
				my $ST1 = substr($exonseq, $stop - 1, 3);
				
				my $stop_codon = "false";
				if($ST0){
					if($ST0 =~ /tag/i || $ST0 =~ /tga/i || $ST0 =~ /taa/i){
						$stop_codon = "true";
					}
				}
				
				my $np0_genome = $A->[4] - $mstop + 1 - 2;
				my $np1_genome = $A->[4] - $mstop + 1;
				if($stop_codon eq 'false'){
					$np0_genome = $A->[4] - $mstop + 2;
					$np1_genome = "NA";
				}
				if($np0_genome < $A->[3]){
					print "! gff conflicting error in [$tid] (-,case1) : [$stop_codon] | $np0_genome < $A->[3]\n";
					die;
				}
				
				my $each_deduced_cds = substr($chrseq, $np0_genome - 1, $A->[4] - $np0_genome + 1);
				
				$each_deduced_cds =~ tr/acgt/ACGT/;
				$each_deduced_cds =~ tr/ACGT/TGCA/;
				$each_deduced_cds = reverse($each_deduced_cds);
				$deduced_cds .= $each_deduced_cds;
				
#				print "CDS.$num_cds | $np0_genome $A->[4] | prev_cdslen=$cum_cdslen (frame=$frame) | (stop=$stop, mtop=$mstop, $ST0 $ST1)\n";
#				print "exon | $A->[3] $A->[4]\n";
				
				$annotation .= join("\t", @{$A})."\n";
				
				if($stop_codon eq 'true'){
					$annotation .= $A->[0]."\t".$A->[1]."\tstop_codon\t".$np0_genome."\t".$np1_genome."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".stop_codon;Parent=".$tid."\n";
				}
				
				$annotation .= $A->[0]."\t".$A->[1]."\tCDS\t".$np0_genome."\t".$A->[4]."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".cds;Parent=".$tid."\n";
				
				$cum_cdslen += $A->[4] - $np0_genome + 1;
				$num_cds++;
			}
			else{
				my $each_deduced_cds = substr($chrseq, $A->[3] - 1, $A->[4] - $A->[3] + 1);
				
				$each_deduced_cds =~ tr/acgt/ACGT/;
				$each_deduced_cds =~ tr/ACGT/TGCA/;
				$each_deduced_cds = reverse($each_deduced_cds);
				$deduced_cds .= $each_deduced_cds;
				
#				print "CDS.$num_cds | $A->[3] $A->[4] | prev_cdslen=$cum_cdslen (frame=$frame) |\n";
				
				$annotation .= join("\t", @{$A})."\n";
				$annotation .= $A->[0]."\t".$A->[1]."\tCDS\t".$A->[3]."\t".$A->[4]."\t".$A->[5]."\t".$A->[6]."\t".$frame."\tID=".$tid.".cds;Parent=".$tid."\n";
				
				$cum_cdslen += $A->[4] - $A->[3] + 1;
				$num_cds++;
			}
		}
		
		$cum_exonlen += $d;
	}
}

my $deduced_proteinseq;
if($deduced_cds){
	my $ln = length($deduced_cds);

	for(my $i = 0; $i < $ln; $i += 3){
		my $codon = substr($deduced_cds, $i, 3);
		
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
				last;
			}
			$deduced_proteinseq .= $aa;
		}
	}
	
	if($deduced_proteinseq){
		if($deduced_proteinseq =~ /$proteinseq/i || $deduced_proteinseq =~ /$proteinseq/i){
	#		print "! protein sequence matched\n";
	#		print $annotation,"\n";
			my $tmpval = 0;
		}
		else{
			$annotation = "";
		}
	}
	else{
#		print "! protein sequence unmatched\n";
#		print ">expected\n$proteinseq\n";
#		print ">deduded\n$deduced_proteinseq\n";
		$annotation = "";
	}
}
else{
	$annotation = "";
}

my $rev_annotation;
if($annotation){
	my @L = split(/\n/, $annotation);
	my $AoA = [];
	foreach my $line (@L){
		my @A = split(/\t/, $line);
		push(@{$AoA}, \@A);
	}
	@{$AoA} = sort {$a->[3] <=> $b->[3]} @{$AoA};
	
	foreach my $A (@{$AoA}){
		$rev_annotation .= join("\t", @{$A})."\n";
	}
}

my $rhash = {};
$rhash->{expected_seq} = $proteinseq;
$rhash->{deduced_seq} = $deduced_proteinseq;

if($rev_annotation){
	$rhash->{judge} = "true";
	$rhash->{annotation} = $rev_annotation;
}
else{
	$rhash->{judge} = "false";
	$rhash->{annotation} = "";
}

return $rhash;
}


#-------------------------------------------------------------------------------
sub Judge_firstexonATG{
my $AoLE = shift;
my $t0 = shift;
my $t1 = shift;
my $start = shift;

my $strand = $AoLE->[0][6];
my $num = @{$AoLE};

my $p0_exon1 = $AoLE->[0][3] - $t0 + 1;
my $p1_exon1 = $AoLE->[0][4] - $t0 + 1;

if($strand eq '-'){
	$p0_exon1 = $t1 - $AoLE->[0][4] + 1;
	$p1_exon1 = $t1 - $AoLE->[0][3] + 1;
}

my $judge = "$p0_exon1 $p1_exon1 non_first_exon";
if($start >= $p0_exon1 && $start <= $p1_exon1){
	$judge = "$p0_exon1 $p1_exon1 first_exon";
}

return $judge;
}


#----------------------------------------------------------
sub Makehash_busco{
my $file = shift;
my $eval_th = shift;

my $hash = {};
if(-e $file){
	print "! [$file] = true\n";
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line =~ /\#/){
			next;
		}
		
		my @A = split(/\t/, $line);
		
		unless($A[1] eq 'Missing'){
			my @tmp = split(/\./, $A[2]);
			my $gid =$tmp[0];
			$hash->{gid}{$gid} = 1;
			$hash->{tid}{$A[2]} = 1;
		}
	}
	close $fh;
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
sub Read_result{
my $file = shift;

open(my $fh, "<", $file) or die;
my $hash = {};
my $i = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	#g9.t1_start18_ln571     blastp  2026    112.555555555556        1       18      571      g9.t1   10      1
	
	my @A = split(/\t/, $line);
	$hash->{subid}{$i} = $A[0];
	$hash->{tid}{$i} = $A[7];
	$hash->{start}{$i} = $A[5];
	$hash->{busco}{$i} = $A[4];		#If it is '10', tid has some busco ID
	$hash->{len}{$i} = $A[6];
	
	$i++;
}
close $fh;

$hash->{num} = $i;

return $hash;
}


#-------------------------------------------------------------------------------
sub Batch_exe{
my $file = shift;
my $num = shift;

#print "! thread [$num] : starting ...\n";
system("bash $file");
#print "! thread [$num] completed.\n";

}


#-------------------------------------------------------------------------------
sub Search_nonCDSannotation_transcript{
my $gff3 = shift;
my $rfile = shift;

print "! reading gff [$gff3]...\n";
open(my $fh, "<", $gff3) or die;
my $hash = {};
my @TID;
my $t2g = {};
my $g2t = {};
my $cnt_mis_strand = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$line =~ s/\"//g;
	
	if($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	my $gid;
	my $tid;
	$A[1] = "ONT";
	$A[5] = ".";
	
#	if($A[2] eq 'gene'){
#		$gid = $A[8];
#		$gid =~ s/ID\=//;
#		$hash->{gene}{$gid} = $line;
#	}
#	elsif($A[2] eq 'transcript'){
	if($A[2] eq 'mRNA'){
		foreach my $val (@tag){
			if($val =~ /gene_id/){
				$gid = $val;
				$gid =~ s/gene_id//;
			}
			elsif($val =~ /transcript_id/){
				$tid = $val;
				$tid =~ s/transcript_id//;
			}
		}
		
		$gid =~ s/\s//g;
		$tid =~ s/\s//g;
		
		unless($t2g->{$tid}){
			$t2g->{$tid} = $gid;
		}
		elsif($t2g->{$tid} ne $gid){
			print "! duplicated gid for [$tid] | [$gid] != [$t2g->{$tid}]\n";
			die;
		}
		
		$g2t->{$gid} .= $tid."\n";
		
		my @mA1 = @A;
		my @mA2 = @A;
		$mA1[8] = "ID=".$tid.";Parent=".$gid.";num_hint_obeyed=1;num_hint_incompatible=0;hint_obeyed=".$tid.";hint_incompatible=NA";
		$mA2[8] = "ID=".$gid;
		$mA1[2] = "transcript";
		$mA2[2] = "gene";
		
		$hash->{gene}{$gid} = join("\t", @mA2);
		$hash->{transcript}{$tid} = join("\t", @mA1);
		push(@TID, $tid);
	}
#	elsif($A[2] eq 'exon' || $A[2] eq 'CDS' || $A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
	elsif($A[2] eq 'exon'){
		foreach my $val (@tag){
			if($val =~ /transcript_id/){
				$tid = $val;
				$tid =~ s/transcript_id//;
				last;
			}
		}
		$tid =~ s/\s//g;
		$A[8] = "ID=".$tid.".exon;Parent=".$tid;
		
		$hash->{exonCDSstartstop}{$tid} .= join("\t", @A)."\n";
		
		if($A[6]){
	#		if($A[2] eq 'exon'){
				$hash->{exon}{$tid} .= join("\t", @A)."\n";
	#		}
	#		elsif($A[2] eq 'CDS'){
	#			$hash->{CDS}{$tid} .= $line."\n";
	#		}
	#		elsif($A[2] eq 'start_codon'){
	#			$hash->{start_codon}{$tid} = $line;
	#		}
	#		elsif($A[2] eq 'stop_codon'){
	#			$hash->{stop_codon}{$tid} = $line;
	#		}
		}
		else{
			$cnt_mis_strand++;
		}
	}
}
close $fh;

if($cnt_mis_strand > 0){
	print "! missing strand information for exon in [$cnt_mis_strand] lines\n";
}
else{
	print "! all exon lines in GFF had strand information\n";
}

my @sTID;
my $ihash = {};
my $cnt0 = 0;
my $cnt1 = 0;
my $cnt2 = 0;
foreach my $tid (@TID){
#	unless($hash->{start_codon}{$tid}){
#		$cnt2++;
#		next;
#	}
	
	unless($hash->{exon}{$tid}){
		next;
	}
	
	my @LE = split(/\n/, $hash->{exon}{$tid});
#	my @LC = split(/\n/, $hash->{CDS}{$tid});
	my @tr = split(/\t/, $hash->{transcript}{$tid});
#	my @start = split(/\t/, $hash->{start_codon}{$tid});
	
	my $Chr = $tr[0];
	my $t0 = $tr[3];
	my $t1 = $tr[4];
#	my $s0 = $start[3];
#	my $s1 = $start[4];
	
	my $AoLE = [];
	my $strand;
	foreach my $line (@LE){
		my @A = split(/\t/, $line);
		push(@{$AoLE}, \@A);
		
		if($A[6] eq '+'){
			$strand = "+";
		}
		elsif($A[6] eq '-'){
			$strand = "-";
		}
	}
	
	if($strand eq '+'){
		@{$AoLE} = sort {$a->[3] <=> $b->[3]} @{$AoLE};
	}
	elsif($strand eq '-'){
		@{$AoLE} = sort {$b->[3] <=> $a->[3]} @{$AoLE};
	}
	
#	if($s0 >= $AoLE->[0][3] && $s1 <= $AoLE->[0][4]){
#		$cnt0++;
#	}
#	else{
		$ihash->{$tid}{transcript_start} = $t0;
		$ihash->{$tid}{transcript_stop} = $t1;
#		$ihash->{$tid}{original_start_codon} = $s0;
#		$ihash->{$tid}{original_stop_codon} = $s1;
		$ihash->{$tid}{exon_info} = $AoLE;
		$ihash->{$tid}{Chr} = $Chr;
		
		push(@sTID, $tid);
		$cnt1++;
#	}
}

#print "! [$cnt0] transcripts have start codon within first exon\n";
#print "! [$cnt1] transcripts have start codon within non-first exon\n";
#print "! [$cnt2] transcripts do not have start_codon feature\n";
print "! [$cnt1] transcripts found in [$gff3]\n";

my $r;
my $selected = {};
my @GID;
foreach my $tid (@sTID){
	my $gid = $t2g->{$tid};
#	my @tmp = split(/\./, $gid);
#	$gid = $tmp[0];
	
	unless($selected->{$gid}){
		unless($hash->{gene}{$gid}){
			print "! missing info [$gid]\n";
			die;
		}
		
		$r .= $hash->{gene}{$gid}."\n";
		$selected->{$gid} = 1;
		push(@GID, $gid);
	}
	$r .= $hash->{transcript}{$tid}."\n";
	$r .= $hash->{exon}{$tid};
#	$r .= $hash->{CDS}{$tid};
}

if($r){
	$r = "##gff-version 3\n".$r;
	open(my $rfh, ">", $rfile);
	print $rfh $r;
	close $rfh;
	print "! output [$rfile]\n";
}

my $rhash = {};
$rhash->{gff} = $hash;
$rhash->{data} = $ihash;
$rhash->{list} = \@sTID;
$rhash->{glist} = \@GID;
$rhash->{g2t} = $g2t;

return $rhash;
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
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		if($seq){
			$hash->{$ID}{seq} = $seq;
			$hash->{$ID}{len} = length($seq);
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

if($seq){
	$hash->{$ID}{seq} = $seq;
	$hash->{$ID}{len} = length($seq);
}

return $hash;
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
		$seq .= $line;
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

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;

	if($mode && $mode eq 'silent'){
		my $v = 1;
	}
	else{
		print "! output [$file]\n";
	}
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
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/ || $file =~ /\.E\.gff/){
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


