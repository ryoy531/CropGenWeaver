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
my $dir = shift;
my $clean_gff3 = shift;
my $genome = shift;
my $core = shift;
my $q = shift;

unless($script_path || $clean_gff3){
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

my $hmm_eval_th = 1e-30;
my $wpath = getcwd();

my $analysis_log = "";
$analysis_log .= "\n------------------------------------------------------------------------------------\n";
$analysis_log .= "gff3 annotation      [$clean_gff3]\n";
$analysis_log .= "genome               [$genome]\n";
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
	my $prefix1 = $clean_gff3;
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
	
	if(-e $clean_gff3){
		system("rm $clean_gff3");
	}
	system("cp ../$clean_gff3 ./");
	
	if(-e $genome){
		system("rm $genome");
	}
	system("cp ../$genome ./");
	
	my $tmpdir = "_tmp";
	unless(-e $tmpdir){
		system("mkdir $tmpdir");
	}
	
	print "\n";
	my $extracted_gff = "_nonfirstexonATG_transcript.gff3";
	my $info = Search_nonfirstexonATG_transcript($clean_gff3, $extracted_gff);
	my $hash_gff = $info->{gff};			#all transcripts
#		$hash->{gene}{$gid} = $line;
#		$hash->{transcript}{$tid} = $line;
#		$hash->{exonCDSstartstop}{$tid} .= $line."\n";
	
	my $sTID = $info->{list};
	my $ihash = $info->{data};
#		$ihash->{$tid}{transcript_start} = $t0;
#		$ihash->{$tid}{transcript_stop} = $t1;
#		$ihash->{$tid}{original_start_codon} = $s0;
#		$ihash->{$tid}{original_stop_codon} = $s1;
#		$ihash->{$tid}{exon_info} = $AoLE;
#		$ihash->{$tid}{Chr} = $Chr;
	
	my $exon_fasta = "test_exon.fasta";
	my $protein_fasta = "test_protein.fasta";
	my $tprefix = "test_protein";
	
	if(-e $extracted_gff){
		unless(-e $exon_fasta && -e $protein_fasta){
			print "! converting gff to sequence...\n";
			my $cmd = "$bin_gffread $extracted_gff -g $genome -w $exon_fasta -y $protein_fasta";
			print "! cmd=[$cmd]\n";
			system("$cmd");
		}
		else{
			print "! [$exon_fasta] [$protein_fasta] already exist. skip gffread...\n";
		}
	}
	else{
		print "! missing [$extracted_gff], abort script...\n";
		goto JUMP;
	}
	
	Fasta_nameclean($protein_fasta);
	my $hprot = Getseqinfo($protein_fasta);
	my $hexon = Getseqinfo($exon_fasta);
	my $hgenome = Getseqinfo($genome);
	
	#---------------------------------------------------------------//
	my $hmmsearch_dir = "hmmsearch_predicted_protein1";
	my $hmmsearch_result = $hmmsearch_dir."/full_table.tsv";
	
	my $core_hmm = $core;
	if($core_hmm > 16){
		$core_hmm = 16;
	}
	
	my @HMM = glob("$lineage/*");
	my $numHMM = @HMM;
	my $d = int($numHMM / $core_hmm) + 1;
	
	unless(-e $hmmsearch_result){
		unless(-e $hmmsearch_dir){
			system("mkdir $hmmsearch_dir");
		}
		
		print "\n! running hmmsearch for predicted protein sequences [1]... (may take a while)\n";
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
					$cmds .= "$bin_hmmsearch -o $hmmlog --domtblout $hmmout $HMM[$j] $protein_fasta\n";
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
	else{
		print "\n";
	}
	
	my $confidentH = Makehash_hmm($hmmsearch_result, $hmm_eval_th);
	
	#---------------------------------------------------------------//
	my $combined_predict_pep_fasta = "combined_predicted_protein.fasta";
	
	my $num_tid = @{$sTID};
	my $each_d = int($num_tid / $core) + 1;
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
	my $cnt_misseq = 0;
	my $seg = 1000;
	my $add = $seg;
	my @Prots;
	my @sTID2;
	my $predicted_protein_seq;
	foreach my $tid (@{$sTID}){
		my $each_proteinseq = $tid."_cand.fasta";
		my $rh = Check_fasta("./$tmpdir/$each_proteinseq");
		my $cnt_eachseq = $rh->{cnt};
		
		if($cnt_eachseq > 0){
			$predicted_protein_seq .= $rh->{fasta};
#			push(@Prots, $each_proteinseq);
#			push(@sTID2, $tid);
			$cnt++;
		}
		else{
			$cnt_misseq++;
		}
		
#		if($cnt == $seg){
#			print "[$cnt]\n";
#			$seg += $add;
#		}
	}
	print "! [$cnt] exon sequences, but no ORF in [$cnt_misseq] sequences\n";
	
	SAVE($combined_predict_pep_fasta, $predicted_protein_seq);
	
	#---------------------------------------------------------------//
	my $pprefix = "combined_predicted_protein";
	my $prhmmsearch_dir = "hmmsearch_".$pprefix;
	my $prhmmsearch_result = $prhmmsearch_dir."/full_table.tsv";
	
	if(-e $combined_predict_pep_fasta && ! -e $prhmmsearch_result){
		unless(-e $prhmmsearch_dir){
			system("mkdir $prhmmsearch_dir");
		}
		
		print "\n! running hmmsearch for predicted protein sequences [2]... (may take a while)\n";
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
				$tmp[2] = $hmm_score_adj;
				$tmp[3] = 1;
				$tmp[4] = $start;
				$tmp[5] = $prhash_seq->{$prtid}{len};
				push(@{$AoH}, \@tmp);
			}
			if($ln_score > 0){
				my @tmp;
				$tmp[0] = $prtid;
				$tmp[1] = $ln_score;
				$tmp[2] = $ln_score;
				$tmp[3] = 1;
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
	print "! re-evaluating CDS annotation...\n";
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
			
			my $origin_seq = $hprot->{$tid}{seq};
			my $strand = $AoLE->[0][6];
			
			my $each_proteinseq = "./".$tmpdir."/".$tid."_cand.fasta";
			my $each_hprot = Getseqinfo($each_proteinseq);
			
			for(my $i = 0; $i < $hnum; $i++){
				my $subid = $eh->{subid}{$i};
				my $start = $eh->{start}{$i};
				my $len = $eh->{len}{$i};
				
				my $ATG_in_firstexon = Judge_firstexonATG($AoLE, $t0, $t1, $start);
				
				my $identical_seq = "not_identical";
				if($origin_seq eq $each_hprot->{$subid}{seq}){
					$identical_seq = "identical";
				}
				
				my $replace_judge = "not_replace";
				if($identical_seq eq 'not_identical'){
					my $eachr = MakeCDSannotation($AoLE, $t0, $t1, $start, $len, $hexon->{$tid}{seq}, $hgenome->{$Chr}{seq}, $each_hprot->{$subid}{seq}, $tid);
					
					if($eachr->{judge} eq 'true'){
						push(@repID, $tid);
						$replace->{$tid} = $eachr->{annotation};
						$replaced_fasta .= ">".$tid."\n".$eachr->{deduced_seq}."\n";
						$replace_judge = "replace";
					}
				}
				
				$summary .= "$tid\t-\t$hnum\t$subid\t$identical_seq\t$strand\t-\t$ATG_in_firstexon\t$replace_judge\n";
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
	
	my $htmp = Tr2gnum(\@allTID);
	my $g2t = $htmp->{g2t};
	my $Gnum = $htmp->{Gnum};
	
	my $num_Gnum = @{$Gnum};
	
	my $gff_result = "##gff-version 3\n";
	my $cnt_rep = 0;
	my $cnt_notrep = 0;
	my $cnt_wostopcodon = 0;
	foreach my $gnum (@{$Gnum}){
		my $gid = "g".$gnum;
		$gff_result .= $hash_gff->{gene}{$gid}."\n";
		
		my @eachTID = split(/\n/, $g2t->{$gid});
		foreach my $tid (@eachTID){
			$gff_result .= $hash_gff->{transcript}{$tid}."\n";
			
			if($replace->{$tid}){
				$gff_result .= $replace->{$tid};
				$cnt_rep++;
				
				unless($replace->{$tid} =~ /stop_codon/){
					$cnt_wostopcodon++;
				}
			}
			else{
				$gff_result .= $hash_gff->{exonCDSstartstop}{$tid};
				$cnt_notrep++;
			}
		}
	}
	print "! [$num_Gnum] genes with [$num_allTID] transcripts in [$clean_gff3]\n";
	print "! [$cnt_notrep] transcripts keep previous annotation\n";
	print "! [$cnt_rep] transcripts are replaced by new annotation, [$cnt_wostopcodon] do not have stop_codon feature\n";
	
	if($cnt_rep > 0){
		my $rprefix = $clean_gff3;
		$rprefix =~ s/\.gff3//;
		$rprefix =~ s/\.gff//;
		
		my $rgff3 = $rprefix."_FixnonfirstexonATG.gff3";
		SAVE($rgff3, $gff_result);
		
		my $nexon_fasta = $rprefix."_FixnonfirstexonATG_exon.fasta";
		my $ncds_fasta = $rprefix."_FixnonfirstexonATG_CDS.fasta";
		my $nprotein_fasta = $rprefix."_FixnonfirstexonATG_protein.fasta";
		
		print "! converting gff to sequence...\n";
		my $cmd = "$bin_gffread $rgff3 -g $genome -w $nexon_fasta -x $ncds_fasta -y $nprotein_fasta";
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
		
		print "! checking consistency of protein sequences...\n";
		Fasta_nameclean($nprotein_fasta);
		my $hrepseq = Getseqinfo("replaced_seq.fasta");
		my $hrevseq = Getseqinfo($nprotein_fasta);
		
		my $cnt_m = 0;
		my $cnt_un = 0;
		my $unmatch_seq;
		foreach my $tid (@repID){
			if($hrepseq->{$tid} && $hrevseq->{$tid}){
				if($hrepseq->{$tid}{seq} =~ /$hrevseq->{$tid}{seq}/i || $hrevseq->{$tid}{seq} =~ /$hrepseq->{$tid}{seq}/i){
					$cnt_m++;
				}
				else{
					$cnt_un++;
					$unmatch_seq .= ">".$tid." replaced\n".$hrepseq->{$tid}{seq}."\n>".$tid." from_gff\n".$hrevseq->{$tid}{seq}."\n\n";
				}
			}
		}
		print "! [$cnt_m] replaced sequences matced\n";
		print "! [$cnt_un] replaced sequences unmatched\n";
		
		if($unmatch_seq){
			SAVE("unmatched_seq.fasta", $unmatch_seq);
		}
	}
	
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

my @GID = keys(%{$g2t});
my @Gnum;
foreach my $gid (@GID){
	my $gnum = $gid;
	$gnum =~ s/g//;
	
	push(@Gnum, $gnum);
}
@Gnum = sort {$a <=> $b} @Gnum;

my $r = {};
$r->{g2t} = $g2t;
$r->{Gnum} = \@Gnum;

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
sub Search_nonfirstexonATG_transcript{
my $gff3 = shift;
my $rfile = shift;

print "! reading gff [$gff3]...\n";
open(my $fh, "<", $gff3) or die;
my $hash = {};
my @TID;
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
	
	if($A[2] eq 'gene'){
		$gid = $A[8];
		$gid =~ s/ID\=//;
		$hash->{gene}{$gid} = $line;
	}
	elsif($A[2] eq 'transcript'){
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
				last;
			}
		}
		$hash->{transcript}{$tid} = $line;
		push(@TID, $tid);
	}
	elsif($A[2] eq 'exon' || $A[2] eq 'CDS' || $A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
				last;
			}
		}
		
		$hash->{exonCDSstartstop}{$tid} .= $line."\n";
		
		if($A[2] eq 'exon'){
			$hash->{exon}{$tid} .= $line."\n";
		}
		elsif($A[2] eq 'CDS'){
			$hash->{CDS}{$tid} .= $line."\n";
		}
		elsif($A[2] eq 'start_codon'){
			$hash->{start_codon}{$tid} = $line;
		}
		elsif($A[2] eq 'stop_codon'){
			$hash->{stop_codon}{$tid} = $line;
		}
	}
}
close $fh;

my @sTID;
my $ihash = {};
my $cnt0 = 0;
my $cnt1 = 0;
my $cnt2 = 0;
foreach my $tid (@TID){
	unless($hash->{start_codon}{$tid}){
		$cnt2++;
		next;
	}
	
	my @LE = split(/\n/, $hash->{exon}{$tid});
	my @LC = split(/\n/, $hash->{CDS}{$tid});
	my @tr = split(/\t/, $hash->{transcript}{$tid});
	my @start = split(/\t/, $hash->{start_codon}{$tid});
	
	my $Chr = $tr[0];
	my $t0 = $tr[3];
	my $t1 = $tr[4];
	my $s0 = $start[3];
	my $s1 = $start[4];
	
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
	
	if($s0 >= $AoLE->[0][3] && $s1 <= $AoLE->[0][4]){
		$cnt0++;
	}
	else{
		$ihash->{$tid}{transcript_start} = $t0;
		$ihash->{$tid}{transcript_stop} = $t1;
		$ihash->{$tid}{original_start_codon} = $s0;
		$ihash->{$tid}{original_stop_codon} = $s1;
		$ihash->{$tid}{exon_info} = $AoLE;
		$ihash->{$tid}{Chr} = $Chr;
		
		push(@sTID, $tid);
		$cnt1++;
	}
}

print "! [$cnt0] transcripts have start codon within first exon\n";
print "! [$cnt1] transcripts have start codon within non-first exon\n";
print "! [$cnt2] transcripts do not have start_codon feature\n";

my $r;
my $selected = {};
foreach my $tid (@sTID){
	my $gid = $tid;
	my @tmp = split(/\./, $gid);
	$gid = $tmp[0];
	
	unless($selected->{$gid}){
		unless($hash->{gene}{$gid}){
			print "! missing info [$gid]\n";
			die;
		}
		
		$r .= $hash->{gene}{$gid}."\n";
		$selected->{$gid} = 1;
	}
	$r .= $hash->{transcript}{$tid}."\n";
	$r .= $hash->{exon}{$tid};
	$r .= $hash->{CDS}{$tid};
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


