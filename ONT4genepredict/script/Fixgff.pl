#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Fix_duplication_gff.pl version 1.01\n";
$version .= "last update: [2019\/3\/11]\n";
$version .= "copyright: ryoichi yano [ryoichiy104\@gmail.com]\n";

#print $version;

#-------------------------------------------------------------------------------

my $gff3 = shift;
my $hint = shift;
my $list_conf = shift;				#output of "Search_confident_pep.pl" : list_confident_blastp.tsv
my $busco_result = shift;			#output of "Search_confident_pep.pl" : full_table_augustus_protein_prot.tsv
my $genome = shift;
my $q = shift;

unless($gff3){
	goto END;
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

#EST hintがオーバーラップする遺伝子や、元々は単一遺伝子であるはずがタンデムにスプリットされてアノテーションされた遺伝子を修正する。Search_confident_pep.pl の中で実行。

unless($gff3){
	$gff3 = File_select(".gff3", "augustus_clean.gff3");
}

unless($hint){
	$hint = File_select(".E.gff", "mRNA/EST hint");
}

unless($list_conf){
	$list_conf = File_select("list_confident_blastp.tsv", "list_confident_blastp.tsv");
}

unless($genome){
	$genome = File_select(".fa", "genome fasta");
}

my $analysis_log = "";
$analysis_log .= "\n------------------------------------------------------------------------------------\n";
$analysis_log .= "augustus gff3      [$gff3]\n";
$analysis_log .= "mRNA/EST hint      [$hint]\n";
$analysis_log .= "BDHblast result    [$list_conf]\n";
$analysis_log .= "genome fasta       [$genome]\n";
$analysis_log .= "------------------------------------------------------------------------------------\n";

unless($q){
#	print $analysis_log;
	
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
	if($q =~ /y/i){
		print "\n";
	}
	
	my $htex = Get_hash_from_hint($hint);		#hash of hint exon
	#$htex->{$grp}{exon} = $AoA;
	#$htex->{$grp}{Chr} = $Chr;
	#$htex->{$grp}{strand} = $strand;

	my $hgffdata = Get_hash_from_gff($gff3);
	my $gfh = $hgffdata->{gff};
	my $h2tF = $hgffdata->{hint2tid}{full};
	my $h2tI = $hgffdata->{hint2tid}{incomp};
	#$gfh->{$tid}{gid} = $gid;
	#$gfh->{$tid}{num_full} = $num_hint_obeyed;
	#$gfh->{$tid}{num_incomp} = $num_hint_incompatible;
	#$gfh->{$tid}{hint_full} = \@HO;
	#$gfh->{$tid}{hint_incomp} = \@HI;
	#$gfh->{$tid}{strand} = $A[6];
	#$gfh->{$tid}{exon} = $AoA;
	#$gfh->{$tid}{exon_str}			#string
	#$gfh->{$tid}{CDS}				#string
	#$gfh->{$tid}{start_codon}		#string
	#$gfh->{$tid}{stop_codon}		#string
	#$gfh->{$tid}{num_exon} = $cnt;
	#$gfh->{$tid}{strand} = $A[6];
	#$gfh->{$tid}{minpos}
	#$gfh->{$tid}{maxpos}
	#$gfh->{gff_gene} = $gene;

	#$hint2tid->{full}{$h} .= $tid."\n";
	#$hint2tid->{incomp}{$h} .= $tid."\n";

	my $gff_gene = $hgffdata->{gff_gene};

	my $hconf = {};
	if($list_conf && -e $list_conf){
		$hconf = Read_list_conf($list_conf);
	}

	my @TID = keys(%{$gfh});
	@TID = sort {$a cmp $b} @TID;
	my $num_tid = @TID;

	my $g2t = Tid2hash(\@TID);		#hash of gid -> tid
	my $t2g = Tid2Gid(\@TID);		#hash of tid -> gid

	my @GID = keys(%{$g2t});
	@GID = sort {$a cmp $b} @GID;
	my $num_gid = @GID;

	print "! [$num_gid] genes in [$gff3]\n";
	print "\n";

	#-------------------------------------------------------------------//
	my $all_merge = {};
	my $all_tandem = {};
	my $list_independent = {};
	my $list_merge = {};
	my $list_tandem = {};
	
	print "! searching for genes with overlapping hints...\n";
	my $H0 = {};
	foreach my $gid (@GID){
		my @eachTID = split(/\n/, $g2t->{$gid});
		
		my $subH = {};
		foreach my $tid (@eachTID){
			my $HO = $gfh->{$tid}{hint_full};
			my $HI = $gfh->{$tid}{hint_incomp};
			
			foreach my $grp (@{$HO}){
				unless($grp eq 'NA' || $grp eq '...'){
					$subH->{$grp} = 1;
				}
			}
			
			foreach my $grp (@{$HI}){
				unless($grp eq 'NA' || $grp eq '...'){
					$subH->{$grp} = 1;
				}
			}
		}
		
		my @subGRP = keys(%{$subH});
		foreach my $grp (@subGRP){
			unless($H0->{$grp}){
				$H0->{$grp} = $gid."\t";
			}
			else{
				$H0->{$grp} .= $gid."\t";
			}
		}
	}
	
	my $hash_HGRP0 = Return_gene_HGRP($H0, "hints in total");
	my $HGRP0 = $hash_HGRP0->{hoverlap};
	
	#-------------------------------------------------------------------//
	print "! searching for genes that share common hint (overlapping genes that can be merged)...\n";
	foreach my $hgrp (@{$HGRP0}){
		my @Gs0 = split(/\t/, $H0->{$hgrp});
		
		my @Gs;
		foreach my $gid (@Gs0){
			if($gid){
				my @eachTID = split(/\n/, $g2t->{$gid});
				my $tid0 = $eachTID[0];
				
				if($htex->{$hgrp}{strand} eq $gfh->{$tid0}{strand}){
					push(@Gs, $gid);
				}
			}
		}
		my $numG = @Gs;
		
		if($numG > 1){
	#		print "! genes with overlapping hits : $H0->{$hgrp}\n";
			my $num_true1 = 0;
			my $num_true2 = 0;
			
			foreach my $gid (@Gs){
				my @eachTID = split(/\n/, $g2t->{$gid});
				
				my $subjudge = "false";
				foreach my $tid (@eachTID){
					my $data = Compare_exon_structure($tid, $hgrp, $gfh->{$tid}{exon}, $htex->{$hgrp}{exon}, $gfh->{$tid}{strand}, $htex->{$hgrp}{strand}, 500, 3000, 0.1, "one_side");
					
					if($data->{judge} eq 'true'){
						$subjudge = "true";
						last;
					}
				}
				
				if($subjudge eq 'true'){
					$num_true1++;
				}
			}
			
			foreach my $gid0 (@Gs){
				foreach my $gid1 (@Gs){
					unless($gid0 eq $gid1){
						my @eachTID0 = split(/\n/, $g2t->{$gid0});
						my @eachTID1 = split(/\n/, $g2t->{$gid1});
						
						foreach my $tid0 (@eachTID0){
							foreach my $tid1 (@eachTID1){
								my $data = Compare_exon_structure($tid0, $tid1, $gfh->{$tid0}{exon}, $gfh->{$tid1}{exon}, $gfh->{$tid0}{strand}, $gfh->{$tid1}{strand}, 500, 3000, 0.1, "one_side");
								
								if($data->{judge} eq 'true'){
									$num_true2++;
								}
							}
						}
					}
				}
			}
			
			if($hgrp =~ /482cd666-1ea2-4595-a8f2-ff81ff7f77f3/){
				print "$hgrp | $num_true2 $num_true1 $numG @Gs\n";
			}
			
			if($num_true2 > 0 && $num_true1 == $numG){
				my $share_hit = Find_common_blasthit(\@Gs, $g2t, $hconf);
				
				if($share_hit eq 'true' || $share_hit eq 'NA'){
					my $tmpstr = join("\t", @Gs)."\t\#can be merged";
					$list_merge->{$tmpstr} .= $hgrp."\n";
					
					foreach my $gid (@Gs){
						$all_merge->{$gid} = 1;
					}
				}
				else{
					my $tmpstr = join("\t", @Gs)."\t\#share common hint but should be distinct genes";
					$list_independent->{$tmpstr} = 1;
				}
			}
		}
	}
	
	Count_keys($all_merge, "genes are overlapping and can be merged");
	
	#-------------------------------------------------------------------//
	print "! searching for genes that share common hint (tandem genes that can be united)...\n";
	foreach my $hgrp (@{$HGRP0}){
		my @Gs0 = split(/\t/, $H0->{$hgrp});
		
		my @Gs1;
		my @Gs2;
		foreach my $gid (@Gs0){
			if($gid){
				my @eachTID = split(/\n/, $g2t->{$gid});
				my $tid0 = $eachTID[0];
				
				if($htex->{$hgrp}{strand} eq $gfh->{$tid0}{strand}){
					push(@Gs1, $gid);
				}
				else{
					push(@Gs2, $gid);
				}
			}
		}
		my $numG1 = @Gs1;
		my $numG2 = @Gs2;
		
		for(my $k = 0; $k < 2; $k++){
			my @Gs;
			my $numG = 0;
			if($k == 0){
				$numG = $numG1;
				@Gs = @Gs1;
			}
			elsif($k == 1){
				$numG = $numG2;
				@Gs = @Gs2;
			}
			
			if($numG > 1){
		#		print "! genes with overlapping hits : $H0->{$hgrp}\n";
				my $num_true1 = 0;
				my $num_true2 = 0;
				
				foreach my $gid (@Gs){
					my @eachTID = split(/\n/, $g2t->{$gid});
					
					my $subjudge = "false";
					foreach my $tid (@eachTID){
						my $data = Compare_exon_structure($tid, $hgrp, $gfh->{$tid}{exon}, $htex->{$hgrp}{exon}, $gfh->{$tid}{strand}, $htex->{$hgrp}{strand}, 200, 3000, 0.1, "one_side");
						
						if($data->{judget} eq 'true' && $data->{judgeh} eq 'false'){
							$subjudge = "true";
							last;
						}
					}
					
					if($subjudge eq 'true'){
						$num_true1++;
					}
				}
				
				foreach my $gid0 (@Gs){
					foreach my $gid1 (@Gs){
						unless($gid0 eq $gid1){
							my @eachTID0 = split(/\n/, $g2t->{$gid0});
							my @eachTID1 = split(/\n/, $g2t->{$gid1});
							
							foreach my $tid0 (@eachTID0){
								foreach my $tid1 (@eachTID1){
									my $data = Compare_exon_structure($tid0, $tid1, $gfh->{$tid0}{exon}, $gfh->{$tid1}{exon}, $gfh->{$tid0}{strand}, $gfh->{$tid1}{strand}, 200, 3000, 0.5, "one_side");
									
									if($data->{judge} eq 'true'){
										$num_true2++;
									}
								}
							}
						}
					}
				}
				
#				if($hgrp =~ /3617bbf6-244d-42e5-85d0-f4b66dc4461f/ || $hgrp =~ /b06e8547-6be2-4cd4-bc63-afbb7c291e0a/ || $hgrp =~ /7d3b30d9-62a9-497c-8bca-3fe57b6d1b42/){
#					print "$hgrp | $num_true2 $num_true1 $numG @Gs\n";
#				}
				
				if($num_true2 == 0 && $num_true1 == $numG){
					my $share_hit = Find_common_blasthit(\@Gs, $g2t, $hconf);
					
					my $AoH = [];
					foreach my $gid (@Gs){
						my @eachTID = split(/\n/, $g2t->{$gid});
						
						my $hhpos = {};
						foreach my $tid (@eachTID){
							my $data = Compare_exon_structure($tid, $hgrp, $gfh->{$tid}{exon}, $htex->{$hgrp}{exon}, $gfh->{$tid}{strand}, $htex->{$hgrp}{strand}, 200, 3000, 0.5, "one_side");
							
							unless($hhpos->{$gid}{max}){
								$hhpos->{$gid}{max} = $data->{max};
							}
							elsif($hhpos->{$gid}{max} < $data->{max}){
								$hhpos->{$gid}{max} = $data->{max};
							}
							
							unless($hhpos->{$gid}{min}){
								$hhpos->{$gid}{min} = $data->{min};
							}
							elsif($hhpos->{$gid}{min} > $data->{min}){
								$hhpos->{$gid}{min} = $data->{min};
							}
						}
						
						my @tmp;
						$tmp[0] = $gid;
						$tmp[1] = $hhpos->{$gid}{min};
						$tmp[2] = $hhpos->{$gid}{max};
						
						push(@{$AoH}, \@tmp);
					}
					
					@{$AoH} = sort {$a->[1] <=> $b->[1]} @{$AoH};
					my $numhp = @{$AoH};
					
					my $hCC = {};		#can be concatenated
					for(my $k = 0; $k < $numhp - 1; $k++){
						my $k0 = $k;
						my $k1 = $k + 1;
						
						my $hpos1_k0 = $AoH->[$k0][2];
						my $hpos0_k1 = $AoH->[$k1][1];
						my $d = $hpos0_k1 - $hpos1_k0;
						
		#				print "[$hpos1_k0] [$hpos0_k1] [$d]\n";
						
						if($d > 0){
							$hCC->{$AoH->[$k0][0]} = 1;
							$hCC->{$AoH->[$k1][0]} = 1;
						}
					}
					
					my @hCCs = keys(%{$hCC});
					
					my $sw = 0;
					if(@hCCs){
						if($share_hit eq 'true' || $share_hit eq 'NA'){
							$sw = 1;
						}
					}
					
					if($sw eq '1'){
						@hCCs = sort {$a cmp $b} @hCCs;
						
						my $tmpstr = join("\t", @hCCs)."\t\#tandemly position with common hint and can be united";
						$list_tandem->{$tmpstr} .= $hgrp."\n";
						
						foreach my $gid (@Gs){
							$all_tandem->{$gid} = 1;
						}
					}
					else{
						my $tmpstr = join("\t", @Gs)."\t\#tandemly position with common hint but should be distinct genes";
						$list_independent->{$tmpstr} = 1;
					}
				}
			}
		}
	}
	
	Count_keys($all_tandem, "genes are tandemly positioned and can be united");
	
	my $Merge = StrHash2Nrgenelist($list_merge);
	my $Tandem = StrHash2Nrgenelist($list_tandem);
	StrHash2list($list_independent, "list_overlapsearch.txt");
	
	#-------------------------------------------------------------------//
	print "! pick up and unifying merge targets...\n";
	my $hmm_eval_th = 1e-30;
	my $rscore_th = 1;				#decreasing this value may increase the number of transcript variants
	my $rscore_th_second = 0.8;		#threshold for secondary comparison
	
	my $hmergeGID = {};
	my $hmergeTID = {};
	my $summary_target;
	
	foreach my $merge (@{$Merge}){
		my @A = split(/\t/, $merge);
		my @subGID;
		my $AoA = [];
		my $AoE = [];
		foreach my $gid (@A){
			unless($gid =~ /\#/){
				push(@subGID, $gid);
				my @eachTID = split(/\n/, $g2t->{$gid});
				
				foreach my $tid (@eachTID){
					my $blast_score = 0;
					if($hconf->{data}{$tid}){
						my @hits = split(/\n/, $hconf->{data}{$tid});
						foreach my $hit (@hits){
							my @B = split(/\t/, $hit);
							$blast_score += $B[10];
						}
					}
					
					my $busco_selected = 1;
					#$gfh->{$tid}{num_full} = $num_hint_obeyed;
					#$gfh->{$tid}{num_incomp} = $num_hint_incompatible;
					
					my $esthint_score = $gfh->{$tid}{num_full} * 10 + $gfh->{$tid}{num_incomp} * 0.1;
					
					if($blast_score > 0){
						my @tmp;
						$tmp[0] = $tid;
						$tmp[1] = $blast_score * $esthint_score;
						$tmp[2] = $gid;
						$tmp[3] = $gfh->{$tid}{exon};
						$tmp[4] = $gfh->{$tid}{strand};
						$tmp[5] = $busco_selected;
						push(@{$AoA}, \@tmp);
					}
					if($esthint_score > 0){
						my @tmp;
						$tmp[0] = $tid;
						$tmp[1] = $esthint_score;
						$tmp[2] = $gid;
						$tmp[3] = $gfh->{$tid}{exon};
						$tmp[4] = $gfh->{$tid}{strand};
						$tmp[5] = $busco_selected;
						push(@{$AoE}, \@tmp);
					}
				}
			}
		}
		
		@subGID = sort {$a cmp $b} @subGID;
		
		my @sTID;
		my @sATID;
		my $top_gid = "NA";
		
		if(@{$AoA}){
			@{$AoA} = sort {$b->[1] <=> $a->[1]} @{$AoA};
			
			my $AoPP = [];
			my @pass_top;
			$pass_top[0] = $AoA->[0][0];		#$tid_tophit
			$pass_top[1] = $AoA->[0][3];		#$AoLE_tophit
			$pass_top[2] = $AoA->[0][4];
			push(@{$AoPP}, \@pass_top);
			
			$top_gid = $AoA->[0][2];
			foreach my $gid (@subGID){
				$hmergeGID->{$gid} = $top_gid."\t".join("\;", @subGID);
			}
			
			my $t = 1;
			my $cnt_sub = 0;
			foreach my $A (@{$AoA}){
				my $rscore = $A->[1] / $AoA->[0][1];		#relative score vs top_score
				my $AoLE_target = $A->[3];
				
				if($cnt_sub == 0){
					$rscore += 1;
				}
				$cnt_sub++;
				
				#compare gene structures to pick up transcript variants with DIFFERENT exon structures
				my $same_structure = "false";
				foreach my $passed (@{$AoPP}){
#					my $compdata = Compare_exon_structure($tid_tophit, $A->[0], $AoLE_tophit, $AoLE_target, $AoA->[0][4], $A->[4], 100, 500, 0.99);
					my $compdata = Compare_exon_structure($passed->[0], $A->[0], $passed->[1], $AoLE_target, $passed->[2], $A->[4], 100, 500, 0.99, "both_side");
					
					if($compdata->{judge} eq 'true'){
						$same_structure = "true";
					}
				}
				
				my $judge = "false";
				if($cnt_sub == 1){
					if($A->[5] > 1){
						$judge = "true";
					}
					elsif($rscore > $rscore_th){
						$judge = "true";
					}
				}
				elsif($same_structure eq 'false'){
					if($rscore >= $rscore_th_second){
						$judge = "true";
					}
				}
				
				if($judge eq 'true'){
					my $altname = $top_gid.".t".$t;
					push(@sTID, $A->[0]);
					push(@sATID, $altname);
					$hmergeTID->{$A->[0]} = $altname;
					$t++;
					
					my @pass_cand;
					$pass_cand[0] = $A->[0];
					$pass_cand[1] = $A->[3];		#$AoLE_target
					$pass_cand[2] = $A->[4];
					push(@{$AoPP}, \@pass_cand);
				}
			}
		}
		elsif(@{$AoE}){
			@{$AoE} = sort {$b->[1] <=> $a->[1]} @{$AoE};
			
			my $AoPP = [];
			my @pass_top;
			$pass_top[0] = $AoE->[0][0];		#$tid_tophit
			$pass_top[1] = $AoE->[0][3];		#$AoLE_tophit
			$pass_top[2] = $AoE->[0][4];
			push(@{$AoPP}, \@pass_top);
			
			$top_gid = $AoE->[0][2];
			foreach my $gid (@subGID){
				$hmergeGID->{$gid} = $top_gid."\t".join("\;", @subGID);
			}
			
			my $t = 1;
			my $cnt_sub = 0;
			foreach my $A (@{$AoE}){
				my $rscore = $A->[1] / $AoE->[0][1];		#relative score vs top_score
				my $AoLE_target = $A->[3];
				
				if($cnt_sub == 0){
					$rscore += 1;
				}
				$cnt_sub++;
				
				#compare gene structures to pick up transcript variants with DIFFERENT exon structures
				my $same_structure = "false";
				foreach my $passed (@{$AoPP}){
#					my $compdata = Compare_exon_structure($tid_tophit, $A->[0], $AoLE_tophit, $AoLE_target, $AoA->[0][4], $A->[4], 100, 500, 0.99);
					my $compdata = Compare_exon_structure($passed->[0], $A->[0], $passed->[1], $AoLE_target, $passed->[2], $A->[4], 100, 500, 0.99, "both_side");
					
					if($compdata->{judge} eq 'true'){
						$same_structure = "true";
					}
				}
				
				my $judge = "false";
				if($cnt_sub == 1){
					if($A->[5] > 1){
						$judge = "true";
					}
					elsif($rscore > $rscore_th){
						$judge = "true";
					}
				}
				elsif($same_structure eq 'false'){
					if($rscore >= $rscore_th_second){
						$judge = "true";
					}
				}
				
				if($judge eq 'true'){
					my $altname = $top_gid.".t".$t;
					push(@sTID, $A->[0]);
					push(@sATID, $altname);
					$hmergeTID->{$A->[0]} = $altname;
					$t++;
					
					my @pass_cand;
					$pass_cand[0] = $A->[0];
					$pass_cand[1] = $A->[3];		#$AoLE_target
					$pass_cand[2] = $A->[4];
					push(@{$AoPP}, \@pass_cand);
				}
			}
		}
		
		my $each_summary_merge = "merge\t".join("\;", @subGID)."\t".join("\;", @sTID)."\t".$top_gid."\t".join("\;", @sATID)."\n";
		$summary_target .= $each_summary_merge;
	}

	#-------------------------------------------------------------------//
	print "! pick up and unifying tandemly split targets...\n";
	my $htandemGID = {};
	my $htandemTID = {};
	my $summary_tandem;
	
	foreach my $tandem (@{$Tandem}){
		my @A = split(/\t/, $tandem);
		my @subGID;
		my $AoE = [];
		my $strand;
		foreach my $gid (@A){
			unless($gid =~ /\#/){
				push(@subGID, $gid);
				my @eachTID = split(/\n/, $g2t->{$gid});
				
				foreach my $tid (@eachTID){
					my $blast_score = 1;
					if($hconf->{data}{$tid}){
						my @hits = split(/\n/, $hconf->{data}{$tid});
						foreach my $hit (@hits){
							my @B = split(/\t/, $hit);
							$blast_score += $B[10];
						}
					}
					
					$strand = $gfh->{$tid}{strand};
					my $esthint_score = $gfh->{$tid}{num_full} + $gfh->{$tid}{num_incomp} * 0.1;
					
					my @tmp;
					$tmp[0] = $tid;
					$tmp[1] = $esthint_score + $blast_score * 1;
					$tmp[2] = $gid;
					$tmp[3] = $gfh->{$tid}{exon};
					$tmp[4] = $gfh->{$tid}{strand};
					$tmp[5] = 1;
					push(@{$AoE}, \@tmp);
				}
			}
		}
		
		@subGID = sort {$a cmp $b} @subGID;
		
		my @sTID;
		my @sATID;
		my $exon_tail = "NA";
		my $top_gid = "NA";
		
		if(@{$AoE}){
			@{$AoE} = sort {$b->[1] <=> $a->[1]} @{$AoE};			#sort by score
			
#			if($strand eq '+'){
#				@{$AoE} = sort {$a->[2] cmp $b->[2]} @{$AoE};		#sort by gid (e.g. g901 > g902)
#			}
#			elsif($strand eq '-'){
#				@{$AoE} = sort {$b->[2] cmp $a->[2]} @{$AoE};		#sort by gid (e.g. g902 > g901)
#			}
			
			my $AoPP = [];
			my @pass_top;
			$pass_top[0] = $AoE->[0][0];		#$tid_tophit
			$pass_top[1] = $AoE->[0][3];		#$AoLE_tophit
			$pass_top[2] = $AoE->[0][4];
			$pass_top[3] = $AoE->[0][2];		#gid
			push(@{$AoPP}, \@pass_top);
			
			$top_gid = $AoE->[0][2];
			foreach my $gid (@subGID){
				$htandemGID->{$gid} = $top_gid."\t".join("\;", @subGID);
			}
			
			my $t = 1;
			foreach my $A (@{$AoE}){
				my $rscore = $A->[1] / $AoE->[0][1];		#relative score vs top_score
				my $AoLE_target = $A->[3];
				
				#compare gene structures to pick up transcript variants with DIFFERENT exon structures
				my $same_structure = "false";
				foreach my $passed (@{$AoPP}){
#					my $compdata = Compare_exon_structure($tid_tophit, $A->[0], $AoLE_tophit, $AoLE_target, $AoE->[0][4], $A->[4], 100, 500, 0.99);
					my $compdata = Compare_exon_structure($passed->[0], $A->[0], $passed->[1], $AoLE_target, $passed->[2], $A->[4], 100, 500, 0.99, "both_side");
					
					if($compdata->{judge} eq 'true'){
						$same_structure = "true";
					}
				}
				
				my $judge = "false";
				if($top_gid eq $A->[2]){
					if($A->[5] > 1){
						$judge = "true";
					}
					elsif($rscore >= $rscore_th){
						$judge = "true";
					}
					elsif($rscore >= $rscore_th_second && $same_structure eq 'false'){
						$judge = "true";
					}
				}
				elsif($top_gid ne $A->[2]){
					$judge = "exon_tail";
				}
				
				if($judge eq 'true'){
					my $altname = $top_gid.".t".$t;
					push(@sTID, $A->[0]);
					push(@sATID, $altname);
					$htandemTID->{$A->[0]} = $altname;
					$t++;
					
					my @pass_cand;
					$pass_cand[0] = $A->[0];
					$pass_cand[1] = $A->[3];		#$AoLE_target
					$pass_cand[2] = $A->[4];
					$pass_cand[3] = $A->[2];		#gid
					push(@{$AoPP}, \@pass_cand);
				}
				elsif($judge eq 'exon_tail'){
					$exon_tail = $A->[0];
					last;
				}
			}
		}
		
		foreach my $gid (@subGID){
			$htandemGID->{$gid} .= "\t".$exon_tail;
		}
		
		my $each_summary_tandem = "tandem\t".join("\;", @subGID)."\t".join("\;", @sTID)."\t".$top_gid."\t".join("\;", @sATID)."\t".$exon_tail."\n";
		$summary_target .= $each_summary_tandem;
	}
	
	SAVE("summary_unify_target.tsv", $summary_target);
	
	#-------------------------------------------------------------------//
	print "! creating revised gff...\n";
	my $selectedGID = {};
	my $selectedTID = {};
	my $ngff = "##gff-version 3\n";
	foreach my $gid (@GID){
		if($selectedGID->{$gid}){
			next;
		}
		
		if($hmergeGID->{$gid}){
			my @info = split(/\t/, $hmergeGID->{$gid});
			my $ugid = $info[0];			#unified gid
			
			my $modgff;
			my @subGID = split(/\;/, $info[1]);
			foreach my $subgid (@subGID){
				unless($selectedGID->{$subgid}){
					$selectedGID->{$subgid} = 1;
					
					my @eachTID = split(/\n/, $g2t->{$subgid});
					@eachTID = sort {$a cmp $b} @eachTID;
					
					foreach my $tid (@eachTID){
						unless($selectedTID->{$tid}){
							if($hmergeTID->{$tid}){
								my $altname = $hmergeTID->{$tid};
								
								my $native_gff = $gfh->{$tid}{allgffstring};
								$native_gff =~ s/$tid/$altname/g;
								$modgff .= $native_gff;
								
								$selectedTID->{$tid} = 1;
							}
						}
					}
				}
			}
			
			if($modgff){
				my $modgff_gene = Modify_genepos_gff($gff_gene->{$ugid}, $modgff);		#modify positions of the gene feature based on modified exon gff
				$ngff .= $modgff_gene.$modgff;
			}
		}
		elsif($htandemGID->{$gid}){
			my @info = split(/\t/, $htandemGID->{$gid});
			my $ugid = $info[0];					#unified gid
			my $AoEXt = $gfh->{$info[2]}{exon};		#array of array, exon position data of exon_tail
			
			my $modgff;
			my @subGID = split(/\;/, $info[1]);
			foreach my $subgid (@subGID){
				unless($selectedGID->{$subgid}){
					$selectedGID->{$subgid} = 1;
					
					my @eachTID = split(/\n/, $g2t->{$subgid});
					@eachTID = sort {$a cmp $b} @eachTID;
					
					foreach my $tid (@eachTID){
						unless($selectedTID->{$tid}){
							if($htandemTID->{$tid}){
								my $altname = $htandemTID->{$tid};
								
								my $native_gff = $gfh->{$tid}{allgffstring};
								$native_gff =~ s/$tid/$altname/g;
								
								my $each_modgff = Attach_exon_tail($native_gff, $AoEXt, $altname, $gfh->{$tid}{strand}, $gfh->{$tid}{num_exon}, $tid, $info[1], $info[2]);
								if($each_modgff){
									$modgff .= $each_modgff;
								}
								
								$selectedTID->{$tid} = 1;
							}
						}
					}
				}
			}
			
			if($modgff){
				my $modgff_gene = Modify_genepos_gff($gff_gene->{$ugid}, $modgff);		#modify positions of the gene feature based on modified exon gff
				$ngff .= $modgff_gene.$modgff;
			}
		}
		else{
			my @eachTID = split(/\n/, $g2t->{$gid});
			@eachTID = sort {$a cmp $b} @eachTID;
			
			$ngff .= $gff_gene->{$gid};
			$selectedGID->{$gid} = 1;
			
			foreach my $tid (@eachTID){
				unless($selectedTID->{$tid}){
					$ngff .= $gfh->{$tid}{allgffstring};
					$selectedTID->{$tid} = 1;
				}
			}
		}
	}
	
	my $prefix = $gff3;
	$prefix =~ s/\.gff3//;
	$prefix =~ s/\.gff//;
	my $resultgff = $prefix."_Fixoverlap.gff3";
	
	SAVE($resultgff, $ngff);
	CountGeneTranscript_gff($resultgff);
	
	if($genome && -e $genome){
		my $exon_fasta = $prefix."_Fixoverlap_exon.fasta";
		my $cds_fasta = $prefix."_Fixoverlap_cds.fasta";
		my $protein_fasta = $prefix."_Fixoverlap_protein.fasta";
		
		print "\n! converting gff to sequence...\n";
		my $bin = "/usr/local/bin/cufflinks-2.2.1.Linux_x86_64/gffread";
#		my $cmd = "$bin $resultgff -g $genome -w $exon_fasta -x $cds_fasta -y $protein_fasta";
		my $cmd = "$bin $resultgff -g $genome -w $exon_fasta -y $protein_fasta";
		print "! cmd=[$cmd]\n";
		system("$cmd");
	}
}

END:{
	my $end = 1;
}



################################################################################
#----------------------------------------------------------
sub Modify_genepos_gff{
my $gene = shift;
my $modgff = shift;

$gene =~ s/\n//;

my @G = split(/\t/, $gene);
my @L = split(/\n/, $modgff);

my @Val;
foreach my $line (@L){
	my @A = split(/\t/, $line);
	push(@Val, $A[3]);
	push(@Val, $A[4]);
}

@Val = sort {$a <=> $b} @Val;
my $nv = @Val;

$G[3] = $Val[0];
$G[4] = $Val[$nv - 1];
$gene = join("\t", @G)."\n";

return $gene;
}


#----------------------------------------------------------
sub Attach_exon_tail{
my $native_gff = shift;
my $AoEXt = shift;
my $altname = shift;
my $strand = shift;
my $tid_num_exon = shift;
my $tid = shift;
my $str = shift;
my $tail = shift;

@{$AoEXt} = sort {$a->[0] <=> $b->[0]} @{$AoEXt};
my $numext = @{$AoEXt};
my $min_ext = $AoEXt->[0][0];
my $max_ext = $AoEXt->[$numext - 1][1];

my @L = split(/\n/, $native_gff);
my @Tr;
my @Val;
my $Chr;
my $pipeline_name;
my $CDSexonstartstop;
my $cnt = 0;
my $tail_policy;
foreach my $line (@L){
	my @A = split(/\t/, $line);
	
	if($A[2] eq 'transcript'){
		@Tr = @A;
		$Chr = $A[0];
		$pipeline_name = $A[1];
	}
	else{
		if($A[2] eq 'exon'){
			if($max_ext <= $A[3] && $min_ext <= $A[3] && $cnt == 0){
				$A[3] = $AoEXt->[$numext - 1][0];
				$tail_policy = "front";
			}
			elsif($max_ext >= $A[4] && $min_ext >= $A[4] && $cnt == ($tid_num_exon - 1)){
				$A[4] = $AoEXt->[0][1];
				$tail_policy = "rear";
			}
			elsif($max_ext <= $A[4] && $min_ext <= $A[3] && $cnt == 0){
				$A[3] = $AoEXt->[$numext - 1][0];
				$tail_policy = "front";
			}
			elsif($max_ext >= $A[4] && $min_ext >= $A[3] && $cnt == ($tid_num_exon - 1)){
				$A[4] = $AoEXt->[0][1];
				$tail_policy = "rear";
			}
			
			push(@Val, $A[3]);
			push(@Val, $A[4]);
			$cnt++;
		}
		$CDSexonstartstop .= join("\t", @A)."\n";
	}
}

unless($tail_policy){
	return $tail_policy;
}

my $tail_gff;
$cnt = 0;
foreach my $A (@{$AoEXt}){
	push(@Val, $A->[0]);
	push(@Val, $A->[1]);
	
	if($tail_policy eq 'front' && $cnt == ($numext - 1)){
		my $skip = 1;
	}
	elsif($tail_policy eq 'rear' && $cnt == 0){
		my $skip = 1;
	}
	else{
		$tail_gff .= $Chr."\t".$pipeline_name."\texon\t".$A->[0]."\t".$A->[1]."\t.\t".$strand."\t.\tID\=".$altname.".exon;Parent\=".$altname."\n";
	}
	
	$cnt++;
}

@Val = sort {$a <=> $b} @Val;
my $nv = @Val;
$Tr[3] = $Val[0];
$Tr[4] = $Val[$nv - 1];

my $modgff = join("\t", @Tr)."\n";
if($tail_policy eq 'front'){
	if($tail_gff){
		$modgff .= $tail_gff.$CDSexonstartstop;
	}
	else{
		$modgff .= $CDSexonstartstop;
	}
}
elsif($tail_policy eq 'rear'){
	if($tail_gff){
		$modgff .= $CDSexonstartstop.$tail_gff;
	}
	else{
		$modgff .= $CDSexonstartstop;
	}
}

#print $modgff,"\n";
#sleep(1);

return $modgff;
}


#----------------------------------------------------------
sub CountGeneTranscript_gff{
my $file = shift;

if(-e $file){
	open(my $fh, "<", $file) or die;
	my $cnt_gene = 0;
	my $cnt_tr = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line =~ /\#/){
			next;
		}
		
		my @A = split(/\t/, $line);
		
		if($A[2] eq 'gene'){
			$cnt_gene++;
		}
		elsif($A[2] eq 'transcript'){
			$cnt_tr++;
		}
	}
	close $fh;
	
	print "! [$cnt_gene] genes with [$cnt_tr] transcripts\n";
}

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
sub Find_common_blasthit{
my $Gs = shift;
my $g2t = shift;
my $hconf = shift;

my $sw = "false";
my $hash = {};
my $numb = 0;
my $numG = @{$Gs};
foreach my $gid (@{$Gs}){
	my @eachTID = split(/\n/, $g2t->{$gid});
	my $hhit = {};
	
	my $blast = 0;
	foreach my $tid (@eachTID){
		if($hconf->{hit}{$tid}){
			my @hits = split(/\n/, $hconf->{hit}{$tid});
			foreach my $hit (@hits){
				$hhit->{$hit} = $gid;
			}
			$blast = 1;
		}
	}
	
	if($blast eq '1'){
		$numb++;
	}
	
	my @K = keys(%{$hhit});
	foreach my $k (@K){
		unless($hash->{$k}){
			$hash->{$k} = 1;
		}
		else{
			$sw = "true";
			last;
		}
	}
}

if($numb != $numG){
	$sw = "NA";
}

return $sw;
}


#-------------------------------------------------------------------------------
sub Read_list_conf{
my $file = shift;

print "! reading data [$file]...\n";
open(my $fh, "<", $file) or die;
my $hash = {};
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /length/ && $line =~ /coverage/){
		next;
	}
	
	my @A = split(/\t/, $line);
	#1=[augustus_protein],2=[TAIR_10_protein],[1] length,[2] length,[1] alignment length,[2] alignment length,[1] %identity,[2] %identity,[1] %coverage,[2] %coverage,k,l
	
	$hash->{data}{$A[0]} .= $line."\n";
	$hash->{hit}{$A[0]} .= $A[1]."\n";
	$hash->{numhit}{$A[0]} += 1;
	
	$cnt++;
}
close $fh;

print "! [$cnt] lines in [$file]\n";

return $hash;
}


#-------------------------------------------------------------------------------
sub StrHash2Nrgenelist{
my $hash = shift;
my $rfile = shift;

my @S = keys(%{$hash});
@S = sort {$a cmp $b} @S;

my $scnt = {};
my $hcnt = {};
my $ghash = {};
foreach my $str (@S){
	my @A = split(/\t/, $str);
	my $numG = @A - 1;
	foreach my $gid (@A){
		unless($gid =~ /\#/){
			$hcnt->{$gid} += 1;
			$ghash->{$gid} .= $str."\n";
		}
	}
	$scnt->{$str} += 1;
}

my $r;
my @R;
my $selected = {};
foreach my $str (@S){
	if($selected->{$str}){
		next;
	}
	
	my @A = split(/\t/, $str);
	my $cnt0 = 0;
	my $cnt1 = 0;
	my $tmph = {};
	foreach my $gid (@A){
		unless($gid =~ /\#/){
			$cnt1 += $hcnt->{$gid};
			
			my @B = split(/\n/, $ghash->{$gid});
			foreach my $sstr (@B){
				$tmph->{$sstr} = 1;
			}
		}
		$cnt0++;
	}
	
	if($cnt0 == $cnt1){
		$r .= $str."\n";
		push(@R, $str);
		$selected->{$str} = 1;
	}
	else{
		my @C = keys(%{$tmph});
		@C = sort {$a cmp $b} @C;
		
		my $AoD = [];
		foreach my $sstr (@C){
			my @D;
			push(@D, $scnt->{$sstr});
			push(@D, $sstr);
			push(@{$AoD}, \@D);
			$selected->{$sstr} = 1;
		}
		@{$AoD} = sort {$b->[0] <=> $a->[0]} @{$AoD};
		
		$r .= $AoD->[0][1]."\n";
		push(@R, $AoD->[0][1]);
	}
}

if($r && $rfile){
	open(my $rfh, ">", $rfile);
	print $rfh $r;
	close $rfh;
}

return \@R;
}


#-------------------------------------------------------------------------------
sub StrHash2list{
my $hash = shift;
my $rfile = shift;

my @S = keys(%{$hash});
@S = sort {$a cmp $b} @S;

my $r;
my @R;
foreach my $str (@S){
	$r .= $str."\n";
	push(@R, $str);
}

if($r && $rfile){
	open(my $rfh, ">", $rfile);
	print $rfh $r;
	close $rfh;
}

return \@R;
}


#-------------------------------------------------------------------------------
sub Create_merged_gff{
my $MC = shift;
my $gfh = shift;
my $g2t = shift;
my $gff_gene = shift;

my @C = keys(%{$MC});
@C = sort {$a cmp $b} @C;

my $checked = {};
foreach my $cid (@C){
	my @G = split(/,/, $MC->{$cid});
	
	my $strand;
	my $diff_strand = "false";
	my $already_checked = 0;
	foreach my $gid (@G){
		unless($checked->{$gid}){
			my @T = split(/\n/, $g2t->{$gid});
			foreach my $tid (@T){
				unless($strand){
					$strand = $gfh->{$tid}{strand};
				}
				elsif($strand ne $gfh->{$tid}{strand}){
					$diff_strand = "true";
				}
			}
		}
		else{
			$already_checked = 1;
		}
	}
	
	if($already_checked eq '1'){
		next;
	}
	elsif($diff_strand eq 'true'){
		foreach my $gid (@G){
			$gff3 .= $gff_gene->{$gid};
			
			my @T = split(/\n/, $g2t->{$gid});
			foreach my $tid (@T){
				$gff3 .= $gfh->{$tid}{start_codon};
				$gff3 .= $gfh->{$tid}{exon_str};
				$gff3 .= $gfh->{$tid}{CDS};
				$gff3 .= $gfh->{$tid}{stop_codon};
			}
		}
	}
	elsif($diff_strand eq 'false'){
		foreach my $gid (@G){
			$gff3 .= $gff_gene->{$gid};
			
			my @T = split(/\n/, $g2t->{$gid});
			foreach my $tid (@T){
				$gff3 .= $gfh->{$tid}{start_codon};
				$gff3 .= $gfh->{$tid}{exon_str};
				$gff3 .= $gfh->{$tid}{CDS};
				$gff3 .= $gfh->{$tid}{stop_codon};
			}
		}
	}
}


}


#-------------------------------------------------------------------------------
sub Collect_TID_with_hint{
my $uT = shift;
my $g2t = shift;
my $gfh = shift;

my @T = keys(%{$uT});
my $hash = {};
foreach my $tid (@T){
	my $num_hint_obeyed = $gfh->{$tid}{num_full};
	my $num_hint_incompatible = $gfh->{$tid}{num_incomp};
	
	if($num_hint_obeyed > 0){
		$hash->{$tid} = 1;
	}
}

return $hash;
}


#-------------------------------------------------------------------------------
sub Collect_GID_with_hint{
my $uG = shift;
my $g2t = shift;
my $gfh = shift;

my @G = keys(%{$uG});
my $hash = {};
foreach my $gid (@G){
	my @T = split(/\n/, $g2t->{$gid});
	foreach my $tid (@T){
		my $num_hint_obeyed = $gfh->{$tid}{num_full};
		my $num_hint_incompatible = $gfh->{$tid}{num_incomp};
		
		if($num_hint_obeyed > 0){
			$hash->{$gid} = 1;
		}
	}
}

return $hash;
}


#-------------------------------------------------------------------------------
sub Collect_unselected_hash{
my $AllID = shift;
my $h = shift;

my $nh = {};
foreach my $id (@{$AllID}){
	unless($h->{$id}){
		$nh->{$id} = 1;
	}
}

return $nh;
}


#-------------------------------------------------------------------------------
sub Combine_hash{
my $h0 = shift;
my $h1 = shift;

my @K0 = keys(%{$h0});
my @K1 = keys(%{$h1});

my $nh = {};
foreach my $id (@K0){
	$nh->{$id} = 1;
}
foreach my $id (@K1){
	$nh->{$id} = 1;
}

return $nh;
}


#-------------------------------------------------------------------------------
sub Make_TIDhash_from_GID{
my $G = shift;
my $g2t = shift;

my $hash = {};
foreach my $gid (@{$G}){
	if($g2t->{$gid}){
		my @T = split(/\n/, $g2t->{$gid});
		
		foreach my $tid (@T){
			$hash->{$tid} = 1;
		}
	}
}

return $hash;
}


#-------------------------------------------------------------------------------
sub Return_gene_HGRP{
my $hash = shift;
my $str = shift;

my @K = keys(%{$hash});
@K = sort {$a cmp $b} @K;
my $num = @K;
print "! [$num] $str\n";

my $single = {};
my $multi = {};
my $hoverlap = {};
foreach my $grp (@K){
	my @Gs0 = split(/\t/, $hash->{$grp});
	my @Gs;
	foreach my $gid (@Gs0){
		if($gid){
			push(@Gs, $gid);
		}
	}
	my $numG = @Gs;
	
	if($numG > 1){
		foreach my $gid (@Gs){
			if($gid){
				$multi->{$gid} = 1;
				$hoverlap->{$grp} = 1;
			}
		}
	}
}

foreach my $grp (@K){
	my @Gs0 = split(/\t/, $hash->{$grp});
	my @Gs;
	foreach my $gid (@Gs0){
		if($gid){
			push(@Gs, $gid);
		}
	}
	my $numG = @Gs;
	
	if($numG == 1 && ! $multi->{$Gs[0]}){
		$single->{$Gs[0]} = 1;
	}
}

my @OK = keys(%{$hoverlap});

my $rhash = {};
$rhash->{single} = $single;
$rhash->{multi} = $multi;
$rhash->{hoverlap} = \@OK;

return $rhash;
}


#-------------------------------------------------------------------------------
sub Combine_array{
my $A1 = shift;
my $A2 = shift;

my @C;
foreach my $val (@{$A1}){
	push(@C, $val);
}
foreach my $val (@{$A2}){
	push(@C, $val);
}

return \@C;
}


#-------------------------------------------------------------------------------
sub AddKeys{
my $allhash = shift;
my $hash = shift;
my $str = shift;

my @K;
if($hash){
	@K = keys(%{$hash});
	@K = sort {$a cmp $b} @K;
	my $num = @K;
	
	foreach my $k (@K){
		$allhash->{$k} = 1;
	}
	print "! [$num] $str\n";
}
else{
	print "! [0] $str\n";
}

return $allhash;
}


#-------------------------------------------------------------------------------
sub Count_keys{
my $hash = shift;
my $str = shift;

my @K;
if($hash){
	@K = keys(%{$hash});
	@K = sort {$a cmp $b} @K;
	my $num = @K;
	print "! [$num] $str\n";
}
else{
	print "! [0] $str\n";
}

return \@K;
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
my $mode = shift;		#one_side or both_side
my $prnt = shift;

unless($mode){
	$mode = "both_side";
}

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
		
		if($mode eq 'one_side'){
			if($d0 <= $th0 || $d1 <= $th1){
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
		elsif($mode eq 'both_side'){
			if($d0 <= $th0 && $d1 <= $th1){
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
}

my $judge = "false";
my $judget = "false";
my $judgeh = "false";

my $scoret = ($num_hit / $numt);
my $scoreh = ($num_hit / $numh);

if($scoret >= $rth && $scoreh >= $rth){
	$judge = "true";
}
if($scoret >= $rth){
	$judget = "true";
}
if($scoreh >= $rth){
	$judgeh = "true";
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

if($grp =~ /3617bbf6-244d-42e5-85d0-f4b66dc4461f/ && $tid =~ /g23898/){
	print "$r";
}

my $rhash = {};
$rhash->{judge} = $judge;
$rhash->{judget} = $judget;
$rhash->{judgeh} = $judgeh;
$rhash->{score} = $scoret + $scoreh;
$rhash->{str} = $tid."\t".$grp."\t".$numt."\t".$numh."\t".$num_hit."\t".$judge."\n";
$rhash->{min} = $hpos_min;
$rhash->{max} = $hpos_max;

return $rhash;
}


#-------------------------------------------------------------------------------
sub Extract_gff{
my $gff3 = shift;
my $G = shift;
my $T = shift;
my $rfile = shift;

print "! extracting gff3...\n";
open(my $fh, "<", $gff3) or die;
my $r = "##gff-version 3\n";
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	my $gid;
	my $tid;
	
	if($A[2] eq 'gene'){
		$gid = $A[8];
	}
	elsif($A[2] eq 'transcript'){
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
	}
	elsif($A[2] eq 'exon' || $A[2] eq 'CDS' || $A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
	}
	
	if($tid && $T->{$tid}){
		$r .= $line."\n";
	}
	elsif($gid && $G->{$gid}){
		$r .= $line."\n";
	}
}
close $fh;

if($r){
	open(my $rfh, ">", $rfile);
	print $rfh $r;
	close $rfh;
	print "! output [$rfile]\n";
}

}


#-------------------------------------------------------------------------------
sub Get_hash_from_gff{
my $gff3 = shift;

print "! reading gff3...\n";
open(my $fh, "<", $gff3) or die;
my $hash = {};
my $gene = {};
my $hint2tid = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	
	if($A[2] eq 'gene'){
		my $gid = $A[8];
		$gid =~ s/ID\=//;
		$gene->{$gid} = join("\t", @A)."\n";
	}
	elsif($A[2] eq 'transcript'){
		my $tid;
		my $gid;
		my $num_hint_obeyed = 0;
		my $num_hint_incompatible = 0;
		my $hint_obeyed;
		my $hint_incompatible;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
			}
			elsif($val =~ /Parent\=/){
				$gid = $val;
				$gid =~ s/Parent\=//;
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
		
		my @HO = split(/,/, $hint_obeyed);
		my @HI = split(/,/, $hint_incompatible);
		
		foreach my $h (@HO){
			$hint2tid->{full}{$h} .= $tid."\n";
		}
		foreach my $h (@HI){
			$hint2tid->{incomp}{$h} .= $tid."\n";
		}
		
		$hash->{$tid}{gid} = $gid;
		$hash->{$tid}{num_full} = $num_hint_obeyed;
		$hash->{$tid}{num_incomp} = $num_hint_incompatible;
		$hash->{$tid}{hint_full} = \@HO;
		$hash->{$tid}{hint_incomp} = \@HI;
		$hash->{$tid}{strand} = $A[6];
		$hash->{$tid}{allgffstring} .= join("\t", @A)."\n";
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

my @TID = keys(%{$hash});
@TID = sort {$a cmp $b} @TID;
my $num = @TID;

print "! [$num] transcripts in [$gff3]\n";

foreach my $tid (@TID){
	$hash->{$tid}{exon_str} = $hash->{$tid}{exon};
	
	my @L = split(/\n/, $hash->{$tid}{exon});
	
	my $AoA = [];
	my $cnt = 0;
	my @AllV;
	foreach my $line (@L){
		my @A = split(/\t/, $line);
		my @V;
		push(@V, $A[3]);
		push(@V, $A[4]);
		push(@AllV, $A[3]);
		push(@AllV, $A[4]);
		
		push(@{$AoA}, \@V);
		$cnt++;
	}
	
	@{$AoA} = sort {$a->[0] <=> $b->[0]} @{$AoA};
	@AllV = sort {$a <=> $b} @AllV;
	my $numV = @AllV;
	
	$hash->{$tid}{exon} = $AoA;
	$hash->{$tid}{num_exon} = $cnt;
	$hash->{$tid}{minpos} = $AllV[0];
	$hash->{$tid}{maxpos} = $AllV[$numV - 1];
}


my $rhash = {};
$rhash->{gff} = $hash;
$rhash->{gff_gene} = $gene;
$rhash->{hint2tid} = $hint2tid;

return $rhash;
}


#-------------------------------------------------------------------------------
sub Get_hash_from_hint{
my $hint = shift;

print "! reading hint...\n";
open(my $fh, "<", $hint) or die;
my $hash = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	
	my $grp;
	foreach my $val (@tag){
		if($val =~ /grp\=/){
			$grp = $val;
			$grp =~ s/grp\=//;
		}
	}
	
	unless($grp){
		print "! missing grp in [$line]\n";
		die;
	}
	else{
		if($A[2] eq 'ep'){
			$A[2] = "exon";
			$hash->{$grp} .= join("\t", @A)."\n";
		}
		elsif($A[2] eq 'exon'){
			$hash->{$grp} .= join("\t", @A)."\n";
		}
	}
}
close $fh;

my @GRP = keys(%{$hash});
@GRP = sort {$a cmp $b} @GRP;
my $num = @GRP;

print "! [$num] hint group in [$hint]\n";

my $nhash = {};
foreach my $grp (@GRP){
	my @L = split(/\n/, $hash->{$grp});
	
	my $AoA = [];
	my $Chr;
	my $strand;
	my $cnt = 0;
	foreach my $line (@L){
#		if($grp eq 'MELO3C019847.2.1'){
#			print "$line\n";
#		}
		
		my @A = split(/\t/, $line);
		my @V;
		push(@V, $A[3]);
		push(@V, $A[4]);
		
		push(@{$AoA}, \@V);
		$Chr = $A[0];
		$strand = $A[6];
		$cnt++;
	}
	@{$AoA} = sort {$a->[0] <=> $b->[0]} @{$AoA};
	
	$nhash->{$grp}{exon} = $AoA;
	$nhash->{$grp}{Chr} = $Chr;
	$nhash->{$grp}{strand} = $strand;
}

return $nhash;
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

