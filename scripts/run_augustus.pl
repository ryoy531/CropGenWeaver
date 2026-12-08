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
$version .= "Augustus_EST.pl version 1.02\n";
$version .= "last update: [2025\/6\/26]\n";
$version .= "copyright: Ryoichi Yano\n";

#-------------------------------------------------------------------------------

my $bin_aug = shift;
my $bin_gffread = shift;
my $ver_aug = shift;
my $dbfasta = shift;
my $cfg_path = shift;
my $hint_gff = shift;
my $core = shift;
my $trvariant = shift;
my $UTR = shift;
my $print_utr = shift;
my $augustus_dir = shift;

my $err = 0;
if(! $bin_aug){
	print "! missing augustus...\n";
	$err++;
}
if(! $bin_gffread){
	print "! missing gffread...\n";
	$err++;
}
if(! $ver_aug){
	print "! missing augustus config parameter...\n";
	$err++;
}
if(! $dbfasta || ! -e $dbfasta){
	print "! missing dbfasta...\n";
	$err++;
}
if(! $cfg_path || ! -d $cfg_path){
	print "! missing qfasta...\n";
	$err++;
}
if($err > 0){
	goto END;
}

if(! $hint_gff || ! -e $hint_gff){
	print "! hint_gff -> [null]\n";
	$hint_gff = "null";
}

my @CFGD = split(/\//, $cfg_path);
my $nCD = @CFGD;
my $spname = $CFGD[$nCD - 1];
pop(@CFGD);
pop(@CFGD);
my $aug_config_path = join("/", @CFGD);

print "\n";
$bin_aug = Personal_annotg::Comma2space($bin_aug);
my @BIN = split(/--bind/, $bin_aug);
$BIN[0] =~ s/LC_ALL=C/LC_ALL=C AUGUSTUS_CONFIG_PATH=$aug_config_path/;
$bin_aug = $BIN[0]."--bind".$BIN[1];
print "! augustus -> [$bin_aug]\n";

$bin_gffread = Personal_annotg::Comma2space($bin_gffread);

my $extrinsic_cfg = "$aug_config_path/extrinsic/extrinsic.M.RM.E.W.cfg";
if(! -e $extrinsic_cfg){
	print "! error : unable to find [$extrinsic_cfg]...\n";
	die;
}
print "! extrinsic_cfg -> [$extrinsic_cfg]\n";

my $tmpdir = "_tmp_split";
if(-d $tmpdir){
	system("rm -R $tmpdir");
}
unless(-e $tmpdir){
	system("mkdir $tmpdir");
}

my $split_fasta = Split_genome_byChr($dbfasta, $tmpdir);
my @CHs = keys(%{$split_fasta});
@CHs = sort {$a cmp $b} @CHs;

my $split_hint = Split_hint_byChr($hint_gff, $tmpdir);

my @nCHs;
foreach my $sid (@CHs){
	if($sid =~ /chr/i || $sid =~ /ch/i){
		if($split_fasta->{$sid}){
			push(@nCHs, $sid);
		}
	}
}
foreach my $sid (@CHs){
	unless($sid =~ /chr/i || $sid =~ /ch/i){
		if($split_fasta->{$sid}){
			push(@nCHs, $sid);
		}
	}
}
@CHs = @nCHs;

my $numCH = @nCHs;
print "\n! [$numCH] sequence entries in [$dbfasta] have some aligned mRNA info\n";

#augustus---------------------------------------------//
print "\n! augustus prediction : genome=[$dbfasta]\n";
if(-e $hint_gff){
	print "! hint GFF = [$hint_gff]\n";
}
my $gff3 = "augustus.gff3";
my $gff3_ch = "augustus_onlychr.gff3";
unless(-e $gff3){
	my $acore = $core;
	print "! will use [$acore] threads...\n";
	
	my @GFF;
	my $d = int($numCH / $acore) + 1;
	
	for(my $n = 0; $n < $d; $n++){
		my $p0 = $n * $acore;
		my $p1 = ($n + 1) * $acore;
		
		my $thrs = [];
		for(my $i = $p0; $i < $p1; $i++){
			if($CHs[$i]){
				my $sid = $CHs[$i];
				
				if($split_fasta->{$sid}){
					my $each_fasta = $split_fasta->{$sid};
					my $each_gff = "./".$tmpdir."/_".$i.".gff3";
					my $each_sh = "./".$tmpdir."/_".$i.".sh";
					
					if(-e $each_fasta){
						my $cmd = "$bin_aug --gff3=on --alternatives-from-evidence=true";
						
						if($trvariant =~ /y/i){
							$cmd .= " --alternatives-from-sampling=true";
						}
						elsif($trvariant =~ /n/i){
							$cmd .= " --alternatives-from-sampling=false";
						}
						
						if($UTR =~ /y/i){
							$cmd .= " --UTR=on";
						}
						if($print_utr =~ /y/i){
							$cmd .= " --print_utr=on";
						}
						
		#				$cmd .= " --AUGUSTUS_CONFIG_PATH=/usr/local/$augustus_dir/config --species=$spname";
						$cmd .= " --species=$spname";
						$cmd .= " --extrinsicCfgFile=$extrinsic_cfg";
						
						if($split_hint->{$sid} && -e $split_hint->{$sid}){
							$cmd .= " --hintsfile=$split_hint->{$sid}";
						}
						$cmd .= " $each_fasta > $each_gff";
						
						unless(-e $each_gff){
							open(my $sfh, ">", $each_sh);
							print $sfh $cmd;
							close $sfh;
							
							my $thr = threads->new(\&Batch_exe, $each_sh, $i);
							push(@{$thrs}, $thr);
						}
						else{
							print "! [$each_gff] already exists. skip partition [$i] ...\n";
						}
						
						push(@GFF, $each_gff);
					}
				}
			}
		}
		
		foreach my $thr (@{$thrs}){
			$thr->join();
		}
	}
	
	Combine_gff(\@GFF, $gff3, $gff3_ch);
}
else{
	print "! [$gff3] already exists. skip augustus...\n";
}

#add exon feature to gff------------------------------------------------//
my $gff3_clean = "augustus_clean.gff3";
my $gff3_clean_full_hint = "augustus_clean_fullhint.gff3";
my $gff3_clean_full_incomp = "augustus_clean_incompatiblehint.gff3";
my $gff3_clean_wo_hint = "augustus_clean_NOhint.gff3";

Clean_gff($gff3, $gff3_clean, $gff3_clean_full_hint, $gff3_clean_full_incomp, $gff3_clean_wo_hint, $split_fasta);

#gffread----------------------------------------------------------------//
my $exon_fasta0 = "augustus_exon.fasta";
my $cds_fasta0 = "augustus_cds.fasta";
my $protein_fasta0 = "augustus_protein.fasta";

if(-e $gff3_clean){
	print "\n! converting gff to sequence...\n";
	my $cmd = "$bin_gffread $gff3_clean -g $dbfasta -w $exon_fasta0 -x $cds_fasta0 -y $protein_fasta0";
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

END:{
	print "\n! End of script.\n\n";
}


################################################################################
#-------------------------------------------------------------------------------
sub Clean_gff{
my $gff3 = shift;
my $gff3_clean = shift;
my $gff3_clean_full_hint = shift;
my $gff3_clean_incomp_hint = shift;
my $gff3_clean_wo_hint = shift;
my $split_fasta = shift;

print "! analyzing gff...\n";
open(my $fh, "<", $gff3) or die;
my $tr2gene = {};		#hash of transcript ID that contains gene ID information
my $gene2tr = {};		#hash of gene ID that contains transcript ID information
my $hgene = {};			#gene feature
my $htranscript = {};	#transcript feature
my $hcds = {};			#cds feature
my $hintron = {};		#intron feature
my $h5utr = {};			#5'-utr feature
my $h3utr = {};			#3'-utr feature
my $hssite = {};		#transcription start site feature
my $hesite = {};		#transcription end site feature
my $hscodon = {};		#start codon feature
my $hecodon = {};		#stop codon feature
my $hstrand = {};		#hash of strand direction
my $tmpID;
my $tmp_line;
my $hnum_hint = {};
my $hstr_hint = {};
my $sw = 0;
my $cnt_strangesid = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line =~ /\#/){
		my @A = split(/\t/, $line);
		if(! $A[0] || ! $split_fasta->{$A[0]}){
			$cnt_strangesid++;
			next;
		}
		
		if($A[2] && $A[8]){
			if($A[2] eq 'gene'){
				my $gid = $A[8];
				$gid =~ s/ID\=//;			#gene ID like 'g1'
				$A[5] = ".";
				$A[7] = ".";
				
				unless($hgene->{$A[8]}){
					$hgene->{$gid} = \@A;
				}
				else{
					print "! gene feature appears to be duplicated for [$A[8]] | abort script...\n";
					die;
				}
			}
			elsif($A[2] eq 'transcript'){
				if($tmp_line){
					my @tmpL = split(/\n/, $tmp_line);
					foreach my $tl (@tmpL){
						if($tl =~ /hint groups fully obeyed/){
							my @vals = split(/\:/, $tl);
							$vals[1] =~ s/\s//g;
							
							unless($vals[1]){
								$hnum_hint->{$tmpID}{obey} = 0;
							}
							else{
								$hnum_hint->{$tmpID}{obey} = $vals[1];
							}
							
							if($vals[2]){
								$hstr_hint->{$tmpID}{obey} = $vals[2];
							}
						}
						elsif($tl =~ /incompatible hint groups/){
							my @vals = split(/\:/, $tl);
							$vals[1] =~ s/\s//g;
							
							unless($vals[1]){
								$hnum_hint->{$tmpID}{incomp} = 0;
							}
							else{
								$hnum_hint->{$tmpID}{incomp} = $vals[1];
							}
							
							if($vals[2]){
								$hstr_hint->{$tmpID}{incomp} = $vals[2];
							}
						}
					}
					
#					print "[$tID] [$hnum_hint->{$tID}]\n";
#					print "$tmp_line\n\n";
#					sleep(1);
					
					$tmp_line = "";
				}
				
				my @tmp = split(/\;/, $A[8]);
				$tmp[0] =~ s/ID\=//;		#transcript ID like 'g1.t1'
				$tmp[1] =~ s/Parent\=//;	#gene ID like 'g1'
				$tmpID = $tmp[0];
				$sw = 1;
				
				unless($htranscript->{$tmp[0]}){
					$tr2gene->{$tmp[0]} = $tmp[1];
					$gene2tr->{$tmp[1]} .= $tmp[0]."\n";
					
					$hstrand->{$tmp[0]} = $A[6];
					
					$A[5] = ".";
					$A[7] = ".";
					$htranscript->{$tmp[0]} = \@A;
				}
				else{
					print "! transcript feature appears to be duplicated for [$tmp[0]] | abort script...\n";
					die;
				}
			}
			elsif($A[2] eq 'transcription_start_site'){
				my @tmp = split(/\;/, $A[8]);
				$tmp[0] =~ s/Parent\=//;	#gene ID like 'g1'
				
				unless($hssite->{$tmp[0]}){
					$A[5] = ".";
					$A[7] = ".";
					$hssite->{$tmp[0]} = \@A;
				}
				else{
					print "! transcription_start_site feature appears to be duplicated for [$tmp[0]] | abort script...\n";
					die;
				}
			}
			elsif($A[2] eq 'transcription_end_site'){
				my @tmp = split(/\;/, $A[8]);
				$tmp[0] =~ s/Parent\=//;	#gene ID like 'g1'
				
				unless($hesite->{$tmp[0]}){
					$A[5] = ".";
					$A[7] = ".";
					$hesite->{$tmp[0]} = \@A;
				}
				else{
					print "! transcription_end_site feature appears to be duplicated for [$tmp[0]] | abort script...\n";
					die;
				}
			}
			elsif($A[2] eq 'start_codon'){
				my @tmp = split(/\;/, $A[8]);
				$tmp[0] =~ s/Parent\=//;	#gene ID like 'g1'
				
				unless($hscodon->{$tmp[0]}){
					$A[5] = ".";
					$hscodon->{$tmp[0]} = join("\t", @A)."\n";
				}
				else{
					print "! start_codon feature appears to be duplicated for [$tmp[0]] | abort script...\n";
					die;
				}
			}
			elsif($A[2] eq 'stop_codon'){
				my @tmp = split(/\;/, $A[8]);
				$tmp[0] =~ s/Parent\=//;	#gene ID like 'g1'
				
				unless($hecodon->{$tmp[0]}){
					$A[5] = ".";
					$hecodon->{$tmp[0]} = join("\t", @A)."\n";
				}
				else{
					print "! stop_codon feature appears to be duplicated for [$tmp[0]] | abort script...\n";
					die;
				}
			}
			elsif($A[2] eq 'five_prime_utr'){
				my @tmp = split(/\;/, $A[8]);
				$tmp[0] =~ s/Parent\=//;	#gene ID like 'g1'
				
				$A[5] = ".";
				$A[7] = ".";
				$h5utr->{$tmp[0]} .= join("\t", @A)."\n";
			}
			elsif($A[2] eq 'three_prime_utr'){
				my @tmp = split(/\;/, $A[8]);
				$tmp[0] =~ s/Parent\=//;	#gene ID like 'g1'
				
				$A[5] = ".";
				$A[7] = ".";
				$h3utr->{$tmp[0]} .= join("\t", @A)."\n";
			}
			elsif($A[2] eq 'intron'){
				my @tmp = split(/\;/, $A[8]);
				$tmp[0] =~ s/Parent\=//;	#gene ID like 'g1'
				
				$A[5] = ".";
				$A[7] = ".";
				$hintron->{$tmp[0]} .= join("\t", @A)."\n";
			}
			elsif($A[2] eq 'CDS'){
				my @tmp = split(/\;/, $A[8]);
				$tmp[0] =~ s/ID\=//;		#property information like 'g1.t1.cds'
				$tmp[1] =~ s/Parent\=//;	#transcript ID like 'g1.t1'
				
				$A[5] = ".";
				$hcds->{$tmp[1]} .= join("\t", @A)."\n";
			}
		}
	}
	else{
		if($line =~ /end gene/){
			$sw = 0;
		}
		
		if($sw eq '1'){
			if($line =~ /hint groups fully obeyed/){
				$tmp_line .= "\n".$line." :";
			}
			elsif($line =~ /incompatible hint groups/){
				$tmp_line .= "\n".$line." :";
			}
			elsif($line =~ /E:/){
				my @H = split(/\(/, $line);
				if($H[1]){
					$H[1] =~ s/\)//;
					$tmp_line .= $H[1];
				}
			}
			else{
				$tmp_line .= $line."\n";
			}
		}
	}
}
close $fh;

if($cnt_strangesid > 0){
	print " - [$cnt_strangesid] lines with strange seq ID... (skipped)\n";
}

if($tmp_line){
	my @tmpL = split(/\n/, $tmp_line);
	foreach my $tl (@tmpL){
		if($tl =~ /hint groups fully obeyed/){
			my @vals = split(/\:/, $tl);
			$vals[1] =~ s/\s//g;
			
			unless($vals[1]){
				$hnum_hint->{$tmpID}{obey} = 0;
			}
			else{
				$hnum_hint->{$tmpID}{obey} = $vals[1];
			}
			
			if($vals[2]){
				$hstr_hint->{$tmpID}{obey} = $vals[2];
			}
		}
		elsif($tl =~ /incompatible hint groups/){
			my @vals = split(/\:/, $tl);
			$vals[1] =~ s/\s//g;
			
			unless($vals[1]){
				$hnum_hint->{$tmpID}{incomp} = 0;
			}
			else{
				$hnum_hint->{$tmpID}{incomp} = $vals[1];
			}
			
			if($vals[2]){
				$hstr_hint->{$tmpID}{incomp} = $vals[2];
			}
		}
	}
}

my @tID = keys(%{$tr2gene});	#array of transcript ID
@tID = sort {$a cmp $b} @tID;

my $hmodtr = {};
my $hregion = {};
my $hint2tid = {};
my $gid2tid_with_hint = {};
foreach my $tid (@tID){
	my $strand = $hstrand->{$tid};
	my $gid = $tr2gene->{$tid};
	
	my @CDS = split(/\n/, $hcds->{$tid});
	my $AoCDS = [];
	my $numCDS = 0;
	foreach my $line (@CDS){
		my @A = split(/\t/, $line);
		push(@{$AoCDS}, \@A);
		$numCDS++;
	}
	
	my $Ao5 = [];
	my $num5 = 0;
	if($h5utr->{$tid}){
		my @U5 = split(/\n/, $h5utr->{$tid});
		foreach my $line (@U5){
			my @A = split(/\t/, $line);
			push(@{$Ao5}, \@A);
			$num5++;
		}
	}
	
	my $Ao3 = [];
	my $num3 = 0;
	if($h3utr->{$tid}){
		my @U3 = split(/\n/, $h3utr->{$tid});
		foreach my $line (@U3){
			my @A = split(/\t/, $line);
			push(@{$Ao3}, \@A);
			$num3++;
		}
	}
	
	@{$AoCDS} = sort {$a->[3] <=> $b->[3]} @{$AoCDS};
	@{$Ao5} = sort {$a->[3] <=> $b->[3]} @{$Ao5};
	@{$Ao3} = sort {$a->[3] <=> $b->[3]} @{$Ao3};
	
	my $exon;
	my $nutr5;
	my $nutr3;
	
#	print "[$tid] [$gid] [$strand]\n";
	
	if($strand eq '+'){
		my $cds0s = $AoCDS->[0][3];					#e.g. [701]		760			#first CDS
		my $cds0e = $AoCDS->[0][4];					#e.g. 701		[760]		#first CDS
		my $cds1s = $AoCDS->[$numCDS - 1][3];		#e.g. [23790]	23930		#last CDS
		my $cds1e = $AoCDS->[$numCDS - 1][4];		#e.g. 23790 	[23930]		#last CDS
		
		my $exon0s;		#pos0 of first exon that includes both 5'-UTR and first CDS
		my $exon0e;		#pos1 of first exon that includes both 5'-UTR and first CDS
		my $exon1s;		#pos0 of last exon that includes both 3'-UTR and last CDS
		my $exon1e;		#pos1 of last exon that includes both 3'-UTR and last CDS
		
		if($num5 > 0){
			foreach my $A (@{$Ao5}){
				if($A->[4] == ($cds0s - 1)){
					$exon0s = $A->[3];
					$exon0e = $cds0e;
#					$nutr5 = join("\t", @{$A})."\n";
#					last;
				}
				else{
					$A->[2] = "exon";
					$A->[8] = "ID\=".$tid.".exon\;Parent\=".$tid;
					$nutr5 .= join("\t", @{$A})."\n";
				}
				
				$hregion->{$gid} .= $A->[3]."\n";
			}
		}
		unless($exon0s || $exon0e){
			$exon0s = $cds0s;
			$exon0e = $cds0e;
		}
		
		if($num3 > 0){
			foreach my $A (@{$Ao3}){
				if($A->[3] == ($cds1e + 1)){
					$exon1s = $cds1s;
					$exon1e = $A->[4];
#					$nutr3 = join("\t", @{$A})."\n";
#					last;
				}
				else{
					$A->[2] = "exon";
					$A->[8] = "ID\=".$tid.".exon\;Parent\=".$tid;
					$nutr3 .= join("\t", @{$A})."\n";
				}
				
				$hregion->{$gid} .= $A->[4]."\n";
			}
		}
		unless($exon1s || $exon1e){
			$exon1s = $cds1s;
			$exon1e = $cds1e;
		}
		
		if($num5 == 0 && $num3 == 0){
			$hregion->{$gid} .= $exon0s."\n";
			$hregion->{$gid} .= $exon1e."\n";
		}
		
#		print "[$num5] [$num3] [$exon0s] [$exon0e] [$exon1s] [$exon1e]\n";
		
		for(my $i = 0; $i < $numCDS; $i++){
			if($i == 0 && ($numCDS - 1) == 0){
				$AoCDS->[$i][3] = $exon0s;
				$AoCDS->[$i][4] = $exon1e;
			}
			elsif($i == 0){
				$AoCDS->[$i][3] = $exon0s;
				$AoCDS->[$i][4] = $exon0e;
			}
			elsif($i == ($numCDS - 1)){
				$AoCDS->[$i][3] = $exon1s;
				$AoCDS->[$i][4] = $exon1e;
			}
			
			$AoCDS->[$i][2] = "exon";
			$AoCDS->[$i][5] = ".";
			$AoCDS->[$i][7] = ".";
			$AoCDS->[$i][8] =~ s/\.cds/\.exon/;
			
			my $tmp = $AoCDS->[$i];
			$exon .= join("\t", @{$tmp})."\n";
		}
	}
	elsif($strand eq '-'){
		my $cds1s = $AoCDS->[0][3];					#e.g. [31120]	31185		#last CDS
		my $cds1e = $AoCDS->[0][4];					#e.g. 31120		[31185]		#last CDS
		my $cds0s = $AoCDS->[$numCDS - 1][3];		#e.g. [34716]	34986		#first CDS
		my $cds0e = $AoCDS->[$numCDS - 1][4];		#e.g. 34716		[34986]		#first CDS
		
		my $exon0s;		#pos0 of first exon that includes both 5'-UTR and first CDS
		my $exon0e;		#pos1 of first exon that includes both 5'-UTR and first CDS
		my $exon1s;		#pos0 of last exon that includes both 3'-UTR and last CDS
		my $exon1e;		#pos1 of last exon that includes both 3'-UTR and last CDS
		
		if($num5 > 0){
			foreach my $A (@{$Ao5}){
				if($A->[3] == ($cds0e + 1)){
					$exon0s = $cds0s;
					$exon0e = $A->[4];
#					$nutr5 = join("\t", @{$A})."\n";
#					last;
				}
				else{
					$A->[2] = "exon";
					$A->[8] = "ID\=".$tid.".exon\;Parent\=".$tid;
					$nutr5 .= join("\t", @{$A})."\n";
				}
				
				$hregion->{$gid} .= $A->[4]."\n";
			}
		}
		unless($exon0s || $exon0e){
			$exon0s = $cds0s;
			$exon0e = $cds0e;
		}
		
		if($num3 > 0){
			foreach my $A (@{$Ao3}){
				if($A->[4] == ($cds1s - 1)){
					$exon1s = $A->[3];
					$exon1e = $cds1e;
#					$nutr3 = join("\t", @{$A})."\n";
#					last;
				}
				else{
					$A->[2] = "exon";
					$A->[8] = "ID\=".$tid.".exon\;Parent\=".$tid;
					$nutr3 .= join("\t", @{$A})."\n";
				}
				
				$hregion->{$gid} .= $A->[3]."\n";
			}
		}
		unless($exon1s || $exon1e){
			$exon1s = $cds1s;
			$exon1e = $cds1e;
		}
		
		if($num5 == 0 && $num3 == 0){
			$hregion->{$gid} .= $exon1s."\n";
			$hregion->{$gid} .= $exon0e."\n";
		}
		
		for(my $i = 0; $i < $numCDS; $i++){
			if($i == 0 && ($numCDS - 1) == 0){
				$AoCDS->[$i][3] = $exon1s;
				$AoCDS->[$i][4] = $exon0e;
			}
			elsif($i == 0){
				$AoCDS->[$i][3] = $exon1s;
				$AoCDS->[$i][4] = $exon1e;
			}
			elsif($i == ($numCDS - 1)){
				$AoCDS->[$i][3] = $exon0s;
				$AoCDS->[$i][4] = $exon0e;
			}
			
			$AoCDS->[$i][2] = "exon";
			$AoCDS->[$i][5] = ".";
			$AoCDS->[$i][7] = ".";
			$AoCDS->[$i][8] =~ s/\.cds/\.exon/;
			
			my $tmp = $AoCDS->[$i];
			$exon .= join("\t", @{$tmp})."\n";
		}
	}
	
	my @EXON = split(/\n/, $exon);
	my $num_exon = @EXON;
	
	my $modinfo;
	if($hscodon->{$tid}){
		$modinfo .= $hscodon->{$tid};
	}
	if($nutr5){
		$modinfo .= $nutr5;
	}
	if($exon){
		$modinfo .= $exon;
	}
	if($hcds->{$tid}){
		$modinfo .= $hcds->{$tid};
	}
#	if($hintron->{$tid}){
#		$modinfo .= $hintron->{$tid};
#	}
	if($hecodon->{$tid}){
		$modinfo .= $hecodon->{$tid};
	}
	if($nutr3){
		$modinfo .= $nutr3;
	}
	
	my @L = split(/\n/, $modinfo);
	my $AoA = [];
	foreach my $line (@L){
		my @A = split(/\t/, $line);
		
		unless($A[3]){
			print "! missing value in column 3 in modinfo for [$tid] | abort script\n";
			die;
		}
		
		push(@{$AoA}, \@A);
	}
	@{$AoA} = sort {$a->[3] <=> $b->[3]} @{$AoA};
	my $num_AoA = @{$AoA};
	
	$htranscript->{$tid}[3] = $AoA->[0][3];
	$htranscript->{$tid}[4] = $AoA->[$num_AoA - 1][4];
	
	my $tid_hnum_obey = 0;
	my $tid_hnum_incomp = 0;
	my $tid_hint_obey = "NA";
	my $tid_hint_incomp = "NA";
	
	if($hstr_hint->{$tid}{obey}){
		$tid_hnum_obey = $hnum_hint->{$tid}{obey};
	}
	if($hstr_hint->{$tid}{incomp}){
		$tid_hnum_incomp = $hnum_hint->{$tid}{incomp};
	}
	if($hstr_hint->{$tid}{obey}){
		$tid_hint_obey = $hstr_hint->{$tid}{obey};
	}
	if($hstr_hint->{$tid}{incomp}){
		$tid_hint_incomp = $hstr_hint->{$tid}{incomp};
	}
	
	my $Aot = $htranscript->{$tid};
	my $rev = join("\t", @{$Aot}).";num_hint_obeyed=".$tid_hnum_obey.";num_hint_incompatible=".$tid_hnum_incomp.";hint_obeyed=".$tid_hint_obey.";hint_incompatible=".$tid_hint_incomp."\n";
	
	foreach my $A (@{$AoA}){
		$rev .= join("\t", @{$A})."\n";
	}
	
	unless($hmodtr->{$tid}{gff}){
		$hmodtr->{$tid}{gff} = $rev;
		$hmodtr->{$tid}{num_obey} = $tid_hnum_obey;
		$hmodtr->{$tid}{num_incomp} = $tid_hnum_incomp;
		$hmodtr->{$tid}{hint_obey} = $tid_hint_obey;
		$hmodtr->{$tid}{hint_incomp} = $tid_hint_incomp;
		
		my @HO = split(/,/, $tid_hint_obey);
		my @HI = split(/,/, $tid_hint_incomp);
		
		if($tid_hnum_obey > 0){				#If tid has fully obey hint
			$gid2tid_with_hint->{full}{$gid} .= $tid."\n";
			
			foreach my $ho (@HO){
				unless($ho eq 'NA'){
					$hint2tid->{obey}{$ho} .= $tid."\n";
				}
			}
		}
		elsif($tid_hnum_incomp > 0){		#If tid does NOT have fully obey hint BUT incompatible hint
			$gid2tid_with_hint->{incomp}{$gid} .= $tid."\n";
			
			foreach my $hi (@HI){
				unless($hi eq 'NA'){
					$hint2tid->{incomp}{$hi} .= $tid."\n";
				}
			}
		}
	}
	else{
		print "! duplicated results for [$tid] | abort script...\n";
		die;
	}
}

my @gID = keys(%{$gene2tr});	#array of transcript ID
@gID = sort {$a cmp $b} @gID;

my $sortID = {};
my $num_gid = 0;
foreach my $gid (@gID){
	my $tmp = $gid;
	$tmp =~ s/g//i;				#e.g. 'g1' -> '1'
	$sortID->{$tmp} = $gid;
	$num_gid++;
}

my $r;
my $r_h;		#fully supported by hint
my $r_ih;		#incompatible hint
my $r_nh;		#no hint

my $summary_fullhint = "gid\ttid\t";
$summary_fullhint .= "MELO3C counter\t";
$summary_fullhint .= "num MELO3C fullhint\tnum other fullhint\tnum MELO3C incompatible\tnum other incompatible\t";
$summary_fullhint .= "MELO3C fullhint\tother fullhint\tMELO3C incompatible\tother incompatible\n";

my $summary_gidcounter = "gid\tMELO3C counter\tcounter\tnum MELO3C counter\tnum counter\n";

for(my $j = 1; $j <= $num_gid; $j++){
	if(! $sortID->{$j}){
		next;
	}
	
	my $gid = $sortID->{$j};
	if(! $hregion->{$gid}){
		next;
	}
	
	my @cand = split(/\n/, $hregion->{$gid});
	my $pmin;
	my $pmax;
	foreach my $val (@cand){
		unless($pmin){
			$pmin = $val;
		}
		elsif($pmin > $val){
			$pmin = $val;
		}
		unless($pmax){
			$pmax = $val;
		}
		elsif($pmax < $val){
			$pmax = $val;
		}
	}
	
	unless($pmax || $pmin){
		print "! missing value to determine genic region for [$gid] | abort script...\n";
		die;
	}
	
	$hgene->{$gid}[3] = $pmin;
	$hgene->{$gid}[4] = $pmax;
	
	my $tmp = $hgene->{$gid};
	my $each_r = join("\t", @{$tmp})."\n";
	
	my @eachtID = split(/\n/, $gene2tr->{$gid});
	@eachtID = sort {$a cmp $b} @eachtID;
	my $num_tID = @eachtID;
	
	my $tid_hnum_obey = 0;
	my $tid_hnum_incomp = 0;
	my @countersF;
	foreach my $tid (@eachtID){
		if($hmodtr->{$tid}{gff}){
			if($gid2tid_with_hint->{full}{$gid}){			#If any transcript variant (including both itself and other one) have fully obeyed hint...
				
				$each_r .= $hmodtr->{$tid}{gff};
				
				if($hnum_hint->{$tid}{obey}){
#					$each_r .= $hmodtr->{$tid}{gff};
					$tid_hnum_obey += $hnum_hint->{$tid}{obey};
					
					my $tmpstr = $hmodtr->{$tid}{hint_obey};
					$tmpstr =~ s/_/,/g;
					
					my @tmpH = split(/,/, $tmpstr);
					my @tmpFM;
					my @tmpFO;
					my $tmp_fullhint_MELO3C = "NA";
					my $tmp_fullhint_other = "NA";
					my $num_fullhint_MELO3C = 0;
					my $num_fullhint_other = 0;
					
					$tmpstr = "";
					$tmpstr = $hmodtr->{$tid}{hint_incomp};
					$tmpstr =~ s/_/,/g;
					my @tmpI = split(/,/, $tmpstr);
					my @tmpIM;
					my @tmpIO;
					my $tmp_incomp_MELO3C = "NA";
					my $tmp_incomp_other = "NA";
					my $num_incomp_MELO3C = 0;
					my $num_incomp_other = 0;
					
					foreach my $th (@tmpH){
						if($th =~ /\.\.\./){
							next;
						}
						elsif($th =~ /MELO3C/){
							push(@tmpFM, $th);
							$num_fullhint_MELO3C++;
						}
						else{
							push(@tmpFO, $th);
							$num_fullhint_other++;
						}
					}
					
					foreach my $th (@tmpI){
						if($th =~ /\.\.\./){
							next;
						}
						elsif($th =~ /MELO3C/){
							push(@tmpIM, $th);
							$num_incomp_MELO3C++;
						}
						else{
							push(@tmpIO, $th);
							$num_incomp_other++;
						}
					}
					
					if($num_fullhint_MELO3C > 0){
						$tmp_fullhint_MELO3C = join(",", @tmpFM);
					}
					if($num_fullhint_other > 0){
						$tmp_fullhint_other = join(",", @tmpFO);
					}
					if($num_incomp_MELO3C > 0){
						$tmp_incomp_MELO3C = join(",", @tmpIM);
					}
					if($num_incomp_other > 0){
						$tmp_incomp_other = join(",", @tmpIO);
					}
					
					my $MELO_counterID = "NA";
					if($num_fullhint_MELO3C > 0){
						$MELO_counterID = $tmp_fullhint_MELO3C;
						
						foreach my $mid (@tmpFM){
							push(@countersF, $mid);
						}
					}
#					elsif($num_incomp_MELO3C > 0){
#						$MELO_counterID = $tmp_incomp_MELO3C;
#						
#						foreach my $mid (@tmpIM){
#							push(@countersF, $mid);
#						}
#					}
					
					if($num_fullhint_other > 0){
						foreach my $mid (@tmpFO){
							push(@countersF, $mid);
						}
					}
#					elsif($num_incomp_other > 0){
#						foreach my $mid (@tmpIO){
#							push(@countersF, $mid);
#						}
#					}
					
					$summary_fullhint .= $gid."\t".$tid."\t";
					$summary_fullhint .= $MELO_counterID."\t";		#includes both case (full hint or incompatible hint is MELO3C gene)
					$summary_fullhint .= $num_fullhint_MELO3C."\t".$num_fullhint_other."\t";
					$summary_fullhint .= $num_incomp_MELO3C."\t".$num_incomp_other."\t";
					$summary_fullhint .= $tmp_fullhint_MELO3C."\t".$tmp_fullhint_other."\t";
					$summary_fullhint .= $tmp_incomp_MELO3C."\t".$tmp_incomp_other."\n";
				}
			}
			else{											#If any transcript variant (including both itself and other one) does NOT have fully obeyed hint...
				$each_r .= $hmodtr->{$tid}{gff};
				
				if($hnum_hint->{$tid}{incomp}){
					$tid_hnum_incomp += $hnum_hint->{$tid}{incomp};
				}
			}
		}
		else{
			print "! missing revised information for [$tid] | abort script\n";
			die;
		}
	}
	
	my $num_countersF = @countersF;
	if($num_countersF > 0){
		my $hmtmp_MELO = {};
		my $hmtmp = {};
		foreach my $mid (@countersF){
			my @mtmp = split(/\./, $mid);
			my $num_mtmp = @mtmp;
			
			my $nmid;
			if($num_mtmp >= 3){
				$nmid = $mtmp[0]."\.".$mtmp[1];
			}
			else{
				$nmid = $mtmp[0];
			}
			
			if($mid =~ /MELO3C/){
				$hmtmp_MELO->{$mid} = 1;
			}
			else{
				$hmtmp->{$mid} = 1;
			}
		}
		
		my @MGID = keys(%{$hmtmp_MELO});
		@MGID = sort {$a cmp $b} @MGID;
		my $num_MGID = @MGID;
		
		my @NGID = keys(%{$hmtmp});
		@NGID = sort {$a cmp $b} @NGID;
		my $num_NGID = @NGID;
		
		if($num_MGID > 0 && $num_NGID > 0){
			$summary_gidcounter .= $gid."\t".join(",", @MGID)."\t".join(",", @NGID)."\t".$num_MGID."\t".$num_NGID."\n";
		}
		elsif($num_MGID > 0){
			$summary_gidcounter .= $gid."\t".join(",", @MGID)."\tNA\t".$num_MGID."\t0\n";
		}
		elsif($num_NGID > 0){
			$summary_gidcounter .= $gid."\tNA\t".join(",", @NGID)."\t0\t".$num_NGID."\n";
		}
	}
#	else{
#		$summary_gidcounter .= $gid."\tNA\tNA\t0\t0\n";
#	}
	
	$r .= $each_r;
	
	if($tid_hnum_obey > 0){
		$r_h .= $each_r;
	}
	elsif($tid_hnum_incomp > 0){
		$r_ih .= $each_r;
	}
	else{
		$r_nh .= $each_r;
	}
}

if($r){
	$r = "##gff-version 3\n".$r;
	open(my $rfh, ">", $gff3_clean);
	print $rfh $r;
	close $rfh;
	print "! output [$gff3_clean]\n";
}

my $disable = 1;
if($disable eq '0'){
	if($r_h){
		$r_h = "##gff-version 3\n".$r_h;
		open(my $rfh, ">", $gff3_clean_full_hint);
		print $rfh $r_h;
		close $rfh;
		print "! output [$gff3_clean_full_hint]\n";
	}
	if($r_ih){
		$r_ih = "##gff-version 3\n".$r_ih;
		open(my $rfh, ">", $gff3_clean_incomp_hint);
		print $rfh $r_ih;
		close $rfh;
		print "! output [$gff3_clean_incomp_hint]\n";
	}
	if($r_nh){
		$r_nh = "##gff-version 3\n".$r_nh;
		open(my $rfh, ">", $gff3_clean_wo_hint);
		print $rfh $r_nh;
		close $rfh;
		print "! output [$gff3_clean_wo_hint]\n";
	}

	if($summary_fullhint){
		open(my $rfh, ">", "list_tid_fullhint.tsv");
		print $rfh $summary_fullhint;
		close $rfh;
		print "! output [list_tid_fullhint.tsv]\n";
	}

	if($summary_gidcounter){
		open(my $rfh, ">", "list_gid_fullhint.tsv");
		print $rfh $summary_gidcounter;
		close $rfh;
		print "! output [list_gid_fullhint.tsv]\n";
	}
}

}


#-------------------------------------------------------------------------------
sub Combine_gff{
my $files = shift;
my $gff3 = shift;
my $gff3_ch = shift;

my $r;
my $ro;
my $gnum = 1;
foreach my $file (@{$files}){
	open(my $fh, "<", $file) or die;
	my @L;
	my $h = {};
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		unless($line =~ /\#/){
			my $gid;
			my @A = split(/\t/, $line);
			if($A[2] && $A[8]){
				if($A[2] eq 'gene'){
					$A[8] =~ s/ID\=//;
					$gid = $A[8];
					
					my $ngid = "g".$gnum;
					$h->{$gid} = $ngid;
					$gnum++;
				}
			}
		}
		
		push(@L, $line);
	}
	close $fh;
	
	foreach my $line (@L){
		my @A = split(/\t/, $line);
		
		my $gid;
		if($A[2] && $A[8]){
			my @T = split(/\;/, $A[8]);
			if($A[2] eq 'gene'){
				$gid = $T[0];
				$gid =~ s/ID\=//;
			}
			elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
				$gid = $T[1];
				$gid =~ s/Parent\=//;
			}
			elsif($A[2] eq 'transcription_start_site' || $A[2] eq 'start_codon' || $A[2] eq 'stop_codon' || $A[2] eq 'transcription_end_site'){
				$gid = $T[0];
				$gid =~ s/Parent\=//;
			}
			elsif($A[2] eq 'exon' || $A[2] eq 'intron' || $A[2] eq 'five_prime_utr' || $A[2] eq 'three_prime_utr'){
				$gid = $T[0];
				$gid =~ s/Parent\=//;
			}
			elsif($A[2] eq 'CDS'){
				$gid = $T[1];
				$gid =~ s/Parent\=//;
			}
		}
		else{
			if($line =~ /start gene /){
				$gid = $line;
				$gid =~ s/\# start gene //;
			}
			elsif($line =~ /end gene /){
				$gid = $line;
				$gid =~ s/\# end gene //;
			}
		}
		
		if($gid && $gid =~ /\.t/){
			my $p = index($gid, "\.t");
			$gid = substr($gid, 0, $p);
		}
		
		if($gid){
			my $ngid = $h->{$gid};
			$line =~ s/$gid/$ngid/g;
			
			unless($A[0] =~ /Chr/i || $A[0] =~ /Ch/i){
				$ro .= $line."\n";
			}
			$r .= $line."\n";
		}
		else{
			$r .= $line."\n";
		}
	}
}

if($r){
	$r = "##gff-version 3\n".$r;
	
	open(my $rfh, ">", $gff3);
	print $rfh $r;
	close $rfh;
	print "! output [$gff3]\n";
}
if($ro){
	$ro = "##gff-version 3\n".$ro;
	
	open(my $rfh, ">", $gff3_ch);
	print $rfh $ro;
	close $rfh;
	print "! output [$gff3_ch]\n";
}

}


#-------------------------------------------------------------------------------
sub Batch_exe{
my $file = shift;
my $num = shift;

print " thread [$num] : starting ...\n";
system("bash $file");
print "! thread [$num] completed.\n";

}


#-------------------------------------------------------------------------------
sub Split_hint_byChr{
my $file = shift;
my $tmpdir = shift;

my $f = {};
if($file && $file ne 'null' && -e $file){
	open(my $fh, "<", $file) or die;
	my $hash = {};
	my $cnt = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		my @A = split(/\t/, $line);
		$hash->{$A[0]} .= $line."\n";
	}
	close $fh;

	my @CHs = keys(%{$hash});

	foreach my $ch (@CHs){
		my $each_hint = "./".$tmpdir."/split_hint_".$ch.".gff";
		
		if($hash->{$ch}){
			open(my $rfh, ">", $each_hint);
			print $rfh $hash->{$ch};
			close $rfh;
			$f->{$ch} = $each_hint;
		}
	}
	$f->{status} = "true";
}
else{
	$f->{status} = "false";
}

return $f;
}


#-------------------------------------------------------------------------------
sub Split_genome_byChr{
my $fasta = shift;
my $tmpdir = shift;

open(my $fh, "<", $fasta) or die;
my $hash = {};
my $ID;
my $seq;
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		if($ID && $seq){
			$hash->{$ID} = ">".$ID."\n".$seq."\n";
#			print " [$cnt] $ID\n";
			$cnt++;
		}
		
		$ID = $line;
		$ID =~ s/\>//;
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
		$seq = "";
	}
	else{
		if($ID){
			$seq .= $line;
		}
	}
}
close $fh;

if($ID && $seq){
	$hash->{$ID} = ">".$ID."\n".$seq."\n";
#	print " [$cnt] $ID\n";
	$cnt++;
}

my @CHs = keys(%{$hash});
@CHs = sort {$a cmp $b} @CHs;
my $numCH = @CHs;

my $f = {};
foreach my $ch (@CHs){
	my $each_fasta = "./".$tmpdir."/split_seq_".$ch.".fasta";
	
	if($hash->{$ch}){
		open(my $rfh, ">", $each_fasta);
		print $rfh $hash->{$ch};
		close $rfh;
		$f->{$ch} = $each_fasta;
	}
}

return $f;
}


#-----------------------------------------------------------------------------
sub SAM2BAM_nopicard{
my $sample = shift;
my $str = shift;
my $core = shift;
my $i = shift;

if($str){
	$sample .= $str;
}
print "[$sample]\n";

if(-e "$sample.sam"){
	unless(-e "$sample.sorted.bam"){
		unless(-e "$sample.bam"){
			print "! [samtools view -bS -1 $sample.sam > $sample.bam -@ $core]\n";
			system("samtools view -bS -1 $sample.sam > $sample.bam -@ $core");
		}
		else{
			print "! [$sample.bam] already exists.\n";
		}
		
		print "! [samtools sort -T $sample -@ $core -m 4G -o $sample.sorted.bam $sample.bam]\n";
		system("samtools sort -T $sample -@ $core -m 4G -o $sample.sorted.bam $sample.bam");

		print "index by samtools [$sample.sorted.bam] ...\n";
		system("samtools index $sample.sorted.bam");
		print "index [$sample.sorted.bam] completed.\n";
#		system("rm $sample.sam");
	}
	else{
		print "! [$sample.sorted.bam] already exists.\n";
	}
}
else{
	print "! [$sample.sam] is absent.\n";
}

}


#-----------------------------------------------------------------------------
sub SAMpurse{
my $file = shift;
my $mismatch_th = shift;

my $tmp = $file.".tmp";
print "! pursing [$file]...\n";
open(my $fh, "<", $file);
my $rec;
my $cnt = 0;
my $mis = 0;
my $mapped = {};
my $unmapped = {};
my $nrID = {};
my $seqlen = 0;
my $seg = 1000000;
my $add = $seg;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	my @A = split(/\t/, $line);
	my $numA = @A;
	
	if($numA < 8){
		$rec .= $line."\n";
	}
	elsif($A[9] && $A[9] ne '*'){
		if($A[1] eq '4'){
			$unmapped->{$A[0]} = $A[9];
		}
		elsif($A[1] eq '0' || $A[1] eq '16'){		#only primary aligned read
			my $tag;
			foreach my $val (@A){
				if($val =~ /NM:i:/){
					$tag = $val;
					last;
				}
			}
			
			unless($tag){
				print "! error : missing NM:i tag in [$line]. abort script.\n";
				die;
			}
			else{
				$tag =~ s/NM:i://;
			}
			
			if($tag <= $mismatch_th){
				$rec .= $line."\n";
				$seqlen += length($A[9]);
				$mapped->{$A[0]} += 1;
			}
			else{
				$unmapped->{$A[0]} = $A[9];
			}
		}
		$nrID->{$A[0]} = 1;
		$cnt++;
	}
	else{
		$mis++;
	}
	
	if($cnt == $seg){
		open(my $rfh, ">>", $tmp);
		print $rfh $rec;
		close $rfh;
		print "[$cnt]\n";
		
		$rec = "";
		$seg += $add;
	}
}
close $fh;

if($rec){
	open(my $rfh, ">>", $tmp);
	print $rfh $rec;
	close $rfh;
	print "! total [$cnt] lines filtered, [$mis] do not contain seq info\n";
}

system("rm $file");
system("mv $tmp $file");

my @nrid = keys(%{$nrID});
my @mid = keys(%{$mapped});
my @uid = keys(%{$unmapped});

my $cnt_unique = 0;
my $cnt_multi = 0;
my $cnt_unmapped = @uid;
foreach my $id (@mid){
#	if($mapped->{$id} > 1){
#		$cnt_multi++;
#	}
#	else{
#		$cnt_unique++;
#	}
	$cnt_unique++;
}

@uid = sort {$a cmp $b} @uid;
my $unmapped_fasta;
my $unmapped_list;
foreach my $id (@uid){
	$id =~ s/\@//;
	$unmapped_fasta .= ">".$id."\n".$unmapped->{$id}."\n";
	$unmapped_list .= $id."\n";
}

my $prefix = $file;
$prefix =~ s/\.sam//;
my $ufile0 = $prefix.".fasta";
my $ufile1 = $prefix.".csv";

#if($unmapped_fasta){
#	open(my $rfh, ">", $ufile0);
#	print $rfh $unmapped_fasta;
#	close $rfh;
#}

#if($unmapped_list){
#	open(my $rfh, ">", $ufile1);
#	print $rfh $unmapped_list;
#	close $rfh;
#}

my $total = @nrid;
my $unique_pcnt = sprintf("%.1f", $cnt_unique / $total * 100);
my $multi_pcnt = sprintf("%.1f", $cnt_multi / $total * 100);
my $unmapped_pcnt = sprintf("%.1f", $cnt_unmapped / $total * 100);
$seqlen = sprintf("%.0f", $seqlen / 1000000);

print "! total read      = [$total]\n";
print "! aligned         = [$cnt_unique ($unique_pcnt \%)]\n";
#print "! aligned 1 time  = [$cnt_unique ($unique_pcnt \%)]\n";
#print "! aligned >1 time = [$cnt_multi ($multi_pcnt \%)]\n";
print "! unmapped        = [$cnt_unmapped ($unmapped_pcnt \%)]\n";
print "! total length    = [$seqlen] Mb\n";
#print "! not aligned     = [$nXM ($nXM_pcnt \%)]\n";
print "\n";

}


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
sub Combine_psl{
my $psl = shift;
my $file = shift;
my $p = shift;

open(my $fh, "<", $file);
my $r;
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($cnt >= 5){
		$r .= $line."\n";
	}
	$cnt++;
}
close $fh;

if($p == 0){
	open(my $rfh, ">", $psl);
	print $rfh $r;
	close $rfh;
}
else{
	open(my $rfh, ">>", $psl);
	print $rfh $r;
	close $rfh;
}

}


#-------------------------------------------------------------------------------
sub Bash_exe{
my $sh_file = shift;
my $num = shift;

system("bash $sh_file\n");
print "! thread [$num] completed.\n";

return $num;
}


#-------------------------------------------------------------------------------
sub Split_query{
my $query = shift;
my $core = shift;
my $qstr = shift;

print "\nreading [$query]...\n";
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
print "splitting query sequence into [$core] files...\n";
print "each file will contain [$d] sequences...\n";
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
sub Search_cfg{
my $path = shift;
my $kw = shift;

my $tmp = "tmp_Augustus_EST.info";
system("find $path > $tmp");

my @P = split(/\//, $path);
my $numP = @P;

open(my $fh, "<", $tmp);
my @R;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	my @A = split(/\//, $line);
	my $numA = @A;
	if(($numP + 1) == $numA && $A[$numA - 1] =~ /$kw/i){
		push(@R, $line);
	}
}
close $fh;

system("rm $tmp");

return \@R;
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

print "! output [$file]\n";

}


#----------------------------------------------------------
sub Generate_config{
my $dbname = shift;
my $MIN_PERCENT_ALIGNED = shift;
my $MIN_AVG_PER_ID = shift;


my $str =<<"EOS";
DATABASE=$dbname
validate_alignments_in_db.dbi:--MIN_PERCENT_ALIGNED=$MIN_PERCENT_ALIGNED
validate_alignments_in_db.dbi:--MIN_AVG_PER_ID=$MIN_AVG_PER_ID
subcluster_builder.dbi:-m=50

EOS

return $str;
}


#----------------------------------------------------------
sub Generate_IDlist{
my $file = shift;

print "reading [$file]...\n";
open(my $fh, "<", $file) or die;
my $IDstr;
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ />/){
		$line =~ s/>//;
		$IDstr .= $line."\n";
		
		$cnt++;
	}
}
close $fh;

print "! [$cnt] sequence\n";

return $IDstr;
}


#----------------------------------------------------------
sub File_select{
my $keyword = shift;
my $str = shift;
my $akw = shift;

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
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/ || $file =~ /\.fastq/){
			if($akw){
				unless($file =~ /$akw/i){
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
sub File_select_h{
my $keyword = shift;
my $str = shift;
my $akw = shift;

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
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/ || $file =~ /\.fastq/){
			if($akw){
				unless($file =~ /$akw/i){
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
	print "Select $str (can be absent): ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}

my $tmp = $q1."t";
if($tmp eq 't'){
	print "[null]\n";
	$q1 = "-";
	return $q1;
}
elsif($files2[$q1] && -e $files2[$q1]){
	print "[$files2[$q1]]\n";
}
else{
	print "[null]\n";
	$q1 = "-";
	return $q1;
}

return $files2[$q1];
}


