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
$version .= "RNAscan2gff_plant.pl version 1.01\n";
$version .= "last update: [2019\/2\/6]\n";
$version .= "copyright: Ryoichi Yano\n";

#-------------------------------------------------------------------------------

my $bin_cmscan = shift;
my $bin_tRNAscan = shift;
my $genome = shift;
my $rfile3 = shift;
my $core = shift;
my $cmdb_dir = shift;
my $nohup = "pipe";

my $script_path = $FindBin::Bin;

my $err = 0;
if(! $bin_cmscan){
	print "! missing cmscan...\n";
	$err++;
}
if(! $bin_tRNAscan){
	print "! missing tRNAscan-SE...\n";
	$err++;
}
if(! $genome || ! -e $genome){
	print "! missing genome fasta...\n";
	$err++;
}
if(! $cmdb_dir || ! -d $cmdb_dir){
	print "! missing RfamDB directory...\n";
	$err++;
}
if($err > 0){
	goto END;
}

if(! $core || $core =~ /\D/ || $core > 32){
	$core = 32;
}
if(! $rfile3){
	$rfile3 = "smallRNA.gff";
}


$bin_cmscan = Personal_annotg::Comma2space($bin_cmscan);
my @BIN = split(/--bind/, $bin_cmscan);
$bin_cmscan = $BIN[0]."--bind".$BIN[1];
print "! cmscan -> [$bin_cmscan]\n";

$bin_tRNAscan = Personal_annotg::Comma2space($bin_tRNAscan);

my $th = 1e-3;

my $cmdb = "$cmdb_dir/Rfam.cm";
my $cmdb_i0 = "$cmdb.i1f";
my $cmdb_i1 = "$cmdb.i1i";
my $cmdb_i2 = "$cmdb.i1m";
my $cmdb_i3 = "$cmdb.i1p";
unless(-e $cmdb){
	print "! missing [$cmdb], this is essential to execute cmscan\n";
	goto END;
}

my $analysis_log = "";
$analysis_log .= "\n------------------------------------------------------------------------------------\n";
$analysis_log .= "genome fasta      [$genome]\n";
$analysis_log .= "CPU thread        [$core]\n";
$analysis_log .= "------------------------------------------------------------------------------------\n";

print $analysis_log;

if($err == 0){
	my $prefix_g = $genome;
	if($prefix_g =~ /\.fasta/){
		$prefix_g =~ s/\.fasta//;
	}
	elsif($prefix_g =~ /\.fa/){
		$prefix_g =~ s/\.fa//;
	}
	
	#---------------------------------------------------------------------------//
#	unless(-e $cmdb_i0 && -e $cmdb_i1 && -e $cmdb_i2 && -e $cmdb_i3){
#		my $cmd = "cmpress $cmdb";
#		print "\n! cmd=[$cmd]\n";
#		system("$cmd");
#	}
	
	my $tmpdir = "_tmp";
	unless(-e $tmpdir){
		system("mkdir $tmpdir");
	}
	
	#--------------------------------------------//
	print "\n! Splitting fasta into each sequence...\n";
	my $f = Split_genome_byChr($genome, $tmpdir);
	my @Chr = keys(%{$f});
	@Chr = sort {$a cmp $b} @Chr;
	my $numC = @Chr;
	print "! [$numC] sequence\n";
	
	my $mode = "both";
	my $rfile1 = "cmscan_".$prefix_g.".gff3";
	my $rfile2 = "tRNAscan_".$prefix_g.".gff3";
	my $gid_list;
	my $stats_hash = {};
	
	#--------------------------------------------//
	if($mode eq 'both' || $mode eq 'cmscan'){
		print "\n! starting cmscan...\n";
		my $d = int($numC / $core) + 1;
		my $R = {};
		for(my $i = 0; $i < $d; $i++){
			my $p0 = $i * $core;
			my $p1 = ($i + 1) * $core;
			
			my $thrs = [];
			for(my $j = $p0; $j < $p1; $j++){
				if($Chr[$j]){
					my $fasta = $f->{$Chr[$j]}{seq};
					my $type = $f->{$Chr[$j]}{type};
					my $each_result = "./".$tmpdir."/result-".$Chr[$j].".txt";
					
					unless(-e $each_result){
						my $cmd = "$bin_cmscan --cpu 1 -o $each_result $cmdb $fasta";
						my $sh = "./".$tmpdir."/cmd-".$Chr[$j].".sh";
						SAVE($sh, $cmd, 1);
						
						my $thr = threads->new(\&Batch_exe, $sh, $j);
						push(@{$thrs}, $thr);
					}
					else{
						print "! [$each_result] already exists, skip scan...\n";
					}
					
					$R->{$Chr[$j]} = $each_result;
				}
			}
			
			foreach my $thr (@{$thrs}){
				$thr->join();
			}
		}
		
		print "\n! collecting gabbage...\n";
		my $trna_gff;
		my $gnum = 0;
		my $nrg = {};
		my $nrt = {};
		for(my $i = 0; $i < $numC; $i++){
			if($Chr[$i] =~ /mitochondria/i || $Chr[$i] =~ /chloroplast/i){
				next;
			}
			
			my $rh = Convert2gff_cmscan($R->{$Chr[$i]}, $gnum, $th, $nrg, $nrt, $Chr[$i], $stats_hash);
			
			if($rh->{rgff}){
				$trna_gff .= $rh->{rgff};
				$gid_list .= $rh->{gid_list};
			}
			$gnum = $rh->{gnum};
			$nrg = $rh->{nrg};
			$nrt = $rh->{nrt};
			$stats_hash = $rh->{stats};
		}
		
		my @NRG = keys(%{$nrg});
		my @NRT = keys(%{$nrt});
		@NRG = sort {$a cmp $b} @NRG;
		@NRT = sort {$a cmp $b} @NRT;
		my $nrg_str = join("\n", @NRG);
		my $nrt_str = join("\n", @NRT);
		my $num_nrg = @NRG;
		my $num_nrt = @NRT;
		
		print "! [$gnum] RNA annotations\n";
		print "! [$num_nrg] groups\n";
		print "! [$num_nrt] features\n";
		
		my $nrg_file = "nr_string_group.txt";
		my $nrt_file = "nr_string_feature.txt";
		SAVE($nrg_file, $nrg_str);
		SAVE($nrt_file, $nrt_str);
		
		SAVE($rfile1, $trna_gff, 2);
	}
	
	#--------------------------------------------//
	if($mode eq 'both' || $mode eq 'tRNAscan'){
		print "\n! starting tRNAscan...\n";
		my $d = int($numC / $core) + 1;
		my $R = {};
		for(my $i = 0; $i < $d; $i++){
			my $p0 = $i * $core;
			my $p1 = ($i + 1) * $core;
			
			my $thrs = [];
			for(my $j = $p0; $j < $p1; $j++){
				if($Chr[$j]){
					my $fasta = $f->{$Chr[$j]}{seq};
					my $type = $f->{$Chr[$j]}{type};
					my $each_result = "./".$tmpdir."/result_tRNA-".$Chr[$j].".txt";
					
					unless(-e $each_result){
						my $cmd;
						if($type eq 'nuc'){
							$cmd = "$bin_tRNAscan -q -E $fasta -o $each_result";
						}
						elsif($type eq 'org'){
							$cmd = "$bin_tRNAscan -q -O $fasta -o $each_result";
						}
						
						my $sh = "./".$tmpdir."/cmd_tRNA-".$Chr[$j].".sh";
						SAVE($sh, $cmd, 1);
						
						my $thr = threads->new(\&Batch_exe, $sh, $j);
						push(@{$thrs}, $thr);
					}
					else{
						print "! [$each_result] already exists, skip scan...\n";
					}
					
					$R->{$Chr[$j]} = $each_result;
				}
			}
			
			foreach my $thr (@{$thrs}){
				$thr->join();
			}
		}
		
		my $trna_gff;
		my $gnum = 0;
		for(my $i = 0; $i < $numC; $i++){
			if($Chr[$i] =~ /mitochondria/i || $Chr[$i] =~ /chloroplast/i){
				next;
			}
			
			my $rh = Convert2gff_tRNA($R->{$Chr[$i]}, $gnum, $stats_hash);
			
			if($rh->{rgff}){
				$trna_gff .= $rh->{rgff};
				$gid_list .= $rh->{gid_list};
			}
			$gnum = $rh->{gnum};
			$stats_hash = $rh->{stats};
		}
		
		SAVE($rfile2, $trna_gff, 2);
	}
	
	my @TYPE = keys(%{$stats_hash});
	@TYPE = sort {$a cmp $b} @TYPE;
	my $stats;
	foreach my $type (@TYPE){
		$stats .= $type."\t".$stats_hash->{$type}."\n";
	}
	
#	SAVE("list_ID.tsv", $gid_list, 2);
	SAVE("stats_ncRNA_type.tsv", $stats, 2);
	
	#--------------------------------------------//
	if(-e $rfile1 && -e $rfile2){
		print "\n";
		my $cmb;
		$cmb .= Read_data($rfile1);
		$cmb .= Read_data($rfile2);
		my $rh = Sort_gff($cmb);
		
		my $rfile4 = "list_ID.tsv";
		SAVE($rfile3, $rh->{nline}, 2);
		SAVE($rfile4, $rh->{gid_list}, 2);
	}
	
	if(-d $tmpdir){
		system("rm -R $tmpdir");
	}
}

END:{
	print "\n! End of script.\n\n";
}


################################################################################
#-------------------------------------------------------------------------------
sub Sort_gff{
my $lines = shift;

my @L = split(/\n/, $lines);
my $AoV = [];
foreach my $l (@L){
	my @A = split(/\t/, $l);
	my @tag = split(/\;/, $A[8]);
	my $gid = "-";
	my $note = "-";
	my $method = "-";
	foreach my $val (@tag){
		if($val =~ /ID\=/){
			$val =~ s/ID\=//;
			$gid = $val;
		}
		elsif($val =~ /Method\=/){
			$val =~ s/Method\=//;
			$method = $val;
		}
		elsif($val =~ /Note\=/){
			$val =~ s/Note\=//;
			$note = $val;
		}
	}
	
	my $sn = 100;
	if($A[0] =~ /chr/i){
		$sn = 1;
	}
	elsif($A[0] =~ /unanchored/i){
		$sn = 2;
	}
	elsif($A[0] =~ /mitochondria/i){
		$sn = 3;
	}
	elsif($A[0] =~ /chloroplast/i){
		$sn = 4;
	}
	
	my $list = $gid."\t".$method."\t".$note."\t".$A[0]."\t".$A[3]."\t".$A[4];
	
	my @V;
	push(@V, $sn);
	push(@V, $A[0]);
	push(@V, $A[3]);
	push(@V, $l);
	push(@V, $list);
	push(@{$AoV}, \@V);
}

@{$AoV} = sort {$a->[2] <=> $b->[2]} @{$AoV};
@{$AoV} = sort {$a->[1] cmp $b->[1]} @{$AoV};
@{$AoV} = sort {$a->[0] <=> $b->[0]} @{$AoV};

my $nline;
my $gid_list;
foreach my $V (@{$AoV}){
	$nline .= $V->[3]."\n";
	$gid_list .= $V->[4]."\n";
}

my $rh = {};
$rh->{nline} = $nline;
$rh->{gid_list} = $gid_list;

return $rh;
}


#-------------------------------------------------------------------------------
sub Read_data{
my $file = shift;

print "! reading [$file]...\n";
open(my $fh, "<", $file) or die;
my $r;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$r .= $line."\n";
}
close $fh;

return $r;
}


#-------------------------------------------------------------------------------
sub Convert2gff_tRNA{
my $file = shift;
my $gnum = shift;
my $stats_hash = shift;

open(my $fh, "<", $file) or die;
my $r;
my $list;
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$cnt++;
	
	if($cnt <= 3){
		next;
	}
	
	my @A = split(/\t/, $line);
	foreach my $val (@A){
		$val =~ s/\s//g;
	}
	
#	foreach my $val (@A){
#		$val =~ s/\s//g;
#		print "[$val]\t";
#	}
#	print "\n";
#	sleep(1);
	
	unless($A[6] == 0){
		next;
	}
	elsif($A[9]){
		next;
	}
	
	$gnum++;
	my $gid = "tRNAscan".$gnum;
	my $tid = "tRNAscan".$gnum.".t1";
	my $feature = "tRNA-".$A[4];
	
	$list .= $gid."\ttRNAscan\t".$feature."\n";
	my $type = "tRNA";
	$stats_hash->{$type} += 1;
	
	if($A[2] < $A[3]){
		#in case of attaching 'gene' tag in GFF3
		$r .= $A[0]."\ttRNAscan\tgene\t".$A[2]."\t".$A[3]."\t.\t+\t.\tID\=".$gid."\;Method\=cmscan\n";
		$r .= $A[0]."\ttRNAscan\ttRNA\t".$A[2]."\t".$A[3]."\t.\t+\t.\tID\=".$tid."\;Parent\=".$gid."\;Note\=tRNA-".$A[4]."\n";
		
		#without attaching 'gene' tag in GFF3
#		$r .= $A[0]."\ttRNAscan\ttRNA\t".$A[2]."\t".$A[3]."\t.\t+\t.\tID\=".$gid."\;Method\=tRNAscan;Note\=".$feature."\n";
	}
	else{
		#in case of attaching 'gene' tag in GFF3
		$r .= $A[0]."\ttRNAscan\tgene\t".$A[3]."\t".$A[2]."\t.\t-\t.\tID\=".$gid."\;Method\=cmscan\n";
		$r .= $A[0]."\ttRNAscan\ttRNA\t".$A[3]."\t".$A[2]."\t.\t-\t.\tID\=".$tid."\;Parent\=".$gid."\;Note\=tRNA-".$A[4]."\n";
		
		#without attaching 'gene' tag in GFF3
#		$r .= $A[0]."\ttRNAscan\ttRNA\t".$A[3]."\t".$A[2]."\t.\t-\t.\tID\=".$gid."\;Method\=tRNAscan;Note\=".$feature."\n";
	}
}
close $fh;

my $rh = {};
$rh->{gnum} = $gnum;
$rh->{rgff} = $r;
$rh->{gid_list} = $list;
$rh->{stats} = $stats_hash;

return $rh;
}


#-------------------------------------------------------------------------------
sub Convert2gff_cmscan{
my $file = shift;
my $gnum = shift;
my $th = shift;
my $nrg = shift;
my $nrt = shift;
my $Chr = shift;
my $stats_hash = shift;

open(my $fh, "<", $file) or die;
my $r;
my $list;
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$cnt++;
	
	unless($line =~ /\?/ || $line =~ /\!/){
		next;
	}
	
	my @A = split(/\s/, $line);
	my @V;
	foreach my $val (@A){
		$val =~ s/\s//g;
		
		my $tmpval = $val."t";
		if($tmpval ne 't'){
			push(@V, $val);
		}
	}
	
	my $feature;
	my $numV = @V;
	if($numV < 12){
		next;
	}
	elsif($numV > 12){
		my @F;
		for(my $i = 12; $i < $numV; $i++){
			push(@F, $V[$i]);
		}
		$feature = join("_", @F);
	}
	
	unless($feature){
		next;
	}
	elsif($V[2] >= $th || $V[5] eq 'cm' || $V[5] =~ /5S_rRNA/i || $V[5] =~ /archaea/i || $V[5] =~ /bacteria/i || $V[5] =~ /Metazoa/i || $V[5] =~ /Protozoa/i || $V[5] =~ /microsporidia/i || $V[5] =~ /tRNA/i || $V[5] =~ /Intron/i || $V[5] =~ /IsrR/i || $V[5] =~ /RNase/i || $V[5] =~ /TPP/ || $V[12] eq '..'){
		next;
	}
#	elsif($V[5] =~ /5S_rRNA/){
#		print "$line\n";
#		sleep(1);
#	}
#	print "[$V[2]] [$V[3]] [$V[5]] [$V[6]] [$V[7]] [$V[8]] [$V[10]] [$feature]\n";
#	sleep(1);
	
	$nrg->{$V[5]} = 1;
	$nrt->{$feature} = 1;
	
	my $type = "other";
	if($feature =~ /Small_nucleolar_RNA/i || $feature =~ /SnoRNA/i){
		$type = "snoRNA";
	}
	elsif($feature =~ /ribosomal_RNA/i){
		$type = "rRNA";
	}
	elsif($feature =~ /signal_recognition_particle_RNA/i){
		$type = "SRP_RNA";
	}
	elsif($feature =~ /spliceosomal_RNA/i){
		$type = "snRNA";
	}
	elsif($feature =~ /microRNA/i){
		$type = "microRNA";
	}
	
	$gnum++;
	my $gid = "cmscan".$gnum;
	my $tid = "cmscan".$gnum.".t1";
	
	$list .= $gid."\tcmscan\t".$feature."\n";
	$stats_hash->{$type} += 1;
	
	unless($type eq 'other'){
		if($V[6] < $V[7]){
			#in case of attaching 'gene' tag in GFF3
			$r .= $Chr."\tcmscan\tgene\t".$V[6]."\t".$V[7]."\t.\t".$V[8]."\t.\tID\=".$gid."\;Method\=cmscan\n";
			$r .= $Chr."\tcmscan\t".$type."\t".$V[6]."\t".$V[7]."\t.\t".$V[8]."\t.\tID\=".$tid."\;Parent\=".$gid.";Note\=".$feature."\n";
			
			#without attaching 'gene' tag in GFF3
	#		$r .= $Chr."\tcmscan\t".$type."\t".$V[6]."\t".$V[7]."\t.\t".$V[8]."\t.\tID\=".$gid."\;Method\=cmscan;Note\=".$feature."\n";
		}
		else{
			#in case of attaching 'gene' tag in GFF3
			$r .= $Chr."\tcmscan\tgene\t".$V[7]."\t".$V[6]."\t.\t".$V[8]."\t.\tID\=".$gid."\;Method\=cmscan\n";
			$r .= $Chr."\tcmscan\t".$type."\t".$V[7]."\t".$V[6]."\t.\t".$V[8]."\t.\tID\=".$tid."\;Parent\=".$gid.";Note\=".$feature."\n";
			
			#without attaching 'gene' tag in GFF3
	#		$r .= $Chr."\tcmscan\t".$type."\t".$V[7]."\t".$V[6]."\t.\t".$V[8]."\t.\tID\=".$gid."\;Method\=cmscan;Note\=".$feature."\n";
		}
	}
}
close $fh;

my $rh = {};
$rh->{gnum} = $gnum;
$rh->{rgff} = $r;
$rh->{nrg} = $nrg;
$rh->{nrt} = $nrt;
$rh->{gid_list} = $list;
$rh->{stats} = $stats_hash;

return $rh;
}


#-------------------------------------------------------------------------------
sub Batch_exe{
my $file = shift;
my $num = shift;

print "! thread [$num] : starting ...\n";
if(system("bash $file") != 0){
	print "! thread [$num] : failed.\n";
	system("cat $file");
}
else{
	print "! thread [$num] completed.\n";
}

if(-e $file){
	system("rm $file");
}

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
	my $each_fasta = "./".$tmpdir."/".$ch.".fasta";
	
	if($hash->{$ch}){
		open(my $rfh, ">", $each_fasta);
		print $rfh $hash->{$ch};
		close $rfh;
		
		$f->{$ch}{seq} = $each_fasta;
		
		if($ch =~ /chloroplast/ || $ch =~ /mitochondria/){
			$f->{$ch}{type} = "org";
		}
		else{
			$f->{$ch}{type} = "nuc";
		}
	}
}

return $f;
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
my $v = shift;

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	
	if($v && $v eq '2'){
		print "! output [$file]\n";
	}
}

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


