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
$version .= "Gth2Gff_pep.pl version 1.02\n";
$version .= "last update: [2024\/1\/16]\n";
$version .= "copyright: Ryoichi Yano\n";

#-------------------------------------------------------------------------------

#protein seqをgenomeにアライメント -> gff3フォーマットで出力

my $bin_gth = shift;
my $dbfasta = shift;
my $qfasta = shift;
my $rgff = shift;
my $core = shift;

my $timelimit = 100 * 60;		# 100 min

my $err = 0;
if(! $bin_gth){
	print "! missing gth...\n";
	$err++;
}
if(! $dbfasta || ! -e $dbfasta){
	print "! missing dbfasta...\n";
	$err++;
}
if(! $qfasta || ! -e $qfasta){
	print "! missing qfasta...\n";
	$err++;
}
if($err > 0){
	goto END;
}

if(! $rgff){
	$rgff = "gth.gff";
}

$bin_gth = Personal_annotg::Comma2space($bin_gth);

my $prefix_q = $qfasta;
if($prefix_q =~ /\.fasta/){
	$prefix_q =~ s/\.fasta//;
}
elsif($prefix_q =~ /\.fa/){
	$prefix_q =~ s/\.fa//;
}

my $prefix_db = $dbfasta;
if($prefix_db =~ /\.fasta/){
	$prefix_db =~ s/\.fasta//;
}
elsif($prefix_db =~ /\.fa/){
	$prefix_db =~ s/\.fa//;
}

#---------------------------------------------------------------------------//
print "\n";
Fixseq($qfasta, $qfasta);

#	my $sample_seq = "METGHNGYKLRCELTGHEDDVRGICVCGNEGIATSSRDKTVRFWNSDGRKYVESKILLGHTSFVGPLAWISPDEEFPEGGI";
#	SAVE("sample.fasta", $sample_seq);
#	my $cmd0 = "gth -genomic $dbfasta -protein sample.fasta -gff3out -skipalignmentout -o sample.gff > log0.txt 2>&1";
#	print "\n! cmd=[$cmd0]\n";
#	system("$cmd0");
#	
#	Rmindex("sample.fasta", "protein");

my $tmpd = "tmp";
unless(-e $tmpd){
	system("mkdir $tmpd");
}
unless(-e "./$tmpd/$dbfasta"){
	system("cp $dbfasta ./$tmpd/$dbfasta");
}

print "\n";
unless(-e $rgff){
	print "! starting Gth2pep db=[$dbfasta] q=[$qfasta]...\n";
	my $splits = Split_query($qfasta, 100, $prefix_q, $core);
	my $j = @{$splits};
	
	print "! preparing dataset for gth...\n";
	my @eachRs;
	my @LOGs;
	my $cmds;
	my $seg = 100;
	my $add = $seg;
	for(my $k = 0; $k < $j; $k++){
		my $each_result = "tmp_q-".$prefix_q.".$k.gff";
		push(@eachRs, $each_result);
		
		unless(-e $each_result){
			my $tmp_db = "./tmp/db.$k.fasta";
			my $tmp_db1 = $tmp_db.".dna.al1";
			my $tmp_db2 = $tmp_db.".dna.des";
			my $tmp_db3 = $tmp_db.".dna.ois";
			my $tmp_db4 = $tmp_db.".dna.prj";
			my $tmp_db5 = $tmp_db.".dna.sds";
			my $tmp_db6 = $tmp_db.".dna.ssp";
			my $tmp_db7 = $tmp_db.".dna.tis";
			my $tmp_db8 = $tmp_db.".md5";
			system("ln -s $dbfasta $tmp_db");
			
			my $each_fasta = $splits->[$k];
			my $tmp1 = $each_fasta.".md5";
			my $tmp2 = $each_fasta.".protein.al1";
			my $tmp3 = $each_fasta.".protein.bck";
			my $tmp4 = $each_fasta.".protein.bwt";
			my $tmp5 = $each_fasta.".protein.des";
			my $tmp6 = $each_fasta.".protein.lcp";
			my $tmp7 = $each_fasta.".protein.llv";
			my $tmp8 = $each_fasta.".protein.ois";
			my $tmp9 = $each_fasta.".protein.prj";
			my $tmp10 = $each_fasta.".protein.sds";
			my $tmp11 = $each_fasta.".protein.ssp";
			my $tmp12 = $each_fasta.".protein.sti1";
			my $tmp13 = $each_fasta.".protein.suf";
			my $tmp14 = $each_fasta.".protein.tis";
			
			my $log_file = "tmp_q-".$prefix_q.".$k.log";
#			my $sh = "spaln -O0 -t1 $dbfasta $splits->[$k] 1> $each_result 2> $log_file";
			$cmds .= "if [ ! -e $log_file ]; then\n";
			$cmds .= "\ttouch $log_file\n";
			$cmds .= "\techo \' run partition [$k]\'\n";
#			$cmds .= "\ttimeout $timelimit $bin_gth -genomic $tmp_db -protein $splits->[$k] -gff3out -skipalignmentout -o $each_result >> $log_file 2>&1\n";
			$cmds .= "\t$bin_gth -genomic $tmp_db -protein $splits->[$k] -gff3out -skipalignmentout -o $each_result >> $log_file 2>&1\n";
			$cmds .= "\tif [ -e $each_result ]; then\n";
			$cmds .= "\t\trm $tmp_db > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp_db1 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp_db2 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp_db3 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp_db4 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp_db5 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp_db6 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp_db7 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp_db8 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $each_fasta > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp1 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp2 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp3 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp4 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp5 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp6 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp7 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp8 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp9 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp10 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp11 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp12 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp13 > /dev/null 2>&1\n";
			$cmds .= "\t\trm $tmp14 > /dev/null 2>&1\n";
			$cmds .= "\tfi\n";
#			$cmds .= "else\n";
#			$cmds .= "\techo \' skip partition [$k]...\'\n";
			$cmds .= "fi\n";
			
			push(@LOGs, $log_file);
			
#				if($k == $seg){
#					print "[$k]\n";
#					$seg += $add;
#				}
		}
	}
	print "! done.\n";
	
	print "! starting gth with [$core] threads...\n";
	my @SHs;
	my $thrs = [];
	for(my $t = 0; $t < $core; $t++){
		my $sh_file = "_cmd_gth_q-".$prefix_q.".$t.sh";
		
		open(my $shfh, ">", $sh_file) or die;
		print $shfh $cmds;
		close $shfh;
		
#			print "! thread [$t] started...\n";
		my $thr = threads->new(\&Bash_exe, $sh_file, $t);
		push(@{$thrs}, $thr);
		push(@SHs, $sh_file);
		sleep(1);
	}
	foreach my $thr (@{$thrs}){
		$thr->join();
	}
	
#		system("rm -R ./tmp");
#		for(my $k = 0; $k < $j; $k++){
#			Rmindex($splits->[$k], "protein");
#		}
	
	print "\n! combining result...\n";
	my $allgff;
	my $gcnt = 1;
	my $tcnt = 1;
	foreach my $each_result (@eachRs){
		my $h = Read_and_combine($each_result, $gcnt, $tcnt);
		if($h->{allgff}){
			$gcnt = $h->{gcnt};
			$tcnt = $h->{tcnt};
			$allgff .= $h->{allgff};
		}
	}
	print "! [$gcnt] genes, [$tcnt] transcripts\n";
	
	SAVE($rgff, $allgff);
	
#		my $cmd = "cat ".join(" ", @eachRs)." > $result";
#		system("$cmd");
#		print "! output [$result]\n";
	
	foreach my $sh_file (@SHs){
#			system("rm $sh_file");
	}
	foreach my $log_file (@LOGs){
		system("rm $log_file");
	}
}
else{
	print "! [$rgff] already exists, skip gth...\n";
}

END:{
	print "\n! End of script.\n\n";
}


################################################################################
#-------------------------------------------------------------------------------
sub Read_and_combine{
my $file = shift;
my $gcnt = shift;
my $tcnt = shift;

my $hg = {};
my $ht = {};
my $r = "";
if(-e $file){
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line =~ /\#/){
			next;
		}
		
		my @A = split(/\t/, $line);
		if($A[2] eq 'five_prime_cis_splice_site' || $A[2] eq 'three_prime_cis_splice_site'){
			next;
		}
		
		if($A[2] eq 'gene'){
			my @tmp = split(/\;/, $A[8]);
			$tmp[0] =~ s/ID\=//;
			
			my $ngid = "gene_".$gcnt;
			$hg->{$tmp[0]} = $ngid;
			$gcnt++;
			
			$A[8] =~ s/$tmp[0]/$hg->{$tmp[0]}/;
		}
		elsif($A[2] eq 'mRNA'){
			my @tmp = split(/\;/, $A[8]);
			$tmp[0] =~ s/ID\=//;
			$tmp[1] =~ s/Parent\=//;
			
			my $ntid = "mRNA_".$tcnt;
			$ht->{$tmp[0]} = $ntid;
			$tcnt++;
			
			unless($hg->{$tmp[1]}){
				print "! error : missing translated gene ID for [$tmp[1]]\n";
				die;
			}
			
			$A[8] =~ s/$tmp[0]/$ht->{$tmp[0]}/;
			$A[8] =~ s/$tmp[1]/$hg->{$tmp[1]}/;
		}
		else{
			my @tmp = split(/\;/, $A[8]);
			my $tid;
			foreach my $tag (@tmp){
				if($tag =~ /Parent\=/){
					$tid = $tag;
					$tid =~ s/Parent\=//;
				}
			}
			
			unless($tid || $ht->{$tid}){
				print "! error : missing translated transcript ID for [$A[8]]\n";
				die;
			}
			
			if($A[2] eq 'CDS'){
				$A[8] = "ID\=".$ht->{$tid}.".CDS\;Parent\=".$ht->{$tid};
			}
			elsif($A[2] eq 'exon'){
				$A[8] = "ID\=".$ht->{$tid}.".exon\;Parent\=".$ht->{$tid};
			}
		}
		
		$r .= join("\t", @A)."\n";
	}
	close $fh;
}

my $rh = {};
$rh->{allgff} = $r;
$rh->{gcnt} = $gcnt;
$rh->{tcnt} = $tcnt;

return $rh;
}


#-------------------------------------------------------------------------------
sub Rmindex{
my $file = shift;
my $type = shift;

my @F;
$F[0] = $file.".md5";
$F[1] = $file.".$type.al1";
$F[2] = $file.".$type.bck";
$F[3] = $file.".$type.bwt";
$F[4] = $file.".$type.des";
$F[5] = $file.".$type.lcp";
$F[6] = $file.".$type.llv";
$F[7] = $file.".$type.ois";
$F[8] = $file.".$type.prj";
$F[9] = $file.".$type.sds";
$F[10] = $file.".$type.sti1";
$F[11] = $file.".$type.suf";
$F[12] = $file.".$type.tis";
$F[13] = $file.".$type.ssp";
$F[14] = $file;

foreach my $f (@F){
	if(-e $f){
		system("rm $f");
	}
}

}


#-------------------------------------------------------------------------------
sub Fixseq{
my $query = shift;
my $rev = shift;

my $fh;
if($query =~ /\.gz/){
	open($fh, "gzip -dc $query |") or die;
}
else{
	open($fh, "<", $query) or die;
}

print "! reading [$query]...\n";
my $cnt = 0;
my $ID;
my $seq;
my $fasta;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		if($seq){
			$fasta .= ">".$ID."\n".$seq."\n";
		}
		$ID = $line;
		$ID =~ s/\>//;
		
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
		
		$seq = "";
		$cnt++;
	}
	else{
		$line =~ s/\*//g;
		$line =~ s/\.//g;
		
		if($line){
			$seq .= $line;
		}
	}
}
close $fh;

print "! [$cnt] sequence\n";

if($seq){
	$fasta .= ">".$ID."\n".$seq."\n";
}

open(my $rfh, ">", $rev) or die;
print $rfh $fasta;
close $rfh;

print "! output [$rev]\n";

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
my $d = shift;
my $qstr = shift;
my $core = shift;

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
my $hash = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		unless($cnt == 0){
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
	$hash->{$ID} = $seq;
}

my @IDs = keys(%{$hash});
print "! [$cnt] sequences\n";

if($cnt < $d){
	$d = int($cnt / $core) + 1;
}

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

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	
	print "! output [$file]\n";
}

}


#----------------------------------------------------------
sub APPEND{
my $file = shift;
my $header = shift;
my $str = shift;

if(-e $file){
	open(my $fh, ">>", $file) or die;
	print $fh $str;
	close $fh;
}
else{
	$str = $header.$str;
	
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
}

}


#----------------------------------------------------------
sub OPEN{
my $file = shift;

open(my $fh, "<", $file) or die;
my $str;
while(my $line = <$fh>){
	$str .= $line;
}
close $fh;

return $str;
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
	if($file =~ /$keyword/ || $file =~ /\.pep/){
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/){
			if($akw){
				unless($file =~ /$akw/){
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

