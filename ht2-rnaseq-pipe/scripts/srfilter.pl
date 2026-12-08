#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;

#SRfilterX1.pl から流用

my $bin_trimmo = shift;
my $read_type = shift;
my $R1_str = shift;
my $R2_str = shift;
my $qc_slw = shift;
my $rm_adaptor = shift;
my $xmxmem = shift;
my $dir_qc = shift;
my $platform = shift;

unless($bin_trimmo){
	goto END;
}
unless($platform){
	$platform = "illumina";
}

if($bin_trimmo && $bin_trimmo =~ /,/){
	my @PD = split(/,/, $bin_trimmo);
	$bin_trimmo = join(" ", @PD);
	
	@PD = split(/ java -jar /, $bin_trimmo);
	$bin_trimmo = $PD[0]." java \"-Xmx".$xmxmem."g\" -jar ".$PD[1];
}

my $tmpdir = "log";
unless(-e $tmpdir){
	system("mkdir $tmpdir");
}
unless(-e $dir_qc){
	system("mkdir $dir_qc");
}

my @Cond = split(/-/, $qc_slw);
my $trim5 = $Cond[0];
my $trim3 = $Cond[1];
my $trimmo_slwindow = "SLIDINGWINDOW:".$Cond[2];

print "\n! start QC with trimmomatic...\n";
print "  read type = [$read_type]\n";
print "  R1 = [$R1_str]\n";
print "  R2 = [$R2_str]\n";
print "  trimmo_slwindow = [$trimmo_slwindow]\n";
print "  LEADING = [$trim5]\n";
print "  TRAILING = [$trim3]\n";
print "  rm_adaptor = [$rm_adaptor]\n";
print "\n";

my $adapter_fasta = "./$tmpdir/adapter.fa";
if($rm_adaptor eq '1'){
	Prep_adaptorfasta($adapter_fasta, $platform);
}

my $log_qc = "./$tmpdir/log_qc.txt";
my $slog = $dir_qc."/stats_fastq.csv";
my $min_length;
my $numf = 0;
if($read_type eq 'PE'){
	my @R1 = split(/,/, $R1_str);
	my @R2 = split(/,/, $R2_str);
	$numf = @R1;
	my $rinfo = Diag_Phred($R1[0]);
	
	for(my $i = 0; $i < $numf; $i++){
		my ($output1, $output2) = TRIMMOMATIC_PE($bin_trimmo, $rm_adaptor, $adapter_fasta, $R1[$i], $R2[$i], $rinfo->{phred}, $trim5, $trim3, $trimmo_slwindow, $rinfo->{minln}, $xmxmem, $dir_qc, $log_qc, "n");
		my $thr1 = threads->new(\&Stats_fastq, $output1, $slog);
		my $thr2 = threads->new(\&Stats_fastq, $output2, $slog);
		$thr1->join();
		$thr2->join();
	}
}
elsif($read_type eq 'SE'){
	my @R1 = split(/,/, $R1_str);
	$numf = @R1;
	my $rinfo = Diag_Phred($R1[0]);
	
	for(my $i = 0; $i < $numf; $i++){
		my $output1 = TRIMMOMATIC_SE($bin_trimmo, $rm_adaptor, $adapter_fasta, $R1[$i], $rinfo->{phred}, $trim5, $trim3, $trimmo_slwindow, $rinfo->{minln}, $xmxmem, $dir_qc, $log_qc, "n");
		Stats_fastq($output1, $slog);
	}
}

END:{
	my $end = 1;
}


##############################################################################
#-----------------------------------------------------------------------------
sub Stats_fastq{
my ($fq, $slog) = @_;

my $fqname = $fq;
if($fq =~ /\//){
	my @D = split(/\//, $fq);
	my $nD = @D;
	$fqname = $D[$nD - 1];
}

my $judge = "false";
if(-e $slog){
	open(my $fh, "<", $slog) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		my @A = split(/,/, $line);
		if($A[0] eq $fqname){
			$judge = "true";
			last;
		}
	}
	close $fh;
}
else{
	my $header = "fastq,read count,total (bp),average (bp),max (bp),min (bp)\n";
	open(my $fh, ">", $slog) or die;
	print $fh $header;
	close $fh;
}

if($judge eq 'true'){
	print "! [$fqname] : already calculated, skip...\n";
	return;
}

if(-e $fq){
	my $fh;
	if($fq =~ /\.gz/){
		open($fh, "gzip -dc $fq |") or die;
	}
	else{
		open($fh, "<", $fq) or die;
	}
	my $cnt = 0;
	my $n = 0;
	my $sum = 0;
	my $max = 0;
	my $min = 1000000000000;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($cnt%4 == 1){
			my $rln = length($line);
			$sum += $rln;
			if($rln < $min){
				$min = $rln;
			}
			if($rln > $max){
				$max = $rln;
			}
			$n++;
		}
		$cnt++;
	}
	close $fh;
	
	my $avr = 0;
	if($n > 0){
		$avr = sprintf("%.1f", $sum / $n);
	}
	my $r = "$fqname,$n,$sum,$avr,$max,$min\n";
	open(my $rfh, ">>", $slog) or die;
	print $rfh $r;
	close $rfh;
	
	print "! [$fqname] : [$n] read | total [$sum] bp | average [$avr] bp\n";
}

}


#-----------------------------------------------------------------------------
sub TRIMMOMATIC_PE{
my $bin = shift;
my $rm_adaptor = shift;
my $adapter_fasta = shift;
my $file1 = shift;
my $file2 = shift;
my $phred = shift;
my $trim5 = shift;
my $trim3 = shift;
my $trimmo_slwindow = shift;
my $min_length = shift;
my $xmxmem = shift;
my $dir_qc = shift;
my $log_qc = shift;
my $ow = shift;

my $output1 = $file1;
my $output2 = $file2;

if($output1 =~ /\//){
	my @D = split(/\//, $output1);
	my $nD = @D;
	$output1 = $D[$nD - 1];
}
if($output2 =~ /\//){
	my @D = split(/\//, $output2);
	my $nD = @D;
	$output2 = $D[$nD - 1];
}

my $un1 = $output1;
my $un2 = $output2;

if($output1 =~ /\.fastq\.gz/){
	$output1 =~ s/\.fastq\.gz/_trimmo\.fastq\.gz/;
	$un1 =~ s/\.fastq\.gz/_unpaired\.fastq\.gz/;
}
elsif($output1 =~ /\.fq\.gz/){
	$output1 =~ s/\.fq\.gz/_trimmo\.fq\.gz/;
	$un1 =~ s/\.fq\.gz/_unpaired\.fq\.gz/;
}
elsif($output1 =~ /\.fastq/){
	$output1 =~ s/\.fastq/_trimmo\.fastq\.gz/;
	$un1 =~ s/\.fastq/_unpaired\.fastq\.gz/;
}
elsif($output1 =~ /\.fq/){
	$output1 =~ s/\.fq/_trimmo\.fq\.gz/;
	$un1 =~ s/\.fq/_unpaired\.fq\.gz/;
}

if($output2 =~ /\.fastq\.gz/){
	$output2 =~ s/\.fastq\.gz/_trimmo\.fastq\.gz/;
	$un2 =~ s/\.fastq\.gz/_unpaired\.fastq\.gz/;
}
elsif($output2 =~ /\.fq\.gz/){
	$output2 =~ s/\.fq\.gz/_trimmo\.fq\.gz/;
	$un2 =~ s/\.fq\.gz/_unpaired\.fq\.gz/;
}
elsif($output2 =~ /\.fastq/){
	$output2 =~ s/\.fastq/_trimmo\.fastq\.gz/;
	$un2 =~ s/\.fastq/_unpaired\.fastq\.gz/;
}
elsif($output2 =~ /\.fq/){
	$output2 =~ s/\.fq/_trimmo\.fq\.gz/;
	$un2 =~ s/\.fq/_unpaired\.fq\.gz/;
}

$output1 = $dir_qc."/".$output1;
$output2 = $dir_qc."/".$output2;
$un1 = $dir_qc."/".$un1;
$un2 = $dir_qc."/".$un2;

if($ow eq 'ow' && -e $output1 && -e $output2){
	system("rm $output1");
	system("rm $output2");
}

if(-e $output1 && -e $output2){
	print "! [$output1] [$output2] already exist, skipping...\n";
}
else{
	my $cmd;
	if($rm_adaptor eq '1'){
		if($bin =~ /singularity/){
			$cmd = "$bin PE $phred $file1 $file2 $output1 $un1 $output2 $un2 LEADING:$trim5 TRAILING:$trim3 $trimmo_slwindow MINLEN:$min_length ILLUMINACLIP:".$adapter_fasta.":2:30:10 >> $log_qc 2>&1";
		}
		else{
			$cmd = "java \"-Xmx".$xmxmem."g\" -jar $bin PE $phred $file1 $file2 $output1 $un1 $output2 $un2 LEADING:$trim5 TRAILING:$trim3 $trimmo_slwindow MINLEN:$min_length ILLUMINACLIP:".$adapter_fasta.":2:30:10 >> $log_qc 2>&1";
		}
	}
	else{
		if($bin =~ /singularity/){
			$cmd = "$bin PE $phred $file1 $file2 $output1 $un1 $output2 $un2 LEADING:$trim5 TRAILING:$trim3 $trimmo_slwindow MINLEN:$min_length >> $log_qc 2>&1";
		}
		else{
			$cmd = "java \"-Xmx".$xmxmem."g\" -jar $bin PE $phred $file1 $file2 $output1 $un1 $output2 $un2 LEADING:$trim5 TRAILING:$trim3 $trimmo_slwindow MINLEN:$min_length >> $log_qc 2>&1";
		}
	}
	
	print "! cmd=[$cmd]\n";
	system("$cmd");
	
	if(-e $un1 && -e $un2){
		system("rm $un1");
		system("rm $un2");
	}
}

return ($output1, $output2);
}


#-----------------------------------------------------------------------------
sub TRIMMOMATIC_SE{
my $bin = shift;
my $rm_adaptor = shift;
my $adapter_fasta = shift;
my $file1 = shift;
my $phred = shift;
my $trim5 = shift;
my $trim3 = shift;
my $trimmo_slwindow = shift;
my $min_length = shift;
my $xmxmem = shift;
my $dir_qc = shift;
my $log_qc = shift;
my $ow = shift;

my $output1 = $file1;

if($output1 =~ /\//){
	my @D = split(/\//, $output1);
	my $nD = @D;
	$output1 = $D[$nD - 1];
}

if($output1 =~ /\.fastq\.gz/){
	$output1 =~ s/\.fastq\.gz/_trimmo\.fastq\.gz/;
}
elsif($output1 =~ /\.fq\.gz/){
	$output1 =~ s/\.fq\.gz/_trimmo\.fq\.gz/;
}
elsif($output1 =~ /\.fastq/){
	$output1 =~ s/\.fastq/_trimmo\.fastq\.gz/;
}
elsif($output1 =~ /\.fq/){
	$output1 =~ s/\.fq/_trimmo\.fq\.gz/;
}

$output1 = $dir_qc."/".$output1;

if($ow eq 'ow' && -e $output1){
	system("rm $output1");
}

if(-e $output1){
	print "! [$output1] already exists, skipping...\n";
}
else{
	my $cmd;
	if($rm_adaptor eq '1'){
		if($bin =~ /singularity/){
			$cmd = "$bin SE $phred $file1 $output1 LEADING:$trim5 TRAILING:$trim3 $trimmo_slwindow MINLEN:$min_length ILLUMINACLIP:".$adapter_fasta.":2:30:10 >> $log_qc 2>&1";
		}
		else{
			$cmd = "java \"-Xmx".$xmxmem."g\" -jar $bin SE $phred $file1 $output1 LEADING:$trim5 TRAILING:$trim3 $trimmo_slwindow MINLEN:$min_length ILLUMINACLIP:".$adapter_fasta.":2:30:10 >> $log_qc 2>&1";
		}
	}
	else{
		if($bin =~ /singularity/){
			$cmd = "$bin SE $phred $file1 $output1 LEADING:$trim5 TRAILING:$trim3 $trimmo_slwindow MINLEN:$min_length >> $log_qc 2>&1";
		}
		else{
			$cmd = "java \"-Xmx".$xmxmem."g\" -jar $bin SE $phred $file1 $output1 LEADING:$trim5 TRAILING:$trim3 $trimmo_slwindow MINLEN:$min_length >> $log_qc 2>&1";
		}
	}
	
	print "! cmd=[$cmd]\n";
	system("$cmd");
}

return $output1;
}


#-----------------------------------------------------------------------------
sub Diag_Phred{
my $file = shift;

my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
}
else{
	open($fh, "<", $file) or die;
}
my $cnt = 0;
my $maxp = 0;
my $minp = 100;
my $convert_mode = 1;
my $read_length = 100;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($cnt%4 == 3){
		my @chars = split(//, $line);
		$read_length = length($line);
		
		foreach my $char (@chars){
			my $p = ord($char);
			if($p > $maxp){
				$maxp = $p;
			}
			if($p < $minp){
				$minp = $p;
			}
			
			if($maxp > 80){
				$convert_mode = 2;
				last;
			}
			elsif($minp < 58){
				$convert_mode = 1;
				last;
			}
		}
		
		if($cnt > 1000){
			last;
		}
	}
	$cnt++;
}
close $fh;

my $min_length = 64;
if($read_length < 60){
	$min_length = 30;
}
elsif($read_length < 110){
	$min_length = 64;
}
elsif($read_length < 160){
	$min_length = 100;
}
else{
	$min_length = 150;
}

my $rh = {};
if($convert_mode == 1){
	print "[$file] [$minp] [$maxp] : phred+33\n";
	print "! min_length will be [$min_length]\n";
	$rh->{phred} = "-phred33";
	$rh->{readln} = $read_length;
	$rh->{minln} = $min_length;
}
elsif($convert_mode == 2){
	print "[$file] [$minp] [$maxp] : phred+64\n";
	print "! min_length will be [$min_length]\n";
	$rh->{phred} = "-phred64";
	$rh->{readln} = $read_length;
	$rh->{minln} = $min_length;
}

return $rh;
}


#---------------------------------------------------------------------
sub Prep_adaptorfasta{
my ($file, $platform) = @_;

#illumina Truseq adapter
my $adapter_junc = "CTGTCTCTTATACACATCTAGATGTGTATAAGAGACAG";
my $adapter_junc_fw = "CTGTCTCTTATACACATCT";
my $adapter_junc_rv = "AGATGTGTATAAGAGACAG";
my $adapter_ext = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
my $adapter_ext1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
my $adapter_ext2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA";

my $adapter_for_trimmomatic =<<"EOS";
>PrefixPE/1
TACACTCTTTCCCTACACGACGCTCTTCCGATCT
>PrefixPE/2
GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
>PE1
TACACTCTTTCCCTACACGACGCTCTTCCGATCT
>PE1_rc
AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA
>PE2
GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
>PE2_rc
AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC
>PCR_Primer1
AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT
>PCR_Primer1_rc
AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT
>PCR_Primer2
CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT
>PCR_Primer2_rc
AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG
EOS

my $adapter_for_trimmomatic_bgi =<<"EOS";
>R1_Primer1
GCTCACAGAACGACATGGCTACGATCCGACTT
>SE_Primer1
AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA
>R2_Primer1
TTGTCTTCCTAAGACCGCTTGGCCTCCGACTT
>BarcodePE_Primer1
ATGTCGTTCTGTGAGCCAAGGAGTTG
>Fw_Filter1
AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA
>Rv_Filter1
AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG
EOS

if($platform eq 'bgi'){
	$adapter_for_trimmomatic = $adapter_for_trimmomatic_bgi;
}

unless(-e $file){
	open(my $rfh, ">", $file);
	print $rfh $adapter_for_trimmomatic;
	close $rfh;
}

}

