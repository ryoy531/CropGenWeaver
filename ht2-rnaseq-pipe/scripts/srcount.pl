#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;

my $read_type = shift;
my $R1_str = shift;
my $R2_str = shift;

unless($read_type){
	goto END;
}

print "\n! count reads in fastq...\n";
print "  read type = [$read_type]\n";
print "  R1 = [$R1_str]\n";
print "  R2 = [$R2_str]\n";
print "\n";

my $slog = "./stats_fastq_qc-n.csv";
my $numf = 0;
if($read_type eq 'PE'){
	my @R1 = split(/,/, $R1_str);
	my @R2 = split(/,/, $R2_str);
	$numf = @R1;
	my $rinfo = Diag_Phred($R1[0]);
	
	for(my $i = 0; $i < $numf; $i++){
		my $thr1 = threads->new(\&Stats_fastq, $R1[$i], $slog);
		my $thr2 = threads->new(\&Stats_fastq, $R2[$i], $slog);
		$thr1->join();
		$thr2->join();
	}
}
elsif($read_type eq 'SE'){
	my @R1 = split(/,/, $R1_str);
	$numf = @R1;
	my $rinfo = Diag_Phred($R1[0]);
	
	for(my $i = 0; $i < $numf; $i++){
		Stats_fastq($R1[$i], $slog);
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


