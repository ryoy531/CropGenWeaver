#!/usr/bin/perl -w
use strict;
use warnings;
use Cwd;
use File::HomeDir;
use threads;

my $wpath = getcwd();
print "\n! searching for files in [$wpath]...\n";

my $F1 = SearchFiles(1);
my $F2 = SearchFiles(2);
my $F3 = SearchFiles(3);
my $F4 = SearchFiles(4);

my $numF = @{$F1} + @{$F2} + @{$F3} + @{$F4};
print "! total [$numF] files\n";

my $hdata = {};
$hdata = SortOut($F1, $hdata);
$hdata = SortOut($F2, $hdata);
$hdata = SortOut($F3, $hdata);
$hdata = SortOut($F4, $hdata);

my $hash = $hdata->{fq};
my $hnrd = $hdata->{nrdir};
my @NRD = keys(%{$hnrd});
@NRD = sort {$a cmp $b} @NRD;
my $hbyte = GetBytes(\@NRD);

my @SID = keys(%{$hash});
@SID = sort {$a cmp $b} @SID;
my $numSID = @SID;
print "! num sample = [$numSID]\n";

if($numSID == 0){
	print "! no data found, stop script...\n\n";
	goto END;
}
print "! sample ID  = [@SID]\n";

print "\nEnter data_type prefix (default illumina): ";
my $data_type = <STDIN>;
$data_type =~ s/\n//;
$data_type =~ s/\r//;
$data_type =~ s/\s//g;
$data_type =~ s/\t//g;
$data_type =~ s/,//g;
unless($data_type){
        $data_type = "illumina";
}
print "! [$data_type]\n";

print "\n! cheking fastq...\n";
my $r = "ID\tdirectory\tR1\tR2\tdata_type\tkbyte_R1\tkbyte_R2\n";
my $num_sample = 0;
foreach my $sample (@SID){
	my $hfq1 = $hash->{$sample}{R1};
	my $hfq2 = $hash->{$sample}{R2};
	my @R1 = keys(%{$hfq1});
	my @R2 = keys(%{$hfq2});
	@R1 = sort {$a cmp $b} @R1;
	@R2 = sort {$a cmp $b} @R2;
	my $num1 = @R1;
	my $num2 = @R2;
	my @KB1;
	my @KB2;
	
	if($num1 == $num2){
		print "! [$sample], R1=[$num1] R2=[$num2]\n";
		for(my $i = 0; $i < $num1; $i++){
			my $j = $i + 1;
			if($hbyte->{$R1[$i]}){
				print " R1 [$j/$num1] : $R1[$i] | $hbyte->{$R1[$i]} kbytes\n";
				push(@KB1, $hbyte->{$R1[$i]});
			}
			else{
				$hbyte->{$R1[$i]} = "NA";
#				print " kbyte missing for R1 [$j/$num1] : $R1[$i]\n";
#				die;
			}
		}
		for(my $i = 0; $i < $num2; $i++){
			my $j = $i + 1;
			if($hbyte->{$R2[$i]}){
				print " R2 [$j/$num2] : $R2[$i] | $hbyte->{$R2[$i]} kbytes\n";
				push(@KB2, $hbyte->{$R2[$i]});
			}
			else{
				$hbyte->{$R2[$i]} = "NA";
#				print " kbyte missing for R2 [$j/$num2] : $R2[$i]\n";
#				die;
			}
		}
		
		$r .= "$sample\t$wpath\t".join(",", @R1)."\t".join(",", @R2)."\t".$data_type."\t".join(",", @KB1)."\t".join(",", @KB2)."\n";
		$num_sample++;
	}
	elsif($num1 > 0 && $num2 == 0){
		print "! [$sample], R1=[$num1]\n";
		for(my $i = 0; $i < $num1; $i++){
			my $j = $i + 1;
			if($hbyte->{$R1[$i]}){
				print " R1 [$j/$num1] : $R1[$i] | $hbyte->{$R1[$i]} kbytes\n";
				push(@KB1, $hbyte->{$R1[$i]});
			}
			else{
				$hbyte->{$R1[$i]} = "NA";
#				print " kbyte missing for R1 [$j/$num1] : $R1[$i]\n";
#				die;
			}
		}
		
		$r .= "$sample\t$wpath\t".join(",", @R1)."\t-\t".$data_type."\t".join(",", @KB1)."\t-"."\n";
		$num_sample++;
	}
	else{
		print "! [$sample], R1=[$num1] R2=[$num2] (!!!!!! unmatched file num !!!!!)\n";
		$r .= "$sample\t$wpath\t".join(",", @R1)."\t".join(",", @R2)."\tunmatched file num\t-\t-\n";
		$num_sample++;
	}
}

print "\n! total [$num_sample] sample ID\n";

print "\nPress ENTER to create table template: ";
my $proc = <STDIN>;

if($r){
	my $rfile = "template_fastq_path_table.tsv";
	open(my $rfh, ">", $rfile);
	print $rfh $r;
	close $rfh;
	print "\n! output [$rfile]\n\n";
}

END:{
	my $end = 1;
}


############################################################
#-----------------------------------------------------------
sub GetBytes{
my $NRD = shift;

my $tmp = "_tmp_du_fqs_";
if(-e $tmp){
	system("rm $tmp");
}

foreach my $dir (@{$NRD}){
	my $cmd = "du -s $dir/*.gz >> $tmp";		# kbyte
	system($cmd);
}

my $hash = {};
if(-e $tmp){
	open(my $fh, "<", $tmp);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
#		print "$line\n";
		
		my @S = split(/\s/, $line);
		my $nS = @S;
		my $kbyte = $S[0];
		my $fpath = $S[$nS - 1];
#		print "$fpath | $kbyte\n";
		$hash->{$fpath} = $kbyte;
	}
	close $fh;
	
	system("rm $tmp");
}

return $hash;
}


#-----------------------------------------------------------
sub SearchFiles{
my $str = shift;

my $tmp = "_tmp_search_fq.$str";

if($str eq '1'){
	system("find . | grep '\.fastq\.gz' | grep -v duplicate | grep -v rawdata | grep -v fail | grep -v collapsed | grep -v qc_read_ | grep -v not_use > $tmp");
}
elsif($str eq '2'){
	system("find . | grep '\.fq\.gz' | grep -v duplicate | grep -v rawdata | grep -v fail | grep -v collapsed | grep -v qc_read_ | grep -v not_use > $tmp");
}
elsif($str eq '3'){
	system("find . | grep '\.fastq' | grep -v '\.gz' | grep -v duplicate | grep -v fail | grep -v collapsed | grep -v rawdata | grep -v qc_read_ | grep -v not_use > $tmp");
}
elsif($str eq '4'){
	system("find . | grep '\.fq' | grep -v '\.gz' | grep -v duplicate | grep -v fail | grep -v collapsed | grep -v rawdata | grep -v qc_read_ | grep -v not_use > $tmp");
}

my @F;
if(-e $tmp){
	my $num = 0;
	open(my $fh, "<", $tmp);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line && $line !~ /\/log\// && $line !~ /_tmp/ && $line !~ /tmp_/){
			my @D = split(/\//, $line);
			my $nD = @D;
			my $fname = $D[$nD - 1];
			my @S = split(/\./, $fname);
			my $nS = @S;
			my $fprefix = $S[$nS - 1];
			if($fprefix =~ /log/){
				next;
			}
			
			if($str eq '1'){
				if($fname =~ /\.fastq\.gz/){
					push(@F, $line);
					$num++;
				}
			}
			elsif($str eq '2'){
				if($fname =~ /\.fq\.gz/){
					push(@F, $line);
					$num++;
				}
			}
			elsif($str eq '3'){
				if($fname =~ /\.fastq/){
					push(@F, $line);
					$num++;
				}
			}
			elsif($str eq '4'){
				if($fname =~ /\.fq/){
					push(@F, $line);
					$num++;
				}
			}
		}
	}
	close $fh;
	
	print " - [$str] = [$num] files\n";
	system("rm $tmp");
}

return \@F;
}


#-----------------------------------------------------------
sub SortOut{
my ($F, $hash) = @_;

foreach my $file (@{$F}){
	my @D = split(/\//, $file);
	my $nD = @D;
	my $pref = $D[$nD - 1];
	$pref =~ s/\.fastq\.gz//;
	$pref =~ s/\.fq\.gz//;
	$pref =~ s/\.fastq//;
	$pref =~ s/\.fq//;
	
	if($file =~ /_R1/){
		my @A = split(/_R1/, $pref);
		$hash->{fq}{$A[0]}{R1}{$file} = 1;
	}
	elsif($file =~ /_1\.f/){
		my @A = split(/_1\.f/, $pref);
		$hash->{fq}{$A[0]}{R1}{$file} = 1;
	}
	elsif($file =~ /_R2/){
		my @A = split(/_R2/, $pref);
		$hash->{fq}{$A[0]}{R2}{$file} = 1;
	}
	elsif($file =~ /_2\.f/){
		my @A = split(/_2\.f/, $pref);
		$hash->{fq}{$A[0]}{R2}{$file} = 1;
	}
	else{
		my @A = split(/.f/, $pref);
		$hash->{fq}{$A[0]}{R1}{$file} = 1;
	}
	
	pop(@D);
	my $dir = join("/", @D);
	$hash->{nrdir}{$dir} = 1;
}

return $hash;
}

