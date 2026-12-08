#!/usr/bin/perl -w
use strict;
use warnings;

my $dir = shift;
my $tmp_fqlist = shift;

if(! $dir || ! -d $dir){
	print "\n! missing dir\n";
	print "! usage : checkerr.pl [PATH] [fastq list]\n";
	goto END;
}
if(! $tmp_fqlist|| ! -e $tmp_fqlist){
	print "\n! missing fastq list\n";
	print "! usage : checkerr.pl [PATH] [fastq list]\n";
	goto END;
}

my @D = split(/\//, $dir);
my $numD = @D;
if(! $D[$numD - 1]){
	pop(@D);
}
$dir = join("\/", @D);

my $herr_sample = {};
my $num_err_sample = 0;

print "\n--------------------------------------------------------\n";
print "[$dir *_log.txt]\n";
if(-e $dir){
	my @F = glob("$dir/*_log.txt");
	my $err = 0;
	my $numF = 0;
	my $bt2_endstr = 0;
	foreach my $file (@F){
		if($file !~ /Bt2/ && $file !~ /failed/){
			my ($err_tmp, $bt2_endstr_tmp) = Check($file, "y");
			$err += $err_tmp;
			$bt2_endstr += $bt2_endstr_tmp;
			$numF++;
			
			if($err_tmp){
				my @DF = split(/\//, $file);
				my $numDF = @DF;
				$file = $DF[$numDF - 1];
				$file =~ s/_log\.txt//;
				$herr_sample->{$file} = 1;
				$num_err_sample++;
			}
		}
	}
	print " [$numF] _log.txt\n";
	print " [$err] with error\n";
	if($bt2_endstr > 0){
		print " [$bt2_endstr] with bowtie2 end string\n";
	}
}

print "\n--------------------------------------------------------\n";
print "[$dir log/*_log*.txt]\n";
if(-e $dir){
	my @F = glob("$dir/log/*_log*.txt");
	my $err = 0;
	my $numF = 0;
	my $bt2_endstr = 0;
	foreach my $file (@F){
		if($file !~ /Bt2/ && $file !~ /failed/){
			my ($err_tmp, $bt2_endstr_tmp) = Check($file, "y");
			$err += $err_tmp;
			$bt2_endstr += $bt2_endstr_tmp;
			$numF++;
		}
	}
	print " [$numF] _log.txt\n";
	print " [$err] with error\n";
	if($bt2_endstr > 0){
		print " [$bt2_endstr] with bowtie2 end string\n";
	}
}

print "\n--------------------------------------------------------\n";
print "[$dir *.log]\n";
if(-e "$dir/log"){
	my @F = glob("$dir/log/*.log");
	my $err = 0;
	my $numF = 0;
	my $bt2_endstr = 0;
	foreach my $file (@F){
		if($file !~ /Bt2/ && $file !~ /pipe_gatk/ && $file !~ /failed/){
			my ($err_tmp, $bt2_endstr_tmp) = Check($file, "y");
			$err += $err_tmp;
			$bt2_endstr += $bt2_endstr_tmp;
			$numF++;
			
			if($err_tmp){
				my @DF = split(/\//, $file);
				my $numDF = @DF;
				$file = $DF[$numDF - 1];
				$file =~ s/sam2bam\.//;
				$file =~ s/\.log//;
				$herr_sample->{$file} = 1;
				$num_err_sample++;
			}
		}
	}
	@F = glob("$dir/*.log");
	foreach my $file (@F){
		if($file !~ /Bt2/ && $file !~ /pipe_gatk/ && $file !~ /failed/){
			my ($err_tmp, $bt2_endstr_tmp) = Check($file, "y");
			$err += $err_tmp;
			$bt2_endstr += $bt2_endstr_tmp;
			$numF++;
			
			if($err_tmp){
				my @DF = split(/\//, $file);
				my $numDF = @DF;
				$file = $DF[$numDF - 1];
				$file =~ s/sam2bam\.//;
				$file =~ s/\.log//;
				$herr_sample->{$file} = 1;
				$num_err_sample++;
			}
		}
	}
	print " [$numF] .log\n";
	print " [$err] with error\n";
}

print "\n--------------------------------------------------------\n";
my $log_fail = "$dir/log_failed.txt";
if(-e $log_fail){
	my $cmd9 = "cat $log_fail";
	DO($cmd9);
}
#else{
#	print "! [$log_fail] is absent (seems no error)\n";
#}

#my $log_status = "$dir/log_status.txt";
#if(-e $log_status){
#	my $cmd9 = "cat $log_status";
#	DO($cmd9);
#}

print "\n--------------------------------------------------------\n";
print "[$dir *.sam *.bam *.gvcf *.vcf *.tbi]\n";
if(-e $dir){
	my @S = glob("$dir/*.sam");
	my @B = glob("$dir/*.bam");
	my @I = glob("$dir/*.bai");
	my @G = glob("$dir/*.gvcf.gz");
	my @T = glob("$dir/*.gvcf.gz.tbi");
	my @A = glob("$dir/*.ann.vcf.gz");
	my $numS = @S;
	my $numB = @B;
	my $numI = @I;
	my $numG = @G;
	my $numT = @T;
	my $numA = @A;
	print " [$numS] sam\n";
	print " [$numB] bam\n";
	print " [$numI] bai\n";
	print " [$numG] gvcf.gz\n";
	print " [$numT] gvcf.gz.tbi\n";
	print " [$numA] ann.vcf.gz\n";
}

if($num_err_sample > 0){
	print "\n--------------------------------------------------------\n";
	print "! samples with errors...\n";
	my @ERRS = keys(%{$herr_sample});
	@ERRS = sort {$a cmp $b} @ERRS;
	
	my $tmp_fqlist_rev = $tmp_fqlist;
	$tmp_fqlist_rev =~ s/\.tsv//;
	$tmp_fqlist_rev .= "_failed.tsv";
	
	if($tmp_fqlist && -e $tmp_fqlist){
		if(! -e $tmp_fqlist_rev){
			system("head -1 $tmp_fqlist > $tmp_fqlist_rev");
		}
	}
	
	foreach my $err_sample (@ERRS){
		print " $err_sample\n";
		if($tmp_fqlist && -e $tmp_fqlist){
			system("cat $tmp_fqlist | grep $err_sample >> $tmp_fqlist_rev");
		}
	}
	
	print "\n! move files to 'failed' directory? (Y/n): ";
	my $qrm = <STDIN>;
	$qrm =~ s/\n//;
	$qrm =~ s/\r//;
	if(! $qrm || $qrm =~ /y/){
		unless(-e "failed"){
			system("mkdir failed");
		}
		foreach my $err_sample (@ERRS){
			my $cmd1 = "mv *".$err_sample."* failed";
			my $cmd2 = "mv ./log/*".$err_sample."* failed";
#			my $cmd3 = "rm *".$err_sample."*";
#			my $cmd4 = "rm ./log/*".$err_sample."*";
			system($cmd1);
			system($cmd2);
#			system($cmd3);
#			system($cmd4);
		}
		print "! moved files\n";
	}
	else{
		print "! do nothing\n";
	}
}

END:{
	print "\n";
}


#---------------------------------------------------------------------
sub Check{
my $file = shift;
my $mode = shift;

open(my $fh, "<", $file);
my $cnt = 0;
my $err = 0;
my $ignore = 0;
my $bt2_endstr = 0;
while(my $l = <$fh>){
	$l =~ s/\n//;
	$l =~ s/\r//;
	$cnt++;
	if($l && $l !~ /INFO/){
		if($l =~ /error/i || $l =~ /EOF/ || $l =~ /CRC/i || $l =~ /unmatch/ || $l =~ /\[E:/ || $l =~ /\[W:/ || $l =~ /\(ERR\)/ || $l =~ /core dump/ || $l =~ /Out of memory/){
			my @Chars = split(//, $l);
			if($Chars[0] ne '#'){
				print "     [$file] : [$l] at line [$cnt]\n";
				$err++;
			}
			else{
				$ignore++;
			}
		}
		elsif($l =~ /\% overall alignment rate/){
			$bt2_endstr++;
		}
	}
}
close $fh;

if($mode && $mode eq 'y'){
	if($err == 0 && $ignore == 0){
#		print " <OK> [$file]\n";
	}
	else{
		if($ignore > 0){
			print " <error but confirmed> [$file]\n";
		}
		else{
			print " <error> [$file]\n";
		}
	}
}

return ($err, $bt2_endstr);
}


#---------------------------------------------------------------------
sub DO{
my $cmd = shift;

#print ">> cmd=[$cmd]\n";
system($cmd);

}
