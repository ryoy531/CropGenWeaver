#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "SAM2BAM.pl, version 1.01\n";
$version .= "last update: [2016\/6\/1]\n";
$version .= "copyright: ryoichi yano [ryoichiy104\@gmail.com]\n";

#print "$version";

#-------------------------------------------------------------------------------

#my $java_ver = JAVA_version_checker();
#unless($java_ver =~ /1.8/){
#	print "\n! java version is not 1.8 but [$java_ver]\n";
#	print "! change version by typing [sudo update-alternatives --config java]\n";
#	print "! aborting script.\n\n";
#	goto END3;
#}

#directory setting--------------------------------------------------------------//
my $script_log = "";
unless($script_log){
	$script_log = "/media/hdd0/script_logs";
	unless(-e $script_log){
		$script_log = getcwd();
	}
}
#directory setting--------------------------------------------------------------//

my $bin_samtools = shift;
my $bin_picard = shift;
my $bin_bbindex = shift;
my $file_str = shift;
my $picard = shift;
my $read_filter_policy = shift;
my $core = shift;
my $data_type = shift;
my $question = "y";

if($bin_samtools && $bin_samtools =~ /,/){
	my @PD = split(/,/, $bin_samtools);
	$bin_samtools = join(" ", @PD);
}
if($bin_picard && $bin_picard =~ /,/){
	my @PD = split(/,/, $bin_picard);
	$bin_picard = join(" ", @PD);
	
	
	@PD = split(/ java -jar /, $bin_picard);
	$bin_picard = $PD[0]." java -Xmx2g -jar ".$PD[1];
}
if($bin_bbindex && $bin_bbindex =~ /,/){
	my @PD = split(/,/, $bin_bbindex);
	$bin_bbindex = join(" ", @PD);
}

print "\n";
unless($file_str){
	$file_str = File_select("sam");
}
my @files = split(/,/, $file_str);
my $num_files = @files;

unless($data_type){
	$data_type = "illumina";
}

unless($picard){
	print "\nUse Picardtool + BuildBAMindex (Y/n): ";
	$picard = <STDIN>;
	$picard =~ s/\n//;
	$picard =~ s/\r//;
	unless($picard){
		$picard = "y";
	}
	if($picard =~ /[0-9]/){
		$picard = "y";
	}
	unless($picard =~ /y/i || $picard =~ /n/i){
		$picard = "y";
	}
	print "! [$picard]\n";
}

unless($read_filter_policy){
	print "\n------------------------------------------------------------------------------------\n";
	print "aligned read filtering: [1] remove secondary alignments\n";
	print "                        [2] remove PCR duplicates with picard\n";
	print "                        [3] [1] + [2] (default)\n";
	print "                        [4] not set\n";
	print "------------------------------------------------------------------------------------\n";
	print "option: ";
	$read_filter_policy = <STDIN>;
	$read_filter_policy =~ s/\n//;
	$read_filter_policy =~ s/\r//;
	unless($read_filter_policy){
		$read_filter_policy = 3;
	}
	elsif($read_filter_policy ne '1' && $read_filter_policy ne '2' && $read_filter_policy ne '3' && $read_filter_policy ne '4'){
		$read_filter_policy = 3;
	}
	print "! [$read_filter_policy]\n";
}

unless($core){
	print "\nEnter CPU threads used for analysis (default 8): ";
	$core = <STDIN>;
	$core =~ s/\n//;
	$core =~ s/\r//;
	unless($core){
		$core = 8;
	}
	unless($core =~ /[0-9]/){
		if($core =~ /[a-z]/i){
			print "! error: not numerous input [$core]\n";
			goto END;
		}
	}
	print "! [$core]\n";
}

print "\n--------------------------------------------------------------------------\n";
print "[files]\n";
my $x = 0;
foreach my $file (@files){
	print "[$x] $file\n";
	$x++;
}
print "\n";
print "Use Picardtool + BuildBAMindex   [$picard]\n";
print "aligned read filter:             [$read_filter_policy]\n";
print "CPU thread                       [$core]\n";
print "--------------------------------------------------------------------------\n";

unless($question){
	print "\nOK? (Y/n): ";
	$question = <STDIN>;
	$question =~ s/\n//;
	$question =~ s/\r//;
	unless($question =~ /y/i){
		$question = "y";
	}
}

if($question =~ /y/i){
	print "\n";
	unless(-e "log"){
		system("mkdir log");
		system("chmod 770 -R log");
	}
	
	#---------------------------------------------------------------//
	print "! SAM2BAM conversion...\n";
	
	my $num_retry = 0;
	my $status_log = "log_status.txt";
	REDO:{
		if($num_retry > 3){
			print "\n! retry sam2bam for [$num_retry] times, but still failed in some samples...\n";
			print "! please check sam files... (abort script)\n";
			goto END;
		}
		if($num_retry > 0){
			$core = 1;
			print "\n! retry sam2bam for with [$core] thread...\n";
		}
	}
	
	my $d = int($num_files / $core) + 1;
	for(my $i = 0; $i < $d; $i++){
		my $p0 = $i * $core;
		my $p1 = ($i + 1) * $core;
		
		my $thrs = [];
		for(my $j = $p0; $j < $p1; $j++){
			if($files[$j]){
				my $sample = $files[$j];
				$sample =~ s/\.sam\.gz//;
				$sample =~ s/\.sam//;
				
				my $log_file = "./log/sam2bam.$sample.log";
				my $cmd = SAM2BAM_script($sample, $core, $j, $data_type, $picard, $bin_samtools, $bin_picard, $bin_bbindex, $log_file);
				
				if($read_filter_policy ne '4'){
					$cmd .= BAMpurge_script($sample, $core, $j, $read_filter_policy, $bin_samtools, $bin_picard, $bin_bbindex, $log_file);
				}
				
				my $thr = threads->new(\&Batch_exe, $sample, $cmd, $j, $log_file, $num_retry);
				push(@{$thrs}, $thr);
			}
		}
		foreach my $thr (@{$thrs}){
			$thr->join();
		}
		
		# error check---------------------------//
		for(my $j = $p0; $j < $p1; $j++){
			if($files[$j]){
				my $sample = $files[$j];
				$sample =~ s/\.sam\.gz//;
				$sample =~ s/\.sam//;
				
				my $log_all = $sample."_log.txt";
				my $log_file = "./log/sam2bam.$sample.log";
				my $err_status1 = CheckErr($log_all);
				my $err_status2 = CheckErr($log_file);
				
				if($err_status1 > 0 || $err_status2 > 0){
					my $bam = "$sample.bam";
					my $bai = "$sample.bai";
					my $matrix = "$sample.rmdup.matrix";
					my $native = "$sample.native.bam";
					my $tmp1 = "$sample.tmp.bam";
					my $tmp2 = "$sample.rmdup_tmp.bam";
					my $tmpdir = "_rmdup_tmp_".$sample;
					
					Rm($bam);
					Rm($bai);
					Rm($matrix);
					Rm($native);
					Rm($tmp1);
					Rm($tmp2);
					Rmtmp($sample);
					Rd($tmpdir);
					$num_retry++;
					LogStatus($status_log, $sample, $num_retry, "retry");
				}
				else{
					print "! [$sample] <looks good>\n";
					print "! sam2bam completed.\n";
					LogStatus($status_log, $sample, $num_retry, "pass");
					$num_retry = 0;
				}
			}
		}
		
		if($num_retry > 0){
			goto REDO;
		}
	}
	#---------------------------------------------------------------//
}

END:{
	print "\n";
}
END2:{
	my $end2 = "";
}


########################################################################################
#-------------------------------------------------------------------------------------------
sub LogStatus{
my ($status_log, $q, $num_repeat, $str) = @_;

if($q){
	my($sec, $min, $hour, $day, $month, $year) = localtime;
	$month = $month +1;
	$year = $year + 1900;
	my $datetime = sprintf("[%04s/%02s/%02s] %02s:%02s:%02s", $year, $month, $day, $hour, $min, $sec);
	
	$str = "$datetime | [sam2bam] : [$q] n=[$num_repeat] status=[$str]\n";
	open(my $rfh, ">>", $status_log);
	print $rfh $str;
	close $rfh;
}

}


#---------------------------------------------------------------------------------------
sub Rmtmp{
my $sample = shift;

my @F = glob("*.bam");
my @B;
foreach my $file (@F){
	if($file =~ /$sample/){
		push(@B, $file);
	}
}

foreach my $file (@B){
	system("rm $file");
}

}


#---------------------------------------------------------------------------------------
sub Rm{
my $file = shift;

if($file && -e $file){
	system("rm $file");
}

}


#---------------------------------------------------------------------------------------
sub Rd{
my $dir = shift;

if($dir && -e $dir){
	system("rm -R $dir");
}

}


#---------------------------------------------------------------------------------------
sub CheckErr{
my $file = shift;

my $err_status = 0;
if($file && -e $file){
	print "! checking log [$file]...\n";
	open(my $fh, "<", $file) or die;
	my $nline;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		unless($line){
			$nline .= "\n";
			next;
		}
		elsif($line =~ /--previous--/){
			$nline .= "\n";
			next;
		}
		elsif($line =~ /\! detected possible error/){
			$nline .= "[--previous--] ".$line."\n";
			next;
		}
		
		my $skip = 0;
		if($line =~ /No such file or directory/){
			print "\n! detected possible error (1) : missing some file(s)\n";
			$err_status++;
			$skip = 1;
		}
		if($line =~ /EOF marker is absent/ || $line =~ /Truncated/){
			print "\n! detected possible error (2) : EOF marker absent\n";
			$err_status++;
			$skip = 1;
		}
		if($line =~ /\bgzf/){
			print "\n! detected possible error (3) : file compression error\n";
			$err_status++;
			$skip = 1;
		}
		if($line =~ /error reading file/ || $line =~ /error closing/ || $line =~ /Parse error/){
			print "\n! detected possible error (4) : sam read error\n";
			$err_status++;
			$skip = 1;
		}
		if($line =~ /\[E:/ && $line =~ /CRC32 checksum mismatch/){
			print "\n! detected possible error (5) : CRC32 error\n";
			$err_status++;
			$skip = 1;
		}
		if($line =~ /\[E:/ || $line =~ /\[W:/){
			print "\n! detected possible error (6) : samtools error\n";
			$err_status++;
			$skip = 1;
		}
		
		if($skip == 0){
			$nline .= $line."\n";
		}
		else{
			$nline .= "[--previous--] ".$line."\n";
		}
	}
	close $fh;
	
	open(my $rfh, ">", $file) or die;
	print $rfh $nline;
	close $rfh;
}

return $err_status;
}


#---------------------------------------------------------------------------------------
sub Batch_exe{
my $sample = shift;
my $cmd = shift;
my $t = shift;
my $log_file = shift;
my $num_retry = shift;

if($cmd){
	if($log_file && -e $log_file){
		my $fnum = $num_retry - 1;
		my $bkup = $log_file.".$fnum";
		system("mv $log_file $bkup");
	}
	
	my $sh = "_sam2bam_script_".$sample.".sh";
	open(my $fh, ">", $sh);
	print $fh $cmd;
	close $fh;
	
	print "! thread [$t] : [$sample] started...\n";
	system("bash $sh > $log_file 2>&1");
	print "! thread [$t] : [$sample] completed\n";
	system("mv $sh log");
}

}


#---------------------------------------------------------------------------------------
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


#---------------------------------------------------------------------------------------
sub SAM2BAM_script{
my $sample = shift;
my $core = shift;
my $i = shift;
my $readtype = shift;
my $picard_option = shift;
my $bin_samtools = shift;
my $bin_picard = shift;
my $bin_bbindex = shift;
my $log_file = shift;

my $cmd = "";
if(-e "$sample.sam"){
	unless(-e "$sample.bam"){
		$cmd .= "$bin_samtools view -bS $sample.sam > $sample.bam -@ $core\n";
		$cmd .= "$bin_samtools sort -T $sample -@ $core -o $sample.bam $sample.bam >> $log_file 2>&1\n";

		#picard---------------------------------------------//
		if($picard_option =~ /y/i){
			if($bin_picard =~ /singularity/ || -e $bin_picard){
				my $I = "$sample.bam";
				my $O = "$sample.tmp.bam";
				if($bin_picard =~ /singularity/){
					$cmd .= "$bin_picard AddOrReplaceReadGroups I=$I O=$O RGLB=lib$i RGPL=$readtype RGPU=unit$i RGSM=$sample >> $log_file 2>&1\n";
				}
				else{
					$cmd .= "java -jar $bin_picard AddOrReplaceReadGroups I=$I O=$O RGLB=lib$i RGPL=$readtype RGPU=unit$i RGSM=$sample >> $log_file 2>&1\n";
				}
				$cmd .= "rm $I\n";
				$cmd .= "mv $O $I\n";
			}
		}
		#picard---------------------------------------------//
		
		if($bin_bbindex =~ /singularity/ || -e $bin_bbindex){
			if($bin_bbindex =~ /singularity/){
				$cmd .= "$bin_bbindex I=$sample.bam O=$sample.bai >> $log_file 2>&1\n";
			}
			else{
				$cmd .= "java -jar $bin_bbindex I=$sample.bam O=$sample.bai >> $log_file 2>&1\n";
			}
		}
		else{
			$cmd .= "$bin_samtools index $sample.bam\n";
		}
	}
}

return $cmd;
}


#---------------------------------------------------------------------------------------
sub BAMpurge_script{
my $sample = shift;
my $core = shift;
my $i = shift;
my $read_filter_policy = shift;
my $bin_samtools = shift;
my $bin_picard = shift;
my $bin_bbindex = shift;
my $log_file = shift;

my $cmd = "";
unless(-e "$sample.rmdup.matrix"){

#			$read_filter_policy
#			print "\n------------------------------------------------------------------------------------\n";
#			print "aligned read filtering: [1] remove secondary alignments\n";
#			print "                        [2] remove PCR duplicates with picard\n";
#			print "                        [3] [1] + [2] (default)\n";
#			print "                        [4] not set\n";
#			print "------------------------------------------------------------------------------------\n";
	
	$cmd .= "mv $sample.bam $sample.native.bam\n";
	if($read_filter_policy eq '1' || $read_filter_policy eq '3'){
		$cmd .= "$bin_samtools view -F 0x100 -hbS $sample.native.bam > $sample.bam -@ $core\n";
	}
	
	#picard---------------------------------------------//
	if($read_filter_policy eq '2' || $read_filter_policy eq '3'){
		if($bin_picard =~ /singularity/ || -e $bin_picard){
			my $I = "$sample.bam";
			my $O = "$sample.rmdup_tmp.bam";
			my $metrics = "$sample.rmdup.matrix";
			my $tmpdir = "_rmdup_tmp_".$sample;
			if($bin_picard =~ /singularity/){
				$cmd .= "$bin_picard MarkDuplicates INPUT=$I OUTPUT=$O METRICS_FILE=$metrics REMOVE_DUPLICATES=true MAX_RECORDS_IN_RAM=1000000 TMP_DIR=./$tmpdir VALIDATION_STRINGENCY=SILENT >> $log_file 2>&1\n";
			}
			else{
				$cmd .= "java -jar -Xmx1G $bin_picard MarkDuplicates INPUT=$I OUTPUT=$O METRICS_FILE=$metrics REMOVE_DUPLICATES=true MAX_RECORDS_IN_RAM=1000000 TMP_DIR=./$tmpdir VALIDATION_STRINGENCY=SILENT >> $log_file 2>&1\n";
			}
			$cmd .= "rm $I\n";
			$cmd .= "mv $O $I\n";
			$cmd .= "rm -R $tmpdir\n";
		}
	}
	#picard---------------------------------------------//
	
	if(-e "$sample.bai"){
		system("rm $sample.bai");
	}
	
	if($bin_bbindex =~ /singularity/ || -e $bin_bbindex){
		if($bin_bbindex =~ /singularity/){
			$cmd .= "$bin_bbindex I=$sample.bam O=$sample.bai >> $log_file 2>&1\n";
		}
		else{
			$cmd .= "java -jar $bin_bbindex I=$sample.bam O=$sample.bai >> $log_file 2>&1\n";
		}
	}
	else{
		$cmd .= "$bin_samtools index $sample.bam\n";
	}
}

return $cmd;
}


#---------------------------------------------------------------------
sub JAVA_version_checker{
system("java -version > java_ver_check.txt 2>&1");

open(my $fh, "<", "java_ver_check.txt") or die;
my $ver;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ /java version/){
		if($line =~ /1.7/){
			$ver = 1.7;
		}
		elsif($line =~ /1.8/){
			$ver = 1.8;
		}
		else{
			$ver = "unknown";
		}
	}
}
close $fh;
system("rm java_ver_check.txt");

return $ver;
}


#----------------------------------------------------------
sub File_select{
my $str = shift;

print "! Enter keyword to select files: ";
my $keyword = <STDIN>;
$keyword =~ s/\n//;
$keyword =~ s/\r//;
unless($keyword){
	$keyword = "null";
}

print "! Enter anti-keyword to select files: ";
my $akeyword = <STDIN>;
$akeyword =~ s/\n//;
$akeyword =~ s/\r//;
unless($akeyword){
	$akeyword = "null";
}

my @files2;
my $q1;

my @files = glob("*");
foreach my $file (@files){
	if($file =~ /\.sam/){
		unless($file =~ /\.pl/ || $file =~ /\~/ || $file =~ /\.csv/){
			if($keyword ne 'null' && $akeyword ne 'null'){
				if($file =~ /$keyword/i && $file !~ /$akeyword/i){
					push(@files2, $file);
				}
			}
			elsif($keyword eq 'null' && $akeyword ne 'null'){
				if($file !~ /$akeyword/i){
					push(@files2, $file);
				}
			}
			elsif($keyword ne 'null' && $akeyword eq 'null'){
				if($file =~ /$keyword/i){
					push(@files2, $file);
				}
			}
			else{
				push(@files2, $file);
			}
		}
	}
}

print "\n";
print "--------------------------------------------------------------------------\n";
my $cnt0 = 0;
foreach my $file (@files2){
	print "[$cnt0] $file\n";
	$cnt0++;
}
print "--------------------------------------------------------------------------\n";

unless($q1){
	print "Select $str file (0,1,4 or all): ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}
elsif($q1 =~ /a/i){
	$q1 = "all";
}

my $file_str = "";
if($q1 eq 'all'){
	print "[all]\n";
	$file_str = join(",", @files2);
}
else{
	my @nums = split(/,/, $q1);
	my @tmp;
	foreach my $n (@nums){
		print "[$files2[$n]]\n";
		push(@tmp, $files2[$n]);
	}
	$file_str = join(",", @tmp);
}

return $file_str;
}


