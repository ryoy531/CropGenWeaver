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
$version .= "Iprscan_batch.pl version 2.01\n";
$version .= "last update: [2021\/6\/9]\n";
$version .= "copyright: Ryoichi Yano\n";

#print "$version\n";

#-------------------------------------------------------------------------------

my $bin_interproscan = shift;
my $file_str = shift;
my $nbatch = shift;
my $concatenate = shift;

my $err = 0;
if(! $bin_interproscan){
	print "! missing interproscan.sh ...\n";
	$err++;
}
if(! $file_str || ! $nbatch){
	print "! missing input...\n";
	$err++;
}
if($err > 0){
	goto END;
}

$bin_interproscan = Personal_annotg::Comma2space($bin_interproscan);

print "\n";
my @files = split(/,/, $file_str);
my $numf = @files;
print "! total [$numf] file\n\n";
my $numq = Check_num(\@files);

my $option = 2;

unless($concatenate){
	$concatenate = "y";
}

my $dir = "iprscan5_batch";
my $script = $bin_interproscan;

print "\n--------------------------------------------------------------------------\n";
print "script path  = [$script]\n";
print "directory    = [$dir]\n";
print "nbatch       = [$nbatch]\n";
print "input fasta\n";
foreach my $file (@files){
	print "  [$file]\n";
}
print "--------------------------------------------------------------------------\n";

#print "\n! cmd=[Iprscan_batch.pl $file_str $option $nbatch $concatenate y $nohup $eaddr $out $timestamp]\n";

#--------------------------------------------------------<<
unless(-e $dir){
	`mkdir $dir`;
}
unless(-e "$dir/temp"){
	`mkdir "$dir/temp"`;
}
unless(-e "$dir/log"){
	`mkdir "$dir/log"`;
}
print "\n";
my $overall_result = "./$dir/iprscan_result_all.txt";

unless(-e $overall_result){
	my $input = "./$dir/input.fa";
	unless(-e $input){
		my $catcmd = "cat ".join(" ", @files)." > $input";
		`$catcmd`;
	}
	
	my $sfiles = [];
	if($option eq '1'){
		$sfiles = Split_fasta($input, $dir);
	}
	elsif($option eq '2'){
		$sfiles = Split_fasta2($input, $dir, $nbatch);
	}
	
	my $fnum = @{$sfiles};
	my $d = int($fnum / $nbatch) + 1;
	
	my @rfiles;
	my @gabbage;
	my $cmds;
	for(my $j = 0; $j < $fnum; $j++){
		if($sfiles->[$j]){
			my $file = $sfiles->[$j];
			my $prefix = $sfiles->[$j];
			$prefix =~ s/split_input/iprscan_result/;
			$prefix =~ s/\.fa//;
			
			my $rfile = $prefix.".txt";
			my $logtxt = $prefix.".log";
			push(@gabbage, $file);
			push(@rfiles, $rfile);
			
			unless(-e $logtxt){
				$cmds .= "if test ! -e \"$logtxt\"; then\n";
				$cmds .= "\ttouch $logtxt\n";
				$cmds .=  "\techo \' run partition [$j] : [$file]\'\n";
				if($option eq '1'){
					$cmds .= "\t$script -cli -i $file -o $rfile -format raw -goterms -iprlookup --cpu 1\n";
				}
				elsif($option eq '2'){
					$cmds .= "\t$script -i $file -o $rfile -f tsv -dp -goterms -iprlookup --cpu 1 --tempdir $dir/_iprscan > $logtxt 2>&1\n";
				}
				$cmds .= "\techo \'done\' >> $logtxt\n";
				$cmds .= "\tif test -e \"$file\"; then\n";
				$cmds .= "\t\trm $file\n";
				$cmds .= "\tfi\n";
				$cmds .= "fi\n";
			}
		}
	}
	
	if($cmds){
		print "\nInterProscan with [$nbatch] partitions...\n";
		my $thrs = [];
		for(my $b = 0; $b < $nbatch; $b++){
			my $each_sh = "$dir/_batch_iprscan.$b.sh";
			SAVE($each_sh, $cmds);
			
			my $thr = threads->new(\&Batch_exe, $each_sh, $b, "$dir/log");
			push(@{$thrs}, $thr);
			sleep(2);
		}
		
		foreach my $thr (@{$thrs}){
			$thr->join();
		}
	}
	else{
		print "! no commands can be applied : log files already exists for all split fasta, skip InterProscan...\n";
	}
	
	if($concatenate eq 'y'){
		unless(-e $overall_result){
			my $catcmd = "cat ".join(" ", @rfiles)." > $overall_result";
			`$catcmd`;
		}
		print "! output [$overall_result]\n";
		
#			foreach my $rfile (@rfiles){
#				`rm $rfile`;
#			}
	}
}
else{
	print "! [$overall_result] already exists.\n";
	print "! skipping iprscan...\n";
}

my $iprscan_tempdir = "./$dir/_iprscan";
if(-d $iprscan_tempdir){
	system("rm -R $iprscan_tempdir");
}

END:{
	print "\n! End of script.\n\n";
}


################################################################################
#----------------------------------------------------------
sub Batch_exe{
my $each_sh = shift;
my $b = shift;
my $logdir = shift;

#print "! run partition [$b] : start...\n";
system("bash $each_sh");
print "! run partition [$b] : completed.\n";

system("mv $each_sh $logdir");

}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $result = shift;

open(my $fh, ">", $file) or die;
print $fh $result;
close $fh;
}


#----------------------------------------------------------
sub Split_fasta2{
my $input = shift;
my $dir = shift;
my $nbatch = shift;

print "! open and split fasta [$input]...\n";
open(my $fh, "<", $input) or die;
my $cnt0 = 0;
my $fasta;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ />/){
		$cnt0++;
	}
	$fasta .= $line."\n";
}
close $fh;

my @L = split(/\n/, $fasta);
my $cnt = 0;
my $i = 0;
my $fa = "";
my $ID = "";
my $seq = "";
my $seg = int($cnt0 / $nbatch) + 1;
my $add = $seg;
my @sfiles;
foreach my $line (@L){
	if($line =~ />/){
		unless($cnt == 0){
			$fa .= $ID."\n".$seq."\n";
			$ID = "";
			$seq = "";
		}
		$ID = $line;
		$cnt++;
	}
	else{
		$seq .= $line;
	}
	
	if($cnt == $seg){
		my $rfile = "./$dir/temp/split_input_$i.fa";
		
		unless(-e $rfile){
			open(my $rfh, ">", $rfile) or die;
			print $rfh $fa;
			close $rfh;
			
#			print "! output [$rfile]\n";
		}
#		else{
#			print "! [$rfile] already exists, skipping...\n";
#		}
		push(@sfiles, $rfile);
		
		$fa = "";
		$seg += $add;
		$i++;
	}
}
close $fh;

if($fa){
	my $rfile = "./$dir/temp/split_input_$i.fa";
	
	unless(-e $rfile){
		open(my $rfh, ">", $rfile) or die;
		print $rfh $fa;
		close $rfh;
		
#		print "! output [$rfile]\n";
	}
#	else{
#		print "! [$rfile] already exists, skipping...\n";
#	}
	push(@sfiles, $rfile);
	$i++;
}

print "! split [$cnt0] sequences into [$i] files\n";

return \@sfiles;
}


#----------------------------------------------------------
sub Split_fasta{
my $input = shift;
my $dir = shift;

open(my $fh, "<", $input) or die;
my $cnt = 0;
my $i = 0;
my $fa = "";
my $ID = "";
my $seq = "";
my $seg = 1000;
my @sfiles;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		unless($cnt == 0){
			$fa .= $ID."\n".$seq."\n";
			$ID = "";
			$seq = "";
		}
		$ID = $line;
		$cnt++;
	}
	else{
		$seq .= $line;
	}
	
	if($cnt == $seg){
		my $rfile = "./$dir/temp/split_input_$i.fa";
		
		unless(-e $rfile){
			open(my $rfh, ">", $rfile) or die;
			print $rfh $fa;
			close $rfh;
			
			print "! output [$rfile]\n";
		}
		else{
			print "! [$rfile] already exists, skipping...\n";
		}
		push(@sfiles, $rfile);
		
		$fa = "";
		$seg += 1000;
		$i++;
	}
}
close $fh;

if($fa){
	my $rfile = "./$dir/temp/split_input_$i.fa";
	
	unless(-e $rfile){
		open(my $rfh, ">", $rfile) or die;
		print $rfh $fa;
		close $rfh;
		
		print "! output [$rfile]\n";
	}
	else{
		print "! [$rfile] already exists, skipping...\n";
	}
	push(@sfiles, $rfile);
	
	$fa = "";
	$seg += 1000;
	$i++;
}

return \@sfiles;
}


#----------------------------------------------------------
sub Check_num{
my $files = shift;

my $cnt = 0;
foreach my $file (@{$files}){
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line =~ />/){
			$cnt++;
		}
	}
	close $fh;
	print "! [$cnt] entries in [$file]\n";
}
print "! total [$cnt] entries\n";

return $cnt;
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
sub File_select{

my @files2;
my $q1;
my @files = glob("*");

foreach my $file (@files){
	if($file =~ /\.fasta/ || $file =~ /\.fa/ || $file =~ /\.pep/){
		unless($file =~ /\.pl/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.bed/ || $file =~ /\.cds/ || $file =~ /\.gff/ || $file =~ /_dir/){
			push(@files2, $file);
		}
	}
}

print "---------------------------------------------------------------------\n";
my $cnt0 = 0;
foreach my $file (@files2){
	print "[$cnt0] $file\n";
	$cnt0++;
}
print "---------------------------------------------------------------------\n";

unless($q1){
	print "Select protein fasta file (0,1,4 or all): ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}

my $file_str = "";
if($q1 eq 'all' || $q1 =~ /a/i){
	print "[all]\n";
	$file_str = join(",", @files2);
}
else{
	print "\n! selected files\n";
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




