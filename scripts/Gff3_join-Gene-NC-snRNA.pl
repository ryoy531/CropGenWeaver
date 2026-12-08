#!/usr/bin/perl -w
use strict;
use warnings;
use Cwd;
use FindBin;
use Getopt::Long;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Gff3_join-Gene-NC-snRNA.pl version 1.01\n";
$version .= "last update: [2023\/12\/2]\n";
$version .= "copyright: Ryoichi Yano\n";

print $version;

#-------------------------------------------------------------------------------

my $script_path = $FindBin::Bin;
my $Gff3_changeprefix = $script_path."/Gff3_changeprefix.pl";
my $Gff3_combineFiles = $script_path."/Gff3_combineFiles.pl";
my $Gff3_changeColumn2 = $script_path."/Gff3_changeColumn2.pl";
my $Gff3_create_summary = $script_path."/Gff3_create_summary.pl";
my $Gff3_sorting = $script_path."/Gff3_sorting.pl";
#my $Gffread2seq = $script_path."/Gffread2seq.pl";

my $wpath = getcwd();
my ($gff_gene, $gff_nc, $gff_sn, $prefix, $digit, $outfile, $attachChrID, $annover, $col2str, $genome, $help, $status);

GetOptions('--1=s' => \$gff_gene, '--2=s' => \$gff_nc, '--3=s' => \$gff_sn, '--prefix=s' => \$prefix, '--digit=i' => \$digit, '--fasta=s' => \$genome, '--output=s' => \$outfile, '--Gmark=s' => \$attachChrID, '--annover=i' => \$annover, '--col2str=s' => \$col2str, '--help' => \$help);

if($help){
	Help();
	goto END;
}
if(! -e $Gff3_changeprefix){
	print "! missing script [$Gff3_changeprefix]...\n";
	$status++;
}
if(! -e $Gff3_combineFiles){
	print "! missing script [$Gff3_combineFiles]...\n";
	$status++;
}
if(! -e $Gff3_create_summary){
	print "! missing script [$Gff3_create_summary]...\n";
	$status++;
}
if(! -e $Gff3_changeColumn2){
	print "! missing script [$Gff3_changeColumn2]...\n";
	$status++;
}

print "\n";
if(! $gff_gene){
	print "! missing Gff_gene...\n";
	$status++;
}
elsif(! -e $gff_gene){
	print "! missing [$gff_gene]...\n";
	$status++;
}
if(! $prefix){
	print "! missing prefix for gene ID...\n";
	$status++;
}
if(! $gff_nc){
	print "! Gff file for non-coding is not specified.\n";
	$gff_nc = "null";
}
elsif(! -e $gff_nc){
	print "! missing [$gff_nc]...\n";
	$status++;
}
if(! $gff_sn){
	print "! Gff file for small RNA is not specified.\n";
	$gff_sn = "null";
}
elsif(! -e $gff_sn){
	print "! missing [$gff_sn]...\n";
	$status++;
}
if(! $outfile){
	print "! missing output file name...\n";
}
elsif(-e $outfile){
	print "! Gff file [$outfile] already exists, once remove it...\n";
	system("rm $outfile");
}
if(! $genome){
	print "! genome fasta is not specified.\n";
	$genome = "null";
}
elsif(! -e $genome){
	print "! missing [$genome]...\n";
	$status++;
}
if($status){
	Help();
	goto END;
}

if(! defined $digit){
	print "! -d is not specified. Gene ID number digit will be [5]\n";
	$digit = 5;
}
elsif($digit ne '5' && $digit ne '6' && $digit ne '7'){
	$digit = 5;
}
if(! defined $attachChrID){
	print "! -G is not specified. Attach [G] between seq ID and gene number.\n";
	$attachChrID = "y";
}
elsif($attachChrID !~ /y/i && $attachChrID !~ /n/i){
	$attachChrID = "y";
}
if(! defined $annover){
	print "! -a is not specified. Not attach annotation version to the end of gene ID.\n";
	$annover = "null";
}
if(! defined $col2str){
	$col2str = "null";
}

my $log_file = "log_join-Gene-NC-snRNA.txt";
if(-e $log_file){
	system("rm $log_file");
}

my @CMD;
my @RG;
my @CP;
if($gff_gene ne 'null'){
	my ($rgff, $localgff, $cpgff) = SetGff($gff_gene);
	push(@RG, $rgff);
	push(@CP, $cpgff);
	push(@CMD, "perl $Gff3_changeprefix $localgff $prefix $attachChrID $digit $annover 1 y >> $log_file");
}
if($gff_nc ne 'null'){
	my ($rgff, $localgff, $cpgff) = SetGff($gff_nc);
	push(@RG, $rgff);
	push(@CP, $cpgff);
	push(@CMD, "perl $Gff3_changeprefix $localgff $prefix $attachChrID $digit $annover 2 y >> $log_file");
}
if($gff_sn ne 'null'){
	my ($rgff, $localgff, $cpgff) = SetGff($gff_sn);
	push(@RG, $rgff);
	push(@CP, $cpgff);
	push(@CMD, "perl $Gff3_changeprefix $localgff $prefix $attachChrID $digit $annover 3 y >> $log_file");
}

my $rgff_str = join(",", @RG);
my $cmd2 = "perl $Gff3_combineFiles $rgff_str pipe $outfile n >> $log_file";

foreach my $cmd (@CMD){
	print "! cmd=[$cmd]\n";
	if(system($cmd) != 0){
		print "! failed.\n";
		goto END;
	}
}
foreach my $cpgff (@CP){
	if($cpgff && $cpgff ne 'null'){
		system("rm $cpgff");
	}
}

print "! cmd=[$cmd2]\n";
if(system($cmd2) != 0){
	print "! failed.\n";
	goto END;
}

if($col2str ne 'null'){
	my $cmd3 = "perl $Gff3_changeColumn2 $outfile $col2str pipe >> $log_file";
	print "! cmd=[$cmd3]\n";
	if(system($cmd3) != 0){
		print "! failed.\n";
		goto END;
	}
}

my $cmd4 = "perl $Gff3_sorting $outfile pipe";
print "! cmd=[$cmd4]\n";
if(system($cmd4) != 0){
	print "! failed.\n";
	goto END;
}

my $cmd5 = "perl $Gff3_create_summary $outfile pipe";
print "! cmd=[$cmd5]\n";
if(system($cmd5) != 0){
	print "! failed.\n";
	goto END;
}

#if($genome ne 'null'){
#	my $cmd5 = "perl $Gffread2seq $outfile $genome y >> $log_file 2>&1";
#	print "! cmd=[$cmd5]\n";
#	if(system($cmd5) != 0){
#		print "! failed.\n";
#		goto END;
#	}
#	system("cat $log_file | grep \'num of transcript\'");
#}

END:{
	print "\n! End of script.\n\n";
}


################################################################################
#-------------------------------------------------------------------------------
sub Help{

my $help_command =<<"EOS";

Basic usage: 
  /path/to/Gff3_join-Gene-NC-snRNA.pl -1 [Gff_gene] -2 [Gff_non-coding] -3 [Gff_small_RNA] -p [GeneID_prefix] -d [GeneID_num_digit] -o [output_Gff] -a [anno_ver]

--1 or -1       : Gff file for gene (mandatory)
--2 or -2       : Gff file for non-coding (can be absent)
--3 or -3       : Gff file for small RNA (can be absent)
--prefix or -p  : New prefix for gene ID [e.g. \'NEWPREF\'xxxxx]
--digit or -d   : Digit for gene ID numbering [e.g. NREPREF01G\'01234\'] (either 5/6/7)
--Gmark or -G   : Attach Chr number + 'G' to gene ID [e.g. NREPREF\'01G\'xxxxx] (default: y)
--annover or -a : Annotation version string [e.g. NREPREFxxGxxxxx\'.1\'] (default null)
--col2str or -c : Column.2 string (e.g. institute name, default null)
--fasta or -f   : genome fasta (can be absent)

EOS

print $help_command;

}


#-------------------------------------------------------------------------------
sub SetGff{
my $file = shift;

my $fname;
my $cpgff = "null";
if($file =~ /\//){
	my @D = split(/\//, $file);
	my $nD = @D;
	$fname = $D[$nD - 1];
	if(! -e $fname){
#		print "! once copy [$file] to cwd...\n";
		system("cp $file $fname");
		$cpgff = $fname;
	}
}
else{
	$fname = $file;
}

my $rfile = $fname;
$rfile =~ s/\.gff3//;
$rfile =~ s/\.gff//;
$rfile .= "_rev.gff";		# must be same with Gff3_changeprefix.pl

return ($rfile, $fname, $cpgff);
}

