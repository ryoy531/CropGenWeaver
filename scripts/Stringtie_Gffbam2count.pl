#!/usr/bin/perl -w
use strict;
use warnings;

my $gff = shift;
my $bam = shift;
my $cpu = shift;

if(! $gff || ! -e $gff){
	print "! missing target gff...\n";
	print "! usage: Stringtie_Gffbam2count.pl [gff] [bam] [cpu]";
	goto END;
}
if(! $bam || ! -e $bam){
	print "! missing target bam...\n";
	print "! usage: Stringtie_Gffbam2count.pl [gff] [bam] [cpu]";
	goto END;
}
if(! $cpu || $cpu =~ /\D/){
	$cpu = 1;
}

my @D = split(/\//, $gff);
my $nD = @D;
my $dir = "null";
my $prefix = "null";
if($nD > 1){
	my @revD;
	for(my $i = 0; $i <= $nD - 2; $i++){
		push(@revD, $D[$i]);
	}
	$dir = join("/", @revD);
	$prefix = $D[$nD - 1];
	$prefix =~ s/\.gff3//;
	$prefix =~ s/\.gff//;
	$prefix =~ s/ht2map_//;
	if($prefix =~ /_L00/){
		my @tmp = split(/_L00/, $prefix);
		$prefix = $tmp[0];
	}
	$prefix =~ s/Gmax_//g;
	$prefix =~ s/_nuclear//g;
	$prefix =~ s/_pseudomol//g;
	$prefix =~ s/_ver//g;
	$prefix =~ s/_v//g;
	$prefix =~ s/\.//g;
}
my $gff_prefix = $D[$nD - 1];
$gff_prefix =~ s/\.gff3//;
$gff_prefix =~ s/\.gff//;

my @B = split(/\//, $bam);
my $nB = @B;
my $bam_prefix = $B[$nB - 1];
$bam_prefix =~ s/\.bam//;

my $output = "stringtie_".$gff_prefix."_".$bam_prefix;
$output =~ s/Gmax_//g;
$output =~ s/_nuclear//g;
$output =~ s/_pseudomol//g;
$output =~ s/_ver//g;
$output =~ s/_v//g;
$output =~ s/\.//g;

my $gtf = "stringtie_".$gff_prefix."_".$bam_prefix.".gtf";
my $fpkm = "stringtie_FPKM_".$gff_prefix."_".$bam_prefix.".tsv";
if($dir ne 'null' && -e "./$dir" && $prefix ne 'null'){
	$output = "./$dir/".$output;
	$gtf = "./$dir/stringtie_".$gff_prefix."_".$bam_prefix.".gtf";
	$fpkm = "./$dir/stringtie_FPKM_".$gff_prefix."_".$bam_prefix.".tsv";
}

print "\n";
print "! dir = [$dir]\n";
print "! bam = [$bam]\n";
print "! gff = [$gff]\n";
print "! fpkm = [$fpkm]\n";

my $cmd1 = "/usr/local/stringtie/stringtie $bam -p $cpu -G $gff -o $gtf -A $fpkm -b $output -e";

if(! -e $gtf){
	print "\n! [$cmd1]\n";
	system($cmd1);
}
else{
	print "\n! [$gtf] already exists...\n";
}

END:{
	print "\n";
}


