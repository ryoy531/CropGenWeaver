#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use Sys::Hostname;
use FindBin;

my $sif = shift;
my $lineage = shift;		# "/media/hdd0/share/busco5/embryophyta_odb12";
my $fasta = shift;
my $core = shift;

my $wpath = getcwd();
my $script_path = $FindBin::Bin;

my $err = 0;
if(! $sif || ! -e $sif){
	print "! missing singularity container...\n";
	$err++;
}
if(! $lineage || ! -e $lineage){
	print "! missing busco5 lineage path...\n";
	$err++;
}
if(! $fasta || ! -e $fasta){
	print "! missing fasta...\n";
	$err++;
}
if($err > 0){
	goto END;
}
if(! $core || $core =~ /\D/ || $core !~ /\d/){
	$core = 16;
}
elsif($core > 32){
	$core = 32;
}

my $path_fasta = $wpath."/".$fasta;
my @Path = split(/\//, $fasta);
my $nP = @Path;
$fasta = $Path[$nP - 1];

my $prefix = $fasta;
if($fasta =~ /\.fasta/){
	$prefix =~ s/\.fasta//;
}
elsif($fasta =~ /\.fa/){
	$prefix =~ s/\.fa//;
}

#-----------------------------------------------------//
my $dir = "busco5_".$prefix."_protein";
my @ODB = split(/\//, $lineage);
my $dir_odb0 = $ODB[0]."/";
if($ODB[1]){
	$dir_odb0 .= $ODB[1];
}
unless(-e $dir){
	my $cmd = "singularity exec --bind $dir_odb0,$wpath,$script_path $sif busco -c $core -i $fasta -o $dir -l $lineage -m prot --offline --config /usr/config/config.ini";
	print "\n! cmd=[$cmd]\n";
	system("$cmd");
}
else{
	print "\n! [$dir] already exists. skip busco...\n";
}
#-----------------------------------------------------//

END:{
	my $END = 1;
}


################################################################################
#-------------------------------------------------------------------------------
sub SAVE{
my $rfile = shift;
my $lines = shift;

if($lines){
	open(my $rfh, ">", $rfile) or die;
	print $rfh $lines;
	close $rfh;
	print "! output [$rfile]\n";
}

}


#-------------------------------------------------------------------------------
sub ADD{
my $rfile = shift;
my $lines = shift;

if($lines){
	open(my $rfh, ">>", $rfile) or die;
	print $rfh $lines;
	close $rfh;
}

}


