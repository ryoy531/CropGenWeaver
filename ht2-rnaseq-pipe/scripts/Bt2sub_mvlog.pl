#!/usr/bin/perl -w
use strict;
use warnings;

my $q = shift;
my $w_path = shift;
my $homedir = shift;
my $str = shift;
my $logdir = shift;

if(! $q || ! $w_path || ! $homedir || ! $str || ! $logdir){
	goto END;
}
unless(-e $logdir){
	system("mkdir $logdir");
}

my @F1 = glob("$w_path/*.sh*");
my @F2 = glob("$homedir/*.sh*");

foreach my $file (@F1){
	if($file && -e $file && $file =~ /$str/ && $file =~ /\.sh/){
		system("cp $file $logdir");
		system("rm $file");
	}
}
foreach my $file (@F2){
	if($file && -e $file && $file =~ /$str/ && $file =~ /\.sh\./){
		system("cp $file $logdir");
		system("rm $file");
	}
}

END:{
	$q = "null";
}

