#!/usr/bin/perl -w
use strict;
use warnings;

my $status_log = shift;		# log_status.txt
my $analysis = shift;
my $rfile = shift;
my $str = shift;

if($status_log && $rfile && $analysis && $str){
	LogStatus2($status_log, $rfile, "0", $analysis, $str);
}

############################################################################################
#-------------------------------------------------------------------------------------------
sub LogStatus2{
my ($status_log, $q, $num_repeat, $analysis, $str) = @_;

if($q){
	my($sec, $min, $hour, $day, $month, $year) = localtime;
	$month = $month +1;
	$year = $year + 1900;
	my $datetime = sprintf("[%04s/%02s/%02s] %02s:%02s:%02s", $year, $month, $day, $hour, $min, $sec);
	
	$str = "$datetime | [$analysis] : [$q] n=[$num_repeat] status=[$str]\n";
	open(my $rfh, ">>", $status_log);
	print $rfh $str;
	close $rfh;
}

}


