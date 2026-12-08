package Personal_common;

#---------------------------------------------------------------------
sub HashSpace2comma{
my $hash = shift;

my @APP = keys(%{$hash});
foreach my $app (@APP){
	$hash->{$app} =~ s/\s/,/g;
}

return $hash;
}


#---------------------------------------------------------------------
sub Comma2space{
my $str = shift;

$str =~ s/,/ /g;

return $str;
}

1
