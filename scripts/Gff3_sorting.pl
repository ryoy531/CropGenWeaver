#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "Gff3_sorting.pl version 1.01\n";
$version .= "last update: [2022\/5\/19]\n";
$version .= "copyright: Ryoichi Yano\n";

#-------------------------------------------------------------------------------

my $gff3 = shift;
my $q = shift;

if(! $gff3 || ! -e $gff3 || ! $q){
	goto END;
}

unless($q){
	print "\nOK? (Y/n): ";
	$q = <STDIN>;
	$q =~ s/\n//;
	$q =~ s/\r//;
	unless($q){
		$q = "y";
	}
}

if($q =~ /y/i || $q =~ /pipe/i){
#	print "\n";
	my $rfile = $gff3;
	my $nfile = $gff3.".native";
	system("cp $gff3 $nfile");
	
	my $hgff = Get_hash_from_gff($nfile);
	my $hash = $hgff->{gff};
	my $GID = $hgff->{GID};
	my $g2t = $hgff->{g2t};
	my $AoGID = $hgff->{AoGID};
	
#	print "\n! preparing revised GFF...\n";
	my $r = "##gff-version 3\n";
	my $nrgid = {};
	foreach my $tmp (@{$AoGID}){
		my $gid = $tmp->[0];
		
		unless($g2t->{$gid}){
			print "! missing tid info for [$gid]\n";
			next;
		}
		
		my @TID = split(/\n/, $g2t->{$gid});
		my $num_TID = @TID;
		my @Npos;
		my $each_gff = "";
		my $i = 0;
		foreach my $tid (@TID){
			push(@Npos, $hash->{$tid}{tidpos0});
			push(@Npos, $hash->{$tid}{tidpos1});
			$each_gff .= $hash->{$tid}{transcript};
			$i++;
		}
		
		@Npos = sort {$a <=> $b} @Npos;
		my $npos0 = $Npos[0];
		@Npos = sort {$b <=> $a} @Npos;
		my $npos1 = $Npos[0];
		
		my @G = split(/\t/, $hash->{$gid}{gene});
		$G[3] = $npos0;
		$G[4] = $npos1;
		$r .= join("\t", @G)."\n";
		$r .= $each_gff;
	}
	
	SAVE($rfile, $r);
}

END:{
	if($q && $q !~ /pipe/i){
		print "\n! end of script.\n\n";
	}
}



################################################################################
#-------------------------------------------------------------------------------
sub Get_hash_from_gff{
my $gff3 = shift;

print "! reading gff3...\n";
open(my $fh, "<", $gff3) or die;
my $hash = {};
my $g2t = {};
my @GID;
my $cnt = 0;
my $AoGID = [];
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\#/){
		next;
	}
	$cnt++;
	
	my @A = split(/\t/, $line);
	unless($line){
#		print "! missing line at [$cnt]\n";
		next;
	}
	
	my @tag = split(/\;/, $A[8]);
	
	if($A[2] eq 'gene'){
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/ && $val !~ /ALT_ID/i){
				$gid = $val;
				$gid =~ s/ID\=//;
				last;
			}
		}
		
		push(@GID, $gid);
		$hash->{$gid}{gene} = $line;
		$hash->{$gid}{gidchr} = $A[0];
		$hash->{$gid}{gidpos0} = $A[3];
		$hash->{$gid}{gidpos1} = $A[4];
		
		my @tmp;
		push(@tmp, $gid);
		push(@tmp, $A[0]);
		push(@tmp, $A[3]);
		push(@{$AoGID}, \@tmp);
	}
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA' || $A[2] eq 'lncRNA'){
		my $tid;
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
			}
			elsif($val =~ /Parent\=/){
				$gid = $val;
				$gid =~ s/Parent\=//;
				last;
			}
		}
		
		if($hash->{$tid}{transcript}){
			print "! duplicated transcript header for [$tid]\n";
		}
		
		$g2t->{$gid} .= $tid."\n";
		$hash->{$tid}{gid} = $gid;
		$hash->{$tid}{strand} = $A[6];
		$hash->{$tid}{transcript} .= $line."\n";
		$hash->{$tid}{tidchr} = $A[0];
		$hash->{$tid}{tidpos0} = $A[3];
		$hash->{$tid}{tidpos1} = $A[4];
	}
	elsif($A[2] eq 'microRNA' || $A[2] eq 'rRNA' || $A[2] eq 'snoRNA' || $A[2] eq 'snRNA' || $A[2] eq 'SRP_RNA' || $A[2] eq 'tRNA'){
		my $tid;
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
			}
			elsif($val =~ /Parent\=/){
				$gid = $val;
				$gid =~ s/Parent\=//;
				last;
			}
		}
		
		$g2t->{$gid} .= $tid."\n";
		$hash->{$tid}{gid} = $gid;
		$hash->{$tid}{strand} = $A[6];
		$hash->{$tid}{otherRNA} .= $line."\n";
		$hash->{$tid}{transcript} .= $line."\n";
		$hash->{$tid}{tidchr} = $A[0];
		$hash->{$tid}{tidpos0} = $A[3];
		$hash->{$tid}{tidpos1} = $A[4];
	}
	elsif($A[2] eq 'exon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		my $gid = $hash->{$tid}{gid};
		
		$hash->{$tid}{exon} .= $line."\n";
		$hash->{$tid}{transcript} .= $line."\n";
	}
	elsif($A[2] eq 'CDS'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		my $gid = $hash->{$tid}{gid};
		
		$hash->{$tid}{CDS} .= $line."\n";
		$hash->{$tid}{transcript} .= $line."\n";
	}
	else{
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		my $gid = $hash->{$tid}{gid};
		
		$hash->{$tid}{other} .= $line."\n";
		$hash->{$tid}{transcript} .= $line."\n";
	}
}
close $fh;

print "! [$cnt] lines in [$gff3]\n";

my $num_gid = @{$AoGID};
print "! [$num_gid] gene ID in [$gff3]\n";

@{$AoGID} = sort {$a->[2] <=> $b->[2]} @{$AoGID};
@{$AoGID} = sort {$a->[1] cmp $b->[1]} @{$AoGID};

my $rhash = {};
$rhash->{gff} = $hash;
$rhash->{g2t} = $g2t;
$rhash->{AoGID} = $AoGID;

return $rhash;
}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;

open(my $fh, ">", $file) or die;
print $fh $str;
close $fh;

#print "! output [$file]\n";

}


#----------------------------------------------------------
sub File_select{
my $keyword = shift;
my $str = shift;

my @files2;
my $q1;

unless($keyword){
	print "\nEnter keyword for file search: ";
	$keyword = <STDIN>;
	$keyword =~ s/\n//;
	$keyword =~ s/\r//;
}

my @files = glob("*");

foreach my $file (@files){
	if($file =~ /$keyword/ || $file =~ /\.pep/){
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/){
			push(@files2, $file);
		}
	}
}

print "\n---------------------------------------------------------------------\n";
my $cnt0 = 0;
foreach my $file (@files2){
	print "[$cnt0] $file\n";
	$cnt0++;
}
print "---------------------------------------------------------------------\n";

unless($q1){
	print "Select $str: ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}

if($files2[$q1] && -e $files2[$q1]){
	print "[$files2[$q1]]\n";
}

return $files2[$q1];
}

