package Personal_annotg;
use Cwd;

#---------------------------------------------------------------------
sub Version{

my $ver = "1.04a";
my $lastupdate = "2026/8/3";
my $copyright = "R.Yano";

return ($ver, $lastupdate, $copyright);
}


#---------------------------------------------------------------------
sub Hash2apppath{
my ($rf, $hash) = @_;

my @App = keys(%{$hash});
@App = sort {$a cmp $b} @App;

my $l = "";
foreach my $app (@App){
	$hash->{$app} =~ s/,/ /g;
	$l .= $app."\t".$hash->{$app}."\n";
}
if($l){
	open(my $rfh, ">", $rf);
	print $rfh $l;
	close $rfh;
}

}


#---------------------------------------------------------------------
sub Search_singularity_app{
my ($hbinpath, $path_sif, $app, $wpath, $host, $HOME, $user, $token) = @_;

my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
}
if(defined $token){
	$tmp .= "_".$token;
}

my $cmd = "";
my $hapath = {};
if($path_sif && -e $path_sif){
	$cmd = "which singularity > $tmp 2>&1";
	if(system($cmd) != 0){
		print "! error : unable to find path of singularity...\n";
		$hbinpath->{err} += 1;
	}
	
	open(my $fh, "<", $tmp);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line){
			my @A = split(/\//, $line);
			my $numA = @A;
			if($A[$numA - 1] eq 'singularity'){
	#			print " [singularity] = [$line] <OK>\n";
				$hbinpath->{singularity} = $line;
				last;
			}
		}
	}
	close $fh;
	system("rm $tmp");
	
	if(! $hbinpath->{singularity} || ! -e $hbinpath->{singularity}){
		print " NOT found [singularity], please check PATH\n";
		$hbinpath->{err} += 1;
	}
}
else{
	$cmd = "which $app > $tmp 2>&1";
	if($app eq 'augustus-3.5.0'){
		$cmd = "which augustus | grep '3\\.5\\.\\0' > $tmp 2>&1";
	}
	if($app eq 'evidence_modeler' && -e '/usr/local/EVM-1.1.1/evidence_modeler.pl'){
		$cmd = "ls /usr/local/EVM-1.1.1/evidence_modeler.pl > $tmp 2>&1";
	}
	if($app eq 'EVM_to_GFF3' && -e '/usr/local/EVM-1.1.1/EvmUtils/EVM_to_GFF3.pl'){
		$cmd = "ls /usr/local/EVM-1.1.1/EvmUtils/EVM_to_GFF3.pl > $tmp 2>&1";
	}
	if(system($cmd) != 0){
		$cmd = "which $app".".pl > $tmp 2>&1";
		if(system($cmd) != 0){
			$cmd = "which $app".".sh > $tmp 2>&1";
			if(system($cmd) != 0){
				$cmd = "err";
			}
		}
	}
	if($cmd eq 'err'){
		print "! error : unable to find path of [$app]...\n";
	}
	
	open(my $fh, "<", $tmp);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line){
			my @A = split(/\//, $line);
			my $numA = @A;
			if($A[$numA - 1] eq $app || $A[$numA - 1] eq "$app.pl" || $A[$numA - 1] eq "$app.sh"){
				$hapath->{$app} = $line;
				last;
			}
			elsif($app eq 'augustus-3.5.0' && $line =~ /augustus/){
				$hapath->{$app} = $line;
				last;
			}
		}
	}
	close $fh;
	system("rm $tmp");
	
	if(! $hapath->{$app}){
		print " NOT found [$app], please check PATH\n";
		$hbinpath->{err} += 1;
	}
}

if($hapath->{$app} || ($path_sif && -e $path_sif && ! $hbinpath->{err}) ){
	$cmd = "";
	if($app eq 'vg'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app version > $tmp 2>&1";
		}
	}
	elsif($app eq 'bowtie2' || $app eq 'gatk' || $app eq 'hisat2' || $app eq 'stringtie' || $app eq 'minimap2' || $app eq 'sniffles' || $app eq 'matcher' || $app eq 'plink' || $app eq 'plink2' || $app eq 'vcftools' || $app eq 'lastal' || $app eq 'last-split' || $app eq 'lastdb' || $app eq 'busco' || $app eq 'miniprot' || $app eq 'cactus-pangenome'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} --version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app --version > $tmp 2>&1";
		}
	}
	elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} --version | grep $app > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app --version | grep $app > $tmp 2>&1";
		}
	}
	elsif($app eq 'gffread' || $app eq 'hisat2_extract_splice_sites.py' || $app eq 'htseq-count' || $app eq 'clustalw' || $app eq 'maf-convert' || $app eq 'hmmsearch' || $app eq 'cluster_gff' || $app eq 'collapse_partials' || $app eq 'polish_clusters' || $app eq 'spliced_bam2gff' || $app eq 'cmscan' || $app eq 'tRNAscan-SE'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} -h > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app -h > $tmp 2>&1";
		}
	}
	elsif($app eq 'blastn' || $app eq 'blastp' || $app eq 'blastx' || $app eq 'makeblastdb'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} -version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app -version > $tmp 2>&1";
		}
	}
	elsif($app eq 'gth'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} -version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif /usr/local/gth-1.7.0/bin/gth -version > $tmp 2>&1";
		}
	}
	elsif($app eq 'paftools.js'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif /opt/miniconda3/bin/k8 /opt/miniconda3/bin/paftools.js > $tmp 2>&1";
		}
	}
	elsif($app eq 'blat'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app > $tmp 2>&1";
		}
	}
	elsif($app eq 'blat2hints'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app.pl > $tmp 2>&1";
		}
	}
	elsif($app eq 'busco'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} -v > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app -v > $tmp 2>&1";
		}
	}
	elsif($app eq 'augustus-3.5.0'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} --version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif /usr/local/augustus-3.5.0/bin/augustus --version > $tmp 2>&1";
		}
	}
	elsif($app eq 'braker'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} --version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app.pl --version > $tmp 2>&1";
		}
	}
	elsif($app eq 'evidence_modeler'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif /usr/local/EVM-1.1.1/evidence_modeler.pl > $tmp 2>&1";
		}
	}
	elsif($app eq 'EVM_to_GFF3'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif /usr/local/EVM-1.1.1/EvmUtils/EVM_to_GFF3.pl > $tmp 2>&1";
		}
	}
	elsif($app eq 'interproscan'){
		if($hapath->{$app}){
			$cmd = "$hapath->{$app} -version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif $app.sh -version > $tmp 2>&1";
		}
	}
	elsif($app =~ /jvarkit\.jar/){
		if($hapath->{$app}){
			$cmd = "java -jar $hapath->{$app} --version > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/ngstools/jvarkit.jar --version > $tmp 2>&1";
		}
	}
	elsif($app =~ /\.jar/){
		if($hapath->{$app}){
			$cmd = "java -jar $hapath->{$app} > $tmp 2>&1";
		}
		elsif($path_sif && -e $path_sif){
			$cmd = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/bin/$app > $tmp 2>&1";
		}
	}
	
	if($cmd){
		system($cmd);
		
		my @WD = split(/\//, $wpath);
		my $spath = "/".$WD[1];
		if($WD[2]){
			$spath .= "/".$WD[2];
		}
		
		my $app_judge = "false";
		open(my $fh, "<", $tmp);
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if(! $line || $line =~ /executable file not found/){
				next;
			}
			
			if($app eq 'vg' && $line =~ /vg version/){
				$line =~ s/vg version //;
				$line =~ s/ \"Annicco\"//;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'java' && $line =~ /openjdk /){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gatk' && $line =~ /The Genome Analysis Toolkit /){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'bowtie2' && $line =~ /bowtie2-align-s version/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
					$hbinpath->{bt2build} = "LC_ALL=C singularity exec --bind $spath $path_sif bowtie2-build";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'hisat2' && $app ne 'hisat2_extract_splice_sites.py' && $line =~ /hisat2-align-s version/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
					$hbinpath->{bt2build} = "LC_ALL=C singularity exec --bind $spath $path_sif hisat2-build";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'stringtie' && $line =~ /2.2.2/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix' || $app eq 'matcher'){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /plink/ && $line =~ /PLINK v\d{1}.\d{1}/){
				$line =~ s/PLINK v//;
				my @tmp = split(/\s/, $line);
				$line = $tmp[0];
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'vcftools' && $line =~ /VCFtools \(\d{1,2}\.\d{1,2}\.\d{1,2}\)/){
				$line =~ s/VCFtools \(//;
				$line =~ s/\)//;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'miniprot' && $line =~ /\d{1,2}\.\d{1,2}-r\d{1,3}/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gth' && $line =~ /gth \(GenomeThreader\) 1\.7\.0/){
				$line =~ s/gth \(GenomeThreader\) //;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'blat' && $line =~ /blat - Standalone BLAT v\. 35x1/){
				$line =~ s/blat - Standalone BLAT v\. //;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'blat2hints' && $line =~ /Usage: /){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app.pl";
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif( ($app eq 'lastal' || $app eq 'last-split' || $app eq 'lastdb') && ($line =~ /lastal \d{1,4}/ || $line =~ /last-split \d{1,4}/ || $line =~ /lastdb \d{1,4}/) ){
				$line =~ s/lastal //;
				$line =~ s/last-split //;
				$line =~ s/lastdb //;
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/g;
				
				if($hapath->{$app}){
					$hbinpath->{$app_prefix} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'minimap2' || $app eq 'sniffles'){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'hisat2_extract_splice_sites.py' && $line =~ /USAGE/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gffread' && $line =~ /USAGE/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'busco' && $line =~ /BUSCO \d{1}.\d{1}.\d{1}/){
				$line =~ s/BUSCO //;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'cactus-pangenome' && $line =~ /9.\d{1}.\d{1}/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/;
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'htseq-count' && $line =~ /version 2\./i){
				my @tmp = split(/version /, $line);
				$line = "ver. ".$tmp[1];
				my $appmod = 'htseq_count';
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$appmod}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$appmod});
				$hbinpath->{$appmod} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif( ($app eq 'blastn' || $app eq 'blastp' || $app eq 'blastx' || $app eq 'makeblastdb') && ($line =~ /blast\D{1}: \d{1}.\d{1,2}/ || $line =~ /makeblastdb: \d{1}.\d{1,2}/) ){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				
				my @tmp = split(/: /, $line);
				if($tmp[1]){
					print " [$app] = [$hbinpath->{$app}] <OK> ($tmp[1])\n";
					
					my @PD = split(/\s/, $hbinpath->{$app});
					$hbinpath->{$app} = join(",", @PD);
					
					$app_judge = "true";
					last;
				}
			}
			elsif($app eq 'clustalw' && $line =~ /CLUSTAL 2\./i){
				my @tmp = split(/ Multiple Sequence Alignments/, $line);
				$tmp[0] =~ s/CLUSTAL//gi;
				$tmp[0] =~ s/\s//g;
				$line = "ver. ".$tmp[0];
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'maf-convert' && $line =~ /Read MAF-format alignments/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/;
				
				if($hapath->{$app}){
					$hbinpath->{$app_prefix} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'paftools.js' && $line =~ /Usage: paftools.js/i){
				my $app_prefix = $app;
				$app_prefix =~ s/\./_/;
				
				if($hapath->{$app}){
					$hbinpath->{$app_prefix} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif /opt/miniconda3/bin/k8 /opt/miniconda3/bin/paftools.js";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'braker' && $line =~ /braker.pl version 3/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app.pl";
				}
				
				$line =~ s/braker\.pl version //;
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'cluster_gff' || $app eq 'collapse_partials' || $app eq 'polish_clusters' || $app eq 'spliced_bam2gff'){
				if($line =~ /USAGE/i){
					if($hapath->{$app}){
						$hbinpath->{$app} = $hapath->{$app};
					}
					else{
	
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
					}
					print " [$app] = [$hbinpath->{$app}] <OK>\n";
					
					my @PD = split(/\s/, $hbinpath->{$app});
					$hbinpath->{$app} = join(" ", @PD);
					
					$app_judge = "true";
					last;
				}
			}
			elsif($app eq 'hmmsearch' && $line =~ /HMMER 3\.\d/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				
				my @tmpL = split(/ \(/, $line);
				$tmpL[0] =~ s/\# //;
				print " [$app] = [$hbinpath->{$app}] <OK> ($tmpL[0])\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /augustus-3\.5\./ && $line =~ /AUGUSTUS \(3\./i){
				my $app_str = "/usr/local/augustus-3.3.2/bin/augustus";
				if($app =~ /augustus-3\.5\./){
					$app_str = "/usr/local/augustus-3.5.0/bin/augustus";
				}
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app_str";
				}
				
				$line =~ s/AUGUSTUS \(//;
				$line =~ s/\) is a gene prediction tool.//;
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				if($app =~ /augustus-3\.5\./){
					$hbinpath->{augustus350} = join(" ", @PD);
				}
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'evidence_modeler' && $line =~ /Evidence Modeler/i){
				my $app_str = "/usr/local/EVM-1.1.1/evidence_modeler.pl";
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app_str";
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'EVM_to_GFF3' && $line =~ /usage/i){
				my $app_str = "/usr/local/EVM-1.1.1/EvmUtils/EVM_to_GFF3.pl";
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app_str";
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'interproscan' && $line =~ /InterProScan version /i){
				my $app_str = "interproscan.sh";
				
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app_str";
				}
				
				$line =~ s/InterProScan version //;
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'busco' && $line =~ /BUSCO 5.8.3/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (5.8.3)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /blast./ && $line =~ /2\.10\.1/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (2.10.1+)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'blat' && $line =~ /Standalone BLAT v\. 35x1/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (35x1)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gth' && $line =~ /1\.7\.0/){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif timeout 6000 $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (1.7.0)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'cmscan' && $line =~ /INFERNAL 1\.1\.2/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (1.1.2)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'tRNAscan-SE' && $line =~ /tRNAscan-SE 2\.0\.6/i){
				if($hapath->{$app}){
					$hbinpath->{$app} = $hapath->{$app};
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif $app";
				}
				print " [$app] = [$hbinpath->{$app}] <OK> (2.0.6)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /jvarkit\.jar/ && $line =~ /55ae70c49/i){
				my $app_prefix = $app;
				$app_prefix =~ s/\.jar//;
				
				if($hapath->{$app}){
					$hbinpath->{$app_prefix} = "java -jar $hapath->{$app}";
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif java -jar /usr/local/ngstools/jvarkit.jar";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /\.jar/ && $line =~ /USAGE/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-0\.38\.jar//;
				$app_prefix =~ s/\.jar//;
				
				if($hapath->{$app}){
					$hbinpath->{$app_prefix} = "java -jar $hapath->{$app}";
				}
				else{
					$hbinpath->{$app} = "LC_ALL=C singularity exec --bind $spath $path_sif java -jar /usr/local/bin/$app";
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
		}
		close $fh;
		system("rm $tmp");
		
		if($app_judge eq 'false'){
			print " NOT found [$app], please check PATH\n";
			$hbinpath->{err} += 1;
		}
	}
	else{
		print " NOT found [$app], please check PATH\n";
		$hbinpath->{err} += 1;
	}
}

return $hbinpath;
}


#---------------------------------------------------------------------
sub Search_app2{
my ($hbin, $script_path, $HOME, $xp_wrapper, $user) = @_;

my @APP = keys(%{$hbin});
@APP = sort {$a cmp $b} @APP;
my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
}

#if($xp_wrapper == 0){
#	print "! checking PATH of required programs...\n";
#}

my $hash = {};
my $happ = {};
foreach my $app (@APP){
	my $Bin = $hbin->{$app};
	foreach my $bin (@{$Bin}){
		if($app =~ /\.sif/){
			system("ls $bin >> $tmp");
		}
		else{
			system("find $script_path | grep $bin | grep -v '4.1.8' > $tmp");
		}
		
		open(my $fh, "<", $tmp);
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			
			if($line){
				my @A = split(/\//, $line);
				my $numA = @A;
				if($A[$numA - 1] eq $bin){
					$hash->{$bin} = $line;
					last;
				}
			}
		}
		close $fh;
		system("rm $tmp");
		
		if(! $hash->{$bin} || ! -e $hash->{$bin}){
			system("which $bin > $tmp");
			open(my $fh, "<", $tmp);
			while(my $line = <$fh>){
				$line =~ s/\n//;
				$line =~ s/\r//;
				
				if($line && $line =~ /$bin/i){
					$hash->{$bin} = $line;
					last;
				}
			}
			close $fh;
			system("rm $tmp");
		}
	}
	
	foreach my $bin (@{$Bin}){
		if($hash->{$bin} && -e $hash->{$bin}){
			if($bin !~ /bowtie2/ && $bin !~ /samtools/ && $bin !~ /gatk/){
				if($xp_wrapper == 0){
					print " [$bin] = [$hash->{$bin}] <OK>\n";
				}
				$happ->{$app} = $hash->{$bin};
			}
			elsif($bin =~ /custom/){
				if($xp_wrapper == 0){
					print " [$bin] = [$hash->{$bin}] <OK>\n";
				}
				$happ->{$app} = $hash->{$bin};
			}
			elsif($bin =~ /bowtie2/){
				my $testcmd = "$hash->{$bin} --version > $tmp";
				system($testcmd);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($line && $line =~ /bowtie2-align-s version /i){
						my @tmp2 = split(/bowtie2-align-s version /, $line);
						my @tmp3 = split(/\./, $tmp2[1]);
						$appver = shift(@tmp3);
						$appver .= ".".join("", @tmp3);
						last;
					}
				}
				close $fh;
				system("rm $tmp");
				
				my @F = split(/\//, $hash->{$bin});
				my $numF = @F;
				$F[$numF - 1] = "bowtie2-build";
				$happ->{bt2build} = join("/", @F);
				unless(-e $happ->{bt2build}){
					$happ->{bt2build} = "bowtie2-build";
				}
				
				if($appver < 2.34){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use ver2.34 or later\n";
					}
					$hash->{err} += 1;
				}
				else{
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] <OK> (version $appver)\n";
					}
					$happ->{$app} = $hash->{$bin};
				}
			}
			elsif($bin =~ /samtools/){
				my $testcmd = "$hash->{$bin} --version > $tmp 2>&1";
				system($testcmd);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($line && $line =~ /samtools /i){
						my @tmp2 = split(/samtools /, $line);
						$appver = $tmp2[1];
						last;
					}
				}
				close $fh;
				system("rm $tmp");
				
				my @tmp = split(/\./, $appver);
				my $ntmp = @tmp;
				my @tmp2;
				for(my $i = 0; $i <= 1; $i++){
					push(@tmp2, $tmp[$i]);
				}
				$appver = join(".", @tmp2);
				
				if($appver < 1.10){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use ver1.10 or later\n";
					}
					$hash->{err} += 1;
				}
				else{
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] <OK> (version $appver)\n";
					}
					$happ->{$app} = $hash->{$bin};
				}
			}
			elsif($bin =~ /gatk/){
				my $testcmd1 = "$hash->{$bin} --version > $tmp 2>&1";
				my $tmp_bin = $hash->{$bin};
				$tmp_bin =~ s/gatk-4.6.1.0\/gatk/gatk-4.6.1.0\/gatk-package-4.6.1.0-local.jar/;
				my $testcmd2 = "$HOME/miniconda3/bin/java -jar $tmp_bin --version >> $tmp 2>&1";
				system($testcmd1);
				system($testcmd2);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($line && $line =~ /The Genome Analysis Toolkit/i){
						my @tmp2 = split(/v/, $line);
						my @tmp3 = split(/\./, $tmp2[1]);
						$appver = shift(@tmp3);
						$appver .= ".".join("", @tmp3);
					}
				}
				close $fh;
				system("rm $tmp");
				
				if($appver < 4.1){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use ver4.1 or later\n";
					}
					$hash->{err} += 1;
				}
				else{
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] <OK> (version $appver)\n";
					}
					$happ->{$app} = $hash->{$bin};
				}
			}
		}
		else{
			print " NOT found [$bin], please check PATH\n";
			$happ->{err} += 1;
		}
	}
}

return $happ;
}


#---------------------------------------------------------------------
sub Check_script_permission{
my $path = shift;
my $HOME = shift;
my $user = shift;

my $judge = 0;
my $tmp = "__tmp_cnDB_".$user."__";
#my $tmp = "$HOME/__tmp_cnDB";
system("ls -all $path > $tmp 2> /dev/null");
system("ls -all $path/scripts >> $tmp 2> /dev/null");
system("ls -all $path/bin >> $tmp 2> /dev/null");

unless(-e $tmp){
	print "! error : you don't have write permission in the current directory ...\n";
	$judge++;
}
else{
	open(my $fh, "<", $tmp);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		my @A = split(/\s/, $line);
		my $n = @A;
		my $permission = $A[0];
		my $file = $A[$n - 1];
		
		if($permission =~ /d/){
			next;
		}
		elsif($file =~ /\.pl/ || $file =~ /\.pm/ || $file =~ /bt2_batch/){
			if(-e "$path/$file"){
				$file = "$path/$file";
			}
			elsif(-e "$path/scripts/$file"){
				$file = "$path/scripts/$file";
			}
			
			if($permission !~ /-..x..x..x/ && $permission !~ /-..x....../){
				print "! error : change file permissions to executable : [$file ($permission)] ...\n";
				$judge++;
			}
		}
	}
	close $fh;
}

if(-e $tmp){
	system("rm $tmp");
}

return $judge;
}


#---------------------------------------------------------------------
sub PrintExec_mlines{
my $lines = shift;

my @L = split(/\n/, $lines);
my $err = 0;
foreach my $cmd (@L){
	if($cmd){
		print "! cmd=[$cmd]\n";
		if(system($cmd) != 0){
			$err++;
		}
	}
}

return $err;
}


#---------------------------------------------------------------------
sub PrintExec{
my $cmd = shift;

if($cmd){
	$cmd =~ s/\n//;
	print "! cmd=[$cmd]\n";
	if(system($cmd) != 0){
		return 1;
	}
	else{
		return 0;
	}
}

}


#---------------------------------------------------------------------
sub CommonHmacKey{

my $key = "7f3a9c2e8b41d6f0a5c9e73b2d184f6c91e4a8b7c3d0f5e6a2b9c1d8e7f0a4";

return $key;
}


#---------------------------------------------------------------------
sub Getgroup{
my $user = shift;

my $hash = {};
if(defined $user){
	while (my @grp = getgrent()) {
	    my ($name, $passwd, $gid, $members) = @grp;
		
	    if ($members =~ /\b\Q$user\E\b/) {
#	        print "$name ($gid)\n";
			$hash->{$name} = 1;
	    }
	}
}

return $hash;
}


#---------------------------------------------------------------------
sub Grpestimae{
my $path = shift;
my $host = shift;

my @D = split(/\//, $path);
my $dname = "null";
if($host && $host eq 'cgrp'){
	$dname = "cgrp";
}
elsif(defined $D[2]){
	$dname = $D[2];
}

return $dname;
}


#---------------------------------------------------------------------
sub Prefix{
my $path = shift;

my @D = split(/\//, $path);
my $fname = pop(@D);
$fname =~ s/\.fasta\.gz//;
$fname =~ s/\.fa\.gz//;
$fname =~ s/\.gff3\.gz//;
$fname =~ s/\.gff\.gz//;
$fname =~ s/\.vcf\.gz//;
$fname =~ s/\.csv\.gz//;
$fname =~ s/\.tsv\.gz//;
$fname =~ s/\.txt\.gz//;
$fname =~ s/\.giraffe\.gbz//;
$fname =~ s/\.gbz//;
$fname =~ s/\.fasta//;
$fname =~ s/\.fa//;
$fname =~ s/\.gff3//;
$fname =~ s/\.gff//;
$fname =~ s/\.vcf//;
$fname =~ s/\.csv//;
$fname =~ s/\.tsv//;
$fname =~ s/\.txt//;

return $fname;
}


#---------------------------------------------------------------------
sub UsrAddr{
my $user = shift;
my $script_path = shift;

my $hash = {};
if(! $user || ! $script_path || ! -e $script_path){
	return $hash;
}

my $list = $script_path."/../sndms-usrlist.tsv";
if(! -e $list){
	return $hash;
}
else{
	open(my $fh, "<", $list) or return $hash;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line){
			my @A = split(/\t/, $line);
			if($A[0] && $A[1] && $A[1] =~ /\@/){
				$hash->{$A[0]} = $A[1];
			}
		}
	}
	close $fh;
}

return $hash;
}


#---------------------------------------------------------------------
sub FormatPath{
my $path = shift;

my @Chars = split(//, $path);
my $lastchar = pop(@Chars);
if($lastchar && $lastchar eq '/'){
	$path = join("", @Chars);
}

return $path;
}


#---------------------------------------------------------------------
sub SetEVMweights{
my $rfile = shift;

my $params =<<"EOS";
PROTEIN gth 1
TRANSCRIPT StringTie 10
ABINITIO_PREDICTION AUGUSTUS 8
EOS

open(my $rfh, ">", $rfile);
print $rfh $params;
close $rfh;

}


#---------------------------------------------------------------------
sub Find_addcand_gene{
my ($gff0prefix, $p0, $BST, $hbuscos, $tmp_rgff7s, $pseudo_rtpmd) = @_;

my $hash = $hbuscos->{busco};
my @BID = keys(%{$hash});
@BID = sort {$a cmp $b} @BID;

my $AoCand = [];
my $cnt_p0 = 0;
my $cnt_add = 0;
foreach my $bid (@BID){
	if($hash->{$bid}{$p0}){
		$cnt_p0++;
		next;
	}
	else{
		my $AoA = [];
		foreach my $each_buscoinfo (@{$BST}){
			my @B = split(/\t/, $each_buscoinfo);
			my $prefix = $B[0];
			my $gff = $B[2];
			
			if($hash->{$bid}{$prefix}){
				my @L = split(/\n/, $hash->{$bid}{$prefix});
				foreach my $line (@L){
					$line .= "\t".$prefix."\t".$bid;
					my @A = split(/\t/, $line);
					push(@{$AoA}, \@A);
				}
			}
		}
		if(@{$AoA}){
			@{$AoA} = sort {$b->[3] <=> $a->[3]} @{$AoA};
			my $topcand = $AoA->[0];
	#		print " - $bid | $topcand->[2] | $topcand->[5]\n";
			push(@{$AoCand}, $topcand);
			$cnt_add++;
		}
	}
}

print "! [$cnt_p0] busco ID present in [$gff0prefix]\n";
print "! [$cnt_add] are missing but found in other GFFs\n";

if($cnt_add > 0){
	my $hgff = {};
	foreach my $each_buscoinfo (@{$BST}){
		my @B = split(/\t/, $each_buscoinfo);
		my $prefix = $B[0];
		my $gff = $B[2];
		
		print " - reading GFF for [$prefix]...\n";
		open(my $fh, "<", $gff) or die;
		my $g2t = {};
		my $t2g = {};
		my $cnt = 0;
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
					if($val =~ /ID\=/){
						$gid = $val;
						$gid =~ s/ID\=//;
					}
				}
				
				$hgff->{$prefix}{$gid}{header} = $line."\n";
				$hgff->{$prefix}{$gid}{data} .= $line."\n";
				$hgff->{$prefix}{$gid}{Chr} = $A[0];
				$hgff->{$prefix}{$gid}{pos0} = $A[3];
				$hgff->{$prefix}{$gid}{pos1} = $A[4];
			}
			elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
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
					}
					if(defined $gid && defined $tid){
						last;
					}
				}
				
				$hgff->{$prefix}{t2g}{$tid} = $gid;
				$hgff->{$prefix}{g2t}{$gid} .= $tid."\n";
				$hgff->{$prefix}{$gid}{data} .= $line."\n";
				$hgff->{$prefix}{$tid}{Chr} = $A[0];
				$hgff->{$prefix}{$tid}{method} = $A[1];
				$hgff->{$prefix}{$tid}{trdata} .= $line."\n";
				$hgff->{$prefix}{$tid}{trpos} .= $A[3]."\n";
				$hgff->{$prefix}{$tid}{trpos} .= $A[4]."\n";
			}
			elsif($A[2] eq 'exon' || $A[2] eq 'CDS' || $A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
				my $tid;
				foreach my $val (@tag){
					if($val =~ /Parent\=/){
						$tid = $val;
						$tid =~ s/Parent\=//;
					}
					if(defined $tid){
						last;
					}
				}
				
				if($hgff->{$prefix}{t2g}{$tid}){
					my $gid = $hgff->{$prefix}{t2g}{$tid};
					$hgff->{$prefix}{$gid}{data} .= $line."\n";
				}
				$hgff->{$prefix}{$tid}{trdata} .= $line."\n";
				$hgff->{$prefix}{$tid}{trpos} .= $A[3]."\n";
				$hgff->{$prefix}{$tid}{trpos} .= $A[4]."\n";
			}
		}
		close $fh;
	}
	
	my $nadd = 0;
	my $sgff = "";
	my $tmptpm = "gene_id\tsample1\tsample2\tsample3\n";
	foreach my $cand (@{$AoCand}){
		my $tid = $cand->[2];
		my $prefix = $cand->[5];
		my $bid = $cand->[6];
		
		if($hgff->{$prefix}{$tid}{trdata} && $hgff->{$prefix}{t2g}{$tid}){
			my $gid = $hgff->{$prefix}{t2g}{$tid};
			my $Chr = $hgff->{$prefix}{$tid}{Chr};
			my @Trpos = split(/\n/, $hgff->{$prefix}{$tid}{trpos});
			@Trpos = sort {$a <=> $b} @Trpos;
			my $min_pos = $Trpos[0];
			@Trpos = sort {$b <=> $a} @Trpos;
			my $max_pos = $Trpos[0];
			
			my $ngid = "suppgn".$nadd;
			my $ntid = "suppgn".$nadd.".t1";
	#		print " - $bid | $gid -> $ngid | $tid -> $ntid\n";
			
			$hgff->{$prefix}{$tid}{trdata} =~ s/$tid/$ntid/g;
			$hgff->{$prefix}{$tid}{trdata} =~ s/$gid/$ngid/g;
			$sgff .= "$Chr\t$hgff->{$prefix}{$tid}{method}\tgene\t$min_pos\t$max_pos\t.\t-\t.\tID=$ngid\n";
			$sgff .= $hgff->{$prefix}{$tid}{trdata}."\n";
			$nadd++;
			
			$tmptpm .= "$ngid,1000,1000,1000\n";
		}
	}
	print "! found [$nadd] genes as supplement\n";
	
	if($sgff){
		open(my $rfh, ">", $tmp_rgff7s);
		print $rfh $sgff;
		close $rfh;
		print "! output [$tmp_rgff7s]\n";
	}
	if($tmptpm){
		open(my $rfh, ">", $pseudo_rtpmd);
		print $rfh $tmptpm;
		close $rfh;
	}
	return $nadd;
}

return 0;
}


#---------------------------------------------------------------------
sub Read_buscotable{
my $file = shift;
my $prefix = shift;
my $hash = shift;

if(-e $file){
	print " - collecting data from [$prefix]...\n";
	open(my $fh, "<", $file);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line || $line =~ /\#/){
			next;
		}
		
	#	# Busco id      Status  Sequence        Score   Length
	#	1064at3193      Complete        g172410.t1      222.8   121
	#	2466at3193      Complete        g145975.t1      411.5   210
		
		my @A = split(/\t/, $line);
		my $nA = @A;
		if($A[0] && $A[2] && $A[3] && $A[4]){
			if($A[1] eq 'Complete' || $A[1] eq 'Duplicated'){
				$hash->{busco}{$A[0]}{$prefix} .= join("\t", @A)."\n";
				$hash->{gid}{$prefix}{$A[2]} = $A[0];
			}
		}
	}
	close $fh;
}
else{
	print " - unable to collect busco data for [$prefix], skip...\n";
}

return $hash;
}


#---------------------------------------------------------------------
sub Prep_combinedlist_RNAseq{
my $str = shift;
my $rfile = shift;
my $wpath = shift;

my @FS = split(/\;/, $str);
my $nf = @FS;
if($nf == 1){
	if(! -e $FS[0] && -e "$wpath/$FS[0]"){
		$FS[0] = "$wpath/$FS[0]";
	}
	if(system("cp $FS[0] $rfile") != 0){
		print "! error: failed to cp [$FS[0]] to [$rfile]...\n";
		die;
	}
}
else{
	for(my $i = 0; $i < $nf; $i++){
		if(! -e $FS[$i] && -e "$wpath/$FS[$i]"){
			$FS[$i] = "$wpath/$FS[$i]";
		}
		if($i == 0){
			if(system("cp $FS[$i] $rfile") != 0){
				print "! error: failed to cp [$FS[0]] to [$rfile]...\n";
				die;
			}
		}
		else{
			if(system("cat $FS[$i] | grep -v '#' >> $rfile") != 0){
				print "! error: failed to cat [$FS[0]] to [$rfile]...\n";
				die;
			}
		}
	}
}

}


#---------------------------------------------------------------------
sub PrepCMDs{
my $file = shift;
my $script_path = shift;

#	genome	config	cpu_default	expected_gene_number	prefix_geneID	digit_geneID	annotation_version	result_GFF	col2_GFF
#	Gmax_Gedenshirazu_pseudomol_v3.02_nuclear.fasta	config.tsv	64	60000	GlymaJGDS.	5	1	auto	NARO
#	Gmax_L77-1794_pseudomol_v3.02_nuclear.fasta	config.tsv	64	60000	GlymaL771794.	5	1	auto	NARO

print "\n! preparing command lines...\n";
open(my $fh, "<", $file);
my $hash = {};
my $hi = {};
my @H;
my @F;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if(! $line){
		next;
	}
	my @A = split(/\t/, $line);
	my $nA = @A;
	if($line =~ /config/ && $line =~ /prefix/){
		for(my $i = 0; $i < $nA; $i++){
			$hi->{$i} = $A[$i];
		}
		@H = @A;
	}
	elsif(@H){
		if($hash->{$A[0]}){
			next;
		}
		for(my $i = 0; $i < $nA; $i++){
			my $info = $hi->{$i};
			$hash->{$A[0]}{$info} = $A[$i];
		}
		push(@F, $A[0]);
	}
}
close $fh;

my $cmds = "";
my $errall = 0;
foreach my $fasta (@F){
	if($hash->{$fasta}{outdir} && $hash->{$fasta}{outdir} eq 'auto'){
		my $tmp = $fasta;
		$tmp =~ s/\.fasta//;
		$tmp =~ s/\.fa//;
		$tmp =~ s/_pseudomol_/_/;
		$hash->{$fasta}{outdir} = "annotGenome_".$tmp;
	}
	
	if($hash->{$fasta}{result_GFF} && $hash->{$fasta}{result_GFF} eq 'auto'){
		my $tmp;
		if($fasta =~ /_pseudomol_/){
			$tmp = $fasta;
			$tmp =~ s/_nuclear\.fasta//;
			$tmp =~ s/_nuclear\.fa//;
			$tmp =~ s/\.fasta//;
			$tmp =~ s/\.fa//;
			my @B = split(/_pseudomol_/, $tmp);
			$tmp = $B[0]."_".$B[1]."_originalID.gff";
		}
		if(! $tmp){
			print "! error : cannot define result_GFF for [$fasta]...\n";
			die;
		}
		else{
			print "! result_GFF for [$fasta] -> [$tmp]\n";
			$hash->{$fasta}{result_GFF} = $tmp;
		}
	}
	
	my $err = 0;
	if(! $hash->{$fasta}{config}){
		print "! error : missing [config] for [$fasta]...\n";
		$err++;
	}
	if(! $hash->{$fasta}{expected_gene_number}){
		print "! error : missing [expected_gene_number] for [$fasta]...\n";
		$err++;
	}
	if(! $hash->{$fasta}{cpu_default}){
		print "! error : missing [cpu_default] for [$fasta]...\n";
		$err++;
	}
	if(! $hash->{$fasta}{digit_geneID}){
		print "! error : missing [digit_geneID] for [$fasta]...\n";
		$err++;
	}
	if(! $hash->{$fasta}{annotation_version}){
		print "! error : missing [annotation_version] for [$fasta]...\n";
		$err++;
	}
	if(! $hash->{$fasta}{col2_GFF}){
		print "! error : missing [col2_GFF] for [$fasta]...\n";
		$err++;
	}
	if(! $hash->{$fasta}{prefix_geneID}){
		print "! error : missing [prefix_geneID] for [$fasta]...\n";
		$err++;
	}
	if(! $hash->{$fasta}{result_GFF}){
		print "! error : missing [result_GFF] for [$fasta]...\n";
		$err++;
	}
	if($err == 0){
		$cmds .= "$script_path/pipe_annotGenome.pl run -g $fasta -c $hash->{$fasta}{config} -o $hash->{$fasta}{outdir} -e $hash->{$fasta}{expected_gene_number} -t $hash->{$fasta}{cpu_default} -d $hash->{$fasta}{digit_geneID} -a $hash->{$fasta}{annotation_version} -i $hash->{$fasta}{col2_GFF} -p $hash->{$fasta}{prefix_geneID} -r $hash->{$fasta}{result_GFF}";
		
		if($hash->{$fasta}{sweep_gabbage} && $hash->{$fasta}{sweep_gabbage} =~ /y/){
			$cmds .= " --sweepbam";
		}
		if($hash->{$fasta}{use_braker3} && $hash->{$fasta}{use_braker3} =~ /n/){
			$cmds .= " --wo_braker";
		}
		elsif($hash->{$fasta}{use_braker} && $hash->{$fasta}{use_braker} =~ /n/){
			$cmds .= " --wo_braker";
		}
		$cmds .= "\n";
	}
	else{
		$errall++;
	}
}
if($errall > 0){
	die;
}

$file =~ s/\.tsv//;
$file =~ s/\.txt//;
my $rfile = "cmd_batch_annotGenome_".$file.".sh";

open(my $rfh, ">", $rfile);
print $rfh $cmds;
close $rfh;
print "! output [$rfile]\n";

}


#---------------------------------------------------------------------
sub Fix_proteinseq{
my $fasta = shift;

#print "! reading [$fasta]...\n";
open(my $fh, "<", $fasta);
my $ID;
my $seq;
my $r;
my $nr = {};
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\>/){
		if($seq){
			$r .= ">".$ID."\n".$seq;
		}
		
		$ID = $line;						#transcript ID
		$ID =~ s/\>//;
		$seq = "";
		
		if($ID =~ /\.t/){
			my @tmp = split(/\.t/, $ID);	#gene ID
			$nr->{$tmp[0]} = 1;
		}
		$cnt++;
	}
	else{
		$line =~ s/\.//g;
		if($line){
			$seq .= $line."\n";
		}
	}
}
close $fh;

if($seq){
	$r .= ">".$ID."\n".$seq;
}

my @NR = keys(%{$nr});
my $numNR = @NR;

#print "! [$fasta] | [$cnt] sequences with [$numNR] genes found.\n";

open(my $rfh, ">", $fasta);
print $rfh $r;
close $rfh;

}


#---------------------------------------------------------------------
sub LnHt2index{
my ($refseq, $subdir) = @_;

my $pref = $refseq;
$pref =~ s/\.fasta//;
$pref =~ s/\.fa//;

my @F = glob("../$subdir/$pref.*.ht2");
foreach my $file (@F){
	system("ln -s $file ./ > /dev/null 2>&1");
}

}


#---------------------------------------------------------------------
sub LnBAMs{
my ($BAM, $subdir) = @_;

foreach my $bam (@{$BAM}){
	my $bai = $bam;
	$bai =~ s/\.bam/\.bai/;
	if(! -l $bam && -e "../$subdir/$bam"){
		system("ln -s ../$subdir/$bam ./");
	}
	if(! -l $bai && -e "../$subdir/$bai"){
		system("ln -s ../$subdir/$bai ./");
	}
}

}


#---------------------------------------------------------------------
sub NrAddArray{
my ($A, $B) = @_;

my $hash = {};
foreach my $str (@{$A}){
	$hash->{$str} = 1;
}
foreach my $str (@{$B}){
	if(! $hash->{$str}){
		push(@{$A}, $str);
	}
}

return $A;
}


#---------------------------------------------------------------------
sub Rm{
my $file = shift;

if(defined $file && -e $file){
	print " - once remove [$file]...\n";
	system("rm -R $file");
}

}


#---------------------------------------------------------------------
sub File2prefix{
my $str = shift;

$str =~ s/\.fasta//;
$str =~ s/\.fa//;
$str =~ s/\.gff3//i;
$str =~ s/\.gff//i;

return $str;
}


#---------------------------------------------------------------------
sub Space2comma{
my $str = shift;

$str =~ s/\s/,/g;

return $str;
}


#---------------------------------------------------------------------
sub Comma2space{
my $str = shift;

$str =~ s/,/ /g;

return $str;
}


#---------------------------------------------------------------------
sub Path2name{
my $path = shift;

my @D = split(/\//, $path);
my $nD = @D;

return $D[$nD - 1];
}


#---------------------------------------------------------------------
sub Sing2Binpath{
my $path = shift;

my @D = split(/\s/, $path);
my $nD = @D;
my @B = split(/\//, $D[$nD - 1]);
pop(@B);
my $bin = join("/", @B);

return $bin;
}


#---------------------------------------------------------------------
sub Fpath{
my ($wpath, $file) = @_;

if($file && $file ne 'null' && $file ne 'false'){
	my $fpath = $file;
	my @Char = split(//, $file);
	if($Char[0] ne '/'){
		my @D = split(/\//, $file);
		my $nD = @D;
		if($D[0] eq '.'){
			my @RD;
			for(my $i = 1; $i < $nD; $i++){
				push(@RD, $D[$i]);
			}
			$fpath = $wpath."/".join("\/", @RD);
		}
		else{
			$fpath = $wpath."/".join("\/", @D);
		}
	}
	
	if(! -e $fpath){
		print "! error : unable to set full path for [$file] [$fpath]...\n";
		die;
	}
	return $fpath;
}
else{
	return $file;
}

#print " [$file] > [$fpath]\n";

}


#---------------------------------------------------------------------
sub Read_sw{
my $file = shift;
my $proc = shift;

my $sw = "on";
if($proc && $file && -e $file){
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		my @A = split(/\t/, $line);
		if($A[0] && $A[1]){
			if($A[0] eq $proc){
				if($A[1] =~ /off/i){
					$sw = "off";
				}
			}
		}
	}
	close $fh;
}

return $sw;
}


#---------------------------------------------------------------------
sub Set_sw{
my $rfile = shift;

my $str =<<"EOS";
hisat2	on
augustus	on
braker	on
gth	on
EVM	on
EOS

open(my $rfh, ">", $rfile);
print $rfh $str;
close $rfh;

}


#---------------------------------------------------------------------
sub MkDir{
my $wdir = shift;

if($wdir){
	if(! -d $wdir){
		if(system("mkdir $wdir") != 0){
			print "! error : failed to create [$wdir]...\n";
			die;
		}
		else{
			print "! created [$wdir]\n";
		}
	}
	else{
		print "! directory [$wdir] already present\n";
	}
}

}


#---------------------------------------------------------------------
sub Purge_STtranscripts{
my $file = shift;
my $th = shift;

if($file && -e $file){
	print "! selecting seq with <= [$th] bp in [$file]...\n";
	open(my $fh, "<", $file) or die;
	my $ID = "";
	my $seq = "";
	my $rfasta = "";
	my $cnt_select = 0;
	my $cnt_skip = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		if($line =~ /\>/){
			if($ID && $seq){
				my $len = length($seq);
				if($len <= $th){
					$rfasta .= ">".$ID."\n".$seq."\n";
					$cnt_select++;
				}
				else{
					$cnt_skip++;
				}
			}
			
			$ID = $line;
			my @tmp = split(/\s/, $line);
			$ID = $tmp[0];
			$ID =~ s/\>//;
			$seq = "";
		}
		else{
			$seq .= $line;
		}
	}
	close $fh;
	
	if($ID && $seq){
		my $len = length($seq);
		if($len <= $th){
			$rfasta .= ">".$ID."\n".$seq."\n";
		}
	}
	
	open(my $rfh, ">", $file);
	print $rfh $rfasta;
	close $rfh;
	print "! [$cnt_select] kept, [$cnt_skip] omitted\n";
}

}


#---------------------------------------------------------------------
sub OnlyOneFQ{
my $hash = shift;

my @K = keys(%{$hash});
@K = sort {$a cmp $b} @K;

my @R;
foreach my $i (@K){
	if($hash->{$i}{R1} && $hash->{$i}{R1} ne '-'){
		push(@R, $hash->{$i}{R1});
	}
	if($hash->{$i}{R2} && $hash->{$i}{R2} ne '-'){
		push(@R, $hash->{$i}{R2});
	}
}

my $r = $R[0];

return $r;
}


#---------------------------------------------------------------------
sub Read_mergelog{
my $file = shift;

if($file && -e $file){
	open(my $fh, "<", $file) or die;
	my $hash = {};
	my $sw = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		if($sw == 1){
			if($line =~ /integrating gff data.../ || $line =~ /End of/){
				$sw = 2;
			}
			else{
				$line =~ s/! / - /;
				print "$line\n";
			}
		}
		if($line =~ /searching for genes that are absent in/){
			$sw = 1;
		}
	}
	close $fh;
}

}


#---------------------------------------------------------------------
sub Read_Gff3_create_summary{
my $file = shift;

if($file && -e $file){
	open(my $fh, "<", $file) or die;
	my $hash = {};
	my $sw = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line || $line =~ /gff,protein coding gene,/){
			next;
		}
		my @A = split(/,/, $line);
		print " - Finally, [$A[1]] protein-coding genes and [$A[2]] transcripts in [$A[0]]\n";
		last;
	}
	close $fh;
}

}


#---------------------------------------------------------------------
sub Read_busco_log{
my $file = shift;

print "! busco5 benchmark result...\n";
if($file && -e $file){
	open(my $fh, "<", $file) or die;
	my $hash = {};
	my $sw = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		if($sw == 1 && $line !~ /\[/){
			my @A;
			my $class = "";
			if($line =~ /Complete BUSCOs/){
				@A = split(/Complete BUSCOs/, $line);
				$class = "C";
			}
			elsif($line =~ /Complete and single-copy BUSCOs/){
				@A = split(/Complete and single-copy BUSCOs/, $line);
				$class = "S";
			}
			elsif($line =~ /Complete and duplicated BUSCOs/){
				@A = split(/Complete and duplicated BUSCOs/, $line);
				$class = "D";
			}
			elsif($line =~ /Fragmented BUSCOs/){
				@A = split(/Fragmented BUSCOs/, $line);
				$class = "F";
			}
			elsif($line =~ /Missing BUSCOs/){
				@A = split(/Missing BUSCOs/, $line);
				$class = "M";
			}
			elsif($line =~ /Total BUSCO groups searched/){
				@A = split(/Total BUSCO groups searched/, $line);
				$class = "T";
				$sw = 0;
			}
			
			if($A[0]){
				$A[0] =~ s/\|//g;
				$A[0] =~ s/\s//g;
				$hash->{$class} = $A[0];
			}
		}
		if($line =~ /Results from dataset embryophyta_odb/){
			$sw = 1;
		}
	}
	close $fh;
	
	my $pcnt_C = sprintf("%.1f", $hash->{C} / $hash->{T} * 100);
	print " Total: $hash->{T} | C: $hash->{C} ($pcnt_C \%) | single: $hash->{S} | duplicated: $hash->{D} | F: $hash->{F} | M: $hash->{M}\n";
}

}


#---------------------------------------------------------------------
sub CheckBAM{
my $file = shift;

my $judge = "yet";
my @BAM;
my @GTF;
if($file && -e $file){
	open(my $fh, "<", $file) or die;
	my $cnt = 0;
	my $cntp = 0;
	my $cnta = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		my @A = split(/\t/, $line);
		if($A[0]){
			if($A[0] eq 'ID'){
				next;
			}
			else{
				my $bam = $A[0].".bam";
				my $bai = $A[0].".bai";
				my $gtf1 = "./stringtie_".$A[0]."/annotation_nullGFF_".$A[0].".gtf";
				my $gtf2 = "./stringtie_".$A[0]."/annotation_refGFF_".$A[0].".gtf";
				
				if(-e $bam && -e $bai && -e $gtf1){
					push(@BAM, $bam);
					push(@GTF, $gtf1);
					$cntp++;
				}
				elsif(-e $bam && -e $bai && -e $gtf2){
					push(@BAM, $bam);
					push(@GTF, $gtf2);
					$cntp++;
				}
				else{
					$cnta++;
				}
				$cnt++;
			}
		}
	}
	close $fh;
	
	if($cntp == $cnt){
		$judge = $cnt;
	}
}

return ($judge, \@BAM, \@GTF);
}


#---------------------------------------------------------------------
sub Read_log_ont{
my $file = shift;

if($file && -e $file){
	open(my $fh, "<", $file) or die;
	my $sw = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		if($sw == 1 && $line !~ /End of script/){
			$line =~ s/! / - /;
			if($line =~ /protein-coding genes/ && $line !~ /Finally,/){
				$line =~ s/ - / - Finally, /;
				$line =~ s/protein-coding genes,/protein-coding genes and/;
			}
			print "$line\n";
		}
		if($line =~ /\[Final result\]/){
			$sw = 1;
		}
	}
	close $fh;
}

}


#---------------------------------------------------------------------
sub CheckConfig{
my $file = shift;
my $homedir = shift;
my $cpu = shift;
my $wpath = shift;

my $hash = {};
if($file && -e $file){
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		my @A = split(/\t/, $line);
		if($A[0] && $A[1]){
			$A[1] =~ s/\~/$homedir/;
			if($A[1] !~ /\// && -e "$wpath/$A[1]" ){
				$A[1] = "$wpath/$A[1]";
			}
			
			if($A[0] eq 'ONT_direct_RNAseq' && ! $hash->{$A[0]} && $A[1] ne '-' && $A[1] ne 'null'){
				if(! -e $A[1]){
					print "! error: unable to find [$A[1]] for 'ONT_direct_RNAseq' in [$file]...\n";
					$hash->{err} += 1;
				}
				else{
					$hash->{$A[0]}{list} = $A[1];
				}
				
				if($A[2] && $A[2] !~ /\D/ && $A[2] =~ /\d/){
					$hash->{$A[0]}{cpu} = $A[2];
				}
				else{
					$hash->{$A[0]}{cpu} = $cpu;
				}
			}
			elsif($A[0] eq 'ONT_cDNAseq' && ! $hash->{$A[0]} && $A[1] ne '-' && $A[1] ne 'null'){
				if(! -e $A[1]){
					print "! error: unable to find [$A[1]] for 'ONT_cDNAseq' in [$file]...\n";
					$hash->{err} += 1;
				}
				else{
					$hash->{$A[0]}{list} = $A[1];
				}
				
				if($A[2] && $A[2] !~ /\D/ && $A[2] =~ /\d/){
					$hash->{$A[0]}{cpu} = $A[2];
				}
				else{
					$hash->{$A[0]}{cpu} = $cpu;
				}
			}
			elsif($A[0] eq 'ISOseq' && ! $hash->{$A[0]} && $A[1] ne '-' && $A[1] ne 'null'){
				if(! -e $A[1]){
					print "! error: unable to find [$A[1]] for 'ISOseq' in [$file]...\n";
					$hash->{err} += 1;
				}
				else{
					$hash->{$A[0]}{list} = $A[1];
				}
				
				if($A[2] && $A[2] !~ /\D/ && $A[2] =~ /\d/){
					$hash->{$A[0]}{cpu} = $A[2];
				}
				else{
					$hash->{$A[0]}{cpu} = $cpu;
				}
			}
			elsif($A[0] eq 'RNAseq_fastq_list' && $A[1] ne '-' && $A[1] ne 'null'){
				if($hash->{$A[0]}){			# If input dataset >= 2
					if(! -e $A[1]){
						print "! error: unable to find [$A[1]] for 'RNAseq_fastq_list' in [$file]...\n";
						$hash->{err} += 1;
					}
					else{
						$hash->{$A[0]}{list} .= ";".$A[1];
						$hash->{$A[0]}{numdat} += 1;
					}
					
					my @RNAseqdata = split(/\;/, $hash->{$A[0]}{list});
					my $num_RNAseq = @RNAseqdata;
					my $htag1 = "cpu".$num_RNAseq;
					my $htag2 = "nproc".$num_RNAseq;
					
					if($A[2] && $A[2] !~ /\D/ && $A[2] =~ /\d/){
						$hash->{$A[0]}{$htag1} = $A[2];
					}
					else{
						$hash->{$A[0]}{$htag1} = $cpu;
					}
					
					if($A[3] && $A[3] !~ /\D/ && $A[3] =~ /\d/){
						$hash->{$A[0]}{$htag2} = $A[3];
					}
					else{
						$hash->{$A[0]}{$htag2} = 1;
					}
				}
				else{
					if(! -e $A[1]){
						print "! error: unable to find [$A[1]] for 'RNAseq_fastq_list' in [$file]...\n";
						$hash->{err} += 1;
					}
					else{
						$hash->{$A[0]}{list} = $A[1];
						$hash->{$A[0]}{numdat} = 1;
					}
					
					if($A[2] && $A[2] !~ /\D/ && $A[2] =~ /\d/){
						$hash->{$A[0]}{cpu} = $A[2];
					}
					else{
						$hash->{$A[0]}{cpu} = $cpu;
					}
					
					if($A[3] && $A[3] !~ /\D/ && $A[3] =~ /\d/){
						$hash->{$A[0]}{nproc} = $A[3];
					}
					else{
						$hash->{$A[0]}{nproc} = 1;
					}
				}
			}
			elsif($A[0] eq 'hint_transcript' && ! $hash->{$A[0]} && $A[1] ne '-' && $A[1] ne 'null'){
				if(! -e $A[1]){
					print "! error: unable to find [$A[1]] for 'hint_transcript' in [$file]...\n";
					$hash->{err} += 1;
				}
				else{
					$hash->{$A[0]}{path} = $A[1];
				}
			}
			elsif($A[0] eq 'Augustus_species' && ! $hash->{$A[0]} && $A[1] ne '-' && $A[1] ne 'null'){
				if(! -d $A[1]){
					print "! error: unable to find [$A[1]] for 'Augustus_species' in [$file]...\n";
					$hash->{err} += 1;
				}
				else{
					$hash->{$A[0]}{path} = $A[1];
				}
				
				if($A[2] && $A[2] !~ /\D/ && $A[2] =~ /\d/){
					$hash->{$A[0]}{cpu} = $A[2];
				}
				else{
					$hash->{$A[0]}{cpu} = $cpu;
				}
			}
			elsif($A[0] eq 'protein_fasta_for_gth' && ! $hash->{$A[0]} && $A[1] ne '-' && $A[1] ne 'null'){
				if(! -e $A[1]){
					print "! error: unable to find [$A[1]] for 'protein_fasta_for_gth' in [$file]...\n";
					$hash->{err} += 1;
				}
				else{
					$hash->{$A[0]}{path} = $A[1];
				}
				
				if($A[2] && $A[2] !~ /\D/ && $A[2] =~ /\d/){
					$hash->{$A[0]}{cpu} = $A[2];
				}
				else{
					$hash->{$A[0]}{cpu} = $cpu;
				}
			}
		}
	}
	close $fh;
}

if(! $hash->{ONT_direct_RNAseq} && ! $hash->{ONT_cDNAseq} && ! $hash->{ISOseq}){
	print "! missing 'ONT_direct_RNAseq' or 'ONT_cDNAseq' or 'ISOseq'...\n";
	$hash->{err} += 1;
}
else{
	if($hash->{ONT_direct_RNAseq} && $hash->{ONT_cDNAseq} && $hash->{ISOseq}){
		$hash->{policy} = "ontDR_ontCD_isoRS";
	}
	elsif($hash->{ONT_direct_RNAseq} && $hash->{ONT_cDNAseq}){
		$hash->{policy} = "ontDR_ontCD";
	}
	elsif($hash->{ONT_direct_RNAseq} && $hash->{ISOseq}){
		$hash->{policy} = "ontDR_isoRS";
	}
	elsif($hash->{ONT_cDNAseq} && $hash->{ISOseq}){
		$hash->{policy} = "ontCD_isoRS";
	}
	elsif($hash->{ONT_direct_RNAseq}){
		$hash->{policy} = "ontDR";
	}
	elsif($hash->{ONT_cDNAseq}){
		$hash->{policy} = "ontCD";
	}
	elsif($hash->{ISOseq}){
		$hash->{policy} = "isoRS";
	}
	
	if(! $hash->{RNAseq_fastq_list}){
		print "! missing 'RNAseq_fastq_list', will use ONT for BRAKER3...\n";
#		$hash->{err} += 1;
	}
	else{
		$hash->{policy} .= "_SR";
	}
	
	if(! $hash->{Augustus_species}){
		print "! missing 'Augustus_species', will skip Augustus...\n";
#		$hash->{err} += 1;
	}
	else{
		$hash->{policy} .= "_AG";
	}
	
	if(! $hash->{protein_fasta_for_gth}){
		print "! missing 'protein_fasta_for_gth', will skip Gth...\n";
#		$hash->{err} += 1;
	}
	else{
		$hash->{policy} .= "_GT";
	}
}

return $hash;
}


#---------------------------------------------------------------------
sub LnFile{
my $file = shift;

if($file && $file ne 'null'){
	my $fname = $file;
	if($file =~ /\//){
		my @D = split(/\//, $file);
		my $nD = @D;
		$fname = $D[$nD - 1];
	}
	
	if(! -e $fname){
		if($file =~ /\// && -e $file){
			system("ln -s $file ./ 2> /dev/null");
		}
		elsif(-e "../$fname"){
			system("ln -s ../$fname ./ 2> /dev/null");
		}
		elsif($file =~ /\// && -e "../$file"){
			system("ln -s ../$file ./ 2> /dev/null");
		}
	}
	return $fname;
}

}


#---------------------------------------------------------------------
sub CpFile{
my ($file, $dir) = @_;

if($file && $file ne 'null'){
	my $fname = $file;
	if($file =~ /\//){
		my @D = split(/\//, $file);
		my $nD = @D;
		$fname = $D[$nD - 1];
	}
	
#	if(! -e $fname){
		if($file =~ /\// && -e $file){
			system("cp $file ./");
		}
		elsif(-e "../$fname"){
			system("cp ../$fname ./");
		}
#	}
	return $fname;
}

}


#---------------------------------------------------------------------
sub Check_readdata{
my $file = shift;
my $host = shift;
my $xp_wrapper = shift;
my $ftype = shift;

if($xp_wrapper == 0){
	print "! checking sample fastq...\n";
}

my $wpath = getcwd();
my $hash = {};
$hash->{status} = "null";

if($file && $file ne '-' && $file ne 'null' && -e $file){
	open(my $fh, "<", $file);
	my $nrID = {};
	my $cnt = 1;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if(! $line){
			next;
		}
		elsif($line =~ /ID/ && $line =~ /directory/){
			next;
		}
		elsif($line =~ /R1\tR2/){
			next;
		}
		
		my @Char = split(//, $line);
		if($Char[0] eq '#'){
			next;
		}
		
		my @A = split(/\t/, $line);
		if(! $A[0]){
			print "\n! error : missing sample ID at line [$cnt]\n";
			$hash->{status} = "fail";
			last;
		}
		else{
			$A[0] =~ s/\s//g;
			if($nrID->{$A[0]}){
				print "\n! error : duplicated sample ID [$A[0]] at line [$nrID->{$A[0]}] [$cnt]\n";
				print "! modify [$file] to avoid overlap sample ID\n";
				$hash->{status} = "fail";
				last;
			}
		}
		if(! $A[1]){
			print "\n! error : missing directory information for sample [$A[0]]\n";
			$hash->{status} = "fail";
			last;
		}
		else{
			$A[1] =~ s/\s//g;
		}
		if(! $A[2] && ! $A[3]){
			print "\n! error : missing fastq string for sample [$A[0]]\n";
			$hash->{status} = "fail";
			last;
		}
		else{
			$A[2] =~ s/\s//g;
			$A[3] =~ s/\s//g;
		}
		
		my @Char1 = split(//, $A[1]);
		if(! -e $A[1]){
			print "\n! error : missing directory [$A[1]] for sample [$A[0]]\n";
			$hash->{status} = "fail";
			last;
		}
		elsif($Char1[0] ne '/'){
			if(-d "$wpath/$A[1]"){
				$A[1] = "$wpath/$A[1]";
			}
			else{
				print "\n! error : fastq directory must be FULL path : [$A[1]] for sample [$A[0]]\n";
				$hash->{status} = "fail";
				last;
			}
		}
		
		$nrID->{$A[0]} = $cnt;
		
	#	if($host eq 'shiho_gsc' && $A[1] =~ /\/lustre\/home/){
	#		$A[1] =~ s/\/lustre\/home/\/prm\/scratch\/home/;
	#	}
		
		my $data_type = "NA";
		if($A[4]){
			$data_type = $A[4];
		}
		
		if($A[2] && $A[3] && $A[3] ne '-'){
			my $nr = {};
			my @R1;
			my @R2;
			
			if($A[2]){
				my @LFq = split(/,/, $A[2]);
				foreach my $cand (@LFq){
					my $path = $A[1]."/".$cand;
					
					my $fjudge = "false";
					if($ftype eq 'fastq' && $cand =~ /\.fq/ || $cand =~ /\.fastq/){
						$fjudge = "true";
					}
					elsif($ftype eq 'fasta' && $cand =~ /\.fasta/){
						$fjudge = "true";
					}
					
					if(! $nr->{$path} && -e $path && $fjudge eq 'true'){
						push(@R1, $path);
						$nr->{$path} = 1;
					}
				}
			}
			if($A[3]){
				my @LFq = split(/,/, $A[3]);
				foreach my $cand (@LFq){
					my $path = $A[1]."/".$cand;
					
					my $fjudge = "false";
					if($ftype eq 'fastq' && $cand =~ /\.fq/ || $cand =~ /\.fastq/){
						$fjudge = "true";
					}
					elsif($ftype eq 'fasta' && $cand =~ /\.fasta/){
						$fjudge = "true";
					}
					
					if(! $nr->{$path} && -e $path && $fjudge eq 'true'){
						push(@R2, $path);
						$nr->{$path} = 1;
					}
				}
			}
			
			@R1 = sort {$a cmp $b} @R1;
			@R2 = sort {$a cmp $b} @R2;
			my $numR1 = @R1;
			my $numR2 = @R2;
			my $str_R1 = join(",", @R1);
			my $str_R2 = join(",", @R2);
			
			$hash->{data}{$cnt}{ID} = $A[0];
			if($A[3] && $A[3] ne '-'){
				if($numR1 == 0 || $numR2 == 0){
					print " [$A[0]] = R1/2 files not present (!!!!!!!! error !!!!!!!!)\n";
					print " [$A[1]] = target directory\n";
					$hash->{data}{$cnt}{status} = "fail";
					$hash->{status} = "fail";
				}
				elsif($numR1 != $numR2){
					print " [$A[0]] = R1/2 files not paired (!!!!!!!! error !!!!!!!!)\n";
					$hash->{data}{$cnt}{status} = "fail";
					$hash->{status} = "fail";
				}
				elsif($numR1 == $numR2){
					if($xp_wrapper == 0){
						print " [$A[0]] = paired-end, $data_type\n";
					}
					$hash->{data}{$cnt}{status} = "PE";
					$hash->{data}{$cnt}{R1} = $str_R1;
					$hash->{data}{$cnt}{R2} = $str_R2;
					$hash->{data}{$cnt}{data_type} = $data_type;
				}
			}
			
			my $i = 0;
			foreach my $fq1 (@R1){
				$i++;
				if($xp_wrapper == 0){
					print "  R1 [$i/$numR1] : [$fq1]\n";
				}
			}
			$i = 0;
			foreach my $fq2 (@R2){
				$i++;
				if($xp_wrapper == 0){
					print "  R2 [$i/$numR2] : [$fq2]\n";
				}
			}
			
			if($hash->{status} && $hash->{status} eq 'fail'){
				last;
			}
		}
		elsif($A[2]){
			my $nr = {};
			my @R1;
			if($A[2]){
				my @LFq = split(/,/, $A[2]);
				foreach my $cand (@LFq){
					my $path = $A[1]."/".$cand;
					
					my $fjudge = "false";
					if($ftype eq 'fastq' && $cand =~ /\.fq/ || $cand =~ /\.fastq/){
						$fjudge = "true";
					}
					elsif($ftype eq 'fasta' && $cand =~ /\.fasta/){
						$fjudge = "true";
					}
					
					if(! $nr->{$path} && -e $path && $fjudge eq 'true'){
						push(@R1, $path);
						$nr->{$path} = 1;
					}
					elsif(! -e $path){
						$hash->{status} = "fail";
					}
				}
			}
			
			@R1 = sort {$a cmp $b} @R1;
			my $numR1 = @R1;
			my $str_R1 = join(",", @R1);
			
			$hash->{data}{$cnt}{ID} = $A[0];
			if($numR1){
				if($xp_wrapper == 0){
					print " [$A[0]] = single-end, $data_type\n";
				}
				$hash->{data}{$cnt}{status} = "SE";
				$hash->{data}{$cnt}{R1} = $str_R1;
				$hash->{data}{$cnt}{data_type} = $data_type;
			}
			else{
				print " [$A[0]] = data not present (!!!!!!!! error !!!!!!!!)\n";
				$hash->{data}{$cnt}{status} = "fail";
				$hash->{status} = "fail";
			}
			
			my $i = 0;
			foreach my $fq1 (@R1){
				$i++;
				if($xp_wrapper == 0){
					print "  R1 [$i/$numR1] : [$fq1]\n";
				}
			}
			
			if($hash->{status} && $hash->{status} eq 'fail'){
				last;
			}
		}
		$cnt++;
	}
	close $fh;
}

return $hash;
}


#---------------------------------------------------------------------
sub Check_readdata_v2{
my $file_str = shift;
my $host = shift;
my $xp_wrapper = shift;
my $ftype = shift;

if($xp_wrapper == 0){
	print "! checking sample fastq...\n";
}
my $wpath = getcwd();

my @FS = split(/\;/, $file_str);
my $hash = {};
$hash->{status} = "null";
my $nf = 0;

foreach my $file (@FS){
	if($file && $file ne '-' && $file ne 'null' && -e $file){
		open(my $fh, "<", $file);
		my $nrID = {};
		my $cnt = 1;
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			
			if(! $line){
				next;
			}
			elsif($line =~ /ID/ && $line =~ /directory/){
				next;
			}
			elsif($line =~ /R1\tR2/){
				next;
			}
			
			my @Char = split(//, $line);
			if($Char[0] eq '#'){
				next;
			}
			
			my @A = split(/\t/, $line);
			if(! $A[0]){
				print "\n! error : missing sample ID at line [$cnt]\n";
				$hash->{status} = "fail";
				last;
			}
			else{
				$A[0] =~ s/\s//g;
				if($nrID->{$A[0]}){
					print "\n! error : duplicated sample ID [$A[0]] at line [$nrID->{$A[0]}] [$cnt]\n";
					print "! modify [$file] to avoid overlap sample ID\n";
					$hash->{status} = "fail";
					last;
				}
			}
			if(! $A[1]){
				print "\n! error : missing directory information for sample [$A[0]]\n";
				$hash->{status} = "fail";
				last;
			}
			else{
				$A[1] =~ s/\s//g;
			}
			if(! $A[2] && ! $A[3]){
				print "\n! error : missing fastq string for sample [$A[0]]\n";
				$hash->{status} = "fail";
				last;
			}
			else{
				$A[2] =~ s/\s//g;
				$A[3] =~ s/\s//g;
			}
			
			my @Char1 = split(//, $A[1]);
			if(! -e $A[1]){
				print "\n! error : missing directory [$A[1]] for sample [$A[0]]\n";
				$hash->{status} = "fail";
				last;
			}
			elsif($Char1[0] ne '/'){
				if(-e "$wpath/$A[1]"){
					$A[1] = "$wpath/$A[1]";
				}
				else{
					print "\n! error : fastq directory must be FULL path : [$A[1]] for sample [$A[0]] (1)\n";
					$hash->{status} = "fail";
					last;
				}
			}
			
			$nrID->{$A[0]} = $cnt;
			
		#	if($host eq 'shiho_gsc' && $A[1] =~ /\/lustre\/home/){
		#		$A[1] =~ s/\/lustre\/home/\/prm\/scratch\/home/;
		#	}
			
			my $data_type = "NA";
			if($A[4]){
				$data_type = $A[4];
			}
			
			if($A[2] && $A[3] && $A[3] ne '-'){
				my $nr = {};
				my @R1;
				my @R2;
				
				if($A[2]){
					my @LFq = split(/,/, $A[2]);
					foreach my $cand (@LFq){
						my $path = $A[1]."/".$cand;
						
						my $fjudge = "false";
						if($ftype eq 'fastq' && $cand =~ /\.fq/ || $cand =~ /\.fastq/){
							$fjudge = "true";
						}
						elsif($ftype eq 'fasta' && $cand =~ /\.fasta/){
							$fjudge = "true";
						}
						
						if(! $nr->{$path} && -e $path && $fjudge eq 'true'){
							push(@R1, $path);
							$nr->{$path} = 1;
						}
					}
				}
				if($A[3]){
					my @LFq = split(/,/, $A[3]);
					foreach my $cand (@LFq){
						my $path = $A[1]."/".$cand;
						
						my $fjudge = "false";
						if($ftype eq 'fastq' && $cand =~ /\.fq/ || $cand =~ /\.fastq/){
							$fjudge = "true";
						}
						elsif($ftype eq 'fasta' && $cand =~ /\.fasta/){
							$fjudge = "true";
						}
						
						if(! $nr->{$path} && -e $path && $fjudge eq 'true'){
							push(@R2, $path);
							$nr->{$path} = 1;
						}
					}
				}
				
				@R1 = sort {$a cmp $b} @R1;
				@R2 = sort {$a cmp $b} @R2;
				my $numR1 = @R1;
				my $numR2 = @R2;
				my $str_R1 = join(",", @R1);
				my $str_R2 = join(",", @R2);
				
				$hash->{$nf}{data}{$cnt}{ID} = $A[0];
				if($A[3] && $A[3] ne '-'){
					if($numR1 == 0 || $numR2 == 0){
						print " [$A[0]] = R1/2 files not present (!!!!!!!! error !!!!!!!!)\n";
						print " [$A[1]] = target directory\n";
						$hash->{$nf}{data}{$cnt}{status} = "fail";
						$hash->{$nf}{status} = "fail";
					}
					elsif($numR1 != $numR2){
						print " [$A[0]] = R1/2 files not paired (!!!!!!!! error !!!!!!!!)\n";
						$hash->{$nf}{data}{$cnt}{status} = "fail";
						$hash->{$nf}{status} = "fail";
					}
					elsif($numR1 == $numR2){
						if($xp_wrapper == 0){
							print " [$A[0]] = paired-end, $data_type\n";
						}
						$hash->{$nf}{data}{$cnt}{status} = "PE";
						$hash->{$nf}{data}{$cnt}{R1} = $str_R1;
						$hash->{$nf}{data}{$cnt}{R2} = $str_R2;
						$hash->{$nf}{data}{$cnt}{data_type} = $data_type;
					}
				}
				
				my $i = 0;
				foreach my $fq1 (@R1){
					$i++;
					if($xp_wrapper == 0){
						print "  R1 [$i/$numR1] : [$fq1]\n";
					}
				}
				$i = 0;
				foreach my $fq2 (@R2){
					$i++;
					if($xp_wrapper == 0){
						print "  R2 [$i/$numR2] : [$fq2]\n";
					}
				}
				
				if($hash->{status} && $hash->{status} eq 'fail'){
					last;
				}
			}
			elsif($A[2]){
				my $nr = {};
				my @R1;
				if($A[2]){
					my @LFq = split(/,/, $A[2]);
					foreach my $cand (@LFq){
						my $path = $A[1]."/".$cand;
						
						my $fjudge = "false";
						if($ftype eq 'fastq' && $cand =~ /\.fq/ || $cand =~ /\.fastq/){
							$fjudge = "true";
						}
						elsif($ftype eq 'fasta' && $cand =~ /\.fasta/){
							$fjudge = "true";
						}
						
						if(! $nr->{$path} && -e $path && $fjudge eq 'true'){
							push(@R1, $path);
							$nr->{$path} = 1;
						}
						elsif(! -e $path){
							$hash->{status} = "fail";
						}
					}
				}
				
				@R1 = sort {$a cmp $b} @R1;
				my $numR1 = @R1;
				my $str_R1 = join(",", @R1);
				
				$hash->{$nf}{data}{$cnt}{ID} = $A[0];
				if($numR1){
					if($xp_wrapper == 0){
						print " [$A[0]] = single-end, $data_type\n";
					}
					$hash->{$nf}{data}{$cnt}{status} = "SE";
					$hash->{$nf}{data}{$cnt}{R1} = $str_R1;
					$hash->{$nf}{data}{$cnt}{data_type} = $data_type;
				}
				else{
					print " [$A[0]] = data not present (!!!!!!!! error !!!!!!!!)\n";
					$hash->{$nf}{data}{$cnt}{status} = "fail";
					$hash->{$nf}{status} = "fail";
				}
				
				my $i = 0;
				foreach my $fq1 (@R1){
					$i++;
					if($xp_wrapper == 0){
						print "  R1 [$i/$numR1] : [$fq1]\n";
					}
				}
				
				if($hash->{status} && $hash->{status} eq 'fail'){
					last;
				}
			}
			$cnt++;
		}
		close $fh;
		
		$hash->{numdata} += 1;
		$nf++;
	}
}

return $hash;
}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;
my $option = shift;

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	
	if(! $option){
		print "! output [$file]\n";
	}
}

}


#---------------------------------------------------------------------
sub Getkey{
my $hash = shift;
my $op = shift;

my @K = keys(%{$hash});
@K = sort {$a cmp $b} @K;

if($op){
	foreach my $ky (@K){
		if(defined $hash->{$ky}{num}){
			print " - $ky = $hash->{$ky}{num}\n";
		}
		else{
			print " - $ky\n";
		}
	}
}

return \@K;
}


#---------------------------------------------------------------------
sub Getkey2{
my $hash = shift;
my $op = shift;

my @K = keys(%{$hash});
@K = sort {$a cmp $b} @K;

if($op){
	foreach my $ky (@K){
		print " - $ky\n";
	}
}

return \@K;
}

1
