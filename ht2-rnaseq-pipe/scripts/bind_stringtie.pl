#!/usr/bin/perl -w
use strict;
use warnings;

my $samples_str = shift;
my $gff = shift;
my $sample_tsv = shift;
my $dir = shift;
my $sh_str = shift;

my $err = 0;
unless($samples_str){
	print "! missing sample names...\n";
	$err = 1;
}
if(! $gff){
	print "! missing Gff...\n";
	$err = 1;
}
elsif(! -e $gff){
	print "! missing [$gff]...\n";
	$err = 1;
}
if($err > 0){
	goto END;
}

my $samples = [];
@{$samples} = split(/,/, $samples_str);
my $nums = @{$samples};

my $hgff = Gff_read_as_hash($gff);

my $hfpkm_strg = {};
foreach my $q (@{$samples}){
	my $subdir = "stringtie_".$q;
	$hfpkm_strg = Read_STRINGTIE($hfpkm_strg, $q, $gff, $subdir);
}

$sample_tsv =~ s/\.tsv//g;
#my $strg_integrated_matrix_gene_fpkm = "stringtie_FPKM_gene__".$nums."samples_".$sample_tsv.".csv";
#my $strg_integrated_matrix_isoform_fpkm = "stringtie_FPKM_isoform__".$nums."samples_".$sample_tsv.".csv";
#my $strg_integrated_matrix_gene_tpm = "stringtie_TPM_gene__".$nums."samples_".$sample_tsv.".csv";
my $strg_integrated_matrix_gene_fpkm = "stringtie_FPKM_gene.csv";
my $strg_integrated_matrix_isoform_fpkm = "stringtie_FPKM_isoform.csv";
my $strg_integrated_matrix_gene_tpm = "stringtie_TPM_gene.csv";
COLLECT_stringtie_count($samples, $hfpkm_strg, $hgff, $strg_integrated_matrix_gene_fpkm, $strg_integrated_matrix_isoform_fpkm, $strg_integrated_matrix_gene_tpm);

if(! -d $dir){
	system("mkdir $dir");
}

$sh_str .= "*";
my @gabbage = glob("$sh_str");
if(@gabbage){
	system("cp $sh_str $dir");
	system("rm $sh_str");
}

END:{
	my $end = 1;
}


#-------------------------------------------------------------------------------
sub Gff_read_as_hash{
my $gff3 = shift;

print "! reading information from [$gff3]...\n";
open(my $fh, "<", $gff3) or die;
my $hash = {};
my $htidall = {};
my $gene = {};
my $gid2ch = {};
my $gid2pos0 = {};
my $gid2pos1 = {};
my $gid2strand = {};
my $gid2gnum = {};
my $gid2tid = {};
my $tid2gid = {};
my $hgnum = {};
my $cnt_gid = 0;
my $cnt_tid = 0;
my @G;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$line =~ s/\"//g;
	
	unless($line){
		next;
	}
	elsif($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	
	if($A[2] eq 'gene'){
		$hgnum->{$A[0]} += 1;
		
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$gid = $val;
				$gid =~ s/ID\=//;
				last;
			}
		}
		
		$gene->{$gid} = join("\t", @A)."\n";
		$gid2ch->{$gid} = $A[0];
		$gid2pos0->{$gid} = $A[3];
		$gid2pos1->{$gid} = $A[4];
		$gid2strand->{$gid} = $A[6];
		$gid2gnum->{$gid} = $hgnum->{$A[0]};
		push(@G, $gid);
		$cnt_gid++;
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
		}
		
		$htidall->{$tid} .= join("\t", @A)."\n";
		$gid2tid->{$gid} .= $tid."\n";
		$tid2gid->{$tid} .= $gid;
		$cnt_tid++;
	}
	elsif($A[2] eq 'exon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		unless($tid){
			foreach my $val (@tag){
				if($val =~ /grp\=/){
					$tid = $val;
					$tid =~ s/grp\=//;
				}
			}
		}
		
		$hash->{$tid}{exon} .= $line."\n";
		$htidall->{$tid} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'CDS'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$hash->{$tid}{CDS} .= $line."\n";
		$htidall->{$tid} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'start_codon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$htidall->{$tid} .= join("\t", @A)."\n";
	}
	elsif($A[2] eq 'stop_codon'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		$htidall->{$tid} .= join("\t", @A)."\n";
	}
}
close $fh;

my @TID = keys(%{$hash});
my $numTID = @TID;
my $hCDS = {};
my $hexon = {};
my $cnt_CDS = 0;
foreach my $tid (@TID){
	if($hash->{$tid}{CDS}){
		$cnt_CDS++;
	}
	
	unless($gff3 =~ /\.E\.gff/){
		if($hash->{$tid}{CDS}){
			my @CDS = split(/\n/, $hash->{$tid}{CDS});
			
			my $AoCDS = [];
			foreach my $line (@CDS){
				my @A = split(/\t/, $line);
				my @B;
				$B[0] = $A[3];
				$B[1] = $A[4];
				$B[2] = $tid;
				$B[3] = $A[6];		#strand
				$B[4] = $A[0];		#chromosome
				push(@{$AoCDS}, \@B);
			}
			@{$AoCDS} = sort {$a->[0] <=> $b->[0]} @{$AoCDS};
			$hCDS->{$tid} = $AoCDS;
		}
	}
	
	if($hash->{$tid}{exon}){
		my @LE = split(/\n/, $hash->{$tid}{exon});
		
		my $AoLE = [];
		foreach my $line (@LE){
			my @A = split(/\t/, $line);
			my @B;
			$B[0] = $A[3];
			$B[1] = $A[4];
			$B[2] = $tid;
			$B[3] = $A[6];		#strand
			$B[4] = $A[0];		#chromosome
			push(@{$AoLE}, \@B);
		}
		@{$AoLE} = sort {$a->[0] <=> $b->[0]} @{$AoLE};
		$hexon->{$tid} = $AoLE;
	}
}

print "! [$cnt_gid] genes, [$cnt_tid] transcripts, [$cnt_CDS] transcripts with CDS\n";

my $rh = {};
$rh->{hCDS} = $hCDS;
$rh->{hexon} = $hexon;
$rh->{htidall} = $htidall;
$rh->{gene} = $gene;
$rh->{gid2ch} = $gid2ch;
$rh->{gid2pos0} = $gid2pos0;
$rh->{gid2pos1} = $gid2pos1;
$rh->{gid2strand} = $gid2strand;
$rh->{gid2gnum} = $gid2gnum;
$rh->{gid2tid} = $gid2tid;
$rh->{tid2gid} = $tid2gid;
$rh->{GID} = \@G;

return $rh;
}


#-------------------------------------------------------------------------------
sub Read_STRINGTIE{
my $hash = shift;
my $sample = shift;
my $annotation = shift;
my $subdir = shift;

my $out_gtf = "./$subdir/annotation_refGFF_".$sample.".gtf";
my $out_fpkm = "./$subdir/FPKM_refGFF_".$sample.".tsv";			#include both FPKM and TPM
my $subdir_ballgown = "./$subdir/ballgown";
my $out_isoform = "$subdir_ballgown/t_data.ctab";

print "! reading data from [$sample]...\n";
if(-e $out_fpkm){
	open(my $fh, "<", $out_fpkm) or die;
	my $nl = 0;
	my $f;
	my $t;
	my $cnt = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		my @A = split(/\t/, $line);
		if($nl == 0){
			#Gene ID Gene Name       Reference       Strand  Start   End     Coverage        FPKM    TPM
			my $numA = @A;
			for(my $i = 0; $i < $numA; $i++){
				$A[$i] =~ s/\s//g;
				
				if($A[$i] eq 'FPKM'){
					$f = $i;
				}
				elsif($A[$i] eq 'TPM'){
					$t = $i;
				}
			}
		}
		else{
			if(! $f){
				print "! format error : missing column for 'FPKM' in [$out_fpkm]\n";
				last;
			}
			elsif(! $t){
				print "! format error : missing column for 'TPM' in [$out_fpkm]\n";
				last;
			}
			
			$hash->{$sample}{gene}{FPKM}{$A[0]} = $A[$f];
			$hash->{$sample}{gene}{TPM}{$A[0]} = $A[$t];
			$cnt++;
		}
		$nl++;
	}
	close $fh;
	
	print "! [$cnt] lines in [$out_fpkm]\n";
}

if(-e $out_isoform){
	open(my $fh, "<", $out_isoform) or die;
	my $nl = 0;
	my $g;
	my $f;
	my $cnt = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		my @A = split(/\t/, $line);
		if($nl == 0){
			#t_id    chr     strand  start   end     t_name  num_exons       length  gene_id gene_name       cov     FPKM
			my $numA = @A;
			for(my $i = 0; $i < $numA; $i++){
				$A[$i] =~ s/\s//g;
				
				if($A[$i] eq 't_name'){
					$g = $i;
				}
				elsif($A[$i] eq 'FPKM'){
					$f = $i;
					last;
				}
			}
		}
		else{
			unless($g){
				print "! format error : missing column for 'gene_id' in [$out_isoform]\n";
				last;
			}
			unless($f){
				print "! format error : missing column for 'FPKM' in [$out_isoform]\n";
				last;
			}
			
			$hash->{$sample}{isoform}{$A[$g]} = $A[$f];
			$cnt++;
		}
		$nl++;
	}
	close $fh;
	
	print "! [$cnt] lines in [$out_isoform]\n";
}
else{
	print "! missing [$out_isoform]...\n";
}

print "! [$sample] completed.\n";

return $hash;
}


#-------------------------------------------------------------------------------
sub COLLECT_stringtie_count{
my $samples = shift;
my $hr = shift;
my $hgff = shift;
my $rfile_gene_fpkm = shift;
my $rfile_isoform_fpkm = shift;
my $rfile_gene_tpm = shift;

my $GID = $hgff->{GID};
my $g2t = $hgff->{gid2tid};

print "\n! collecting FPKM /TPM data from genes with transcript/mRNA feature...\n";
my $header = "gene_id,".join(",", @{$samples})."\n";
my $rg_fpkm = $header;
my $rg_tpm = $header;
my $rt_fpkm = $header;
my $cnt_g = 0;
my $cnt_t = 0;
foreach my $gid (@{$GID}){
	if($g2t->{$gid}){
		$cnt_g++;
		
		my @FG;
		my @TG;
		push(@FG, $gid);
		push(@TG, $gid);
		foreach my $q (@{$samples}){
			if($hr->{$q}{gene}{FPKM}{$gid}){
				push(@FG, $hr->{$q}{gene}{FPKM}{$gid});
			}
			else{
				push(@FG, 0);
			}
			
			if($hr->{$q}{gene}{TPM}{$gid}){
				push(@TG, $hr->{$q}{gene}{TPM}{$gid});
			}
			else{
				push(@TG, 0);
			}
		}
		$rg_fpkm .= join(",", @FG)."\n";
		$rg_tpm .= join(",", @TG)."\n";
		
		my @TID = split(/\n/, $g2t->{$gid});
		foreach my $tid (@TID){
			$cnt_t++;
			
			my @FT;
			push(@FT, $tid);
			foreach my $q (@{$samples}){
				if($hr->{$q}{isoform}{$tid}){
					push(@FT, $hr->{$q}{isoform}{$tid});
				}
				else{
					push(@FT, 0);
				}
			}
			$rt_fpkm .= join(",", @FT)."\n";
		}
	}
}

print "! [$cnt_g] genes, [$cnt_t] transcripts\n";

if($rg_fpkm){
	open(my $rfh, ">", $rfile_gene_fpkm);
	print $rfh $rg_fpkm;
	close $rfh;
	print "! output [$rfile_gene_fpkm]\n";
}
if($rg_tpm){
	open(my $rfh, ">", $rfile_gene_tpm);
	print $rfh $rg_tpm;
	close $rfh;
	print "! output [$rfile_gene_tpm]\n";
}

if($rt_fpkm){
	open(my $rfh, ">", $rfile_isoform_fpkm);
	print $rfh $rt_fpkm;
	close $rfh;
	print "! output [$rfile_isoform_fpkm]\n";
}

}


