=head
# PURPOSE: are brain-associated genes expressed in undifferentiated human spermatogonia (the Capponi and Tan datasets)?

AFTER USAGE:

library(tidyverse)
theme_set(theme_bw())

df<-read.table('C:/Users/User/Desktop/testis_brain/expression_of_brain_genes_in_Capponi_and_Tan_uSPG.txt',header=T,sep='\t')
ggplot(df, aes(x=as.factor(Association), y=X..with.TPM....3, fill=as.factor(Sample.description))) + geom_boxplot() + theme_bw() + xlab('Phenotypic association') + ylab('% of genes >= 3 TPM') + labs(fill = 'Cell type') + theme(legend.position = "bottom") + coord_flip()

=cut 

use strict;
use warnings;

# REQUIREMENTS
my $in_file1 = '/data/home/Stephen/bulk_testis_atlas/parsed_kallisto_output/Homo_sapiens.expression_per_gene_per_sample.txt'; # # from bulk_testis_atlas/11.store_raw_testis_brain_kallisto_TPMs.pl
my $in_file2 = 'germline_expression_at_protein_level_of_brain_associated_genes.txt'; # from 2.summarise_germline_protein_expression_of_brain_genes.pl
if (!(-e($in_file1))) { print "ERROR: cannot find $in_file1\n"; exit 1; }
if (!(-e($in_file2))) { print "ERROR: cannot find $in_file2\n"; exit 1; }

# PARAMETERS
my $min_tpm = 3;
my @samples_of_interest = ("SRS25121132","SRS25121134","SRS25121135","SRS25121136","SRS25121129","SRS25121130","SRS25121131","SRS6051961","SRS6051962","SRS6051963","SRS6051964","SRS6051965","SRS6051966","SRS6051967","SRS6051968"); # ,"SRS25121133" # i.e. from Capponi et al. and Tan et al.
my %samples_of_interest = map {$_ => 1} @samples_of_interest;

# OUTPUT
my $out_file = 'expression_of_brain_genes_in_Capponi_and_Tan_uSPG.txt';
open(OUT,'>',$out_file) or die $!;
print OUT "Association\tNo. of genes\tSample ID\tSample description\tNo. with TPM >= $min_tpm\t% with TPM >= $min_tpm\n";

# STORE EXPRESSION LEVEL ESTIMATES FOR THE CAPPONI, ET AL. HUMAN UNDIFFERENTIATED SPERMATOGONIAL SAMPLES
my %tpms = (); my %sample_ids = ();
open(IN,$in_file1) or die $!;
while(<IN>)
	{ my $line = $_; chomp($line);
	  my @line = split(/\t/,$line);
	  if ($. == 1)
		{ for(my $x=5;$x<@line;$x++)
			{ my $sample_id = $line[$x];
			  $sample_ids{$x} = $sample_id;
			}
		}
	  next if ($. <= 8);
	  my $gene_ids = $line[1]; my @gene_ids = split(/\,/,$gene_ids);
	  for(my $x=5;$x<@line;$x++)
		{ my $sample_id = $sample_ids{$x};
		  next if (!(exists($samples_of_interest{$sample_id}))); # CHECKPOINT: exclude samples which are not of interest to us
		  my $tpm = $line[$x];
		  foreach my $gene_id (@gene_ids)
			{ $tpms{$gene_id}{$sample_id} = $tpm; }
		}
	}
close(IN) or die $!;

# IDENTIFY THE NUMBER OF BRAIN-ASSOCIATED GENES DETECTABLY EXPRESSED (TPM >= 5) IN EACH SAMPLE
my %no_genes_with_brain_association = (); my %no_genes_with_tpm_gt_X = ();
open(IN,$in_file2) or die $!;
while(<IN>)
	{ next if ($. == 1);
	  my $line = $_; chomp($line);
	  my @line = split(/\t/,$line);
	  next if (!(defined($line[4])));
	  my $gene_id = $line[1]; my $assoc_with_macro = $line[20]; my $assoc_with_autism = $line[21]; my $assoc_with_schizo = $line[22]; my $associ_with_epilepsy = $line[23]; my $assoc_with_iq = $line[24]; my $assoc_with_weight = $line[25]; my $assoc_with_har = $line[26];
	  my $num_associations = $line[27];
	  if ($assoc_with_macro     eq 'yes') { $no_genes_with_brain_association{'macrocephaly'}++;  	 }
	  if ($assoc_with_autism    eq 'yes') { $no_genes_with_brain_association{'autism'}++;	     	 }
	  if ($assoc_with_schizo    eq 'yes') { $no_genes_with_brain_association{'schizophrenia'}++; 	 }
	  if ($associ_with_epilepsy eq 'yes') { $no_genes_with_brain_association{'epilepsy'}++;      	 }
	  if ($assoc_with_iq 	    eq 'yes') { $no_genes_with_brain_association{'IQ/attainment'}++;  	 }
	  if ($assoc_with_weight    eq 'yes') { $no_genes_with_brain_association{'brain weight'}++;  	 }
	  if ($assoc_with_har 	    eq 'yes') { $no_genes_with_brain_association{'human accelerated'}++; }
	  if ($num_associations 	    >= 3) { $no_genes_with_brain_association{'>=3 explicit'}++;      }
	  foreach my $sample_id (@samples_of_interest)
		{ next if (!(exists($tpms{$gene_id}{$sample_id})));
		  my $tpm = $tpms{$gene_id}{$sample_id};
		  if ($tpm >= $min_tpm)
			{ if ($assoc_with_macro     eq 'yes') { $no_genes_with_tpm_gt_X{'macrocephaly'}{$sample_id}++;      }
			  if ($assoc_with_autism    eq 'yes') { $no_genes_with_tpm_gt_X{'autism'}{$sample_id}++;            }
			  if ($assoc_with_schizo    eq 'yes') { $no_genes_with_tpm_gt_X{'schizophrenia'}{$sample_id}++;     }
			  if ($associ_with_epilepsy eq 'yes') { $no_genes_with_tpm_gt_X{'epilepsy'}{$sample_id}++;          }
			  if ($assoc_with_iq 	    eq 'yes') { $no_genes_with_tpm_gt_X{'IQ/attainment'}{$sample_id}++;     }
			  if ($assoc_with_weight    eq 'yes') { $no_genes_with_tpm_gt_X{'brain weight'}{$sample_id}++;      }
			  if ($assoc_with_har 	    eq 'yes') { $no_genes_with_tpm_gt_X{'human accelerated'}{$sample_id}++; }
			  if ($num_associations 	    >= 3) { $no_genes_with_tpm_gt_X{'>=3 explicit'}{$sample_id}++;      }
			}
		}
	}
close(IN) or die $!;

my @associations = ();
while((my $association,my $irrel)=each(%no_genes_with_brain_association))
	{ push(@associations,$association); }
my @sorted_associations = sort {$a cmp $b} @associations;
foreach my $association (@sorted_associations)
	{ my $total = $no_genes_with_brain_association{$association};
	  foreach my $sample_id (@samples_of_interest)
		{ my $sample_desc = '';
		  if 	($sample_id eq 'SRS25121132') { $sample_desc = 'FSD1+ uSPG'; 	 }
		  elsif ($sample_id eq 'SRS25121134') { $sample_desc = 'FSD1+ uSPG'; 	 }
		  elsif ($sample_id eq 'SRS25121135') { $sample_desc = 'FSD1+ uSPG'; 	 }
		  elsif ($sample_id eq 'SRS25121136') { $sample_desc = 'FSD1+ uSPG'; 	 }
		  elsif ($sample_id eq 'SRS25121129') { $sample_desc = 'unfractionated'; }
		  elsif ($sample_id eq 'SRS25121130') { $sample_desc = 'unfractionated'; }
		  elsif ($sample_id eq 'SRS25121131') { $sample_desc = 'unfractionated'; }
		  elsif ($sample_id eq 'SRS25121133') { $sample_desc = 'unfractionated'; }
		  elsif ($sample_id eq 'SRS6051961')  { $sample_desc = 'PLPPR3+ uSPG';   }
		  elsif ($sample_id eq 'SRS6051962')  { $sample_desc = 'PLPPR3+ uSPG';   }
		  elsif ($sample_id eq 'SRS6051963')  { $sample_desc = 'PLPPR3+ uSPG';   }
		  elsif ($sample_id eq 'SRS6051964')  { $sample_desc = 'PLPPR3+ uSPG';   }
		  elsif ($sample_id eq 'SRS6051965')  { $sample_desc = 'KIT+ dSPG'; 	 }
		  elsif ($sample_id eq 'SRS6051966')  { $sample_desc = 'KIT+ dSPG'; 	 }
		  elsif ($sample_id eq 'SRS6051967')  { $sample_desc = 'KIT+ dSPG'; 	 }
		  elsif ($sample_id eq 'SRS6051968')  { $sample_desc = 'KIT+ dSPG'; 	 }
		  next unless (($sample_desc eq 'FSD1+ uSPG') or ($sample_desc eq 'PLPPR3+ uSPG'));
		  my $no_with_tpm_gt_X = 0;
		  if (exists($no_genes_with_tpm_gt_X{$association}{$sample_id}))
			{ $no_with_tpm_gt_X = $no_genes_with_tpm_gt_X{$association}{$sample_id}; }
		  my $pc_with_tpm_gt_X = sprintf("%.2f",(($no_with_tpm_gt_X/$total)*100));
		  print OUT "$association\t$total\t$sample_id\t$sample_desc\t$no_with_tpm_gt_X\t$pc_with_tpm_gt_X\n";
		}
	}

close(OUT) or die $!;
exit 1;