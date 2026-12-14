=head
PURPOSE: where are selfish spermatogonial genes expressed at the protein level?

Notes:
1. All protein expression data was sourced from the Human Protein Atlas v23 (proteinatlas.org, hereafter “HPA”); specifically, the file “normal_tissue.tsv” (containing protein-level expression per cell type) from https://v23.proteinatlas.org/about/download.
2. The HPA assigns a reliability score for protein expression data, as described at https://www.proteinatlas.org/about/assays+annotation#ih_reliability and taking one of four classifications, in descending order of levels of support: Enhanced, Approved, Supported, and Uncertain. For the purpose of this table, data with a reliability score of "Uncertain" is excluded.
3. The HPA contains data for testis/cells in seminiferous ducts (although note in the main text that this is a loose category as it comprises predominantly germ + Sertoli cells) as well as the following specific male germ cell types: testis/elongated or late spermatids, testis/pachytene spermatocytes, testis/preleptotene spermatocytes, testis/round or early spermatids, testis/spermatogonia cells
4. The HPA contains data for the following neuronal cell types: caudate/neuronal cells, cerebral cortex/neuronal cells, dorsal raphe/neuronal cells, hippocampus/neuronal cells, hypothalamus/neuronal cells, substantia nigra/neuronal cells

=cut

use strict;
use warnings;

# REQUIREMENTS
my $in_file = 'HPA/v23/normal_tissue.tsv'; # from https://www.proteinatlas.org/about/download
if (!(-e($in_file))) { print "ERROR: cannot find $in_file\n"; exit 1; }

# PARAMETERS
my @selfish_genes   = ("ARID1B","BCAS3","BRAF","CBL","CERT1","CSNK2A1","CTBP1","CTNNB1","DYRK1A","FGFR2","FGFR3","FOXG1","G3BP1","GNB1","GRIN2B","HRAS","KCNA1","KDM5B","KRAS","MAP2K1","MAP2K2","MIB1","MTOR","NARS1","NF1","NRAS","PACS1","PACS2","PPP1CB","PPP2R5D","PSMC5","PTEN","PTPN11","RAF1","RET","SHOC2","SMAD4","SOS1","SPRY2","TCF7L2","TNPO3");
my %selfish_genes   = map {$_ => 1} @selfish_genes;
my @male_germ_cells = ("testis/elongated or late spermatids","testis/pachytene spermatocytes","testis/preleptotene spermatocytes","testis/round or early spermatids","testis/spermatogonia cells");
my %male_germ_cells = map {$_ => 1} @male_germ_cells;
my @neuronal_cells  = ("caudate/neuronal cells","cerebral cortex/neuronal cells","dorsal raphe/neuronal cells","hippocampus/neuronal cells","hypothalamus/neuronal cells","substantia nigra/neuronal cells");
my %neuronal_cells  = map {$_ => 1} @neuronal_cells;

# OUTPUT
my $out_file = 'protein_expression_of_selfish_genes.txt';
open(OUT,'>',$out_file) or die $!;

# STORE PROTEIN-LEVEL EXPRESSION DATA PER CELL TYPE
my %levels = (); my %cell_types_seen = ();
open(IN,$in_file) or die $!;
while(<IN>)
	{ next if ($. == 1);
	  my $line = $_; chomp($line);
	  my @line = split(/\t/,$line);
	  my $gene_name = $line[1]; my $tissue = $line[2]; my $cell_type = $line[3]; my $level = $line[4]; my $reliability = $line[5];
	  $cell_type =~ s/\'//g;
	  next if ($reliability eq 'Uncertain'); # CHECKPOINT: retain only those proteins with status of Enhanced, Supported, or Approved
	  next if ($tissue eq 'N/A'); # CHECKPOINT: exclude entries which do not have an assigned tissue
	  $levels{$gene_name}{"$tissue/$cell_type"} = $level;
	  $cell_types_seen{"$tissue/$cell_type"}++;
	}
close(IN) or die $!;

my @cell_types = ();
while((my $cell_type,my $irrel)=each(%cell_types_seen))
	{ push(@cell_types,$cell_type); }
my @sorted_cell_types = sort {$a cmp $b} @cell_types;
my $total_no_of_cell_types = @sorted_cell_types;
my $cell_types_header = join("\t",@sorted_cell_types);
print OUT "Gene name\tNo. cell types in which protein is detected (excluding data marked as ‘uncertain’)\t% cell types in which protein is detected\tIs protein detected in one or more male germ cells?\tIs protein detected in spermatogonia?\tNo. male germ cell types in which protein is detected\tNo. neuronal cell types in which protein is detected\tIs protein detected in both spermatogonia and neurons?\t$cell_types_header\n";
foreach my $gene_name (@selfish_genes)
	{ my $out_line = '';
	  my $num_cell_types_in_which_protein_detected = 0; my $in_spg = 'no'; my $in_male_germline = 'no';
	  my $num_male_germ_cell_types_in_which_protein_detected = 0;
	  my $num_neuronal_cell_types_in_which_protein_detected = 0;
	  foreach my $cell_type (@sorted_cell_types)
		{ my $level = 'No data OR uncertain data';
		  if (exists($levels{$gene_name}{$cell_type}))
			{ $level = $levels{$gene_name}{$cell_type};
			  if ($level ne 'Not detected')
				{ $num_cell_types_in_which_protein_detected++;
				  if ($cell_type eq 'testis/spermatogonia cells')
					{ $in_spg = 'yes'; }
				  if ($cell_type eq 'testis/cells in seminiferous ducts')
					{ $in_spg = 'not checked';
					  $in_male_germline = 'probably (in seminiferous ducts)';
					}
				  if (exists($male_germ_cells{$cell_type}))
					{ $num_male_germ_cell_types_in_which_protein_detected++;
					  $in_male_germline = 'yes';
					}
				  if (exists($neuronal_cells{$cell_type}))
					{ $num_neuronal_cell_types_in_which_protein_detected++; }
				}
			}
		  $out_line .= "$level\t";
		}
	  $out_line =~ s/\t$//;
	  my $pct_cell_types_in_which_protein_detected = sprintf("%.2f",(($num_cell_types_in_which_protein_detected/$total_no_of_cell_types)*100));
	  my $in_spg_and_neuron = 'no';
	  if (($num_male_germ_cell_types_in_which_protein_detected > 0) and ($num_neuronal_cell_types_in_which_protein_detected > 0))
		{ $in_spg_and_neuron = 'yes'; }
	  print OUT "$gene_name\t$num_cell_types_in_which_protein_detected\t$pct_cell_types_in_which_protein_detected\t$in_male_germline\t$in_spg\t$num_male_germ_cell_types_in_which_protein_detected\t$num_neuronal_cell_types_in_which_protein_detected\t$in_spg_and_neuron\t$out_line\n";
	}

close(OUT) or die $!;
exit 1;