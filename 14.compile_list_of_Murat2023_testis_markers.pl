use strict;
use warnings;

# PARAMETERS
my $ens_version   = 'Ens106'; # 'Ens115';
my @selfish_genes = ("ARID1B","BCAS3","BRAF","CBL","CERT1","CSNK2A1","CTBP1","CTNNB1","DYRK1A","FGFR2","FGFR3","FOXG1","G3BP1","GNB1","GRIN2B","HRAS","KCNA1","KDM5B","KRAS","MAP2K1","MAP2K2","MIB1","MTOR","NARS1","NF1","NRAS","PACS1","PACS2","PPP1CB","PPP2R5D","PSMC5","PTEN","PTPN11","RAF1","RET","SHOC2","SMAD4","SOS1","SPRY2","TCF7L2","TNPO3");
my %selfish_genes = map {$_ => 1} @selfish_genes;

# REQUIREMENTS
my $in_dir    = "dataframes_for_making_upset_plot_of_Murat2023_marker_genes.$ens_version"; # from 13.parse_Murat2023_testis_marker_file.pl
my $in_file1  = "$in_dir/uSPG-primate.txt";
my $in_file2  = "$in_dir/dSPG-primate.txt";
my $in_file3  = "$in_dir/leptotene_SPC-primate.txt";
my $in_file4  = "$in_dir/zygotene_SPC-primate.txt";
my $in_file5  = "$in_dir/pachytene_SPC-primate.txt";
my $in_file6  = "$in_dir/early_round_SPD-primate.txt";
my $in_file7  = "$in_dir/late_round_SPD-primate.txt";
my $in_file8  = "$in_dir/elongated_SPD-primate.txt";
my $in_file9  = "$in_dir/Sertoli-primate.txt";
my $in_file10 = "$in_dir/other_somatic-primate.txt";
my $in_file11 = "$in_dir/spermatogonia-all.txt";
my $in_file12 = "$in_dir/spermatocytes-all.txt";
my $in_file13 = "$in_dir/round_SPD-all.txt";
my $in_file14 = "$in_dir/elongated_SPD-all.txt";
my $in_file15 = "$in_dir/Sertoli-all.txt";
my $in_file16 = "$in_dir/other_somatic-all.txt";
my $fatal     = 0;
if (!(-d($in_dir)))    { $fatal++; print "ERROR: cannot find $in_dir\n";    }
if (!(-e($in_file1)))  { $fatal++; print "ERROR: cannot find $in_file1\n";  }
if (!(-e($in_file2)))  { $fatal++; print "ERROR: cannot find $in_file2\n";  }
if (!(-e($in_file3)))  { $fatal++; print "ERROR: cannot find $in_file3\n";  }
if (!(-e($in_file4)))  { $fatal++; print "ERROR: cannot find $in_file4\n";  }
if (!(-e($in_file5)))  { $fatal++; print "ERROR: cannot find $in_file5\n";  }
if (!(-e($in_file6)))  { $fatal++; print "ERROR: cannot find $in_file6\n";  }
if (!(-e($in_file7)))  { $fatal++; print "ERROR: cannot find $in_file7\n";  }
if (!(-e($in_file8)))  { $fatal++; print "ERROR: cannot find $in_file8\n";  }
if (!(-e($in_file9)))  { $fatal++; print "ERROR: cannot find $in_file9\n";  }
if (!(-e($in_file10))) { $fatal++; print "ERROR: cannot find $in_file10\n"; }
if (!(-e($in_file11))) { $fatal++; print "ERROR: cannot find $in_file11\n"; }
if (!(-e($in_file12))) { $fatal++; print "ERROR: cannot find $in_file12\n"; }
if (!(-e($in_file13))) { $fatal++; print "ERROR: cannot find $in_file13\n"; }
if (!(-e($in_file14))) { $fatal++; print "ERROR: cannot find $in_file14\n"; }
if (!(-e($in_file15))) { $fatal++; print "ERROR: cannot find $in_file15\n"; }
if (!(-e($in_file16))) { $fatal++; print "ERROR: cannot find $in_file16\n"; }
exit 1 if ($fatal > 0);

# OUTPUT
my $out_file = "concat_dataframes_for_making_upset_plot_of_Murat2023_marker_genes.$ens_version.txt";
open(OUT,'>',$out_file) or die $!;
print OUT "Dataset\tTesticular cell type\tCommon gene name for orthogroup/Ensembl gene IDs in this orthogroup\tbonobo\tchimp\tgibbon\tgorilla\thuman\tmacaque\tmarmoset\tchicken\tmouse\topossum\tplatypus\tNo. of species in which gene is differentially expressed in this testicular cell type\tIs this gene one in which selfish spermatogonial mutations have been observed?\n";

for(my $x=1;$x<=16;$x++)
	{ my $in_file; my $dataset; my $cell_type;
	  if    ($x == 1)  { $in_file = $in_file1;  $dataset = '7 primate'; $cell_type = 'uSPG'; 			}
	  elsif ($x == 2)  { $in_file = $in_file2;  $dataset = '7 primate'; $cell_type = 'dSPG'; 			}
	  elsif ($x == 3)  { $in_file = $in_file3;  $dataset = '7 primate'; $cell_type = 'leptotene SPC';   }
	  elsif ($x == 4)  { $in_file = $in_file4;  $dataset = '7 primate'; $cell_type = 'zygotene SPC';    }
	  elsif ($x == 5)  { $in_file = $in_file5;  $dataset = '7 primate'; $cell_type = 'pachytene SPC';   }
	  elsif ($x == 6)  { $in_file = $in_file6;  $dataset = '7 primate'; $cell_type = 'early round SPD'; }
	  elsif ($x == 7)  { $in_file = $in_file7;  $dataset = '7 primate'; $cell_type = 'late round SPD';  }
	  elsif ($x == 8)  { $in_file = $in_file8;  $dataset = '7 primate'; $cell_type = 'elongated SPD'; 	}
	  elsif ($x == 9)  { $in_file = $in_file9;  $dataset = '7 primate'; $cell_type = 'Sertoli'; 		}
	  elsif ($x == 10) { $in_file = $in_file10; $dataset = '7 primate'; $cell_type = 'other somatic'; 	}
	  elsif ($x == 11) { $in_file = $in_file11; $dataset = '11 animal'; $cell_type = 'spermatogonia'; 	}
	  elsif ($x == 12) { $in_file = $in_file12; $dataset = '11 animal'; $cell_type = 'spermatocytes'; 	}
	  elsif ($x == 13) { $in_file = $in_file13; $dataset = '11 animal'; $cell_type = 'round SPD'; 		}
	  elsif ($x == 14) { $in_file = $in_file14; $dataset = '11 animal'; $cell_type = 'elongated SPD'; 	}
	  elsif ($x == 15) { $in_file = $in_file15; $dataset = '11 animal'; $cell_type = 'Sertoli'; 		}
	  elsif ($x == 16) { $in_file = $in_file16; $dataset = '11 animal'; $cell_type = 'other somatic'; 	}
	  open(IN,$in_file) or die $!;
	  while(<IN>)
		{ next if ($. == 1);
		  my $line = $_; chomp($line);
		  my @line = split(/\t/,$line);
		  my $gene_name_and_ids = $line[0]; my $bonobo = '';; my $chimp = ''; my $gibbon = ''; my $gorilla = ''; my $human = ''; my $macaque = ''; my $marmoset = ''; my $chicken = ''; my $mouse = ''; my $opossum = ''; my $platypus = '';
		  if (($x >= 1) and ($x <= 10))
			{ $bonobo = $line[1]; $chimp = $line[2]; $gibbon = $line[3]; $gorilla = $line[4]; $human = $line[5]; $macaque = $line[6]; $marmoset = $line[7]; }
		  elsif ($x >= 11)
			{ $bonobo = $line[1]; $chicken = $line[2]; $chimp = $line[3]; $gibbon = $line[4]; $gorilla = $line[5]; $human = $line[6]; $macaque = $line[7]; $marmoset = $line[8]; $mouse = $line[9]; $opossum = $line[10]; $platypus = $line[11]; }
		  my $num_true = 0;
		  if ($bonobo   eq 'TRUE') { $num_true++; }
		  if ($chimp    eq 'TRUE') { $num_true++; }
		  if ($gibbon   eq 'TRUE') { $num_true++; }
		  if ($gorilla  eq 'TRUE') { $num_true++; }
		  if ($human    eq 'TRUE') { $num_true++; }
		  if ($macaque  eq 'TRUE') { $num_true++; }
		  if ($marmoset eq 'TRUE') { $num_true++; }
		  if ($chicken  eq 'TRUE') { $num_true++; }
		  if ($mouse    eq 'TRUE') { $num_true++; }
		  if ($opossum  eq 'TRUE') { $num_true++; }
		  if ($platypus eq 'TRUE') { $num_true++; }
		  my $gene_name; my $is_selfish = 'no';
		  if ($gene_name_and_ids =~ /^(.*?)\|.+$/) { $gene_name = $1; }
		  if (exists($selfish_genes{$gene_name})) { $is_selfish = 'yes'; }
		  print OUT "$dataset\t$cell_type\t$gene_name_and_ids\t$bonobo\t$chimp\t$gibbon\t$gorilla\t$human\t$macaque\t$marmoset\t$chicken\t$mouse\t$opossum\t$platypus\t$num_true\t$is_selfish\n";
		}
	  close(IN) or die $!;
	}

close(OUT) or die $!;
exit 1;