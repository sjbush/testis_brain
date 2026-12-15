=head
# PURPOSE: are male fertility-associated genes detectably expressed in the brain at the critical embryonic stages of neurodevelopment? 

library(tidyverse)
library(ggbeeswarm)
theme_set(theme_bw())

# SUPPLEMENTARY FIGURE 13
df<-read.table('C:/Users/User/Desktop/testis_brain/expression_of_testis_genes_during_brain_development.txt',header=T,sep='\t')
df$Age <- factor(df$Age, levels = c("8 pcw","9 pcw","12 pcw","13 pcw","16 pcw","17 pcw","19 pcw","21 pcw","24 pcw","25 pcw","26 pcw","35 pcw","37 pcw","4 mos","10 mos","1 yrs","2 yrs","3 yrs","4 yrs","8 yrs","11 yrs","13 yrs","15 yrs","18 yrs","19 yrs","21 yrs","23 yrs","30 yrs","36 yrs","37 yrs","40 yrs"))
df.sub <- subset(df,(df$Is.this.a.gene.with.selfish.spermatogonial.mutations..one.of.n.14.. == 'yes'))
df <- df.sub
ggplot(df, aes(x=as.factor(Age), y=Avg..RPKM)) + geom_boxplot() + theme_bw() + xlab('Age') + ylab('Mean RPKM') + theme(axis.text.x=element_text(angle=90)) + scale_y_log10(limits=c(0.1,100),breaks=c(0.1,1,10,100),labels=c(0.1,1,10,100))

# SUPPLEMENTARY FIGURE 14
df<-read.table('C:/Users/User/Desktop/testis_brain/expression_of_testis_genes_during_brain_development.txt',header=T,sep='\t')
df$Age <- factor(df$Age, levels = c("8 pcw","9 pcw","12 pcw","13 pcw","16 pcw","17 pcw","19 pcw","21 pcw","24 pcw","25 pcw","26 pcw","35 pcw","37 pcw","4 mos","10 mos","1 yrs","2 yrs","3 yrs","4 yrs","8 yrs","11 yrs","13 yrs","15 yrs","18 yrs","19 yrs","21 yrs","23 yrs","30 yrs","36 yrs","37 yrs","40 yrs"))
df.sub <- subset(df,(df$Is.this.a.spermatogenesis.associated.gene..one.of.n.217.. == 'yes'))
df <- df.sub
ggplot(df, aes(x=as.factor(Age), y=Avg..RPKM)) + geom_violin() + theme_bw() + xlab('Age') + ylab('Mean RPKM') + theme(axis.text.x=element_text(angle=90)) + scale_y_log10(limits=c(0.001,1000),breaks=c(0.001,0.01,0.1,1,10,100,1000),labels=c(0.001,0.01,0.1,1,10,100,1000))

# SUPPLEMENTARY FIGURE 15
df<-read.table('C:/Users/User/Desktop/testis_brain/expression_of_testis_genes_during_brain_development.txt',header=T,sep='\t')
df$Age <- factor(df$Age, levels = c("8 pcw","9 pcw","12 pcw","13 pcw","16 pcw","17 pcw","19 pcw","21 pcw","24 pcw","25 pcw","26 pcw","35 pcw","37 pcw","4 mos","10 mos","1 yrs","2 yrs","3 yrs","4 yrs","8 yrs","11 yrs","13 yrs","15 yrs","18 yrs","19 yrs","21 yrs","23 yrs","30 yrs","36 yrs","37 yrs","40 yrs"))
df.sub <- subset(df,(df$Is.this.a.male.fertility.associated.gene..one.of.n.154.. == 'yes'))
df <- df.sub
ggplot(df, aes(x=as.factor(Age), y=Avg..RPKM)) + geom_violin() + theme_bw() + xlab('Age') + ylab('Mean RPKM') + theme(axis.text.x=element_text(angle=90)) + scale_y_log10(limits=c(0.001,1000),breaks=c(0.001,0.01,0.1,1,10,100,1000),labels=c(0.001,0.01,0.1,1,10,100,1000))

=cut

use strict;
use warnings;
use Acme::Tools qw(avg);

# REQUIREMENTS
my $in_file1 = 'BrainSpan_dev_transcriptome/rows_metadata.csv'; # this is the Allen BrainSpan Atlas Developmental Transcriptome dataset, specifically the file of normalised expression level estimates “RNA-seq Gencode v10 summarised to genes”, downloaded from https://www.brainspan.org/api/v2/well_known_file_download/267666525. For details, see https://www.brainspan.org/static/download.html
my $in_file2 = 'BrainSpan_dev_transcriptome/columns_metadata.csv';
my $in_file3 = 'BrainSpan_dev_transcriptome/expression_matrix.csv';
if (!(-e($in_file1))) { print "ERROR: cannot find $in_file1\n"; exit 1; }
if (!(-e($in_file2))) { print "ERROR: cannot find $in_file2\n"; exit 1; }
if (!(-e($in_file3))) { print "ERROR: cannot find $in_file3\n"; exit 1; }

# PARAMETERS
my @ages = ("8 pcw","9 pcw","12 pcw","13 pcw","16 pcw","17 pcw","19 pcw","21 pcw","24 pcw","25 pcw","26 pcw","35 pcw","37 pcw","4 mos","10 mos","1 yrs","2 yrs","3 yrs","4 yrs","8 yrs","11 yrs","13 yrs","15 yrs","18 yrs","19 yrs","21 yrs","23 yrs","30 yrs","36 yrs","37 yrs","40 yrs");
my $ages = join("\t",@ages);
my @ssc_genes = (qw/ENSG00000161940 ENSG00000244405 ENSG00000151892 ENSG00000172201 ENSG00000132130 ENSG00000188425 ENSG00000139515 ENSG00000163508 ENSG00000154096/); # BCL6B, ETV5, GFRA1, ID4, LHX1, NANOS2, PDX1, TBR2 (EOMES), THY1
my %ssc_genes = map {$_ => 1} @ssc_genes;
my @selfish_genes = (qw/ENSG00000157764 ENSG00000110395 ENSG00000066468 ENSG00000068078 ENSG00000174775 ENSG00000133703 ENSG00000169032 ENSG00000126934 ENSG00000213281 ENSG00000179295 ENSG00000132155 ENSG00000165731 ENSG00000141646 ENSG00000115904/);
my %selfish_genes = map {$_ => 1} @selfish_genes;
my $num_selfish_genes = scalar keys %selfish_genes;
my @spermatogenesis_genes = (qw/ENSG00000152990
ENSG00000110395
ENSG00000010278
ENSG00000183765
ENSG00000137090
ENSG00000143006
ENSG00000046604
ENSG00000107105
ENSG00000111674
ENSG00000119888
ENSG00000171824
ENSG00000068078
ENSG00000102081
ENSG00000151892
ENSG00000172201
ENSG00000091409
ENSG00000150093
ENSG00000157404
ENSG00000131914
ENSG00000147381
ENSG00000111704
ENSG00000188425
ENSG00000187556
ENSG00000166049
ENSG00000009709
ENSG00000116273
ENSG00000028277
ENSG00000007062
ENSG00000181433
ENSG00000101115
ENSG00000134595
ENSG00000134668
ENSG00000126752
ENSG00000241476
ENSG00000165584
ENSG00000268009
ENSG00000157350
ENSG00000154096
ENSG00000007255
ENSG00000258992
ENSG00000154277
ENSG00000171794
ENSG00000109906
ENSG00000155592
ENSG00000148773
ENSG00000165731
ENSG00000165643
ENSG00000146857
ENSG00000113916
ENSG00000161940
ENSG00000012048
ENSG00000116254
ENSG00000134852
ENSG00000124092
ENSG00000205250
ENSG00000135625
ENSG00000244405
ENSG00000138685
ENSG00000150907
ENSG00000136574
ENSG00000172273
ENSG00000137309
ENSG00000105997
ENSG00000125968
ENSG00000115738
ENSG00000130522
ENSG00000127528
ENSG00000136826
ENSG00000071655
ENSG00000005302
ENSG00000185697
ENSG00000101057
ENSG00000122859
ENSG00000136931
ENSG00000148200
ENSG00000143799
ENSG00000064933
ENSG00000185668
ENSG00000164256
ENSG00000101883
ENSG00000170365
ENSG00000113658
ENSG00000120693
ENSG00000120669
ENSG00000124766
ENSG00000149136
ENSG00000168610
ENSG00000135111
ENSG00000071564
ENSG00000148737
ENSG00000114126
ENSG00000242852
ENSG00000187546
ENSG00000153930
ENSG00000107518
ENSG00000112276
ENSG00000214814
ENSG00000166225
ENSG00000128322
ENSG00000115221
ENSG00000108244
ENSG00000173621
ENSG00000196091
ENSG00000095777
ENSG00000197168
ENSG00000170091
ENSG00000124818
ENSG00000204688
ENSG00000132429
ENSG00000153253
ENSG00000074621
ENSG00000065609
ENSG00000123610
ENSG00000163092
ENSG00000144331
ENSG00000136518
ENSG00000072364
ENSG00000049618
ENSG00000133794
ENSG00000105011
ENSG00000154438
ENSG00000085224
ENSG00000152430
ENSG00000204256
ENSG00000169925
ENSG00000158428
ENSG00000129315
ENSG00000153046
ENSG00000149187
ENSG00000159259
ENSG00000116254
ENSG00000138433
ENSG00000134852
ENSG00000125107
ENSG00000214575
ENSG00000165934
ENSG00000119203
ENSG00000160917
ENSG00000008405
ENSG00000121671
ENSG00000204209
ENSG00000071626
ENSG00000109832
ENSG00000110367
ENSG00000100697
ENSG00000178028
ENSG00000179151
ENSG00000100393
ENSG00000183495
ENSG00000129654
ENSG00000119392
ENSG00000170627
ENSG00000116478
ENSG00000196591
ENSG00000068024
ENSG00000162639
ENSG00000185122
ENSG00000080824
ENSG00000171757
ENSG00000143194
ENSG00000181085
ENSG00000152601
ENSG00000139793
ENSG00000076770
ENSG00000073111
ENSG00000136146
ENSG00000099917
ENSG00000042429
ENSG00000112282
ENSG00000008838
ENSG00000160563
ENSG00000198160
ENSG00000130382
ENSG00000073146
ENSG00000132780
ENSG00000189134
ENSG00000170485
ENSG00000037474
ENSG00000166889
ENSG00000148843
ENSG00000033800
ENSG00000125207
ENSG00000197181
ENSG00000134627
ENSG00000112531
ENSG00000175582
ENSG00000132341
ENSG00000087903
ENSG00000080298
ENSG00000081019
ENSG00000175792
ENSG00000183207
ENSG00000160633
ENSG00000080503
ENSG00000099956
ENSG00000173473
ENSG00000139613
ENSG00000091640
ENSG00000006282
ENSG00000096063
ENSG00000136450
ENSG00000147133
ENSG00000141384
ENSG00000064995
ENSG00000139546
ENSG00000156414
ENSG00000198586
ENSG00000146872
ENSG00000144747
ENSG00000107614
ENSG00000196367
ENSG00000211460
ENSG00000116918
ENSG00000204815
ENSG00000103275
ENSG00000253797
ENSG00000108651
ENSG00000136709
ENSG00000082898/);
my %spermatogenesis_genes = map {$_ => 1} @spermatogenesis_genes;
my $num_spermatogenesis_genes = scalar keys %spermatogenesis_genes;
my @fertility_genes = (qw/ENSG00000187003
ENSG00000181786
ENSG00000143199
ENSG00000173698
ENSG00000104899
ENSG00000135409
ENSG00000011201
ENSG00000118137
ENSG00000169083
ENSG00000102931
ENSG00000118690
ENSG00000169126
ENSG00000130734
ENSG00000105146
ENSG00000085185
ENSG00000125378
ENSG00000101144
ENSG00000173068
ENSG00000166762
ENSG00000109881
ENSG00000284862
ENSG00000141519
ENSG00000167131
ENSG00000163492
ENSG00000198003
ENSG00000079335
ENSG00000198707
ENSG00000197748
ENSG00000206530
ENSG00000120051
ENSG00000089101
ENSG00000181378
ENSG00000105792
ENSG00000183833
ENSG00000158023
ENSG00000001626
ENSG00000171316
ENSG00000140459
ENSG00000160882
ENSG00000148795
ENSG00000137869
ENSG00000231852
ENSG00000139549
ENSG00000150990
ENSG00000100206
ENSG00000137090
ENSG00000154099
ENSG00000165506
ENSG00000256061
ENSG00000080572
ENSG00000114841
ENSG00000039139
ENSG00000115423
ENSG00000118997
ENSG00000124721
ENSG00000197653
ENSG00000105877
ENSG00000187775
ENSG00000122735
ENSG00000179532
ENSG00000171962
ENSG00000177990
ENSG00000187741
ENSG00000187790
ENSG00000107831
ENSG00000158815
ENSG00000077782
ENSG00000131808
ENSG00000170820
ENSG00000188738
ENSG00000136574
ENSG00000147174
ENSG00000147437
ENSG00000109163
ENSG00000136720
ENSG00000203859
ENSG00000130948
ENSG00000157423
ENSG00000187535
ENSG00000147255
ENSG00000152580
ENSG00000144730
ENSG00000248099
ENSG00000161609
ENSG00000116014
ENSG00000161594
ENSG00000104826
ENSG00000138039
ENSG00000010626
ENSG00000129295
ENSG00000159374
ENSG00000013619
ENSG00000095015
ENSG00000167077
ENSG00000162039
ENSG00000138587
ENSG00000057468
ENSG00000204410
ENSG00000124920
ENSG00000162711
ENSG00000169297
ENSG00000136931
ENSG00000008710
ENSG00000139151
ENSG00000142731
ENSG00000114554
ENSG00000118557
ENSG00000146453
ENSG00000064835
ENSG00000163421
ENSG00000101292
ENSG00000175325
ENSG00000129646
ENSG00000101883
ENSG00000130363
ENSG00000111834
ENSG00000169218
ENSG00000133105
ENSG00000075213
ENSG00000140623
ENSG00000165181
ENSG00000112053
ENSG00000066230
ENSG00000181449
ENSG00000134595
ENSG00000125398
ENSG00000100146
ENSG00000141255
ENSG00000152582
ENSG00000277893
ENSG00000147465
ENSG00000184895
ENSG00000066923
ENSG00000167098
ENSG00000171772
ENSG00000161860
ENSG00000196074
ENSG00000139351
ENSG00000169836
ENSG00000156414
ENSG00000249961
ENSG00000120498
ENSG00000121101
ENSG00000133863
ENSG00000007350
ENSG00000108395
ENSG00000135951
ENSG00000149292
ENSG00000137473
ENSG00000134588
ENSG00000120008
ENSG00000184937
ENSG00000196584
ENSG00000141497/);
my %fertility_genes = map {$_ => 1} @fertility_genes;
my $num_fertility_genes = scalar keys %fertility_genes;

# OUTPUT
my $out_file = 'expression_of_testis_genes_during_brain_development.txt';
open(OUT,'>',$out_file) or die $!;
print OUT "Ensembl gene ID\tGene name\t";
print OUT "Is this a SSC-enriched gene?\t";
print OUT "Is this a gene with selfish spermatogonial mutations (one of n=$num_selfish_genes)?\t";
print OUT "Is this a spermatogenesis-associated gene (one of n=$num_spermatogenesis_genes)?\t";
print OUT "Is this a male fertility-associated gene (one of n=$num_fertility_genes)?\t";
print OUT "Age\tn\tAvg. RPKM\n";

# STORE GENE NAMES
my %gene_names = (); my %gene_id_to_name_lookup = ();
open(IN,$in_file1) or die $!;
while(<IN>)
	{ next if ($. == 1);
	  my $line = $_; chomp($line); $line =~ s/\"//g;
	  my @line = split(/\,/,$line);
	  my $row_num = $line[0]; my $gene_id = $line[2]; my $gene_name = $line[3];
	  $gene_names{$row_num}{name} = $gene_name;
	  $gene_names{$row_num}{id}   = $gene_id;
	  $gene_id_to_name_lookup{$gene_id} = $gene_name;
	}
close(IN) or die $!;

# STORE SAMPLE NAMES
my %sample_names = ();
open(IN,$in_file2) or die $!;
while(<IN>)
	{ next if ($. == 1);
	  my $line = $_; chomp($line); $line =~ s/\"//g;
	  my @line = split(/\,/,$line);
	  my $col_num = $line[0]; my $age = $line[3]; my $sex = $line[4]; my $structure_acronym = $line[6];
	  $sample_names{$col_num}{age} = $age;
	  $sample_names{$col_num}{sex} = $sex;
	  $sample_names{$col_num}{struc} = $structure_acronym;
	}
close(IN) or die $!;

# PARSE EXPRESSION MATRIX
my $eof;
open(IN,$in_file3) or die $!;
while(<IN>) { $eof = $.; }
close(IN) or die $!;
my %exp = ();
open(IN,$in_file3) or die $!;
while(<IN>)
	{ my $pc = sprintf("%.2f",(($./$eof)*100)); print "$pc%...\n";
	  my $line = $_; chomp($line);
	  my @line = split(/\,/,$line);
	  my $row_num = $line[0];
	  my $gene_id = $gene_names{$row_num}{id};
	  for(my $x=1;$x<@line;$x++)
		{ my $exp   = $line[$x];
		  my $age   = $sample_names{$x}{age};
		  my $sex   = $sample_names{$x}{sex};
		  my $struc = $sample_names{$x}{struc};
		  next if ($struc ne 'CBC');
		  push(@{$exp{$gene_id}{$age}},$exp);
		}
	}
close(IN) or die $!;

my @gene_ids = ();
while((my $gene_id,my $irrel)=each(%exp))
	{ push(@gene_ids,$gene_id); }
my @sorted_gene_ids = sort {"\L$a" cmp "\L$b"} @gene_ids;
foreach my $gene_id (@sorted_gene_ids)
	{ print "$gene_id...\n";
	  my $is_this_a_ssc_gene = 'no'; my $is_this_a_selfish_gene = 'no'; my $is_this_a_spermatogenesis_gene = 'no'; my $is_this_a_male_fertility_gene = 'no';
	  if (exists($ssc_genes{$gene_id})) 			{ $is_this_a_ssc_gene 		  	  = 'yes'; }
	  if (exists($selfish_genes{$gene_id})) 		{ $is_this_a_selfish_gene 		  = 'yes'; }
	  if (exists($spermatogenesis_genes{$gene_id})) { $is_this_a_spermatogenesis_gene = 'yes'; }
	  if (exists($fertility_genes{$gene_id})) 	    { $is_this_a_male_fertility_gene  = 'yes'; }
	  foreach my $age (@ages)
		{ next if (!(exists($exp{$gene_id}{$age})));
		  my @rpkm = @{$exp{$gene_id}{$age}};
		  my $avg_rpkm = avg(@rpkm);
		  my $n = @rpkm;
		  my $gene_name = $gene_id_to_name_lookup{$gene_id};
		  print OUT "$gene_id\t$gene_name\t$is_this_a_ssc_gene\t$is_this_a_selfish_gene\t$is_this_a_spermatogenesis_gene\t$is_this_a_male_fertility_gene\t$age\t$n\t$avg_rpkm\n";
		}
	}
close(OUT) or die $!;

exit 1;
