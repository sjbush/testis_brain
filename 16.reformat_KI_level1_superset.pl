=head

AFTER USAGE:

library(tidyverse)
library(ggbeeswarm)
theme_set(theme_bw())

# SUPPLEMENTARY FIGURE 10: beeswarm plot of the brain cellular specificity of selfishly-selected genes
df<-read.table('C:/Users/User/Desktop/testis_brain/Documents/Raw data/Skene2018_KI_level1_superset_transposed.txt',header=T,sep='\t')
df.sub<-subset(df,(df$Gene == 'Braf' | df$Gene == 'Cbl' | df$Gene == 'Fgfr2' | df$Gene == 'Fgfr3' | df$Gene == 'Hras' | df$Gene == 'Kras' | df$Gene == 'Map2k1' | df$Gene == 'Map2k2' | df$Gene == 'Nras' | df$Gene == 'Ptpn11' | df$Gene == 'Raf1' | df$Gene == 'Ret' | df$Gene == 'Smad4' | df$Gene == 'Sos1'))
df<-df.sub
fig <- ggplot(df, aes(x=as.factor(Cell.type),y=Specificity,color=as.factor(Gene))) + geom_beeswarm(size=1) + xlab('Cell type') + ylab('Specificity') + theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + scale_color_manual(name="Gene",values=c("red","pink","deepskyblue","gold","darkmagenta","blue","violet","brown","darkblue","green","grey","black","purple","chartreuse"))

# beeswarm plot of the brain cellular specificity of genes only detected at the protein level in human spermatogonia, and no other germ cell type, from von Kopylow and Speiss (2017)
df<-read.table('C:/Users/User/Desktop/testis_brain/Documents/Raw data/Skene2018_KI_level1_superset_transposed.txt',header=T,sep='\t')
df.sub<-subset(df,(df$Gene == 'Braf' | df$Gene == 'Cbl' | df$Gene == 'Cd9' | df$Gene == 'Chek2' | df$Gene == 'Dmrt1' | df$Gene == 'Dmrtb1' | df$Gene == 'Dsg2' | df$Gene == 'Elavl2' | df$Gene == 'Eno2' | df$Gene == 'Epcam' | df$Gene == 'Exosc10' | df$Gene == 'Ffgf3' | df$Gene == 'Fmr1' | df$Gene == 'Gfra1' | df$Gene == 'Id4' | df$Gene == 'Itga6' | df$Gene == 'Itgb1' | df$Gene == 'Kit' | df$Gene == 'Lin28a' | df$Gene == 'Magea4' | df$Gene == 'Nanog' | df$Gene == 'Nanos2' | df$Gene == 'Nanos3' | df$Gene == 'Pasd1' | df$Gene == 'Pax7' | df$Gene == 'Phf13' | df$Gene == 'Pou2f2' | df$Gene == 'Prom1' | df$Gene == 'Sage1' | df$Gene == 'Sall4' | df$Gene == 'Sox3' | df$Gene == 'Spocd1' | df$Gene == 'Ssx1' | df$Gene == 'Ssx2' | df$Gene == 'Ssx3' | df$Gene == 'Ssx4' | df$Gene == 'St3gal2' | df$Gene == 'Thy1' | df$Gene == 'Trappc6a' | df$Gene == 'Tspy1' | df$Gene == 'Uchl1' | df$Gene == 'Utf1' | df$Gene == 'Zbtb16' | df$Gene == 'Zkscan2'))
df<-df.sub
fig <- ggplot(df, aes(x=as.factor(Cell.type),y=Specificity)) + geom_beeswarm(size=1) + xlab('Cell type') + ylab('Specificity') + theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1))
fig <- ggplot(df, aes(x = reorder(as.factor(Cell.type),Specificity,FUN=median), y = Specificity)) + geom_beeswarm(size=1) + xlab('Cell type') + ylab('Specificity') + theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1))

# beeswarm plot of the brain cellular specificity of SSC-enriched genes
df<-read.table('C:/Users/User/Desktop/testis_brain/Documents/Raw data/Skene2018_KI_level1_superset_transposed.txt',header=T,sep='\t')
df.sub<-subset(df,(df$Gene == 'Bclb6' | df$Gene == 'Etv5' | df$Gene == 'Id4' | df$Gene == 'Lhx1' | df$Gene == 'Nanos2' | df$Gene == 'Pdx1' | df$Gene == 'Eomes' | df$Gene == 'Gfra1' | df$Gene == 'Thy1'))
df<-df.sub
fig <- ggplot(df, aes(x=as.factor(Cell.type),y=Specificity)) + geom_beeswarm(size=1) + xlab('Cell type') + ylab('Specificity') + theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1))
fig <- ggplot(df, aes(x = reorder(as.factor(Cell.type),Specificity,FUN=median), y = Specificity)) + geom_beeswarm(size=1) + xlab('Cell type') + ylab('Specificity') + theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1))

# SUPPLEMENTARY FIGURE 11: violin plot of the brain cellular specificity of the following set of combined gene lists (n = 218 genes):
# (1) Genes only detected at the protein level in human spermatogonia, and no other germ cell type, from von Kopylow and Speiss (2017)
# (2) Other markers of undifferentiated, differentiating, and differentiated human spermatogonia, listed in Cheng, et al. (2022) and not repeating those above
# (3) Transcription factors expressed in human SSCs or spermatogonia, determined by single-cell RNA-sequencing, compiled in Table 1 of Fang, et al. (2022), and not repeating those above
# (4) Genes considered uniquely active in human germ cells by Liao, et al. (2024), implying possible human-specific roles in spermatogenesis
# (5) Core (conserved) components of the metazoan spermatogenic program, from Figure 2E of Correia, et al. (2024)
df<-read.table('C:/Users/User/Desktop/testis_brain/Documents/Raw data/Skene2018_KI_level1_superset_transposed.txt',header=T,sep='\t')
df.sub<-subset(df,(df$Gene == 'Braf' | df$Gene == 'Cbl' | df$Gene == 'Cd9' | df$Gene == 'Chek2' | df$Gene == 'Dmrt1' | df$Gene == 'Dmrtb1' | df$Gene == 'Dsg2' | df$Gene == 'Elavl2' | df$Gene == 'Eno2' | df$Gene == 'Epcam' | df$Gene == 'Exosc10' | df$Gene == 'Ffgf3' | df$Gene == 'Fmr1' | df$Gene == 'Gfra1' | df$Gene == 'Id4' | df$Gene == 'Itga6' | df$Gene == 'Itgb1' | df$Gene == 'Kit' | df$Gene == 'Lin28a' | df$Gene == 'Magea4' | df$Gene == 'Nanog' | df$Gene == 'Nanos2' | df$Gene == 'Nanos3' | df$Gene == 'Pasd1' | df$Gene == 'Pax7' | df$Gene == 'Phf13' | df$Gene == 'Pou2f2' | df$Gene == 'Prom1' | df$Gene == 'Sage1' | df$Gene == 'Sall4' | df$Gene == 'Sox3' | df$Gene == 'Spocd1' | df$Gene == 'Ssx1' | df$Gene == 'Ssx2' | df$Gene == 'Ssx3' | df$Gene == 'Ssx4' | df$Gene == 'St3gal2' | df$Gene == 'Thy1' | df$Gene == 'Trappc6a' | df$Gene == 'Tspy1' | df$Gene == 'Uchl1' | df$Gene == 'Utf1' | df$Gene == 'Zbtb16' | df$Gene == 'Zkscan2' | df$Gene == 'Mki67' | df$Gene == 'Ret' | df$Gene == 'Sohlh1' | df$Gene == 'Stra8' | df$Gene == 'Bcl6' | df$Gene == 'Bcl6b' | 
df$Gene == 'Brca1' | df$Gene == 'Chd5' | df$Gene == 'Clock' | df$Gene == 'Ctcfl' | df$Gene == 'E2f4' | df$Gene == 'Egr4' | df$Gene == 'Etv5' | df$Gene == 'Fgf2' | df$Gene == 'Foxo1' | (df$Gene == 'Gata4' | df$Gene == 'Hinfp' | df$Gene == 'Hmga1' | df$Gene == 'Hoxa3' | df$Gene == 'Id1' | df$Gene == 'Id2' | df$Gene == 'Jund' | df$Gene == 'Klf2' | df$Gene == 'Klf4' | df$Gene == 'Mbd3' | df$Gene == 'Msl3' | df$Gene == 'Mybl1' | df$Gene == 'Mybl2' | df$Gene == 'Neurog3' | df$Gene == 'Nr5a1' | df$Gene == 'Nr6a1' | df$Gene == 'Parp1' | df$Gene == 'Pms1' | df$Gene == 'Pou3f1' | df$Gene == 'Prdm9' | df$Gene == 'Rhoxf1' | df$Gene == 'Smad1' | df$Gene == 'Smad5' | df$Gene == 'Smad9' | df$Gene == 'Sohlh2' | df$Gene == 'Sox4' | df$Gene == 'Ssrp1' | df$Gene == 'Stat3' | df$Gene == 'Tbx3' | df$Gene == 'Tcf3' | df$Gene == 'Tcf7l2' | df$Gene == 'Tfdp2' | df$Gene == 'Znf709' | df$Gene == 'Agmo' | df$Gene == 'Ankfn1' | df$Gene == 'Atrnl1' | df$Gene == 'Bves' | df$Gene == 'Fer1l6' | df$Gene == 'Fra2' | df$Gene == 'Igll1' | df$Gene == 'Itgb6' | 
df$Gene == 'Krt23' | df$Gene == 'Lrfn4' | df$Gene == 'Mybpc1' | df$Gene == 'Myo3a' | df$Gene == 'Nek5' | df$Gene == 'Nsg2' | df$Gene == 'Opn5' | df$Gene == 'Or2h1' | df$Gene == 'Popdc3' | df$Gene == 'Scn3a' | df$Gene == 'Slc24a1' | df$Gene == 'Snap91' | df$Gene == 'Tnfaip6' | df$Gene == 'Xirp2' | df$Gene == 'Znf385b' | df$Gene == 'Actl6a' | df$Gene == 'Aff4' | df$Gene == 'Arid1b' | df$Gene == 'Arntl' | df$Gene == 'Asf1b' | df$Gene == 'Asz1' | df$Gene == 'Atrx' | df$Gene == 'Boll' | df$Gene == 'Brd2' | df$Gene == 'Brd3' | df$Gene == 'Catip' | df$Gene == 'Ccnt1' | df$Gene == 'Cdyl' | df$Gene == 'Celf1' | df$Gene == 'Chaf1b' | df$Gene == 'Chd5' | df$Gene == 'Cir1' | df$Gene == 'Clock' | df$Gene == 'Cnot1' | df$Gene == 'Cpeb1' | df$Gene == 'Cpsf2' | df$Gene == 'Cpsf3' | df$Gene == 'Cpsf4' | df$Gene == 'Cry1' | df$Gene == 'Cry2' | df$Gene == 'Daxx' | df$Gene == 'Dazap1' | df$Gene == 'Ddx25' | df$Gene == 'Ddx6' | df$Gene == 'Dicer1' | df$Gene == 'Dmap1' | df$Gene == 'Edc3' | df$Gene == 'Ep300' | df$Gene == 'Ep400' | df$Gene == 'Foxj1' | df$Gene == 'Gle1' | df$Gene == 'Gtsf1' | df$Gene == 'Hdac1' | df$Gene == 'Hdac2' | df$Gene == 'Hdac4' | df$Gene == 'Henmt1' | df$Gene == 'Hsf1' | df$Gene == 'Hsp90aa1' | df$Gene == 'Lrrc34' | df$Gene == 'Mael' | df$Gene == 'Mapk15' | df$Gene == 'Mbnl1' | df$Gene == 'Mbnl2' | df$Gene == 'Mbnl3' | df$Gene == 'Mcm2' | df$Gene == 'Med4' | df$Gene == 'Med15' | df$Gene == 'Med17' | df$Gene == 'Med23' | df$Gene == 'Med24' | df$Gene == 'Med27' | df$Gene == 'Mier1' | df$Gene == 'Mllt1' | df$Gene == 'Mov10l1' | df$Gene == 'Nasp' | df$Gene == 'Nkapl' | df$Gene == 'Npas2' | df$Gene == 'Nsun2' | df$Gene == 'Patl1' | df$Gene == 'Pdcd11' | df$Gene == 'Pias1' | df$Gene == 'Piwil1' | df$Gene == 'Piwil2' | df$Gene == 'Piwil4' | df$Gene == 'Qki' | df$Gene == 'Rab6a' | df$Gene == 'Ran' | df$Gene == 'Rfx2' | df$Gene == 'Rfx3' | df$Gene == 'Rsbn1' | df$Gene == 'Ruvbl1' | df$Gene == 'Ruvbl2' | df$Gene == 'Safb' | df$Gene == 'Smarca2' | df$Gene == 'Smarcb1' | df$Gene == 'Smarcc1' | df$Gene == 'Smarcc2' | df$Gene == 'Spag7' | df$Gene == 'Spata20' | df$Gene == 'Srpk1' | 
df$Gene == 'Srsf1' | df$Gene == 'Taf1' | df$Gene == 'Taf4b' | df$Gene == 'Taf11' | df$Gene == 'Tarbp2' | df$Gene == 'Tdrd9' | df$Gene == 'Tlk1' | df$Gene == 'Tkl2' | df$Gene == 'Tmf1' | df$Gene == 'Trdmt1' | df$Gene == 'Trrap' | df$Gene == 'Tsn' | df$Gene == 'Tsnax' | df$Gene == 'Ttc25' | df$Gene == 'Ube2i' | df$Gene == 'Utp14c' | df$Gene == 'Utp6' | df$Gene == 'Wdr33' | df$Gene == 'Xpo1'))
)
df<-df.sub
fig <- ggplot(df, aes(x=as.factor(Cell.type),y=Specificity)) + geom_violin() + xlab('Cell type') + ylab('Specificity') + theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1))
fig <- ggplot(df, aes(x = reorder(as.factor(Cell.type),Specificity,FUN=median), y = Specificity)) + geom_violin() + xlab('Cell type') + ylab('Specificity') + theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1))

# SUPPLEMENTARY FIGURE 12: violin plot of the brain cellular specificity of the following set of combined gene lists (n = 154 genes in total): Monogenic causes of human male infertility, from systematic reviews reported in Table 2 of Houston, et al. (2021) and Table 3 of Zhao, et al. (2025), the latter a replication and expansion
df<-read.table('C:/Users/User/Desktop/testis_brain/Documents/Raw data/Skene2018_KI_level1_superset_transposed.txt',header=T,sep='\t')
df.sub<-subset(df,(df$Gene == 'Actl7a' | df$Gene == 'Actl9' | df$Gene == 'Adcy10' | df$Gene == 'Adgrg2' | df$Gene == 'Amh' | df$Gene == 'Amhr2' | df$Gene == 'Anos1' | df$Gene == 'Apoa1' | df$Gene == 'Ar' | df$Gene == 'Arl2bp' | df$Gene == 'Armc2' | df$Gene == 'Armc4' | df$Gene == 'Atg4d' | df$Gene == 'Aurkc' | df$Gene == 'Bcorl1' | df$Gene == 'Bmp4' | df$Gene == 'Bmp7' | df$Gene == 'Bnc2' | df$Gene == 'Catsper2' | df$Gene == 'Ccdc34' | df$Gene == 'Ccdc39' | df$Gene == 'Ccdc40' | df$Gene == 'Ccdc103' | df$Gene == 'Ccdc141' | df$Gene == 'Ccdc151' | df$Gene == 'Ccd14a' | df$Gene == 'Cep290' | df$Gene == 'Cfap43' | df$Gene == 'Cfap44' | df$Gene == 'Cfap58' | df$Gene == 'Cfap61' | df$Gene == 'Cfap65' | df$Gene == 'Cfap69' | df$Gene == 'Cfap91' | df$Gene == 'Cfap251' | df$Gene == 'Cftr' | df$Gene == 'Chd7' | df$Gene == 'Cyp11a1' | df$Gene == 'Cyp11b1' | df$Gene == 'Cyp17a1' | df$Gene == 'Cyp19a1' | df$Gene == 'Cyp21a2' | df$Gene == 'Dhh' | df$Gene == 'Dhx37' | df$Gene == 'Dmc1' | df$Gene == 'Dmrt1' | df$Gene == 'Dnaaf1' | df$Gene == 'Dnaaf2' | df$Gene == 'Dnaaf4' | df$Gene == 'Dnaaf6' | df$Gene == 'Dnah1' | df$Gene == 'Dnah5' | df$Gene == 'Dnah6' | df$Gene == 'Dnah7' | df$Gene == 'Dnah8' | df$Gene == 'Dnah10' | df$Gene == 'Dnah11' | df$Gene == 'Dnah17' | df$Gene == 'Dnai1' | df$Gene == 'Dnhd1' | df$Gene == 'Drc3' | df$Gene == 'Dyp19l2' | df$Gene == 'Fanca' | df$Gene == 'Fancm' | df$Gene == 'Fgf8' | df$Gene == 'Fgf17' | df$Gene == 'Fgfr1' | df$Gene == 'Fshb' | df$Gene == 'Fshr' | df$Gene == 'Fsip2' | df$Gene == 'Gata4' | df$Gene == 'Gcna' | df$Gene == 'Gnrh1' | df$Gene == 'Gnrhr' | df$Gene == 'Hs6St1' | df$Gene == 'Hsd3b2' | df$Gene == 'Hsd17b3' | df$Gene == 'Hydin' | df$Gene == 'Ift140' | df$Gene == 'Igsf1' | df$Gene == 'Igsf10' | df$Gene == 'Il17rd' | df$Gene == 'Insl3' | df$Gene == 'Kash5' | df$Gene == 'Kiss1r' | df$Gene == 'Klhl10' | df$Gene == 'Lhb' | df$Gene == 'Lhcgr' | df$Gene == 'Lrrc23' | df$Gene == 'Lrrc6' | df$Gene == 'M1ap' | df$Gene == 'Mamld1' | df$Gene == 'Map3k1' | df$Gene == 'Mei1' | df$Gene == 'Meiob' | df$Gene == 'Mns1' | df$Gene == 'Msh4' | df$Gene == 'Msh5' | df$Gene == 'Myrf' | df$Gene == 'Nlrp3' | df$Gene == 'Nr0b1' | df$Gene == 'Nr5a1' | df$Gene == 'Pkd1' | df$Gene == 'Plcz1' | df$Gene == 'Plk4' | df$Gene == 'Plxna1' | df$Gene == 'Pmfbp1' | df$Gene == 'Pnldc1' | df$Gene == 'Pou1f1' | df$Gene == 'Prok2' | df$Gene == 'Prokr2' | df$Gene == 'Prop1' | df$Gene == 'Qrich2' | df$Gene == 'Rhoxf1' | df$Gene == 'Rsph3' | df$Gene == 'Rsph4a' | df$Gene == 'Rspo1' | df$Gene == 'Rxfp2' | df$Gene == 'Sema3a' | df$Gene == 'Septin12' | df$Gene == 'Shoc1' | df$Gene == 'Slc26a8' | df$Gene == 'Slc9a3' | df$Gene == 'Sox2' | df$Gene == 'Sox3' | df$Gene == 'Sox9' | df$Gene == 'Sox10' | df$Gene == 'Spata22' | df$Gene == 'Spef2' | df$Gene == 'Srd5a2' | df$Gene == 'Star' | df$Gene == 'Sry' | df$Gene == 'Stag3' | df$Gene == 'Sun5' | df$Gene == 'Syce1' | df$Gene == 'Syce2' | df$Gene == 'Sycp2' | df$Gene == 'Sycp3' | df$Gene == 'Tacr3' | df$Gene == 'Tdrd9' | df$Gene == 'Terb1' | df$Gene == 'Tex11' | df$Gene == 'Tex14' | df$Gene == 'Tex15' | df$Gene == 'Tktl1' | df$Gene == 'Trim37' | df$Gene == 'Tsga10' | df$Gene == 'Ttc12' | df$Gene == 'Ttc29' | df$Gene == 'Usp26' | df$Gene == 'Wdr11' | df$Gene == 'Wt1' | df$Gene == 'Xrcc2' | df$Gene == 'Zmynd15'))
df<-df.sub
fig <- ggplot(df, aes(x=as.factor(Cell.type),y=Specificity)) + geom_violin() + xlab('Cell type') + ylab('Specificity') + theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1))
fig <- ggplot(df, aes(x = reorder(as.factor(Cell.type),Specificity,FUN=median), y = Specificity)) + geom_violin() + xlab('Cell type') + ylab('Specificity') + theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1))

=cut

use strict;
use warnings;

# REQUIREMENTS
my $in_file = 'C:/Users/User/Desktop/testis_brain/Documents/Raw data/Skene2018_KI_level1_superset.txt';
if (!(-e($in_file))) { print "ERROR: cannot find $in_file\n"; exit 1; }

# OUTPUT
my $out_file = 'C:/Users/User/Desktop/testis_brain/Documents/Raw data/Skene2018_KI_level1_superset_transposed.txt';
open(OUT,'>',$out_file) or die $!;
print OUT "Gene\tCell type\tSpecificity\n";

my %cell_type_headers = (); my %specificity = ();
open(IN,$in_file) or die $!;
while(<IN>)
	{ my $line = $_; chomp($line);
	  my @line = split(/\t/,$line);
	  my $gene = $line[0];
	  if ($. == 1)
		{ for(my $x=1;$x<@line;$x++)
			{ my $cell_type = $line[$x];
			  $cell_type_headers{$x} = $cell_type;
			}
		}
	  next if ($. == 1);
	  for(my $x=1;$x<@line;$x++)
		{ my $specificity = $line[$x];
		  my $cell_type = $cell_type_headers{$x};
		  $specificity{$gene}{$cell_type} = $specificity;
		}
	}
close(IN) or die $!;

my @genes = ();
while((my $gene,my $irrel)=each(%specificity))
	{ push(@genes,$gene); }
my @sorted_genes = sort {"\L$a" cmp "\L$b"} @genes;
foreach my $gene (@sorted_genes)
	{ my @cell_types = ();
	  while((my $cell_type,my $irrel)=each(%{$specificity{$gene}}))
		{ push(@cell_types,$cell_type); }
	  my @sorted_cell_types = sort {"\L$a" cmp "\L$b"} @cell_types;
	  foreach my $cell_type (@sorted_cell_types)
		{ my $specificity = $specificity{$gene}{$cell_type};
		  print OUT "$gene\t$cell_type\t$specificity\n";
		}
	}

close(OUT) or die $!;
exit 1;