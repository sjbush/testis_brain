=head

BEFORE USAGE: download the set of orthologues for each species, using 12.obtain_GO_terms.pl. As an example: wget -O /data/home/Stephen/testis_brain/orthologue_lookups_Ens115/human_to_bonobo.txt "http://www.ensembl.org/biomart/martservice?query=$(cat /data/home/Stephen/testis_brain/orthologue_lookups_Ens115_BioMart_XMLs/human_to_bonobo.xml)"

AFTER USAGE: make a multi-panel figure of upset plots showing the degree of overlap between marker genes for each testicular cell type in each species, PLUS a single upset plot showing the number of 1-to-1 orthologous marker genes per testicular cell type across species

library(grid)
library(dplyr)
library(tidyverse)
library(ComplexUpset)
theme_set(theme_bw())

# SUPPLEMENTARY FIGURE 16: multi-panel figure of upset plots showing the degree of overlap between marker genes for each testicular cell type in each of 7 primate species

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/uSPG-primate.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig16A <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('A. uSPG')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/dSPG-primate.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig16B <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('B. dSPG')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/leptotene_SPC-primate.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig16C <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=10,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('C. leptotene SPC')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/zygotene_SPC-primate.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig16D <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('D. zygotene SPC')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/pachytene_SPC-primate.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig16E <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('E. pachytene SPC')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/early_round_SPD-primate.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig16F <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('F. early round SPD')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/late_round_SPD-primate.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig16G <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('G. late round SPD')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/elongated_SPD-primate.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig16H <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('H. elongated SPD')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/Sertoli-primate.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig16I <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('I. Sertoli')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/other_somatic-primate.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig16J <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('J. other somatic')

png(file="C:/Users/User/Desktop/testis_brain/Documents/Supplementary Figure 16.png",width=18,height=12,units='in',res=300) # see http://www.sthda.com/english/articles/24-ggpubr-publication-ready-plots/81-ggplot2-easy-way-to-mix-multiple-graphs-on-the-same-page/
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow=3,ncol=3)))
define_region <- function(row, col){
  viewport(layout.pos.row = row, layout.pos.col = col)
} 
print(fig16A, vp = define_region(row=1,col=1))
print(fig16B, vp = define_region(row=1,col=2))
print(fig16C, vp = define_region(row=1,col=3))
print(fig16D, vp = define_region(row=2,col=1))
print(fig16E, vp = define_region(row=2,col=2))
print(fig16F, vp = define_region(row=2,col=3))
print(fig16G, vp = define_region(row=3,col=1))
print(fig16H, vp = define_region(row=3,col=2))
print(fig16I, vp = define_region(row=3,col=3))
dev.off()

# SUPPLEMENTARY FIGURE 17: multi-panel figure of upset plots showing the degree of overlap between marker genes for each testicular cell type in each of 11 animal species

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/spermatogonia-all.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig17A <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('A. spermatogonia')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/spermatocytes-all.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig17B <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=30,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('B. spermatocytes')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/round_SPD-all.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig17C <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('C. round SPD')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/elongated_SPD-all.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig17D <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('D. elongated SPD')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/Sertoli-all.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig17E <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=20,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('E. Sertoli')

df<-read.table('C:/Users/User/Desktop/testis_brain/dataframes_for_making_upset_plot_of_Murat2023_marker_genes.Ens106/other_somatic-all.txt',header=T,sep='\t')
rownames(df)<-df$Gene.name
df$Gene.name<-NULL
fig17F <- upset(
    df,
    colnames(df),
	name='Species',
	width_ratio=0.1,
	min_size=5,
	wrap=TRUE,
	set_sizes=(upset_set_size() + theme(axis.text.x=element_text(angle=90))),
    base_annotations=list(
        "No. of genes differentially\nexpressed in this cell type"=intersection_size(
            text=list(vjust=-0.1,hjust=-0.1,angle=45,size=3,col='black'),
            mapping=aes(fill='bars_color')
        ) + scale_fill_manual(values=c('bars_color'='gray70'), guide='none')
    )
) + ggtitle('F. other somatic')

png(file="C:/Users/User/Desktop/testis_brain/Documents/Supplementary Figure 17.png",width=18,height=10,units='in',res=300) # see http://www.sthda.com/english/articles/24-ggpubr-publication-ready-plots/81-ggplot2-easy-way-to-mix-multiple-graphs-on-the-same-page/
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow=2,ncol=3)))
define_region <- function(row, col){
  viewport(layout.pos.row = row, layout.pos.col = col)
} 
print(fig17A, vp = define_region(row=1,col=1))
print(fig17B, vp = define_region(row=1,col=2))
print(fig17C, vp = define_region(row=1,col=3))
print(fig17D, vp = define_region(row=2,col=1))
print(fig17E, vp = define_region(row=2,col=2))
print(fig17F, vp = define_region(row=2,col=3))
dev.off()

# SUPPLEMENTARY FIGURE 18: number of brain-associated genes that are also testicular cell type markers in other species, using all brain-associated genes (i.e. an inclusive set)

df<-read.table('C:/Users/User/Desktop/testis_brain/data_for_making_barplots_of_brain_cf_Murat2023_marker_genes.Ens106/data_for_making_barplot_of_all_brain_associated_genes_found_among_Murat2023_testis_markers-primate.txt',header=T,sep='\t')
df$Species <- factor(df$Species, levels = c("bonobo","chimp","gibbon","gorilla","human","macaque","marmoset"))
df$Cell.type <- factor(df$Cell.type, levels = c("uSPG","dSPG","leptotene SPC","zygotene SPC","pachytene SPC","early round SPD","late round SPD","elongated SPD","Sertoli","other somatic"))
#fig18a <- ggplot(df, aes(x=as.factor(Cell.type),y=Number,fill=as.factor(Species))) + geom_bar(position='dodge', stat='identity') + xlab('Cell type') + ylab("Number of brain-associated genes differentially expressed\nper cell type, counting only explicit phenotypes (n=5212)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('A. Seven primates (higher granularity of cell type annotation)')
means <- df %>% group_by(Cell.type) %>% summarise(mean_value=mean(Number))
fig18a <- ggplot(df, aes(x=Cell.type,y=Number,fill=Species)) + 
geom_col(position=position_dodge(width=0.9)) + 
geom_point(data=means, aes(x=Cell.type,y=mean_value), inherit.aes=FALSE, size=4, colour="black") +
geom_crossbar(data=means, aes(x=Cell.type,y=mean_value,ymin=mean_value,ymax=mean_value), inherit.aes=FALSE, size=0.6, colour="black") +
xlab('Cell type') + ylab("No. of brain-associated genes differentially expressed\nper cell type, counting only explicit phenotypes (n=5212)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('A. Seven primates (higher granularity of cell type annotation)')

df<-read.table('C:/Users/User/Desktop/testis_brain/data_for_making_barplots_of_brain_cf_Murat2023_marker_genes.Ens106/data_for_making_barplot_of_all_brain_associated_genes_found_among_Murat2023_testis_markers-all.txt',header=T,sep='\t')
df$Species <- factor(df$Species, levels = c("bonobo","chimp","gibbon","gorilla","human","macaque","marmoset","mouse","opossum","platypus","chicken"))
df$Cell.type <- factor(df$Cell.type, levels = c("spermatogonia","spermatocytes","round SPD","elongated SPD","Sertoli","other somatic"))
#fig18b <- ggplot(df, aes(x=as.factor(Cell.type),y=Number,fill=as.factor(Species))) + geom_bar(position='dodge', stat='identity') + xlab('Cell type') + ylab("Number of brain-associated genes differentially expressed\nper cell type, counting only explicit phenotypes (n=5212)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('B. Eleven animals (lower granularity of cell type annotation)')
means <- df %>% group_by(Cell.type) %>% summarise(mean_value=mean(Number))
fig18b <- ggplot(df, aes(x=Cell.type,y=Number,fill=Species)) + 
geom_col(position=position_dodge(width=0.9)) + 
geom_point(data=means, aes(x=Cell.type,y=mean_value), inherit.aes=FALSE, size=4, colour="black") +
geom_crossbar(data=means, aes(x=Cell.type,y=mean_value,ymin=mean_value,ymax=mean_value), inherit.aes=FALSE, size=0.6, colour="black") +
xlab('Cell type') + ylab("No. of brain-associated genes differentially expressed\nper cell type, counting only explicit phenotypes (n=5212)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('B. Eleven animals (lower granularity of cell type annotation)')

png(file="C:/Users/User/Desktop/testis_brain/Documents/Supplementary Figure 18.png",width=14,height=10,units='in',res=300) # see http://www.sthda.com/english/articles/24-ggpubr-publication-ready-plots/81-ggplot2-easy-way-to-mix-multiple-graphs-on-the-same-page/
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow=2,ncol=1)))
define_region <- function(row, col){
  viewport(layout.pos.row = row, layout.pos.col = col)
} 
print(fig18a, vp = define_region(row=1,col=1))
print(fig18b, vp = define_region(row=2,col=1))
dev.off()

# FIGURE 4: number of genes with >=3 explicit brain-associated phenotypes that are also testicular cell type markers in other species

df<-read.table('C:/Users/User/Desktop/testis_brain/data_for_making_barplots_of_brain_cf_Murat2023_marker_genes.Ens106/data_for_making_barplot_of_3plus_brain_associated_genes_found_among_Murat2023_testis_markers-primate.txt',header=T,sep='\t')
df$Species <- factor(df$Species, levels = c("bonobo","chimp","gibbon","gorilla","human","macaque","marmoset"))
df$Cell.type <- factor(df$Cell.type, levels = c("uSPG","dSPG","leptotene SPC","zygotene SPC","pachytene SPC","early round SPD","late round SPD","elongated SPD","Sertoli","other somatic"))
#fig4a <- ggplot(df, aes(x=as.factor(Cell.type),y=Number,fill=as.factor(Species))) + geom_bar(position='dodge', stat='identity') + xlab('Cell type') + ylab("Number of genes with >=3 explicit brain-associated phenotypes\ndifferentially expressed per cell type (n=271)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('A. Seven primates (higher granularity of cell type annotation)')
means <- df %>% group_by(Cell.type) %>% summarise(mean_value=mean(Number))
fig4a <- ggplot(df, aes(x=Cell.type,y=Number,fill=Species)) + 
geom_col(position=position_dodge(width=0.9)) + 
geom_point(data=means, aes(x=Cell.type,y=mean_value), inherit.aes=FALSE, size=4, colour="black") +
geom_crossbar(data=means, aes(x=Cell.type,y=mean_value,ymin=mean_value,ymax=mean_value), inherit.aes=FALSE, size=0.6, colour="black") +
xlab('Cell type') + ylab("No. of genes with >=3 explicit brain-associated phenotypes\ndifferentially expressed per cell type (n=271)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('A. Seven primates (higher granularity of cell type annotation)')

df<-read.table('C:/Users/User/Desktop/testis_brain/data_for_making_barplots_of_brain_cf_Murat2023_marker_genes.Ens106/data_for_making_barplot_of_3plus_brain_associated_genes_found_among_Murat2023_testis_markers-all.txt',header=T,sep='\t')
df$Species <- factor(df$Species, levels = c("bonobo","chimp","gibbon","gorilla","human","macaque","marmoset","mouse","opossum","platypus","chicken"))
df$Cell.type <- factor(df$Cell.type, levels = c("spermatogonia","spermatocytes","round SPD","elongated SPD","Sertoli","other somatic"))
#fig4b <- ggplot(df, aes(x=as.factor(Cell.type),y=Number,fill=as.factor(Species))) + geom_bar(position='dodge', stat='identity') + xlab('Cell type') + ylab("Number of genes with >=3 explicit brain-associated phenotypes\ndifferentially expressed per cell type (n=271)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('B. Eleven animals (lower granularity of cell type annotation)')
means <- df %>% group_by(Cell.type) %>% summarise(mean_value=mean(Number))
fig4b <- ggplot(df, aes(x=Cell.type,y=Number,fill=Species)) + 
geom_col(position=position_dodge(width=0.9)) + 
geom_point(data=means, aes(x=Cell.type,y=mean_value), inherit.aes=FALSE, size=4, colour="black") +
geom_crossbar(data=means, aes(x=Cell.type,y=mean_value,ymin=mean_value,ymax=mean_value), inherit.aes=FALSE, size=0.6, colour="black") +
xlab('Cell type') + ylab("No. of genes with >=3 explicit brain-associated phenotypes\ndifferentially expressed per cell type (n=271)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('B. Eleven animals (lower granularity of cell type annotation)')

png(file="C:/Users/User/Desktop/testis_brain/Documents/Figure 4.png",width=14,height=10,units='in',res=300) # see http://www.sthda.com/english/articles/24-ggpubr-publication-ready-plots/81-ggplot2-easy-way-to-mix-multiple-graphs-on-the-same-page/
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow=2,ncol=1)))
define_region <- function(row, col){
  viewport(layout.pos.row = row, layout.pos.col = col)
} 
print(fig4a, vp = define_region(row=1,col=1))
print(fig4b, vp = define_region(row=2,col=1))
dev.off()

# SUPPLEMENTARY FIGURE 19: number of macrocephaly-associated genes that are also testicular cell type markers in other species

df<-read.table('C:/Users/User/Desktop/testis_brain/data_for_making_barplots_of_brain_cf_Murat2023_marker_genes.Ens106/data_for_making_barplot_of_macrocephaly_associated_genes_found_among_Murat2023_testis_markers-primate.txt',header=T,sep='\t')
df$Species <- factor(df$Species, levels = c("bonobo","chimp","gibbon","gorilla","human","macaque","marmoset"))
df$Cell.type <- factor(df$Cell.type, levels = c("uSPG","dSPG","leptotene SPC","zygotene SPC","pachytene SPC","early round SPD","late round SPD","elongated SPD","Sertoli","other somatic"))
#fig19a <- ggplot(df, aes(x=as.factor(Cell.type),y=Number,fill=as.factor(Species))) + geom_bar(position='dodge', stat='identity') + xlab('Cell type') + ylab("Number of macrocephaly/megalencephaly-associated genes\ndifferentially expressed per cell type (n=339)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('A. Seven primates (higher granularity of cell type annotation)')
means <- df %>% group_by(Cell.type) %>% summarise(mean_value=mean(Number))
fig19a <- ggplot(df, aes(x=Cell.type,y=Number,fill=Species)) + 
geom_col(position=position_dodge(width=0.9)) + 
geom_point(data=means, aes(x=Cell.type,y=mean_value), inherit.aes=FALSE, size=4, colour="black") +
geom_crossbar(data=means, aes(x=Cell.type,y=mean_value,ymin=mean_value,ymax=mean_value), inherit.aes=FALSE, size=0.6, colour="black") +
xlab('Cell type') + ylab("No. of macrocephaly/megalencephaly genes\ndifferentially expressed per cell type (n=339)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('A. Seven primates (higher granularity of cell type annotation)')

df<-read.table('C:/Users/User/Desktop/testis_brain/data_for_making_barplots_of_brain_cf_Murat2023_marker_genes.Ens106/data_for_making_barplot_of_macrocephaly_associated_genes_found_among_Murat2023_testis_markers-all.txt',header=T,sep='\t')
df$Species <- factor(df$Species, levels = c("bonobo","chimp","gibbon","gorilla","human","macaque","marmoset","mouse","opossum","platypus","chicken"))
df$Cell.type <- factor(df$Cell.type, levels = c("spermatogonia","spermatocytes","round SPD","elongated SPD","Sertoli","other somatic"))
#fig19b <- ggplot(df, aes(x=as.factor(Cell.type),y=Number,fill=as.factor(Species))) + geom_bar(position='dodge', stat='identity') + xlab('Cell type') + ylab("Number of macrocephaly/megalencephaly-associated genes\ndifferentially expressed per cell type (n=339)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('B. Eleven animals (lower granularity of cell type annotation)')
means <- df %>% group_by(Cell.type) %>% summarise(mean_value=mean(Number))
fig19b <- ggplot(df, aes(x=Cell.type,y=Number,fill=Species)) + 
geom_col(position=position_dodge(width=0.9)) + 
geom_point(data=means, aes(x=Cell.type,y=mean_value), inherit.aes=FALSE, size=4, colour="black") +
geom_crossbar(data=means, aes(x=Cell.type,y=mean_value,ymin=mean_value,ymax=mean_value), inherit.aes=FALSE, size=0.6, colour="black") +
xlab('Cell type') + ylab("No. of macrocephaly/megalencephaly genes\ndifferentially expressed per cell type (n=339)") + labs(fill='Species') + scale_fill_manual(values=c("bonobo" = "red", "chimp" = "orange", "gibbon" = "yellow", "gorilla" = "green", "human" = "forestgreen", "macaque" = "cornflowerblue", "marmoset" = "purple", "mouse" = "chocolate3", "opossum" = "gray70", "platypus" = "coral4", "chicken" = "black")) + theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + ggtitle('B. Eleven animals (lower granularity of cell type annotation)')

png(file="C:/Users/User/Desktop/testis_brain/Documents/Supplementary Figure 19.png",width=14,height=10,units='in',res=300) # see http://www.sthda.com/english/articles/24-ggpubr-publication-ready-plots/81-ggplot2-easy-way-to-mix-multiple-graphs-on-the-same-page/
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow=2,ncol=1)))
define_region <- function(row, col){
  viewport(layout.pos.row = row, layout.pos.col = col)
} 
print(fig19a, vp = define_region(row=1,col=1))
print(fig19b, vp = define_region(row=2,col=1))
dev.off()

=cut

use strict;
use warnings;

# PARAMETERS
my $ens_version = 'Ens106'; # 'Ens115';
## note that some pairs of species in the Ensembl database have no WGA coverage associated with them; accordingly, some of the files in $in_dir/$file will have different-length lines
my @no_wga_cov = ();
if ($ens_version eq 'Ens115')
	{ @no_wga_cov = (qw/bonobo_to_chicken bonobo_to_opossum bonobo_to_platypus chicken_to_bonobo chicken_to_chimp chicken_to_gibbon chicken_to_gorilla chicken_to_macaque chicken_to_marmoset chicken_to_mouse chicken_to_opossum chicken_to_platypus chimp_to_chicken chimp_to_opossum chimp_to_platypus gibbon_to_chicken gibbon_to_opossum gibbon_to_platypus gorilla_to_chicken gorilla_to_opossum gorilla_to_platypus macaque_to_chicken macaque_to_opossum macaque_to_platypus marmoset_to_chicken marmoset_to_opossum marmoset_to_platypus mouse_to_chicken mouse_to_opossum mouse_to_platypus opossum_to_bonobo opossum_to_chicken opossum_to_chimp opossum_to_gibbon opossum_to_gorilla opossum_to_macaque opossum_to_marmoset opossum_to_mouse platypus_to_bonobo platypus_to_chicken platypus_to_chimp platypus_to_gibbon platypus_to_gorilla platypus_to_macaque platypus_to_marmoset platypus_to_mouse/); }
elsif ($ens_version eq 'Ens106')
	{ @no_wga_cov = (qw/bonobo_to_chicken bonobo_to_opossum bonobo_to_marmoset bonobo_to_platypus chicken_to_bonobo chicken_to_chimp chicken_to_gibbon chicken_to_gorilla chicken_to_macaque chicken_to_marmoset chicken_to_mouse chicken_to_opossum chicken_to_platypus chimp_to_chicken chimp_to_marmoset chimp_to_opossum chimp_to_platypus gibbon_to_chicken gibbon_to_marmoset gibbon_to_opossum gibbon_to_platypus gorilla_to_chicken gorilla_to_marmoset gorilla_to_opossum gorilla_to_platypus macaque_to_chicken macaque_to_marmoset macaque_to_opossum macaque_to_platypus marmoset_to_bonobo marmoset_to_chicken marmoset_to_chimp marmoset_to_gorilla marmoset_to_gibbon marmoset_to_macaque marmoset_to_mouse marmoset_to_opossum marmoset_to_platypus mouse_to_chicken mouse_to_marmoset mouse_to_opossum mouse_to_platypus opossum_to_bonobo opossum_to_chicken opossum_to_chimp opossum_to_gibbon opossum_to_gorilla opossum_to_macaque opossum_to_marmoset opossum_to_mouse platypus_to_bonobo platypus_to_chicken platypus_to_chimp platypus_to_gibbon platypus_to_gorilla platypus_to_macaque platypus_to_marmoset platypus_to_mouse/); }
my %no_wga_cov = map {$_ => 1} @no_wga_cov;

# REQUIREMENTS
my $in_file1 = 'Documents/Raw data/Murat2023_TableS4_marker_genes_for_testis_cell_types.txt'; # supplementary table 4 of Murat 2023 (https://doi.org/10.1038/s41586-022-05547-7)
my $in_file2 = 'germline_expression_at_protein_level_of_brain_associated_genes.conservative.txt'; # from 2.summarise_germline_protein_expression_of_brain_genes.pl
my $in_dir   = "orthologue_lookups_$ens_version"; # from 30pre.obtain_GO_terms.pl
my $fatal    = 0;
if (!(-d($in_dir)))   { $fatal++; print "ERROR: cannot find $in_dir\n";   }
if (!(-e($in_file1))) { $fatal++; print "ERROR: cannot find $in_file1\n"; }
if (!(-e($in_file2))) { $fatal++; print "ERROR: cannot find $in_file2\n"; }
exit 1 if ($fatal > 0);

# OUTPUT
my $out_file0a = "orthogroup_contents_for_11_metazoans.$ens_version.txt";
open(OUT0A,'>',$out_file0a) or die $!;

my $out_dir1 = "dataframes_for_making_upset_plot_of_Murat2023_marker_genes.$ens_version";
if (!(-d($out_dir1))) { mkdir $out_dir1 or die $!; }
my $out_file1a  = "$out_dir1/uSPG-primate.txt";
my $out_file2a  = "$out_dir1/dSPG-primate.txt";
my $out_file3a  = "$out_dir1/leptotene_SPC-primate.txt";
my $out_file4a  = "$out_dir1/zygotene_SPC-primate.txt";
my $out_file5a  = "$out_dir1/pachytene_SPC-primate.txt";
my $out_file6a  = "$out_dir1/early_round_SPD-primate.txt";
my $out_file7a  = "$out_dir1/late_round_SPD-primate.txt";
my $out_file8a  = "$out_dir1/elongated_SPD-primate.txt";
my $out_file9a  = "$out_dir1/Sertoli-primate.txt";
my $out_file10a = "$out_dir1/other_somatic-primate.txt";

my $out_file1b  = "$out_dir1/spermatogonia-all.txt";
my $out_file2b  = "$out_dir1/spermatocytes-all.txt";
my $out_file3b  = "$out_dir1/round_SPD-all.txt";
my $out_file4b  = "$out_dir1/elongated_SPD-all.txt";
my $out_file5b  = "$out_dir1/Sertoli-all.txt";
my $out_file6b  = "$out_dir1/other_somatic-all.txt";

my $out_dir2 = "data_for_making_barplots_of_brain_cf_Murat2023_marker_genes.$ens_version";
if (!(-d($out_dir2))) { mkdir $out_dir2 or die $!; }
my $out_file11a  = "$out_dir2/data_for_making_barplot_of_all_brain_associated_genes_found_among_Murat2023_testis_markers-primate.txt";
my $out_file11b  = "$out_dir2/data_for_making_barplot_of_all_brain_associated_genes_found_among_Murat2023_testis_markers-all.txt";
my $out_file12a  = "$out_dir2/data_for_making_barplot_of_macrocephaly_associated_genes_found_among_Murat2023_testis_markers-primate.txt";
my $out_file12b  = "$out_dir2/data_for_making_barplot_of_macrocephaly_associated_genes_found_among_Murat2023_testis_markers-all.txt";
my $out_file13a  = "$out_dir2/data_for_making_barplot_of_3plus_brain_associated_genes_found_among_Murat2023_testis_markers-primate.txt";
my $out_file13b  = "$out_dir2/data_for_making_barplot_of_3plus_brain_associated_genes_found_among_Murat2023_testis_markers-all.txt";
my $out_file14   = "$out_dir2/num_of_Murat2023_testis_markers_crossref_with_gene_sets.txt";
open(OUT1A,'>',$out_file1a) or die $!; open(OUT2A,'>',$out_file2a) or die $!; open(OUT3A,'>',$out_file3a) or die $!; open(OUT4A,'>',$out_file4a) or die $!; open(OUT5A,'>',$out_file5a)   or die $!;
open(OUT6A,'>',$out_file6a) or die $!; open(OUT7A,'>',$out_file7a) or die $!; open(OUT8A,'>',$out_file8a) or die $!; open(OUT9A,'>',$out_file9a) or die $!; open(OUT10A,'>',$out_file10a) or die $!;
open(OUT1B,'>',$out_file1b) or die $!; open(OUT2B,'>',$out_file2b) or die $!; open(OUT3B,'>',$out_file3b) or die $!; open(OUT4B,'>',$out_file4b) or die $!; open(OUT5B,'>',$out_file5b)   or die $!; open(OUT6B,'>',$out_file6b) or die $!;
open(OUT11A,'>',$out_file11a) or die $!; open(OUT12A,'>',$out_file12a) or die $!; open(OUT13A,'>',$out_file13a) or die $!;
open(OUT11B,'>',$out_file11b) or die $!; open(OUT12B,'>',$out_file12b) or die $!; open(OUT13B,'>',$out_file13b) or die $!;
print OUT11A "Cell type\tSpecies\tNumber\n"; print OUT12A "Cell type\tSpecies\tNumber\n"; print OUT13A "Cell type\tSpecies\tNumber\n";
print OUT11B "Cell type\tSpecies\tNumber\n"; print OUT12B "Cell type\tSpecies\tNumber\n"; print OUT13B "Cell type\tSpecies\tNumber\n";
open(OUT14,'>',$out_file14) or die $!;
print OUT14 "Species\tNo. of marker genes in original Murat 2023 dataset (their Table S4)\tNo. of marker genes analysed after standardising gene names\t% of marker genes analysed after standardising gene names\n";

# PARAMETERS
my %cell_type_names_PRIMATE = (
'Undifferentiated_Spermatogonia' => 'uSPG',
'Differentiated_Spermatogonia' => 'dSPG',
'Spermatogonia' => 'SPG',
'Leptotene_Spermatocytes' => 'leptotene SPC',
'Zygotene_Spermatocytes' => 'zygotene SPC',
'Pachytene_Spermatocytes' => 'pachytene SPC',
'Spermatocytes' => 'SPC',
'Early_Round_spermatids' => 'early round SPD',
'Late_Round_spermatids' => 'late round SPD',
'Round_Spermatids' => 'round SPD',
'Elongated_spermatids' => 'elongated SPD',
'Elongated_Spermatids' => 'elongated SPD',
'Other_somatic' => 'other somatic',
'Sertoli' => 'Sertoli',
);
my %cell_type_names_ALL = (
'Undifferentiated_Spermatogonia' => 'spermatogonia',
'Differentiated_Spermatogonia' => 'spermatogonia',
'Spermatogonia' => 'spermatogonia',
'Leptotene_Spermatocytes' => 'spermatocytes',
'Zygotene_Spermatocytes' => 'spermatocytes',
'Pachytene_Spermatocytes' => 'spermatocytes',
'Spermatocytes' => 'spermatocytes',
'Early_Round_spermatids' => 'round SPD',
'Late_Round_spermatids' => 'round SPD',
'Round_Spermatids' => 'round SPD',
'Elongated_spermatids' => 'elongated SPD',
'Elongated_Spermatids' => 'elongated SPD',
'Other_somatic' => 'other somatic',
'Sertoli' => 'Sertoli',
);

# IDENTIFY THE SET OF ONE-TO-ONE ORTHOLOGUES ACROSS ALL SPECIES
opendir(DIR,$in_dir) or die $!;
my @files = readdir(DIR);
closedir(DIR) or die $!;
my @sorted_files = sort {$a cmp $b} @files;
my $files_seen = 0; my $files_total = @sorted_files; $files_total = $files_total-2;
my %species = (); my %orthologues = (); my %all_orthology_types = (); my %names_per_gene = (); my %species_per_gene = ();
for(my $x=0;$x<@sorted_files;$x++)
	{ my $file = $sorted_files[$x];
	  next if (($file eq '.') or ($file eq '..'));
	  $files_seen++;
	  print "file $files_seen of $files_total: $file...\n";
	  if ($file =~ /^(.*?)\_to\_(.*?)\.txt$/)
		{ my $species1 = $1; my $species2 = $2;
		  my $filename = "$species1"."_to_"."$species2";
		  $species{$species1}++; $species{$species2}++;
		  open(IN,"$in_dir/$file") or die $!;
		  while(<IN>)
			{ next if ($. == 1);
			  my $line = $_; chomp($line); $line =~ s/\r//g;
			  my @line = split(/\t/,$line);
			  next if (!(defined($line[4])));
			  my $gene_id1 = $line[0]; my $gene_name1 = $line[1]; my $gene_id2 = $line[2]; my $gene_name2 = $line[3]; my $homology_type = $line[4]; $homology_type =~ s/^ortholog\_//;
			  my $pct_gene2_identical_to_gene1 = $line[5]; my $pct_gene1_identical_to_gene2 = $line[6]; my $orthology_confidence = '';
			  if (exists($no_wga_cov{$filename})) { $orthology_confidence = $line[8]; } else { $orthology_confidence = $line[9]; }
			  if ($gene_name1 eq '') { $gene_name1 = $gene_id1; }
			  if ($gene_name2 eq '') { $gene_name2 = $gene_id2; }
			  # CHECKPOINT: restrict analysis only to one-to-one orthologues with a orthology confidence score of 1 (this score takes into consideration both gene order conservation and whole genome alignment coverage)
			  if (($homology_type eq 'one2one') and ($orthology_confidence == 1))
				{ $orthologues{$gene_id1}{$gene_id2}++;
				  $orthologues{$gene_id2}{$gene_id1}++;
				  $species_per_gene{$gene_id1} = $species1;
				  $species_per_gene{$gene_id2} = $species2;
				  $names_per_gene{$gene_id1} = $gene_name1;
				  $names_per_gene{$gene_id2} = $gene_name2;
				}
			  $all_orthology_types{$gene_id1}{$gene_id2} = "$homology_type ($orthology_confidence)";
			  $all_orthology_types{$gene_id2}{$gene_id1} = "$homology_type ($orthology_confidence)";
			}
		  close(IN) or die $!;
		}
	}
	
my @species = ();
while((my $species,my $irrel)=each(%species))
	{ push(@species,$species); }
my @sorted_species = sort {$a cmp $b} @species;
my $header_line = '';
foreach my $species (@sorted_species)
	{ $header_line .= "$species name\t$species Ens ID\t"; }
$header_line =~ s/\t$//;
my $species_comparison_line = '';
my @species2 = @sorted_species;
foreach my $species1 (@sorted_species)
	{ foreach my $species2 (@sorted_species)
		{ next if ($species1 eq $species2);
		  my $comparison = "$species1"."_to_"."$species2";
		  $species_comparison_line .= "$comparison\t";
		}
	}
$species_comparison_line =~ s/\t$//;
print OUT0A "Common gene name for this orthogroup\tNo. of orthogroups with this gene name (if > 1, note that despite multiple orthogroups having a common gene name, they all differ in their complement of Ensembl IDs)\tEnsembl IDs in this orthogroup\t";
print OUT0A "No. of species\t$header_line\t";
print OUT0A "Maximum no. of possible high-confidence one-to-one orthology relationships between each pair of genes in the orthogroup\t";
print OUT0A "Actual no. of high-confidence one-to-one orthology relationships between each pair of genes in the orthogroup\t";
print OUT0A "Difference between max. no. of possible high-conf one-to-one orthologues and observed no.\t";
print OUT0A "% shortfall, i.e. % difference between max. no. of possible high-conf one-to-one orthologues and observed no.\t";
print OUT0A "No. of low-confidence one-to-one orthology relationships between each pair of genes in the orthogroup\t";
print OUT0A "No. of one-to-many orthology relationships between each pair of genes in the orthogroup (irrespective of confidence)\t";
print OUT0A "No. of many-to-many orthology relationships between each pair of genes in the orthogroup (irrespective of confidence)\t";
print OUT0A "$species_comparison_line\n";

my @gene_ids = ();
while((my $gene_id,my $irrel)=each(%orthologues))
	{ push(@gene_ids,$gene_id); }
my @sorted_gene_ids = sort {$a cmp $b} @gene_ids;
my %out_lines = (); my %names_to_use = (); my %orthogroups_printed = ();
my $genes_seen = 0; my $genes_total = @sorted_gene_ids;
foreach my $gene_id (@sorted_gene_ids)
	{ $genes_seen++;
	  print "identifying orthogroups: $genes_seen of $genes_total...\n";
	  my $species = $species_per_gene{$gene_id};
	  my $gene_name = $names_per_gene{$gene_id};
	  my %orthogroup = (); my %ids_in_orthogroup = ();
	  $orthogroup{$species}{ens_id} = $gene_id;
	  $orthogroup{$species}{name}   = $gene_name;
	  $ids_in_orthogroup{$gene_id}++;
	  
	  # WARNING: the ugliest, nastiest piece of code in all of Perl to follow. We want to be sure we have the full nested set of gene-to-gene orthology relationships. A horrendous set of nested loops, deep enough to cover all possibilities, should do this. What it lacks in elegance it makes up for in efficacy.
	  # WHAT IS AN ORTHOGROUP? A set of genes whereby every member has a high-confidence one-to-one orthology relationship with at least one other member, but not necessarily all of them. For example, for some of the genes in the orthogroup, the pairwise relationship to another orthologue may be one-to-many or one-to-one but low-confidence.
	  # Our most conservative orthogroups are those where every member has a high-confidence one-to-one orthology relationship with every other member - although this is a high bar to clear.
	  while((my $gene_id2,my $irrel)=each(%{$orthologues{$gene_id}})) # for each focal gene ($gene_id), find every gene connected to it and then, for every one of THOSE genes, all genes connected to them in turn. This will create the MAXIMUM-SIZED orthogroup.
		{ my $species = $species_per_gene{$gene_id2};
	      my $gene_name = $names_per_gene{$gene_id2};
	      $orthogroup{$species}{ens_id} = $gene_id2;
	      $orthogroup{$species}{name}   = $gene_name;
		  $ids_in_orthogroup{$gene_id2}++;
		  while((my $gene_id,my $irrel)=each(%{$orthologues{$gene_id2}}))
			{ next if (exists($ids_in_orthogroup{$gene_id}));
			  my $species = $species_per_gene{$gene_id};
			  my $gene_name = $names_per_gene{$gene_id};
			  $orthogroup{$species}{ens_id} = $gene_id;
			  $orthogroup{$species}{name}   = $gene_name;
			  $ids_in_orthogroup{$gene_id}++; # end of loop (we've tested what everything connected to $gene_id, $gene_id2, is itself connected to)
#=cut		  
			  while((my $gene_id2,my $irrel)=each(%{$orthologues{$gene_id}}))
				{ next if (exists($ids_in_orthogroup{$gene_id2}));
			      my $species = $species_per_gene{$gene_id2};
				  my $gene_name = $names_per_gene{$gene_id2};
				  $orthogroup{$species}{ens_id} = $gene_id2;
				  $orthogroup{$species}{name}   = $gene_name;
				  $ids_in_orthogroup{$gene_id2}++;
				  while((my $gene_id,my $irrel)=each(%{$orthologues{$gene_id2}}))
					{ next if (exists($ids_in_orthogroup{$gene_id}));
					  my $species = $species_per_gene{$gene_id};
					  my $gene_name = $names_per_gene{$gene_id};
					  $orthogroup{$species}{ens_id} = $gene_id;
					  $orthogroup{$species}{name}   = $gene_name;
					  $ids_in_orthogroup{$gene_id}++; # end of loop (we've tested what everything connected to $gene_id of the previous loop, $gene_id2, is itself connected to)
					  
					  while((my $gene_id2,my $irrel)=each(%{$orthologues{$gene_id}}))
						{ next if (exists($ids_in_orthogroup{$gene_id2}));
						  my $species = $species_per_gene{$gene_id2};
						  my $gene_name = $names_per_gene{$gene_id2};
						  $orthogroup{$species}{ens_id} = $gene_id2;
						  $orthogroup{$species}{name}   = $gene_name;
						  $ids_in_orthogroup{$gene_id2}++;
						  while((my $gene_id,my $irrel)=each(%{$orthologues{$gene_id2}}))
							{ next if (exists($ids_in_orthogroup{$gene_id}));
							  my $species = $species_per_gene{$gene_id};
							  my $gene_name = $names_per_gene{$gene_id};
							  $orthogroup{$species}{ens_id} = $gene_id;
							  $orthogroup{$species}{name}   = $gene_name;
							  $ids_in_orthogroup{$gene_id}++; # end of loop (we've tested what everything connected to $gene_id of the previous loop, $gene_id2, is itself connected to)
							  
							  while((my $gene_id2,my $irrel)=each(%{$orthologues{$gene_id}}))
								{ next if (exists($ids_in_orthogroup{$gene_id2}));
								  my $species = $species_per_gene{$gene_id2};
								  my $gene_name = $names_per_gene{$gene_id2};
								  $orthogroup{$species}{ens_id} = $gene_id2;
								  $orthogroup{$species}{name}   = $gene_name;
								  $ids_in_orthogroup{$gene_id2}++;
								  while((my $gene_id,my $irrel)=each(%{$orthologues{$gene_id2}}))
									{ next if (exists($ids_in_orthogroup{$gene_id}));
									  my $species = $species_per_gene{$gene_id};
									  my $gene_name = $names_per_gene{$gene_id};
									  $orthogroup{$species}{ens_id} = $gene_id;
									  $orthogroup{$species}{name}   = $gene_name;
									  $ids_in_orthogroup{$gene_id}++; # end of loop (we've tested what everything connected to $gene_id of the previous loop, $gene_id2, is itself connected to)
									
									  while((my $gene_id2,my $irrel)=each(%{$orthologues{$gene_id}}))
										{ next if (exists($ids_in_orthogroup{$gene_id2}));
										  my $species = $species_per_gene{$gene_id2};
										  my $gene_name = $names_per_gene{$gene_id2};
										  $orthogroup{$species}{ens_id} = $gene_id2;
										  $orthogroup{$species}{name}   = $gene_name;
										  $ids_in_orthogroup{$gene_id2}++;
										  while((my $gene_id,my $irrel)=each(%{$orthologues{$gene_id2}}))
											{ next if (exists($ids_in_orthogroup{$gene_id}));
											  my $species = $species_per_gene{$gene_id};
											  my $gene_name = $names_per_gene{$gene_id};
											  $orthogroup{$species}{ens_id} = $gene_id;
											  $orthogroup{$species}{name}   = $gene_name;
											  $ids_in_orthogroup{$gene_id}++; # end of loop (we've tested what everything connected to $gene_id of the previous loop, $gene_id2, is itself connected to)
											}
										}
									}
								}
							}
						}
					}
				}
#=cut
			}
		}
	  my @ids_in_orthogroup = ();
	  while((my $species,my $irrel)=each(%orthogroup))
		{ my $gene_id = $orthogroup{$species}{ens_id};
		  push(@ids_in_orthogroup,$gene_id);
		}
	  my @sorted_ids_in_orthogroup = sort {$a cmp $b} @ids_in_orthogroup; # we shall use a sort list of all the Ensembl gene IDs in a given orthogroup to determine if we've processed this exact orthogroup before
	  my $sorted_ids_in_orthogroup = join(",",@sorted_ids_in_orthogroup);
	  # we need to assign a common gene name to all members of this orthogroup. how to do this?
	  # (1) if the orthogroup contains a human gene, we'll use the human name.
	  # (2) otherwise we'll use the most common name, having excluded any gene without one (i.e. for which the Ensembl gene ID is also its gene name).
	  # (3) if no name is more common in the orthogroup than any other, then the orthogroup will be named for all of its constituents.
	  my $name_to_use = '';
	  if (exists($orthogroup{'human'})) # TEST 1: if the orthogroup contains a human gene, we'll use the human name...
		{ $name_to_use = $orthogroup{'human'}{name}; }
	  else
		{ my %names_in_orthogroup = ();
		  while((my $species,my $irrel)=each(%orthogroup))
			{ my $name = uc($orthogroup{$species}{name});
			  $names_in_orthogroup{$name}{$species}++ unless ($name =~ /^ENS.*?\d+$/); # TEST 2: else use the most common name, having excluded any gene without one...
			}
		  my @names_in_orthogroup = ();
		  while((my $name,my $irrel)=each(%names_in_orthogroup))
			{ my $num = scalar keys %{$names_in_orthogroup{$name}};
			  push(@names_in_orthogroup,[$num,$name]);
			}
		  my @sorted_names_in_orthogroup = map { $_->[0] } sort { $b->[1] <=> $a->[1] } map { [$_, $_->[0]] } @names_in_orthogroup;
		  my $num_names_in_orthogroup = @sorted_names_in_orthogroup;
		  if ($num_names_in_orthogroup != 0)
			{ if (defined($sorted_names_in_orthogroup[1])) # we'll use the most common one in the orthogroup, having confirmed that it is definitely used at least one more time than the second most common name...
				{ my $num_most_common_name 		= $sorted_names_in_orthogroup[0][0];
				  my $num_next_most_common_name = $sorted_names_in_orthogroup[1][0];
				  if ($num_most_common_name > $num_next_most_common_name)
					{ $name_to_use = $sorted_names_in_orthogroup[0][1]; }
				}
			  else # ... unless, of course, there is only one gene name in the orthogroup to begin with, in which case we will use that one
				{ $name_to_use = $sorted_names_in_orthogroup[0][1]; }
			}
		}
	  if ($name_to_use eq '') # TEST 3: if a name still cannot be assigned, we'll use the contents of the orthogroup
		{ $name_to_use = $sorted_ids_in_orthogroup;	}
	  if ($name_to_use eq '') # CHECKPOINT: throw an error if after all of the above we still cannot name the orthogroup
		{ print "ERROR: unable to identify an appropriate name to use for the orthogroup containing $gene_id; this message should not be seen\n"; exit 1; }
	  next if (exists($orthogroups_printed{$sorted_ids_in_orthogroup})); # CHECKPOINT: skip if we've processed this whole orthogroup already
	  $orthogroups_printed{$sorted_ids_in_orthogroup}++;
	  push(@{$out_lines{$name_to_use}},\%orthogroup);
	  push(@{$names_to_use{$name_to_use}},$sorted_ids_in_orthogroup);
	}
my @orthogroup_names = ();
while((my $orthogroup_name,my $irrel)=each(%out_lines))
	{ push(@orthogroup_names,$orthogroup_name); }
my @sorted_orthogroup_names = sort {"\L$a" cmp "\L$b"} @orthogroup_names;
my %all_genes_in_all_orthogroups = (); my %all_genes_in_all_orthogroups_with_orthogroup_name = ();
my $num_shortfall_orthogroups = 0; my $num_no_shortfall_orthogroups = 0;
foreach my $orthogroup_name (@sorted_orthogroup_names)
	{ my @out_lines    = @{$out_lines{$orthogroup_name}};
	  my @names_to_use = @{$names_to_use{$orthogroup_name}};
	  my $num_times_this_orthogroup_name_is_used = @names_to_use;
	  for(my $x=0;$x<@out_lines;$x++)
		{ my $ids  = $names_to_use[$x];
		  my @ids  = split(",",$ids);
		  my $num  = @ids; # i.e. number of Ensembl gene IDs/species
		  my $href = $out_lines[$x];
		  my %hash = %$href;
		  my $out_line = ''; my %orthogroup = ();
	      foreach my $species (@sorted_species)
			{ my $name = ''; if (exists($hash{$species}{name}))   { $name = $hash{$species}{name};   }
			  my $id   = ''; if (exists($hash{$species}{ens_id})) { $id   = $hash{$species}{ens_id}; }
			  $out_line .= "$name\t$id\t";
			  $orthogroup{$species} = $id;
			  if ($id ne '')
				{ $all_genes_in_all_orthogroups{$id}++;
				  $all_genes_in_all_orthogroups_with_orthogroup_name{$id}{$orthogroup_name} = "$orthogroup_name|$ids";
				}
			}
		  $out_line =~ s/\t$//;
		  # SANITY TEST: let's count the no. of high-confidence orthology relationships between every gene in the orthogroup vs. every other gene.
		  # How many of these relationships are actually high-confidence one-to-one?
		  # In the best possible case, the number of pairwise high-confidence one-to-one orthology relationships ($num_high_conf_one2one_comparisons_seen) will equal the number of species ($num) * ($num-1)
		  # i.e. for 2 species, there are 2*1 = 2 possible comparisons, for 3 species there are 3*2 = 6 possible comparisons, and for 4 species there are 4*3 = 12 possible comparisons
		  my $species_comparison_line = ''; my $num_high_conf_one2one_comparisons_seen = 0; my $num_low_conf_one2one_comparisons_seen = 0; my $num_one2many_comparisons_seen = 0; my $num_many2many_comparisons_seen = 0;
		  foreach my $species1 (@sorted_species)
			{ foreach my $species2 (@sorted_species)
				{ next if ($species1 eq $species2);
				  my $gene_id1 = $orthogroup{$species1};
				  my $gene_id2 = $orthogroup{$species2};
				  my $comparison = '.';
				  if (exists($all_orthology_types{$gene_id1}{$gene_id2}))
					{ $comparison = $all_orthology_types{$gene_id1}{$gene_id2};
					  if ($comparison eq 'one2one (1)')
						{ $num_high_conf_one2one_comparisons_seen++; }
					  elsif ($comparison eq 'one2one (0)')
						{ $num_low_conf_one2one_comparisons_seen++; }
					  elsif ($comparison =~ /^one2many.*?$/)
						{ $num_one2many_comparisons_seen++; }
					  elsif ($comparison =~ /^many2many.*?$/)
						{ $num_many2many_comparisons_seen++; }
					}
				  $species_comparison_line .= "$comparison\t";
				}
			}
		  $species_comparison_line =~ s/\t$//;
		  my $total_poss_comparisons = $num*($num-1);
		  my $shortfall = $total_poss_comparisons-$num_high_conf_one2one_comparisons_seen;
		  if ($shortfall > 0) { $num_shortfall_orthogroups++; } elsif ($shortfall == 0) { $num_no_shortfall_orthogroups++; }
		  my $pct_shortfall = sprintf("%.2f",(($shortfall/$total_poss_comparisons)*100));
		  print OUT0A "$orthogroup_name\t$num_times_this_orthogroup_name_is_used\t$ids\t$num\t$out_line\t$total_poss_comparisons\t$num_high_conf_one2one_comparisons_seen\t$shortfall\t$pct_shortfall\t$num_low_conf_one2one_comparisons_seen\t$num_one2many_comparisons_seen\t$num_many2many_comparisons_seen\t$species_comparison_line\n";
		}
	}
close(OUT0A) or die $!;
my $num_ids_in_output = scalar keys %all_genes_in_all_orthogroups;
my $num_ids_appearing_more_than_once = 0; my $num_ids_appearing_more_than_once_in_diff_named_orthogroups = 0;
while((my $id,my $num)=each(%all_genes_in_all_orthogroups))
	{ if ($num > 1)
		{ $num_ids_appearing_more_than_once++; # see the two PCDH11X orthogroups for an example. This is because you can have subtly different orthogroups where across certain species the genes are in one-to-one relationships within pairwise comparisons but when introducing other species some of the relationships become one-to-many. *The way to think of this is that in each orthogroup each gene has a one-to-one orthologue with at least one other gene in that orthogroup but not necessarily all of them (i.e because for some of the genes in the orthogroup, the relationship could be one-to-many, or one-to-one but low-confidence).*
		  my $num_of_different_orthogroup_names = scalar keys %{$all_genes_in_all_orthogroups_with_orthogroup_name{$id}};
		  if ($num_of_different_orthogroup_names > 1)
		   { $num_ids_appearing_more_than_once_in_diff_named_orthogroups++;
		     my @orthogroup_names = ();
			 while((my $orthogroup_name,my $irrel)=each(%{$all_genes_in_all_orthogroups_with_orthogroup_name{$id}}))
				{ push(@orthogroup_names,$orthogroup_name); }
			 my @sorted_orthogroup_names = sort {"\L$a" cmp "\L$b"} @orthogroup_names;
			 my $orthogroup_names = join(", ",@sorted_orthogroup_names);
			 print "WARNING: gene $id appears in $num_of_different_orthogroup_names different orthogroups, each with a different name: $orthogroup_names\n";
		   }
		}
	}
my $pct_ids_appearing_more_than_once = sprintf("%.2f",(($num_ids_appearing_more_than_once/$num_ids_in_output)*100));
my $pct_ids_appearing_more_than_once_in_diff_named_orthogroups = sprintf("%.2f",(($num_ids_appearing_more_than_once_in_diff_named_orthogroups/$num_ids_appearing_more_than_once)*100));
my $num_species = @sorted_species; my $num_orthogroups = scalar keys %orthogroups_printed;
my $pct_no_shortfall_orthogroups = sprintf("%.2f",(($num_no_shortfall_orthogroups/$num_orthogroups)*100));
my $pct_shortfall_orthogroups = sprintf("%.2f",(($num_shortfall_orthogroups/$num_orthogroups)*100));
print "In total, the data comprise $num_ids_in_output distinct Ensembl IDs across $num_species species, representing $num_orthogroups orthogroups\n";
print "Orthogroups are defined as sets of genes whereby every member has a high-confidence one-to-one orthology relationship with at least one other member, but not necessarily all of them. For example, the ALG10B orthogroup comprises 3 genes from human, gorilla and chimp (ENSG00000175548, ENSGGOG00000024625, ENSPTRG00000029678), each of which has a high-confidence one-to-one relationship with every other member. By contrast, the SFTPA1 orthogroup also comprises 3 genes from human, gorilla and chimp (ENSG00000122852, ENSGGOG00000022096, ENSPTRG00000002673), of which the human-to-gorilla, gorilla-to-human, chimp-to-human and human-to-chimp comparisons are high-confidence one-to-one but the chimp-to-gorilla and gorilla-to-chimp are not (they are instead low-confidence one-to-one).\n";
print "Of the set of $num_orthogroups orthogroups, $num_no_shortfall_orthogroups ($pct_no_shortfall_orthogroups%) have no shortfall between no. of possible high-confidence one-to-one relationships (i.e. number of species represented in the orthogroup * (number of species-1)) and the number observed (like ALG10B, and reflecting our most conservative set of orthogroups) whereas $num_shortfall_orthogroups orthogroups ($pct_shortfall_orthogroups%) have, like SFTPA1, a shortfall (i.e. difference between max no. of possible high-conf one-to-one relationships and no. observed > 0).\n";
print "A further consequence of this inclusive definition of orthogroups is that of the total set of $num_ids_in_output Ensembl IDs, $num_ids_appearing_more_than_once ($pct_ids_appearing_more_than_once%) appear in more than one orthogroup (often because one or more of the genes has a one-to-many rather than one-to-one relationship with some of the members).\n";
print "Of these $num_ids_appearing_more_than_once Ensembl IDs, $num_ids_appearing_more_than_once_in_diff_named_orthogroups ($pct_ids_appearing_more_than_once_in_diff_named_orthogroups%) appeared in orthogroups with different names and so are excluded from subsequent analyses.\n";
print "Overall, we reasoned that a strict definition of orthogroups, restricted only to high-confidence one-to-one orthologues (such as for ALG10B), would scale poorly with an increasing number of species and lead to the unnecessary exclusion of too great a volume of data.\n";

# STORE THE SET OF TESTICULAR CELL MARKERS FROM MURAT, ET AL. 2023, EITHER BY:
# (A) TREATING EACH GENE NAME AS IF IT IS COMPARABLE ACROSS SPECIES (A FLAWED ASSUMPTION!), OR
# (B) RESTRICTING OURSELVES ONLY TO THOSE GENES FOUND WITHIN A SET OF ONE-TO-ONE ORTHOLOGUES ACROSS ALL SPECIES PRESENT IN THE ANALYSIS
my %markers_ALL = (); my %markers_ALL_no_Ens_IDs = (); my %species_ALL = ();
my %markers_PRIMATE = (); my %markers_PRIMATE_no_Ens_IDs = (); my %species_PRIMATE = ();
my %ens_ids_per_species = (); my %ens_ids_used_per_species = ();
open(IN,$in_file1) or die $!;
while(<IN>)
	{ next if ($. == 1);
	  my $line = $_; chomp($line);
	  my @line = split(/\t/,$line);
	  my $species = $line[0]; my $ens_id = $line[1];
	  $ens_ids_per_species{$species}{$ens_id}++;

	  # (A) TREATING EACH GENE NAME AS IF IT IS COMPARABLE ACROSS SPECIES (A FLAWED ASSUMPTION!)
#	  my $gene_name = uc($line[2]); $gene_name =~ s/\_//g; if ($gene_name eq '') { $gene_name = $ens_id; }

	  # (B) RESTRICTING OURSELVES ONLY TO THOSE GENES FOUND WITHIN A SET OF ONE-TO-ONE ORTHOLOGUES ACROSS ALL SPECIES PRESENT IN THE ANALYSIS
	  my $gene_name = ''; # i.e. orthogroup name
	  if (exists($all_genes_in_all_orthogroups_with_orthogroup_name{$ens_id}))
		{ my $num_of_different_orthogroup_names = scalar keys %{$all_genes_in_all_orthogroups_with_orthogroup_name{$ens_id}};
		  if ($num_of_different_orthogroup_names == 1)
			{ while((my $orthogroup_name,my $irrel)=each(%{$all_genes_in_all_orthogroups_with_orthogroup_name{$ens_id}}))
				{ my $orthogroup_name_and_ids = $all_genes_in_all_orthogroups_with_orthogroup_name{$ens_id}{$orthogroup_name}; # the orthogroup name and its consistent Ensembl IDs define a UNIQUE variable name; the orthogroup name by itself (which is a gene name) may otherwise be used multiple times
				  $gene_name = $orthogroup_name_and_ids;
				}
			}
		}
	  next if ($gene_name eq '');
	  my $actual_gene_name = $gene_name;
	  if ($gene_name =~ /^(.*?)\|.+$/) # this is necessary if we have chosen as our gene-naming route the option "(B) RESTRICTING OURSELVES ONLY TO THOSE GENES FOUND WITHIN A SET OF ONE-TO-ONE ORTHOLOGUES ACROSS ALL SPECIES PRESENT IN THE ANALYSIS"
		{ $actual_gene_name = $1; } # the actual gene name is the one without the "and IDs" component introduced by $orthogroup_name_and_ids; this is necessary when comparing names from each "brain gene list" to those of the Murat et al. marker genes
	  $ens_ids_used_per_species{$species}{$ens_id}++;

	  my $cell_type = $line[3]; if ($cell_type =~ /^(.*?)\.\d+$/) { $cell_type = $1; } # remove numbers from the end of each cluster name
	 
	  # we'll treat the primate samples as a separate set as for these 8 germ and 2 somatic cell types have been classified - a higher degree of granularity than for the other species
	  if (($species eq 'human') or ($species eq 'bonobo') or ($species eq 'chimp') or ($species eq 'gibbon') or ($species eq 'gorilla') or ($species eq 'macaque') or ($species eq 'marmoset'))
		{ if (!(exists($cell_type_names_PRIMATE{$cell_type}))) { print "ERROR: unable to find a name for $cell_type (in $in_file1, line $.)\n"; exit 1; }
		  my $final_cell_type = $cell_type_names_PRIMATE{$cell_type};
		  $markers_PRIMATE_no_Ens_IDs{$final_cell_type}{$actual_gene_name}{$species}++;
		  $markers_PRIMATE{$final_cell_type}{$gene_name}{$species}++;
		  $species_PRIMATE{$species}++;
		}
	  
	  if (!(exists($cell_type_names_ALL{$cell_type}))) { print "ERROR: unable to find a name for $cell_type (in $in_file1, line $.)\n"; exit 1; }
	  my $final_cell_type = $cell_type_names_ALL{$cell_type};
	  $markers_ALL_no_Ens_IDs{$final_cell_type}{$actual_gene_name}{$species}++;
	  $markers_ALL{$final_cell_type}{$gene_name}{$species}++;
	  $species_ALL{$species}++;
	}
close(IN) or die $!;

# AFTER STANDARDISING GENE NAMES FROM MURAT 2023 TO ENSURE A MEANINGFUL CROSS-SPECIES COMPARISON, HOW MANY GENES DO WE HAVE LEFT TO CROSS-REFERENCE WITH OUR SET OF BRAIN GENES?
my @murat_species = ();
while((my $species,my $irrel)=each(%ens_ids_per_species))
	{ push(@murat_species,$species); }
my @sorted_murat_species = sort {$a cmp $b} @murat_species;
foreach my $species (@sorted_murat_species)
	{ my $num_ens_ids_per_species = scalar keys %{$ens_ids_per_species{$species}};
	  my $num_ens_ids_used_per_species = 0;
	  if (exists($ens_ids_used_per_species{$species}))
		{ $num_ens_ids_used_per_species = scalar keys %{$ens_ids_used_per_species{$species}}; }
	  my $pct_ens_ids_used_per_species = sprintf("%.2f",(($num_ens_ids_used_per_species/$num_ens_ids_per_species)*100));
	  print OUT14 "$species\t$num_ens_ids_per_species\t$num_ens_ids_used_per_species\t$pct_ens_ids_used_per_species\n";
	}
close(OUT14) or die $!;

# OUTPUT DATA SUITABLE FOR CREATING UPSET PLOTS: FOR EACH CELL TYPE, THE NUMBER OF SPECIES EACH MARKER GENE IS EXPRESSED IN
# MANY MARKER GENES ARE SPECIES-SPECIFIC BUT WE CAN SEE FROM THESE PLOTS THAT THERE ARE STILL A NUMBER OF REPEATEDLY OCCURRING GENES, SUGGESTING CONSERVED TRANSCRIPTIONAL PROGRAMS FOR THAT CELL TYPE
my @species_PRIMATE = ();
while((my $species,my $irrel)=each(%species_PRIMATE))
	{ push(@species_PRIMATE,$species); }
my @sorted_species_PRIMATE = sort {$a cmp $b} @species_PRIMATE;
my $species_line_PRIMATE = join("\t",@sorted_species_PRIMATE);
my @species_ALL = ();
while((my $species,my $irrel)=each(%species_ALL))
	{ push(@species_ALL,$species); }
my @sorted_species_ALL = sort {$a cmp $b} @species_ALL;
my $species_line_ALL = join("\t",@sorted_species_ALL);
print OUT1A  "Gene name\t$species_line_PRIMATE\n"; print OUT1B  "Gene name\t$species_line_ALL\n";
print OUT2A  "Gene name\t$species_line_PRIMATE\n"; print OUT2B  "Gene name\t$species_line_ALL\n";
print OUT3A  "Gene name\t$species_line_PRIMATE\n"; print OUT3B  "Gene name\t$species_line_ALL\n";
print OUT4A  "Gene name\t$species_line_PRIMATE\n"; print OUT4B  "Gene name\t$species_line_ALL\n";
print OUT5A  "Gene name\t$species_line_PRIMATE\n"; print OUT5B  "Gene name\t$species_line_ALL\n";
print OUT6A  "Gene name\t$species_line_PRIMATE\n"; print OUT6B  "Gene name\t$species_line_ALL\n";
print OUT7A  "Gene name\t$species_line_PRIMATE\n";
print OUT8A  "Gene name\t$species_line_PRIMATE\n";
print OUT9A  "Gene name\t$species_line_PRIMATE\n";
print OUT10A "Gene name\t$species_line_PRIMATE\n";
for(my $x=0;$x<=1;$x++)
	{ my %markers = (); my @sorted_species = ();
	  if ($x == 0)
		{ %markers = %markers_PRIMATE;
		  @sorted_species = @sorted_species_PRIMATE;
		}
	  elsif ($x == 1)
		{ %markers = %markers_ALL;
		  @sorted_species = @sorted_species_ALL;
		}
	  my @cell_types = ();
	  while((my $cell_type,my $irrel)=each(%markers))
		{ push(@cell_types,$cell_type); }
	  my @sorted_cell_types = sort {$a cmp $b} @cell_types;
	  foreach my $cell_type (@sorted_cell_types)
		{ my @gene_names = ();
		  while((my $gene_name,my $irrel)=each(%{$markers{$cell_type}}))
			{ push(@gene_names,$gene_name); }
		  my @sorted_gene_names = sort {$a cmp $b} @gene_names;
		  foreach my $gene_name (@sorted_gene_names)
			{ my $out_line = '';
			  foreach my $species (@sorted_species)
				{ my $true_or_false = 'FALSE'; # the default
				  if (exists($markers{$cell_type}{$gene_name}{$species}))
					{ $true_or_false = 'TRUE'; }
				  $out_line .= "$true_or_false\t";
				}
			  $out_line =~ s/\t$//;
			  if ($x == 0)
				{ if    ($cell_type eq 'uSPG') 			  { print OUT1A  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'dSPG') 			  { print OUT2A  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'leptotene SPC')   { print OUT3A  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'zygotene SPC')    { print OUT4A  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'pachytene SPC')   { print OUT5A  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'early round SPD') { print OUT6A  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'late round SPD')  { print OUT7A  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'elongated SPD')   { print OUT8A  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'Sertoli') 		  { print OUT9A  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'other somatic')   { print OUT10A "$gene_name\t$out_line\n"; }
				}
			  elsif ($x == 1)
				{ if    ($cell_type eq 'spermatogonia')   { print OUT1B  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'spermatocytes')   { print OUT2B  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'round SPD')       { print OUT3B  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'elongated SPD')   { print OUT4B  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'Sertoli') 		  { print OUT5B  "$gene_name\t$out_line\n"; }
				  elsif ($cell_type eq 'other somatic')   { print OUT6B  "$gene_name\t$out_line\n"; }
				}
			}
		}
	}

close(OUT1A) or die $!; close(OUT2A) or die $!; close(OUT3A) or die $!; close(OUT4A) or die $!; close(OUT5A)  or die $!;
close(OUT6A) or die $!; close(OUT7A) or die $!; close(OUT8A) or die $!; close(OUT9A) or die $!; close(OUT10A) or die $!;
close(OUT1B) or die $!; close(OUT2B) or die $!; close(OUT3B) or die $!; close(OUT4B) or die $!; close(OUT5B)  or die $!;
close(OUT6B) or die $!;

# STORE THE FULL SET OF BRAIN-ASSOCIATED GENES, ALONG WITH THE SET OF MACROCEPHALY-ASSOCIATED GENES, AND THOSE GENES WITH >= 3 EXPLICIT BRAIN PHENOTYPES
my %all_genes = (); my %macro_genes = (); my %three_or_more_pheno_genes = ();
open(IN,$in_file2) or die $!;
while(<IN>)
	{ next if ($. == 1);
	  my $line = $_; chomp($line);
	  my @line = split(/\t/,$line);
	  next if (!(defined($line[4])));
	  my $gene_name = uc($line[0]); my $assoc_with_macro = $line[20]; my $num_assocs = $line[27];
	  $all_genes{$gene_name}++;
	  if ($assoc_with_macro eq 'yes') { $macro_genes{$gene_name}++; }
	  if ($num_assocs >= 3) { $three_or_more_pheno_genes{$gene_name}++; }
	}
close(IN) or die $!;
my $num_all_genes   = scalar keys %all_genes;
my $num_macro_genes = scalar keys %macro_genes;
my $num_3plus_genes = scalar keys %three_or_more_pheno_genes;
print "no. of brain-associated genes: $num_all_genes\n";
print "no. of macrocephaly or megalencephaly-associated genes: $num_macro_genes\n";
print "no. of genes with >=3 explicit brain-associated phenotypes: $num_3plus_genes\n";

# OUTPUT DATA IN ORDER TO MAKE A BARPLOT SUMMARISING THE NUMBER OF BRAIN-ASSOCIATED GENES DIFFERENTIALLY EXPRESSED IN A GIVEN SPECIES' CELL TYPE
for(my $y=0;$y<=1;$y++)
	{ my %markers = (); my @sorted_species = ();
	  if ($y == 0)
		{ %markers = %markers_PRIMATE_no_Ens_IDs;
		  @sorted_species = @sorted_species_PRIMATE;
		}
	  elsif ($y == 1)
		{ %markers = %markers_ALL_no_Ens_IDs;
		  @sorted_species = @sorted_species_ALL;
		}
	  my @cell_types = ();
	  while((my $cell_type,my $irrel)=each(%markers))
		{ push(@cell_types,$cell_type); }
	  my @sorted_cell_types = sort {$a cmp $b} @cell_types;
	  foreach my $cell_type (@sorted_cell_types)
		{ foreach my $species (@sorted_species)
			{ for(my $x=0;$x<=2;$x++)
				{ my %genes = ();
				  if 	($x == 0) { %genes = %all_genes;   }
				  elsif ($x == 1) { %genes = %macro_genes; }
				  elsif ($x == 2) { %genes = %three_or_more_pheno_genes; }
				  my $num_brain_genes_de_in_this_cell_type = 0;
				  while((my $gene_name,my $irrel)=each(%genes))
					{ if (exists($markers{$cell_type}{$gene_name}{$species}))
						{ $num_brain_genes_de_in_this_cell_type++; }
					}
				  if ($y == 0)
					{ if 	($x == 0) { print OUT11A "$cell_type\t$species\t$num_brain_genes_de_in_this_cell_type\n"; }
					  elsif ($x == 1) { print OUT12A "$cell_type\t$species\t$num_brain_genes_de_in_this_cell_type\n"; }
					  elsif ($x == 2) { print OUT13A "$cell_type\t$species\t$num_brain_genes_de_in_this_cell_type\n"; }
					}
				  elsif ($y == 1)
					{ if 	($x == 0) { print OUT11B "$cell_type\t$species\t$num_brain_genes_de_in_this_cell_type\n"; }
					  elsif ($x == 1) { print OUT12B "$cell_type\t$species\t$num_brain_genes_de_in_this_cell_type\n"; }
					  elsif ($x == 2) { print OUT13B "$cell_type\t$species\t$num_brain_genes_de_in_this_cell_type\n"; }
					}
				}
			}
		}
	}
close(OUT11A) or die $!; close(OUT12A) or die $!; close(OUT13A) or die $!;
close(OUT11B) or die $!; close(OUT12B) or die $!; close(OUT13B) or die $!;
exit 1;