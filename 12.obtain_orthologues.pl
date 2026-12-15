=head

BEFORE USAGE, OBTAIN A LIST OF ALL ENSEMBL SPECIES-SPECIFIC DATASETS. WE CAN DO SO BY FIRST OBTAINING THE LIST OF ENSEMBL MARTS HERE...

https://www.ensembl.org/biomart/martservice?type=registry
https://metazoa.ensembl.org/biomart/martservice?type=registry
https://plants.ensembl.org/biomart/martservice?type=registry
https://fungi.ensembl.org/biomart/martservice?type=registry
https://protists.ensembl.org/biomart/martservice?type=registry

... AND THEN DOWNLOADING THEIR CONTENTS (I.E. SPECIES) AS SO:

curl -o list_of_Ens115_species.txt "https://www.ensembl.org/biomart/martservice?type=datasets&mart=ENSEMBL_MART_ENSEMBL"
curl -o list_of_EnsMetazoa62_species.txt "https://metazoa.ensembl.org/biomart/martservice?type=datasets&mart=metazoa_mart"
curl -o list_of_EnsPlants62_species.txt "https://plants.ensembl.org/biomart/martservice?type=datasets&mart=plants_mart"
curl -o list_of_EnsFungi62_species.txt "https://fungi.ensembl.org/biomart/martservice?type=datasets&mart=fungi_mart"
curl -o list_of_EnsProtists62_species.txt "https://protists.ensembl.org/biomart/martservice?type=datasets&mart=protists_mart"

AFTER USAGE, RUN $out_file AS SO:

nohup ./download_orthologue_lookups_Ens115.sh &> download_orthologue_lookups_Ens115.log

=cut

use strict;
use warnings;

# PARAMETERS
my $ens_version = 'Ens115'; # 'Ens106'; # NOTE: the locations of each archived Ensembl version can be found at https://www.ensembl.org/info/website/archives/index.html
my $mart_url = 'www.ensembl.org'; # the default (i.e. most recent) Ensembl site always uses this URL
if ($ens_version eq 'Ens115')
	{ $mart_url = 'sep2025.archive.ensembl.org'; }
elsif ($ens_version eq 'Ens106')
	{ $mart_url = 'apr2022.archive.ensembl.org'; }
if ($mart_url eq '') { print "ERROR: no Ensembl URL specified\n"; exit 1; }
## the genome version numbers given for each of the species in %datasets is that of Ens 115 | Ens 106, as detailed at https://www.ensembl.org/info/website/archives/assembly.html
## note that the purpose of downloading these Ensembl species-specific orthology lookups is so that we can compare results across species for Murat, et al. 2023, a paper which uses a specific set of genome versions: "For each species, we downloaded the reference genome from Ensembl release 87 (ref. 53): hg38 (human), CHIMP2.1.4 (chimpanzee), rheMac8 (rhesus macaque), C_jacchus3.2.1 (marmoset), mm10 (mouse), monDom5 (opossum), and galGal5 (chicken); from Ensembl release 96 (ref. 55): gorGor4 (gorilla) and Nleu_3.0 (gibbon); and from Ensembl release 100 (ref. 56): mOrnAna1.p.v1 (platypus)"
my %datasets = (
"bonobo" => "ppaniscus", # panpan1.1 | panpan1.1
"chicken" => "ggallus", # bGalGal1.mat.broiler.GRCg7b | GRCg6a
"chimp" => "ptroglodytes", # Pan_tro_3.0 | Pan_tro_3.0
"gibbon" => "nleucogenys", # Nleu_3.0 | Nleu_3.0
"gorilla" => "ggorilla", # gorGor4 | gorGor4
"human" => "hsapiens", # GRCh38.p14 | GRCh38.p13
"macaque" => "mmulatta", # Mmul_10 | Mmul_10
"marmoset" => "cjacchus", # mCalJac1.pat.X | mCalJac1.pat.X
"mouse" => "mmusculus", # GRCm39 | GRCm39
"opossum" => "mdomestica", # ASM229v1 | ASM229v1
"platypus" => "oanatinus" # mOrnAna1.p.v1 | mOrnAna1.p.v1
);
## note that some pairs of species in the Ensembl database have no WGA coverage associated with them; accordingly, we will exclude the get 'homolog_wga_coverage' command from them
## note also that there are more species without WGA coverage in Ens 106 than later Ensembl versions and so we must use different arrays
my @no_wga_cov = ();
if ($ens_version eq 'Ens115')
	{ @no_wga_cov = (qw/bonobo_to_chicken bonobo_to_opossum bonobo_to_platypus chicken_to_bonobo chicken_to_chimp chicken_to_gibbon chicken_to_gorilla chicken_to_macaque chicken_to_marmoset chicken_to_mouse chicken_to_opossum chicken_to_platypus chimp_to_chicken chimp_to_opossum chimp_to_platypus gibbon_to_chicken gibbon_to_opossum gibbon_to_platypus gorilla_to_chicken gorilla_to_opossum gorilla_to_platypus macaque_to_chicken macaque_to_opossum macaque_to_platypus marmoset_to_chicken marmoset_to_opossum marmoset_to_platypus mouse_to_chicken mouse_to_opossum mouse_to_platypus opossum_to_bonobo opossum_to_chicken opossum_to_chimp opossum_to_gibbon opossum_to_gorilla opossum_to_macaque opossum_to_marmoset opossum_to_mouse platypus_to_bonobo platypus_to_chicken platypus_to_chimp platypus_to_gibbon platypus_to_gorilla platypus_to_macaque platypus_to_marmoset platypus_to_mouse/); }
elsif ($ens_version eq 'Ens106')
	{ @no_wga_cov = (qw/bonobo_to_chicken bonobo_to_opossum bonobo_to_marmoset bonobo_to_platypus chicken_to_bonobo chicken_to_chimp chicken_to_gibbon chicken_to_gorilla chicken_to_macaque chicken_to_marmoset chicken_to_mouse chicken_to_opossum chicken_to_platypus chimp_to_chicken chimp_to_marmoset chimp_to_opossum chimp_to_platypus gibbon_to_chicken gibbon_to_marmoset gibbon_to_opossum gibbon_to_platypus gorilla_to_chicken gorilla_to_marmoset gorilla_to_opossum gorilla_to_platypus macaque_to_chicken macaque_to_marmoset macaque_to_opossum macaque_to_platypus marmoset_to_bonobo marmoset_to_chicken marmoset_to_chimp marmoset_to_gorilla marmoset_to_gibbon marmoset_to_macaque marmoset_to_mouse marmoset_to_opossum marmoset_to_platypus mouse_to_chicken mouse_to_marmoset mouse_to_opossum mouse_to_platypus opossum_to_bonobo opossum_to_chicken opossum_to_chimp opossum_to_gibbon opossum_to_gorilla opossum_to_macaque opossum_to_marmoset opossum_to_mouse platypus_to_bonobo platypus_to_chicken platypus_to_chimp platypus_to_gibbon platypus_to_gorilla platypus_to_macaque platypus_to_marmoset platypus_to_mouse/); }
my %no_wga_cov = map {$_ => 1} @no_wga_cov;

# OUTPUT
my $out_dir1 = "orthologue_lookups_BioMart_XMLs_$ens_version";
my $out_dir2 = "orthologue_lookups_$ens_version";
if (!(-d($out_dir1))) { mkdir $out_dir1 or die $!; }
if (!(-d($out_dir2))) { mkdir $out_dir2 or die $!; }
my $sh_file = "download_orthologue_lookups_$ens_version.sh";
open(SH,'>',$sh_file) or die $!;
print SH "#!/bin/bash\n";

my @species = ();
while((my $species,my $irrel)=each(%datasets))
	{ push(@species,$species); }
my @sorted_species = sort {$a cmp $b} @species;
my @species2 = @sorted_species;
foreach my $species1 (@sorted_species)
	{ foreach my $species2 (@sorted_species)
		{ next if ($species1 eq $species2);
		  print "$species1 to $species2...\n";
		  my $xml = "$out_dir1/$species1"."_to_"."$species2.xml";
		  my $out = "$out_dir2/$species1"."_to_"."$species2.txt";
		  my $spp = "$species1"."_to_"."$species2";
#		  if (!(-e($xml)))
#			{ 
			  my $fatal = 0;
			  if (!(exists($datasets{$species1}))) { $fatal++; print "ERROR: unable to identify the dataset associated with $species1\n"; }
			  if (!(exists($datasets{$species2}))) { $fatal++; print "ERROR: unable to identify the dataset associated with $species2\n"; }
			  exit 1 if ($fatal > 0);
			  my $species1_dataset = $datasets{$species1};
			  my $species2_dataset = $datasets{$species2};
			  open(OUT,'>',$xml) or die $!;
			  print OUT "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
			  print OUT "<!DOCTYPE Query>\n";
			  print OUT "<Query  virtualSchemaName = \"default\" formatter = \"TSV\" header = \"1\" uniqueRows = \"0\" count = \"\" datasetConfigVersion = \"0.6\" >\n";
			  print OUT "\n";			
			  print OUT "\t<Dataset name = \"$species1_dataset"; print OUT "_gene_ensembl\" interface = \"default\" >\n";
			  print OUT "\t\t<Attribute name = \"ensembl_gene_id\" />\n";
			  print OUT "\t\t<Attribute name = \"external_gene_name\" />\n";
			  print OUT "\t\t<Attribute name = \"$species2_dataset"; print OUT "_homolog_ensembl_gene\" />\n";
			  print OUT "\t\t<Attribute name = \"$species2_dataset"; print OUT "_homolog_associated_gene_name\" />\n";
			  print OUT "\t\t<Attribute name = \"$species2_dataset"; print OUT "_homolog_orthology_type\" />\n";
			  print OUT "\t\t<Attribute name = \"$species2_dataset"; print OUT "_homolog_perc_id\" />\n";
			  print OUT "\t\t<Attribute name = \"$species2_dataset"; print OUT "_homolog_perc_id_r1\" />\n";
			  print OUT "\t\t<Attribute name = \"$species2_dataset"; print OUT "_homolog_goc_score\" />\n";
			  if (!(exists($no_wga_cov{$spp}))) { print OUT "\t\t<Attribute name = \"$species2_dataset"; print OUT "_homolog_wga_coverage\" />\n"; }
			  print OUT "\t\t<Attribute name = \"$species2_dataset"; print OUT "_homolog_orthology_confidence\" />\n";
			  print OUT "\t</Dataset>\n";
			  print OUT "</Query>\n";
			  close(OUT) or die $!;
#			}
		  if (!(-e($out)))
			{ print SH "wget --tries=0 -O \"$out\" \"http://$mart_url/biomart/martservice?query=\$(cat \'$xml\')\"\n"; }
		}
	}

close(SH) or die $!;
exit 1;
