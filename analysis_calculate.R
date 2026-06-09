
#calculate
rm(list = ls())
load("submission2/data/meta_omics_forest.RData")

library(vegan)
#richness
#rownames(fungi_asv0) == metadata$sample_name
metadata$fungi_richness<-vegan::specnumber(fungi_asv0)

#rownames(fungi_tsp_taxa0) == metadata$sample_name
metadata$fungi_richness.tsp<-vegan::specnumber(fungi_tsp_taxa0)

#rownames(fungi_tsp_taxa0) == metadata$sample_name
metadata$fungi_richness.mgm<-vegan::specnumber(fungi_mgm_taxa0)

#rownames(fungi_tsp.ko) == metadata$sample_name
metadata$fungi_ko.s<-vegan::specnumber(fungi_tsp.ko)

#rownames(fungi_tsp.cazy) == metadata$sample_name
metadata$fungi_cazy.s<-vegan::specnumber(fungi_tsp.cazy)

#rownames(fungi_tsp.cog) == metadata$sample_name
metadata$fungi_cog.s<-vegan::specnumber(fungi_tsp.cog)

#rownames(fungi_tsp.ko) == metadata$sample_name
metadata$fungi_mgm.ko.s<-vegan::specnumber(fungi_mgm.ko)

#rownames(fungi_tsp.cazy) == metadata$sample_name
metadata$fungi_mgm.cazy.s<-vegan::specnumber(fungi_mgm.cazy)

#rownames(fungi_tsp.cog) == metadata$sample_name
metadata$fungi_mgm.cog.s<-vegan::specnumber(fungi_mgm.cog)

#rownames(fungi_tsp.kog) == metadata$sample_name
#metadata$fungi_kog.s<-vegan::specnumber(fungi_tsp.kog)

#rownames(bac_asv0) == metadata$sample_name
metadata$bac_richness<-vegan::specnumber(bac_asv0)

#rownames(fungi_tsp_taxa0) == metadata$sample_name
metadata$bac_richness.tsp<-vegan::specnumber(bact_tsp_taxa0)

#rownames(fungi_tsp_taxa0) == metadata$sample_name
metadata$bac_richness.mgm<-vegan::specnumber(bact_mgm_taxa0)

#rownames(bact_tsp.ko) == metadata$sample_name
metadata$bact_ko.s<-vegan::specnumber(bact_tsp.ko)

#rownames(bact_tsp.cazy) == metadata$sample_name
metadata$bact_cazy.s<-vegan::specnumber(bact_tsp.cazy)

#rownames(bact_tsp.cog) == metadata$sample_name
metadata$bact_cog.s<-vegan::specnumber(bact_tsp.cog)

#rownames(bact_mgm.ko) == metadata$sample_name
metadata$bact_mgm.ko.s<-vegan::specnumber(bact_mgm.ko)

#rownames(bact_mgm.cazy) == metadata$sample_name
metadata$bact_mgm.cazy.s<-vegan::specnumber(bact_mgm.cazy)

#rownames(bact_tsp.cog) == metadata$sample_name
metadata$bact_mgm.cog.s<-vegan::specnumber(bact_mgm.cog)

#shannon
#rownames(fungi_asv0) == metadata$sample_name
metadata$fungi_shannon<-vegan::diversity(fungi_asv0,index = "shannon")

#rownames(fungi_tsp_taxa0) == metadata$sample_name
metadata$fungi_shannon.tsp<-vegan::diversity(fungi_tsp_taxa0,index = "shannon")

#rownames(fungi_tsp_taxa0) == metadata$sample_name
metadata$fungi_shannon.mgm<-vegan::diversity(fungi_mgm_taxa0,index = "shannon")

#rownames(fungi_tsp.ko) == metadata$sample_name
metadata$fungi_ko.H<-vegan::diversity(fungi_tsp.ko,index = "shannon")

#rownames(fungi_tsp.cazy) == metadata$sample_name
metadata$fungi_cazy.H<-vegan::diversity(fungi_tsp.cazy,index = "shannon")

#rownames(fungi_tsp.cog) == metadata$sample_name
metadata$fungi_cog.H<-vegan::diversity(fungi_tsp.cog,index = "shannon")

#rownames(fungi_tsp.ko) == metadata$sample_name
metadata$fungi_mgm.ko.H<-vegan::diversity(fungi_mgm.ko,index = "shannon")

#rownames(fungi_tsp.cazy) == metadata$sample_name
metadata$fungi_mgm.cazy.H<-vegan::diversity(fungi_mgm.cazy,index = "shannon")

#rownames(fungi_tsp.cog) == metadata$sample_name
metadata$fungi_mgm.cog.H<-vegan::diversity(fungi_mgm.cog,index = "shannon")

#rownames(fungi_tsp.kog) == metadata$sample_name
#metadata$fungi_kog.H<-vegan::diversity(fungi_tsp.kog,index = "shannon")

#rownames(bac_asv0) == metadata$sample_name
metadata$bac_shannon<-vegan::diversity(bac_asv0,index = "shannon")

#rownames(fungi_tsp_taxa0) == metadata$sample_name
metadata$bac_shannon.tsp<-vegan::diversity(bact_tsp_taxa0,index = "shannon")

#rownames(fungi_tsp_taxa0) == metadata$sample_name
metadata$bac_shannon.mgm<-vegan::diversity(bact_mgm_taxa0,index = "shannon")

#rownames(bact_tsp.ko) == metadata$sample_name
metadata$bact_ko.H<-vegan::diversity(bact_tsp.ko,index = "shannon")

#rownames(bact_tsp.cazy) == metadata$sample_name
metadata$bact_cazy.H<-vegan::diversity(bact_tsp.cazy,index = "shannon")

#rownames(bact_tsp.cog) == metadata$sample_name
metadata$bact_cog.H<-vegan::diversity(bact_tsp.cog,index = "shannon")

#rownames(bact_mgm.ko) == metadata$sample_name
metadata$bact_mgm.ko.H<-vegan::diversity(bact_mgm.ko,index = "shannon")

#rownames(bact_mgm.cazy) == metadata$sample_name
metadata$bact_mgm.cazy.H<-vegan::diversity(bact_mgm.cazy,index = "shannon")

#rownames(bact_mgm.cog) == metadata$sample_name
metadata$bact_mgm.cog.H<-vegan::diversity(bact_mgm.cog,index = "shannon")

library(cols4all)
#c4a_gui()
my_col<-c4a('palette36',36)

#my_col2<-c("#e66101","#d8b365","#FBE426","#b2abd2","#3283FE")
my_col2 <- c("#E64B35","#C9A24D","#F4A582","#8491B4","#3C5488")

my_col3<-c("#7F3C8D", "#11A579", "#3969AC", "#F2B701", "#E73F74", "#80BA5A", 
           "#E68310","#008695","#A5AA99","#B5EFB5", "#66B0FF", "#CF1C90",
           "#F97B72", "#4B4B8F","grey",c4a("dark24",24))

my_method_col<-c("Metabarcoding" = "#4B3B6E",
                 "Metagenomic" = "#A4455D",
                 "Metatranscriptomic" = "#B9B23A")

my_taxa_col<-c("Bacteria"="#E64B35FF",
               "Fungi"="#4DBBD5FF")
