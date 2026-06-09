
#Taxonomy####
#diff analysis####
#fungi####
df.sum<-data.frame(sum=colSums(fungi_asv0),
                   id=colnames(fungi_asv0))
df.sum<-df.sum[df.sum$sum>0,]
fungi_asv1<-fungi_asv0[colnames(fungi_asv0) %in% df.sum$id]
fungi_asv1_id<-fungi_asv_id[fungi_asv_id$ID %in% colnames(fungi_asv1),]
sum(fungi_asv1_id$ID == colnames(fungi_asv1))

df.sum<-data.frame(sum=colSums(fungi_mgm_taxa0),
                   id=colnames(fungi_mgm_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
fungi_mgm_taxa1<-fungi_mgm_taxa0[colnames(fungi_mgm_taxa0) %in% df.sum$id]
fungi_mgm_taxa1_id<-fungi_mgm_taxa_id[fungi_mgm_taxa_id$ID %in% colnames(fungi_mgm_taxa1),]
sum(fungi_mgm_taxa1_id$ID == colnames(fungi_mgm_taxa1))

df.sum<-data.frame(sum=colSums(fungi_tsp_taxa0),
                   id=colnames(fungi_tsp_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
fungi_tsp_taxa1<-fungi_tsp_taxa0[colnames(fungi_tsp_taxa0) %in% df.sum$id]
fungi_tsp_taxa1_id<-fungi_tsp_taxa_id[fungi_tsp_taxa_id$ID %in% colnames(fungi_tsp_taxa1),]
sum(fungi_tsp_taxa1_id$ID == colnames(fungi_tsp_taxa1))

library(tidyverse)
####Metabarcoding
relabu<-fungi_asv1
relabu<-data.frame(t(relabu))
relabu$sign<-fungi_asv1_id$Class
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:7,13,25,29,35,36)]
relabu.aggre2<-relabu.aggre0[,c(8:12,14:24,26:28,30:34,37:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre.its<-data.frame(t(relabu.aggre1))

####Metagenome
relabu<-fungi_mgm_taxa1
relabu<-data.frame(t(relabu))
relabu$sign<-fungi_mgm_taxa1_id$Class
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:8,10:12,47)]
relabu.aggre2<-relabu.aggre0[,c(9,13:46,48:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre.mgm<-data.frame(t(relabu.aggre1))

####Metatranscriptome
relabu<-fungi_tsp_taxa1
relabu<-data.frame(t(relabu))
relabu$sign<-fungi_tsp_taxa1_id$Class
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))
relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:10,12:13)]
relabu.aggre2<-relabu.aggre0[,c(11,14:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre.tsp<-data.frame(t(relabu.aggre1))

library(edgeR)

colnames(relabu.aggre.its)<-paste(colnames(relabu.aggre.its),"_its",sep = "")
relabu.aggre.its<-relabu.aggre.its[order(rownames(relabu.aggre.its)),]
colnames(relabu.aggre.mgm)<-paste(colnames(relabu.aggre.mgm),"_mgm",sep = "")
relabu.aggre.mgm<-relabu.aggre.mgm[order(rownames(relabu.aggre.mgm)),]
colnames(relabu.aggre.tsp)<-paste(colnames(relabu.aggre.tsp),"_tsp",sep = "")
relabu.aggre.tsp<-relabu.aggre.tsp[order(rownames(relabu.aggre.tsp)),]

rownames(relabu.aggre.its) == rownames(relabu.aggre.mgm)
rownames(relabu.aggre.its) == rownames(relabu.aggre.tsp)

#differential analysis
data2<-cbind(relabu.aggre.its,relabu.aggre.mgm,relabu.aggre.tsp)

group_list <- factor(c(rep("itS",180),rep("mgm", 180), rep("tsp", 180)))

#construct DGElist
dge_list<-DGEList(counts = data2,group = group_list)

#remove the lower abundance/(cpm,tpm)
keep<-rowSums(dge_list$counts)>=0
dge_keep<-dge_list[keep, ,keep.lib.sizes=FALSE]

#scale the raw library sizes degelist
dge<-calcNormFactors(dge_keep)

#construct Design Matrices
design.mat<-model.matrix(~0+dge$samples$group)

#fit the GLM
Common_GLM<-estimateGLMCommonDisp(dge,design.mat)
Tagwise_GLM<-estimateGLMTagwiseDisp(Common_GLM,design.mat)

fit<-glmFit(Tagwise_GLM,design.mat)

#conducts likelihood ratio tests
lrt_its_mgm <- glmLRT(fit,contrast = c(1,-1,0))
lrt_its_tsp <-glmLRT(fit,contrast=c(1,0,-1))
lrt_mgm_tsp <-glmLRT(fit,contrast=c(0,1,-1))

# extant the main information: logFC, PValue, FDR
# data <- topTags(lrt, n = nrow(dgelist$counts))
# data <- as.data.frame(data)

data <- topTags(lrt_its_mgm,n = nrow(fit$counts))
data <- as.data.frame(data)

# Identify the differential OTUs though defalut parms
de_its_mgm <- decideTestsDGE(lrt_its_mgm,adjust.method = "fdr",p.value = 0.05)
de_its_tsp <- decideTestsDGE(lrt_its_tsp,adjust.method = "fdr",p.value = 0.05)
de_mgm_tsp <- decideTestsDGE(lrt_mgm_tsp,adjust.method = "fdr",p.value = 0.05)

#  1 indicating each otu is classified as significantly significant up-regulated
rich_its <-rownames(data2)[de_its_mgm == 1 & de_its_tsp == 1]

# construct enrich_A data
enrich_its <- data.frame(rownames = rich_its, 
                         enrich = rep("Metabarcoding", length(rich_its)))


rich_mgm <- rownames(data2)[de_its_mgm == -1 & de_mgm_tsp == 1]

enrich_mgm <- data.frame(rownames = rich_mgm, 
                         enrich = rep("Metagenomic", length(rich_mgm)))

rich_tsp <- rownames(data2)[de_its_tsp == -1 & de_mgm_tsp == -1]

enrich_tsp <- data.frame(rownames = rich_tsp, 
                         enrich = rep("Metatranscriptomic", length(rich_tsp)))

rich_mgm_tsp <- rownames(data2)[de_its_mgm == -1 & de_its_tsp == -1 & de_mgm_tsp == 0]

enrich_mgm_tsp<-data.frame(rownames = rich_mgm_tsp,
                           enrich = rep("MetaG & MetaT",
                                        length(rich_mgm_tsp)))

enrich_index<-rbind(enrich_its,enrich_mgm,enrich_tsp,enrich_mgm_tsp)

#plot####
####Metabarcoding
relabu<-decostand(fungi_asv1,method = "total")
relabu<-data.frame(t(relabu))
relabu$sign<-fungi_asv1_id$Class
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:7,13,25,29,35,36)]
relabu.aggre2<-relabu.aggre0[,c(8:12,14:24,26:28,30:34,37:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre1<-relabu.aggre1[order(rownames(relabu.aggre1)),]
rownames(relabu.aggre1) == metadata$sample_name
relabu.aggre1$MAT<-metadata$MAT
relabu.aggre1$Site <- metadata$Site

relabu.mean<-aggregate(relabu.aggre1[,1:14],by=list(relabu.aggre1$Site),FUN = "mean")
rownames(relabu.mean)<-relabu.mean$Group.1
colnames(relabu.mean)[1]<-"Site"
relabu.mean<-relabu.mean[order(relabu.mean$MAT),]
relabu.mean$Site<-factor(relabu.mean$Site,levels = relabu.mean$Site)

relabu.mean0<-gather(relabu.mean,"Taxonomy","Abundance",-Site,-MAT)
relabu.mean0$Taxonomy<-factor(relabu.mean0$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaB.fungi<-relabu.mean0

relabu.aggre1$Forest_type<-metadata$Forest_type
relabu.mean1<-gather(relabu.aggre1,"Taxonomy","Abundance",-Site,-MAT,-Forest_type)
relabu.mean1$Taxonomy<-factor(relabu.mean1$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaB1.fungi<-relabu.mean1

####Metagenome
relabu<-decostand(fungi_mgm_taxa1,method = "total")
relabu<-data.frame(t(relabu))
relabu$sign<-fungi_mgm_taxa1_id$Class
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:8,10:12,47)]
relabu.aggre2<-relabu.aggre0[,c(9,13:46,48:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre1<-relabu.aggre1[order(rownames(relabu.aggre1)),]
rownames(relabu.aggre1) == metadata$sample_name
relabu.aggre1$MAT<-metadata$MAT
relabu.aggre1$Site <- metadata$Site

relabu.mean<-aggregate(relabu.aggre1[,1:14],by=list(relabu.aggre1$Site),FUN = "mean")
rownames(relabu.mean)<-relabu.mean$Group.1
colnames(relabu.mean)[1]<-"Site"
relabu.mean<-relabu.mean[order(relabu.mean$MAT),]
relabu.mean$Site<-factor(relabu.mean$Site,levels = relabu.mean$Site)

relabu.mean0<-gather(relabu.mean,"Taxonomy","Abundance",-Site,-MAT)
relabu.mean0$Taxonomy<-factor(relabu.mean0$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaG.fungi<-relabu.mean0

relabu.aggre1$Forest_type<-metadata$Forest_type
relabu.mean1<-gather(relabu.aggre1,"Taxonomy","Abundance",-Site,-MAT,-Forest_type)
relabu.mean1$Taxonomy<-factor(relabu.mean1$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaG1.fungi<-relabu.mean1

####Metatranscriptome
relabu<-decostand(fungi_tsp_taxa1,method = "total")
relabu<-data.frame(t(relabu))
relabu$sign<-fungi_tsp_taxa1_id$Class
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))
relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:10,12:13)]
relabu.aggre2<-relabu.aggre0[,c(11,14:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre1<-relabu.aggre1[order(rownames(relabu.aggre1)),]
rownames(relabu.aggre1) == metadata$sample_name
relabu.aggre1$MAT<-metadata$MAT
relabu.aggre1$Site <- metadata$Site

relabu.mean<-aggregate(relabu.aggre1[,1:14],by=list(relabu.aggre1$Site),FUN = "mean")
rownames(relabu.mean)<-relabu.mean$Group.1
colnames(relabu.mean)[1]<-"Site"
relabu.mean<-relabu.mean[order(relabu.mean$MAT),]
relabu.mean$Site<-factor(relabu.mean$Site,levels = relabu.mean$Site)

relabu.mean0<-gather(relabu.mean,"Taxonomy","Abundance",-Site,-MAT)
relabu.mean0$Taxonomy<-factor(relabu.mean0$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaT.fungi<-relabu.mean0

relabu.aggre1$Forest_type<-metadata$Forest_type
relabu.mean1<-gather(relabu.aggre1,"Taxonomy","Abundance",-Site,-MAT,-Forest_type)
relabu.mean1$Taxonomy<-factor(relabu.mean1$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaT1.fungi<-relabu.mean1

#combine
relabu.mean.metaB.fungi$Method <- "Metabarcoding"
relabu.mean.metaG.fungi$Method <- "Metagenomic"
relabu.mean.metaT.fungi$Method <- "Metatranscriptomic"

relabu.mean.combine<-rbind(relabu.mean.metaB.fungi,
                           relabu.mean.metaG.fungi,
                           relabu.mean.metaT.fungi)

relabu.wide.methods <- relabu.mean.combine %>%
  pivot_wider(
    names_from = Method,
    values_from = Abundance
  )

relabu.wide.methods<-relabu.wide.methods[
  relabu.wide.methods$Taxonomy %in% enrich_index$rownames,]

relabu.wide.methods<-merge(relabu.wide.methods,enrich_index,
                           by.x = "Taxonomy",by.y = "rownames",all = TRUE)

relabu.wide.methods<-relabu.wide.methods[relabu.wide.methods$Taxonomy != "Others",]
relabu.wide.methods$enrich<-factor(relabu.wide.methods$enrich,
                                   levels = c("Metabarcoding","Metagenomic",
                                              "Metatranscriptomic","MetaG & MetaT"))

library(ggtern)
library(colorRamps)
library(wesanderson)

#ternary plot
relabu.wide.methods.mean <- relabu.wide.methods %>%
  dplyr::group_by(Taxonomy) %>%
  dplyr::summarise(
    Metabarcoding = mean(Metabarcoding),
    Metagenomic = mean(Metagenomic),
    Metatranscriptomic = mean(Metatranscriptomic),
    pH = mean(MAT),
    Site = first(Site),
    enrich = first(enrich)
  )

p <- ggtern(
  data = relabu.wide.methods.mean,
  aes(
    x = Metabarcoding,
    y = Metagenomic,
    z = Metatranscriptomic,
    shape = enrich,
    color = Taxonomy,
    size = 
  )
) +
  geom_point(size = 3, alpha = 0.8) +
  scale_shape_manual("Method",values = c(19,17,15,18))+
  scale_color_manual(values = my_taxa_cols) +
  theme_rgbw(base_size = 15) +
  theme(
    tern.axis.title.T = element_blank(),
    tern.axis.title.L = element_blank(),
    tern.axis.title.R = element_blank(),
    
    tern.axis.line.T = element_line(color = my_method_col["Metagenomic"], linewidth = 0.6),
    tern.axis.line.L = element_line(color = my_method_col["Metabarcoding"], linewidth = 0.6),
    tern.axis.line.R = element_line(color = my_method_col["Metatranscriptomic"], linewidth = 0.6),
    
    tern.axis.arrow.T = element_line(color = my_method_col["Metagenomic"], linewidth = 0.6),
    tern.axis.arrow.L = element_line(color = my_method_col["Metabarcoding"], linewidth = 0.6),
    tern.axis.arrow.R = element_line(color = my_method_col["Metatranscriptomic"], linewidth = 0.6),
    
    tern.axis.text.T = element_text(color = my_method_col["Metagenomic"]),
    tern.axis.text.L = element_text(color = my_method_col["Metabarcoding"]),
    tern.axis.text.R = element_text(color = my_method_col["Metatranscriptomic"]),
    
    legend.position = "right"
  )
p

#point plot
relabu.mean.metaB1.fungi$Method <- "Metabarcoding"
relabu.mean.metaG1.fungi$Method <- "Metagenomic"
relabu.mean.metaT1.fungi$Method <- "Metatranscriptomic"

relabu.mean.combine1<-rbind(relabu.mean.metaB1.fungi,
                            relabu.mean.metaG1.fungi,
                            relabu.mean.metaT1.fungi)

relabu.mean.combine0 <- relabu.mean.combine1 %>%
  filter(Taxonomy %in% c("Agaricomycetes", "Sordariomycetes", 
                         "Glomeromycetes", "Mucoromycetes"))

relabu.mean.combine0$Taxonomy<-factor(relabu.mean.combine0$Taxonomy,
                                      levels = c("Agaricomycetes", "Sordariomycetes", 
                                                 "Glomeromycetes", "Mucoromycetes"))
library(ggpubr)

p2<-ggplot(data = relabu.mean.combine0,
           aes(x=MAT,y=Abundance*100))+
  facet_wrap(~Taxonomy,
             ncol = 2,nrow = 2,
             scales="free_y")+
  #geom_star(aes(fill = Method,starshape = Forest_type),size=3,alpha=0.6)+
  #geom_point(aes(colour = Method),size=3,alpha=0.8)+
  #scale_starshape_manual(values = c(15,13,16,11,1),name="Forest Type")+
  #scale_fill_manual(values =c("#7F3C8D","#11A579"))+
  scale_colour_manual(values =my_method_col,name="Method")+
  geom_smooth(aes(colour = Method),method = "lm",se=FALSE)+
  theme_bw()+
  stat_cor(aes(colour = Method),
           cor.coef.name = c("rho"),
           method = "spearman")+
  scale_colour_manual(values = my_method_col,name="Method")+
  labs(x="MAT",y="Relative Abundance (%)")+
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        strip.text = element_text(size = 15),
        plot.title = element_text(size = 15),
        panel.grid = element_blank())
p2

#bacteria####
df.sum<-data.frame(sum=colSums(bac_asv0_gtdb),
                   id=colnames(bac_asv0_gtdb))
df.sum<-df.sum[df.sum$sum>0,]
bac_asv1<-bac_asv0_gtdb[colnames(bac_asv0_gtdb) %in% df.sum$id]
bac_asv1_id<-bac_asv_id_gtdb[bac_asv_id_gtdb$ID %in% colnames(bac_asv1),]
sum(bac_asv1_id$ID == colnames(bac_asv1))

df.sum<-data.frame(sum=colSums(bact_mgm_taxa0),
                   id=colnames(bact_mgm_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
bact_mgm_taxa1<-bact_mgm_taxa0[colnames(bact_mgm_taxa0) %in% df.sum$id]
bact_mgm_taxa1_id<-bact_mgm_taxa_id[bact_mgm_taxa_id$ID %in% colnames(bact_mgm_taxa1),]
sum(bact_mgm_taxa1_id$ID == colnames(bact_mgm_taxa1))

df.sum<-data.frame(sum=colSums(bact_tsp_taxa0),
                   id=colnames(bact_tsp_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
bact_tsp_taxa1<-bact_tsp_taxa0[colnames(bact_tsp_taxa0) %in% df.sum$id]
bact_tsp_taxa1_id<-bact_tsp_taxa_id[bact_tsp_taxa_id$ID %in% colnames(bact_tsp_taxa1),]
sum(bact_tsp_taxa1_id$ID == colnames(bact_tsp_taxa1))

library(tidyverse)
####Metabarcoding
relabu<-bac_asv1
relabu<-data.frame(t(relabu))
relabu$sign<-bac_asv1_id$Phylum
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:8,10,14:15,18)]
relabu.aggre2<-relabu.aggre0[,c(9,11:13,16:17,19:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)
relabu.aggre.16s<-data.frame(t(relabu.aggre1))

####Metagenome
relabu<-bact_mgm_taxa1
relabu<-data.frame(t(relabu))
relabu$sign<-bact_mgm_taxa1_id$Phylum
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre$Group.1[
  relabu.aggre$Group.1 == "Candidatus Rokubacteria"
] <- "Candidatus Rokuibacteriota"

relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:5,7:13)]
relabu.aggre2<-relabu.aggre0[,c(6,14:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)
relabu.aggre.mgm<-data.frame(t(relabu.aggre1))

####Metatranscriptome
relabu<-bact_tsp_taxa1
relabu<-data.frame(t(relabu))
relabu$sign<-bact_tsp_taxa1_id$Phylum
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)

relabu.aggre$Group.1[
  relabu.aggre$Group.1 == "Candidatus Rokubacteria"
] <- "Candidatus Rokuibacteriota"

relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:6,8:12,14)]
relabu.aggre2<-relabu.aggre0[,c(7,13,15:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre.tsp<-data.frame(t(relabu.aggre1))

library(edgeR)

colnames(relabu.aggre.16s)<-paste(colnames(relabu.aggre.16s),"_16s",sep = "")
relabu.aggre.16s<-relabu.aggre.16s[order(rownames(relabu.aggre.16s)),]
colnames(relabu.aggre.mgm)<-paste(colnames(relabu.aggre.mgm),"_mgm",sep = "")
relabu.aggre.mgm<-relabu.aggre.mgm[order(rownames(relabu.aggre.mgm)),]
colnames(relabu.aggre.tsp)<-paste(colnames(relabu.aggre.tsp),"_tsp",sep = "")
relabu.aggre.tsp<-relabu.aggre.tsp[order(rownames(relabu.aggre.tsp)),]

rownames(relabu.aggre.16s) == rownames(relabu.aggre.mgm)
rownames(relabu.aggre.16s) == rownames(relabu.aggre.tsp)

#differential analysis
data2<-cbind(relabu.aggre.16s,relabu.aggre.mgm,relabu.aggre.tsp)

group_list <- factor(c(rep("16S",180),rep("mgm", 180), rep("tsp", 180)))

#construct DGElist
dge_list<-DGEList(counts = data2,group = group_list)

#remove the lower abundance/(cpm,tpm)
keep<-rowSums(dge_list$counts)>=0
dge_keep<-dge_list[keep, ,keep.lib.sizes=FALSE]

#scale the raw library sizes degelist
dge<-calcNormFactors(dge_keep)

#construct Design Matrices
design.mat<-model.matrix(~0+dge$samples$group)

#fit the GLM
Common_GLM<-estimateGLMCommonDisp(dge,design.mat)
Tagwise_GLM<-estimateGLMTagwiseDisp(Common_GLM,design.mat)

fit<-glmFit(Tagwise_GLM,design.mat)

#conducts likelihood ratio tests
lrt_16s_mgm <- glmLRT(fit,contrast = c(1,-1,0))
lrt_16s_tsp <-glmLRT(fit,contrast=c(1,0,-1))
lrt_mgm_tsp <-glmLRT(fit,contrast=c(0,1,-1))

# extant the main information: logFC, PValue, FDR
# data <- topTags(lrt, n = nrow(dgelist$counts))
# data <- as.data.frame(data)

# Identify the differential OTUs though defalut parms
de_16s_mgm <- decideTestsDGE(lrt_16s_mgm,adjust.method = "fdr",p.value = 0.05)
de_16s_tsp <- decideTestsDGE(lrt_16s_tsp,adjust.method = "fdr",p.value = 0.05)
de_mgm_tsp <- decideTestsDGE(lrt_mgm_tsp,adjust.method = "fdr",p.value = 0.05)

#  1 indicating each otu is classified as significantly significant up-regulated
rich_16s <-rownames(data2)[de_16s_mgm == 1 & de_16s_tsp == 1]

# construct enrich_A data
enrich_16s <- data.frame(rownames = rich_16s, 
                         enrich = rep("Metabarcoding", length(rich_16s)))

rich_mgm <- rownames(data2)[de_16s_mgm == -1 & de_mgm_tsp == 1]

enrich_mgm <- data.frame(rownames = rich_mgm, 
                         enrich = rep("Metagenomic", length(rich_mgm)))

rich_tsp <- rownames(data2)[de_16s_tsp == -1 & de_mgm_tsp == -1]

enrich_tsp <- data.frame(rownames = rich_tsp, 
                         enrich = rep("Metatranscriptomic", length(rich_tsp)))

rich_mgm_tsp <- rownames(data2)[de_16s_mgm == -1 & de_16s_tsp == -1 & de_mgm_tsp == 0]

enrich_mgm_tsp<-data.frame(rownames = rich_mgm_tsp,
                           enrich = rep("MetaG & MetaT",
                                        length(rich_mgm_tsp)))

enrich_index<-rbind(enrich_16s,enrich_mgm,enrich_tsp,enrich_mgm_tsp)

####Metabarcoding
relabu<-decostand(bac_asv1,method = "total")
relabu<-data.frame(t(relabu))
relabu$sign<-bac_asv1_id$Phylum
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:8,10,14:15,18)]
relabu.aggre2<-relabu.aggre0[,c(9,11:13,16:17,19:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre1<-relabu.aggre1[order(rownames(relabu.aggre1)),]
rownames(relabu.aggre1) == metadata$sample_name
relabu.aggre1$pH<-metadata$pH
relabu.aggre1$Site <- metadata$Site

relabu.mean<-aggregate(relabu.aggre1[,1:14],by=list(relabu.aggre1$Site),FUN = "mean")
rownames(relabu.mean)<-relabu.mean$Group.1
colnames(relabu.mean)[1]<-"Site"
relabu.mean<-relabu.mean[order(relabu.mean$pH),]
relabu.mean$Site<-factor(relabu.mean$Site,levels = relabu.mean$Site)

relabu.mean0<-gather(relabu.mean,"Taxonomy","Abundance",-Site,-pH)
relabu.mean0$Taxonomy<-factor(relabu.mean0$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaB<-relabu.mean0

relabu.aggre1$Forest_type<-metadata$Forest_type
relabu.mean1<-gather(relabu.aggre1,"Taxonomy","Abundance",-Site,-pH,-Forest_type)
relabu.mean1$Taxonomy<-factor(relabu.mean1$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaB1<-relabu.mean1

####Metagenome
relabu<-decostand(bact_mgm_taxa1,method = "total")
relabu<-data.frame(t(relabu))
relabu$sign<-bact_mgm_taxa1_id$Phylum
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre$Group.1[
  relabu.aggre$Group.1 == "Candidatus Rokubacteria"
] <- "Candidatus Rokuibacteriota"

relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:5,7:13)]
relabu.aggre2<-relabu.aggre0[,c(6,14:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre1<-relabu.aggre1[order(rownames(relabu.aggre1)),]
rownames(relabu.aggre1) == metadata$sample_name
relabu.aggre1$pH<-metadata$pH
relabu.aggre1$Site <- metadata$Site

relabu.mean<-aggregate(relabu.aggre1[,1:14],by=list(relabu.aggre1$Site),FUN = "mean")
rownames(relabu.mean)<-relabu.mean$Group.1
colnames(relabu.mean)[1]<-"Site"
relabu.mean<-relabu.mean[order(relabu.mean$pH),]
relabu.mean$Site<-factor(relabu.mean$Site,levels = relabu.mean$Site)

relabu.mean0<-gather(relabu.mean,"Taxonomy","Abundance",-Site,-pH)
relabu.mean0$Taxonomy<-factor(relabu.mean0$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaG<-relabu.mean0

relabu.aggre1$Forest_type<-metadata$Forest_type
relabu.mean1<-gather(relabu.aggre1,"Taxonomy","Abundance",-Site,-pH,-Forest_type)
relabu.mean1$Taxonomy<-factor(relabu.mean1$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaG1<-relabu.mean1

####Metatranscriptome
relabu<-decostand(bact_tsp_taxa1,method = "total")
relabu<-data.frame(t(relabu))
relabu$sign<-bact_tsp_taxa1_id$Phylum
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)

relabu.aggre$Group.1[
  relabu.aggre$Group.1 == "Candidatus Rokubacteria"
] <- "Candidatus Rokuibacteriota"

relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:6,8:12,14)]
relabu.aggre2<-relabu.aggre0[,c(7,13,15:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre1<-relabu.aggre1[order(rownames(relabu.aggre1)),]
rownames(relabu.aggre1) == metadata$sample_name
relabu.aggre1$pH<-metadata$pH
relabu.aggre1$Site <- metadata$Site

relabu.mean<-aggregate(relabu.aggre1[,1:14],by=list(relabu.aggre1$Site),FUN = "mean")
rownames(relabu.mean)<-relabu.mean$Group.1
colnames(relabu.mean)[1]<-"Site"
relabu.mean<-relabu.mean[order(relabu.mean$pH),]
relabu.mean$Site<-factor(relabu.mean$Site,levels = relabu.mean$Site)

relabu.mean0<-gather(relabu.mean,"Taxonomy","Abundance",-Site,-pH)
relabu.mean0$Taxonomy<-factor(relabu.mean0$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaT<-relabu.mean0

relabu.aggre1$Forest_type<-metadata$Forest_type
relabu.mean1<-gather(relabu.aggre1,"Taxonomy","Abundance",-Site,-pH,-Forest_type)
relabu.mean1$Taxonomy<-factor(relabu.mean1$Taxonomy,levels = c(colnames(relabu.aggre1[1:13])))
relabu.mean.metaT1<-relabu.mean1

#combine
relabu.mean.metaB$Method <- "Metabarcoding"
relabu.mean.metaG$Method <- "Metagenomic"
relabu.mean.metaT$Method <- "Metatranscriptomic"

relabu.mean.combine<-rbind(relabu.mean.metaB,relabu.mean.metaG,relabu.mean.metaT)

relabu.wide.methods <- relabu.mean.combine %>%
  pivot_wider(
    names_from = Method,
    values_from = Abundance
  )

relabu.wide.methods<-relabu.wide.methods[
  relabu.wide.methods$Taxonomy %in% enrich_index$rownames,]

relabu.wide.methods<-merge(relabu.wide.methods,enrich_index,
                           by.x = "Taxonomy",by.y = "rownames",all = TRUE)

relabu.wide.methods<-relabu.wide.methods[relabu.wide.methods$Taxonomy != "Others",]
relabu.wide.methods$enrich<-factor(relabu.wide.methods$enrich,
                                   levels = c("Metabarcoding",
                                              "Metatranscriptomic","MetaG & MetaT"))

library(ggtern)
library(colorRamps)
library(wesanderson)

my_taxa_cols <- c(
  "#1B9E77",  # teal-green
  "#D95F02",  # muted orange
  "#7570B3",  # blue-purple
  "#E7298A",  # rose
  "#66A61E",  # olive green
  "#E6AB02",  # ochre
  "#A6761D",  # brown
  "#666666",  # dark grey
  "#1F78B4",  # steel blue
  "#FC8D62"   # salmon
)

relabu.wide.methods.mean <- relabu.wide.methods %>%
  dplyr::group_by(Taxonomy) %>%
  dplyr::summarise(
    Metabarcoding = mean(Metabarcoding),
    Metagenomic = mean(Metagenomic),
    Metatranscriptomic = mean(Metatranscriptomic),
    pH = mean(pH),
    Site = first(Site),
    enrich = first(enrich)
  )

p <- ggtern(
  data = relabu.wide.methods.mean,
  aes(
    x = Metabarcoding,
    y = Metagenomic,
    z = Metatranscriptomic,
    shape = enrich,
    color = Taxonomy,
    size = 
  )
) +
  geom_point(size = 3, alpha = 0.8) +
  scale_shape_manual(values = c(19, 15, 18)) +
  scale_color_manual(values = my_taxa_cols) +
  theme_rgbw(base_size = 15) +
  theme(
    tern.axis.title.T = element_blank(),
    tern.axis.title.L = element_blank(),
    tern.axis.title.R = element_blank(),
    
    tern.axis.line.T = element_line(color = my_method_col["Metagenomic"], linewidth = 0.6),
    tern.axis.line.L = element_line(color = my_method_col["Metabarcoding"], linewidth = 0.6),
    tern.axis.line.R = element_line(color = my_method_col["Metatranscriptomic"], linewidth = 0.6),
    
    tern.axis.arrow.T = element_line(color = my_method_col["Metagenomic"], linewidth = 0.6),
    tern.axis.arrow.L = element_line(color = my_method_col["Metabarcoding"], linewidth = 0.6),
    tern.axis.arrow.R = element_line(color = my_method_col["Metatranscriptomic"], linewidth = 0.6),
    
    tern.axis.text.T = element_text(color = my_method_col["Metagenomic"]),
    tern.axis.text.L = element_text(color = my_method_col["Metabarcoding"]),
    tern.axis.text.R = element_text(color = my_method_col["Metatranscriptomic"]),
    
    legend.position = "right"
  )
p

#point
relabu.mean.metaB1$Method <- "Metabarcoding"
relabu.mean.metaG1$Method <- "Metagenomic"
relabu.mean.metaT1$Method <- "Metatranscriptomic"

relabu.mean.combine1<-rbind(relabu.mean.metaB1,relabu.mean.metaG1,relabu.mean.metaT1)

relabu.mean.combine0 <- relabu.mean.combine1 %>%
  filter(Taxonomy %in% c("Acidobacteriota", "Actinomycetota", 
                         "Myxococcota", "Bacillota"))

relabu.mean.combine0$Taxonomy<-factor(relabu.mean.combine0$Taxonomy,
                                      levels = c("Acidobacteriota", "Bacillota",
                                                 "Actinomycetota", "Myxococcota"))
library(ggpubr)

p2<-ggplot(data = relabu.mean.combine0,
           aes(x=pH,y=Abundance*100))+
  facet_wrap(~Taxonomy,scales="free_y",ncol = 2,nrow = 2)+
  #geom_star(aes(fill = Method,starshape = Forest_type),size=3,alpha=0.6)+
  #geom_point(aes(colour = Method),size=3,alpha=0.8)+
  #scale_starshape_manual(values = c(15,13,16,11,1),name="Forest Type")+
  #scale_fill_manual(values =c("#7F3C8D","#11A579"))+
  scale_colour_manual(values = my_method_col,name="Method")+
  geom_smooth(aes(colour = Method),method = "lm",se=FALSE)+
  theme_bw()+
  stat_cor(aes(colour = Method),
           cor.coef.name=c("rho"),
           method = "spearman")+
  scale_colour_manual(values = my_method_col,name="Method")+
  labs(x="pH",y="Relative Abundance (%)")+
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        strip.text = element_text(size = 15),
        panel.grid = element_blank())
p2

#mcoa####
#fungi####
load("submission2/data/mcoa/fungi_com_Mcoa.Rdata")

df4<-df4[df4$Axis2 > -2,]

library(ggplot2)

p1 <- ggplot(df4) +
  geom_point(size=3, 
             aes(x=Axis1,y=Axis2,
                 color=Forest_type,
                 shape = type_2)) +
  scale_colour_manual(values= my_col2,name="Forest Type")+
  scale_shape_discrete(name = "Method Type")+
  labs(x = "MCOA1(18.17%)",y = "MCOA2(9.46%)",title = "Fungal taxonomic composition") +
  theme_bw() +
  theme(
    #plot.title = element_text(size = 20, face = "bold",hjust=0.5), 
    legend.title = element_text(colour = "black",size = 15,face = "bold"),
    legend.text = element_text(colour = "black",size = 12,face = "bold"),
    axis.text = element_text(colour = "black",size = 15, face = "bold"),
    axis.title = element_text(colour = "black",size = 15, face = "bold")) 
p1

#add contour line
library(mgcv)
library(metR)
fit_MAT <- gam(MAT ~ s(Axis1, Axis2), data = df4)

grid <- expand.grid(
  Axis1 = seq(min(df4$Axis1), max(df4$Axis1), length = 100),
  Axis2 = seq(min(df4$Axis2), max(df4$Axis2), length = 100)
)
grid$MAT <- predict(fit_MAT, newdata = grid)

p1 <- ggplot(df4) +
  geom_point(
    aes(x = Axis1, y = Axis2, colour = Forest_type, shape = type_2),
    size = 3.5, stroke = 0.3
  ) +
  geom_contour(
    data = grid,
    aes(x = Axis1, y = Axis2, z = MAT),
    colour = "black",
    bins = 10,
    linewidth = 0.3
  ) +
  geom_text_contour(
    data = grid,
    aes(x = Axis1, y = Axis2, z = MAT),
    colour = "black",
    check_overlap = TRUE,
    stroke = 0.15,
    size = 5
  ) +
  scale_colour_manual(values = my_col2, name = "Forest type") +
  scale_shape_discrete(name = "Method type") +
  labs(
    x = "MCOA1 (18.17%)",
    y = "MCOA2 (9.46%)",
    title = "Fungal taxonomic composition"
  ) +
  annotate("text",
           x = -Inf, y = Inf,
           label = "MAT contours",
           hjust = -0.3, vjust = 1.5,
           size = 5,
           colour = "black")+
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(size = 15, hjust = 0.5),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 15),
    axis.text = element_text(size = 15, colour = "black"),
    axis.title = element_text(size = 15, colour = "black"),
    legend.position = "right",
    axis.line = element_line(size = 0.4)
  )

p1

#bacteria####

load("submission2/data/mcoa/bac_com_Mcoa.Rdata")

df4_bac<-df4_bac[df4_bac$Axis2 < 6,]

p2 <- ggplot(df4_bac) +
  geom_point(size=3, 
             aes(x=Axis1,y=Axis2,
                 color=Forest_type,
                 shape = type_2)) +
  scale_colour_manual(values= my_col2,name="Forest type")+
  scale_shape_discrete(name = "Method type")+
  labs(x = "MCOA1(36.47%)",
       y = "MCOA2(15.08%)",
       title = "Bacterial taxonomic composition") +
  theme_bw() +
  theme(
    #plot.title = element_text(size = 20, face = "bold",hjust=0.5), 
    legend.title = element_text(colour = "black",size = 15,face = "bold"),
    legend.text = element_text(colour = "black",size = 12,face = "bold"),
    axis.text = element_text(colour = "black",size = 15, face = "bold"),
    axis.title = element_text(colour = "black",size = 15, face = "bold")) 
p2

#add contour line
library(mgcv)
library(metR)
fit_pH <- gam(pH ~ s(Axis1, Axis2), data = df4_bac)

grid <- expand.grid(
  Axis1 = seq(min(df4_bac$Axis1), max(df4_bac$Axis1), length = 100),
  Axis2 = seq(min(df4_bac$Axis2), max(df4_bac$Axis2), length = 100)
)
grid$pH <- predict(fit_pH, newdata = grid)

p2 <- ggplot(df4_bac) +
  geom_point(
    aes(x = Axis1, y = Axis2, colour = Forest_type, shape = type_2),
    size = 3.5, stroke = 0.3
  ) +
  geom_contour(
    data = grid,
    aes(x = Axis1, y = Axis2, z = pH),
    colour = "black",
    bins = 10,
    #breaks = seq(3, 8, by = 0.5), 
    linewidth = 0.3
  ) +
  geom_text_contour(
    data = grid,
    aes(x = Axis1, y = Axis2, z = pH),
    colour = "black",
    check_overlap = TRUE,
    #breaks = seq(3, 8, by = 0.5), 
    stroke = 0.15,
    size = 5
  ) +
  scale_colour_manual(values = my_col2, name = "Forest type") +
  scale_shape_discrete(name = "Method type") +
  labs(
    x = "MCOA1(36.47%)",
    y = "MCOA2(15.08%)",
    title = "Bacterial taxonomic composition"
  ) +
  annotate("text",
           x = -Inf, y = Inf,
           label = "pH contours",
           hjust = -0.3, vjust = 1.5,
           size = 5,
           colour = "black")+
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(size = 15, hjust = 0.5),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 15),
    axis.text = element_text(size = 15, colour = "black"),
    axis.title = element_text(size = 15, colour = "black"),
    legend.position = "right",
    axis.line = element_line(size = 0.4)
  )

p2

#nmds and envfit####
#fungi####
df.sum<-data.frame(sum=colSums(fungi_asv0),
                   id=colnames(fungi_asv0))
df.sum<-df.sum[df.sum$sum>0,]
fungi_asv1<-fungi_asv0[colnames(fungi_asv0) %in% df.sum$id]

df.sum<-data.frame(sum=colSums(fungi_mgm_taxa0),
                   id=colnames(fungi_mgm_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
fungi_mgm_taxa1<-fungi_mgm_taxa0[colnames(fungi_mgm_taxa0) %in% df.sum$id]

df.sum<-data.frame(sum=colSums(fungi_tsp_taxa0),
                   id=colnames(fungi_tsp_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
fungi_tsp_taxa1<-fungi_tsp_taxa0[colnames(fungi_tsp_taxa0) %in% df.sum$id]

#ITS
#nmds analysis
library(vegan)
set.seed(999)
otu<-decostand(fungi_asv1,method = "total")
nmds.its<-metaMDS(otu,distance = "bray")
nmds.its

env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:5,7:23)]<-log(env.sub[c(2:5,7:23)]+1)

#env.sub<-data.frame(scale(env.sub))
colnames(env.sub)<-c("MAT","MAP",
                     "Temp Seasonality","Precip Seasonality","Soil Moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","P",
                     "S","K","Ca","Mg",
                     "Al","Fe","Mn")

en.its<-envfit(nmds.its,env.sub,permutations = 999, na.rm = TRUE)
en.its
#plot(nmds.its)
#plot(en.its)

#extract scores and add color var
mds.data.scores.its = as.data.frame(scores(nmds.its$points))
rownames(mds.data.scores.its) == rownames(fungi_asv0)
mds.data.scores.its<-cbind(mds.data.scores.its,metadata)

#extract envfit scores
mds.en_coord_cont.its = as.data.frame(scores(en.its, "vectors")) * ordiArrowMul(en.its)
mds.en_coord_cont.its$envfactor<-rownames(mds.en_coord_cont.its)

library(ggplot2)
library(ggpubr)
library(ggrepel)
library(tidyverse)

#Extract vectors (loadings and significance)
ef<-en.its
ef_df <- as.data.frame(ef$vectors$arrows * sqrt(ef$vectors$r))  # scaled arrows
ef_df$Dim1 <- ef$vectors$arrows[, 1]
ef_df$Dim2 <- ef$vectors$arrows[, 2]
ef_df$r2   <- ef$vectors$r
ef_df$pval <- ef$vectors$pvals

#Round values for neatness
ef_df <- ef_df %>% 
  dplyr::select(Dim1, Dim2, r2, pval) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

#add star
ef_df <- ef_df %>%
  mutate(Significance = case_when(
    pval <= 0.001 ~ "***",
    pval <= 0.01  ~ "**",
    pval <= 0.05  ~ "*",
    pval <= 0.1   ~ ".",
    TRUE ~ ""
  ))

ef_df.its<-ef_df

rownames(ef_df.its)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#metagenome
#nmds analysis
library(vegan)
set.seed(999)
otu<-decostand(fungi_mgm_taxa1,method = "total")
nmds.mgm<-metaMDS(otu,distance = "bray")
nmds.mgm

env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:5,7:23)]<-log(env.sub[c(2:5,7:23)]+1)
#env.sub<-data.frame(scale(env.sub))

colnames(env.sub)<-c("MAT","MAP",
                     "Temp Seasonality","Precip Seasonality","Soil Moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","P",
                     "S","K","Ca","Mg",
                     "Al","Fe","Mn")

en.mgm<-envfit(nmds.mgm,env.sub,permutations = 999, na.rm = TRUE)
en.mgm
#plot(nmds.mgm)
#plot(en.mgm)

#extract scores and add color var
mds.data.scores.mgm = as.data.frame(scores(nmds.mgm$points))
rownames(mds.data.scores.mgm) == rownames(fungi_mgm_taxa0)
mds.data.scores.mgm<-cbind(mds.data.scores.mgm,metadata)

#extract envfit scores
mds.en_coord_cont.mgm = as.data.frame(scores(en.mgm, "vectors")) * (ordiArrowMul(en.mgm)*0.5)
mds.en_coord_cont.mgm$envfactor<-rownames(mds.en_coord_cont.mgm)

#Extract vectors (loadings and significance)
ef<-en.mgm
ef_df <- as.data.frame(ef$vectors$arrows * sqrt(ef$vectors$r))  # scaled arrows
ef_df$Dim1 <- ef$vectors$arrows[, 1]
ef_df$Dim2 <- ef$vectors$arrows[, 2]
ef_df$r2   <- ef$vectors$r
ef_df$pval <- ef$vectors$pvals

#Round values for neatness
ef_df <- ef_df %>% 
  dplyr::select(Dim1, Dim2, r2, pval) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

#add star
ef_df <- ef_df %>%
  mutate(Significance = case_when(
    pval <= 0.001 ~ "***",
    pval <= 0.01  ~ "**",
    pval <= 0.05  ~ "*",
    pval <= 0.1   ~ ".",
    TRUE ~ ""
  ))

ef_df.mgm<-ef_df

rownames(ef_df.mgm)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#TSCP
#nmds analysis
library(vegan)
set.seed(999)
otu<-decostand(fungi_tsp_taxa1,method = "total")
nmds.tsp<-metaMDS(otu,distance = "bray")
nmds.tsp

env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:5,7:23)]<-log(env.sub[c(2:5,7:23)]+1)
#env.sub<-data.frame(scale(env.sub))

colnames(env.sub)<-c("MAT","MAP",
                     "Temp Seasonality","Precip Seasonality","Soil Moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","P",
                     "S","K","Ca","Mg",
                     "Al","Fe","Mn")

en.tsp<-envfit(nmds.tsp,env.sub,permutations = 999, na.rm = TRUE)
en.tsp
#plot(nmds.tsp)
#plot(en.tsp)

#extract scores and add color var
mds.data.scores.tsp = as.data.frame(scores(nmds.tsp$points))
rownames(mds.data.scores.tsp) == rownames(fungi_tsp_taxa0)
mds.data.scores.tsp<-cbind(mds.data.scores.tsp,metadata)

#extract envfit scores
mds.en_coord_cont.tsp = as.data.frame(scores(en.tsp, "vectors")) * (ordiArrowMul(en.tsp)*0.5)
mds.en_coord_cont.tsp$envfactor<-rownames(mds.en_coord_cont.tsp)

#Extract vectors (loadings and significance)
ef<-en.tsp
ef_df <- as.data.frame(ef$vectors$arrows * sqrt(ef$vectors$r))  # scaled arrows
ef_df$Dim1 <- ef$vectors$arrows[, 1]
ef_df$Dim2 <- ef$vectors$arrows[, 2]
ef_df$r2   <- ef$vectors$r
ef_df$pval <- ef$vectors$pvals

#Round values for neatness
ef_df <- ef_df %>% 
  dplyr::select(Dim1, Dim2, r2, pval) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

#add star
ef_df <- ef_df %>%
  mutate(Significance = case_when(
    pval <= 0.001 ~ "***",
    pval <= 0.01  ~ "**",
    pval <= 0.05  ~ "*",
    pval <= 0.1   ~ ".",
    TRUE ~ ""
  ))

ef_df.tsp<-ef_df

rownames(ef_df.tsp)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#combine envfit results
ef_df.its<-ef_df.its %>%
  mutate(Method = "Metabarcoding",
         Taxa = "Fungi",
         env = rownames(.))

ef_df.mgm<-ef_df.mgm %>%
  mutate(Method = "Metagenomic",
         Taxa = "Fungi",
         env = rownames(.))

ef_df.tsp<-ef_df.tsp %>%
  mutate(Method = "Metatranscriptomic",
         Taxa = "Fungi",
         env = rownames(.))

fungi_taxa_envfit<-rbind(ef_df.its,ef_df.mgm,ef_df.tsp)
#write.csv(fungi_taxa_envfit,file = "submission2/data/envfit/fungi_taxa_envfit.csv")

library(dplyr)
library(tidyverse)

load("submission2/data/envfit/taxa_envfit.Rdata")

fungi_taxa_envfit0 <- fungi_taxa_envfit %>%
  filter(
    env %in% c(
      "MAT", "MAP", "Temp.season", "Perc.season",
      "pH", "Extractable Ca", "Extractable Al",
      "Extractable P", "Extractable S"
    )
  )

fungi_taxa_envfit0 <- fungi_taxa_envfit0 %>%
  mutate(env=str_replace(env,"Extractable Ca","Ca")) %>%
  mutate(env=str_replace(env,"Extractable Al","Al")) %>%
  mutate(env=str_replace(env,"Extractable P","P")) %>%
  mutate(env=str_replace(env,"Extractable S","S"))

data <- fungi_taxa_envfit0

env_levels <- unique(data$env)
n_env <- length(env_levels)

data <- data %>%
  mutate(
    env = factor(env, levels = env_levels),
    angle = 2 * pi * (as.numeric(env) - 1) / n_env
  )

data <- data %>%
  mutate(
    x = r2 * sin(angle),
    y = r2 * cos(angle)
  )

df_polygon <- data %>%
  arrange(Method, angle) %>%
  group_by(Method) %>%
  slice(c(1:n(), 1)) %>%
  ungroup()

max_value <- 1
radii <- seq(0.2, 1, by = 0.2)

ring_polygons <- lapply(radii, function(r){
  a <- seq(0, 2*pi, length.out = 200)
  data.frame(
    x = r * sin(a),
    y = r * cos(a),
    r = r
  )
}) |> bind_rows()

df_segments <- data %>%
  distinct(env, angle) %>%
  mutate(
    xend = sin(angle) * max_value,
    yend = cos(angle) * max_value
  )

label_df <- data %>%
  distinct(env, angle) %>%
  mutate(
    x = sin(angle) * 1.1,
    y = cos(angle) * 1.1
  )

axis_labels <- data.frame(x= radii,
                          y=0,
                          label = radii)

library(ggplot2)

outer_r <- max(ring_polygons$r, na.rm = TRUE)

p1 <- ggplot() +
  
  # grid rings
  geom_polygon(
    data = subset(ring_polygons, r < outer_r),
    aes(x = x, y = y, group = r),
    color = "grey70",
    fill = NA,
    linewidth = 0.4,
    linetype = "dashed"
  ) +
  
  # outer grid ring (black solid)
  geom_polygon(
    data = subset(ring_polygons, r == outer_r),
    aes(x = x, y = y, group = r),
    color = "black",
    fill = NA,
    linewidth = 0.4
  ) +
  
  # radial lines
  geom_segment(
    data = df_segments,
    aes(x = 0, y = 0, xend = xend, yend = yend),
    color = "grey75"
  ) +
  
  # method polygons
  geom_polygon(
    data = df_polygon,
    aes(x = x, y = y, group = Method, fill = Method),
    alpha = 0.35,
    linewidth = 1
  ) +
  
  geom_point(
    data = df_polygon,
    aes(x = x, y = y, colour = Method),
    size = 2.5,
    stroke = 0.4
  ) +
  
  # labels
  geom_text(
    data = label_df,
    aes(x = sin(angle)*(max_value+max_value*0.08),
        y = cos(angle)*(max_value+max_value*0.08),
        label = env),
    size = 5,hjust = 0.5,vjust = 0.5,
  ) +
  geom_text(data = axis_labels, 
            aes(x=x,y=y, label = label),
            color ="grey50", size =3, vjust = -0.5)+
  scale_fill_manual(values = my_method_col) +
  scale_colour_manual(values = my_method_col) +
  coord_equal() +
  theme_void() +
  ggtitle("Envfit (R²)-Fungal taxonomic composition") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 15),
    legend.title = element_text(size = 15),
    legend.text  = element_text(size = 15)
  )

p1

#bacteria####
df.sum<-data.frame(sum=colSums(bac_asv0_gtdb),
                   id=colnames(bac_asv0_gtdb))
df.sum<-df.sum[df.sum$sum>0,]
bac_asv1<-bac_asv0_gtdb[colnames(bac_asv0_gtdb) %in% df.sum$id]
bac_asv1_id<-bac_asv_id_gtdb[bac_asv_id_gtdb$ID %in% colnames(bac_asv1),]
sum(bac_asv1_id$ID == colnames(bac_asv1))

df.sum<-data.frame(sum=colSums(bact_mgm_taxa0),
                   id=colnames(bact_mgm_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
bact_mgm_taxa1<-bact_mgm_taxa0[colnames(bact_mgm_taxa0) %in% df.sum$id]
bact_mgm_taxa1_id<-bact_mgm_taxa_id[bact_mgm_taxa_id$ID %in% colnames(bact_mgm_taxa1),]
sum(bact_mgm_taxa1_id$ID == colnames(bact_mgm_taxa1))

df.sum<-data.frame(sum=colSums(bact_tsp_taxa0),
                   id=colnames(bact_tsp_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
bact_tsp_taxa1<-bact_tsp_taxa0[colnames(bact_tsp_taxa0) %in% df.sum$id]
bact_tsp_taxa1_id<-bact_tsp_taxa_id[bact_tsp_taxa_id$ID %in% colnames(bact_tsp_taxa1),]
sum(bact_tsp_taxa1_id$ID == colnames(bact_tsp_taxa1))

#metabarcoding
#nmds analysis
library(vegan)
set.seed(999)
otu<-decostand(bac_asv1,method = "total")
nmds.16s<-metaMDS(otu,distance = "bray")
nmds.16s

env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:5,7:23)]<-log(env.sub[c(2:5,7:23)]+1)

#env.sub<-data.frame(scale(env.sub))
colnames(env.sub)<-c("MAT","MAP",
                     "Temp Seasonality","Precip Seasonality","Soil Moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","P",
                     "S","K","Ca","Mg",
                     "Al","Fe","Mn")

en.16s<-envfit(nmds.16s,env.sub,permutations = 999, na.rm = TRUE)
en.16s
#plot(nmds.16s)
#plot(en.16s)

#extract scores and add color var
mds.data.scores.16s = as.data.frame(scores(nmds.16s$points))
rownames(mds.data.scores.16s) == rownames(bac_asv0)
mds.data.scores.16s<-cbind(mds.data.scores.16s,metadata)

#extract envfit scores
mds.en_coord_cont.16s = as.data.frame(scores(en.16s, "vectors")) * ordiArrowMul(en.16s)
mds.en_coord_cont.16s$envfactor<-rownames(mds.en_coord_cont.16s)

#Extract vectors (loadings and significance)
ef<-en.16s
ef_df <- as.data.frame(ef$vectors$arrows * sqrt(ef$vectors$r))  # scaled arrows
ef_df$Dim1 <- ef$vectors$arrows[, 1]
ef_df$Dim2 <- ef$vectors$arrows[, 2]
ef_df$r2   <- ef$vectors$r
ef_df$pval <- ef$vectors$pvals

#Round values for neatness
ef_df <- ef_df %>% 
  dplyr::select(Dim1, Dim2, r2, pval) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

#add star
ef_df <- ef_df %>%
  mutate(Significance = case_when(
    pval <= 0.001 ~ "***",
    pval <= 0.01  ~ "**",
    pval <= 0.05  ~ "*",
    pval <= 0.1   ~ ".",
    TRUE ~ ""
  ))

ef_df.16s<-ef_df

rownames(ef_df.16s)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#metagenome
#nmds analysis
library(vegan)
set.seed(999)
otu<-decostand(bact_mgm_taxa1,method = "total")
nmds.mgm<-metaMDS(otu,distance = "bray")
nmds.mgm

env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:5,7:23)]<-log(env.sub[c(2:5,7:23)]+1)
#env.sub<-data.frame(scale(env.sub))

colnames(env.sub)<-c("MAT","MAP",
                     "Temp Seasonality","Precip Seasonality","Soil Moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","P",
                     "S","K","Ca","Mg",
                     "Al","Fe","Mn")

en.mgm<-envfit(nmds.mgm,env.sub,permutations = 999, na.rm = TRUE)
en.mgm
#plot(nmds.mgm)
#plot(en.mgm)

#extract scores and add color var
mds.data.scores.mgm = as.data.frame(scores(nmds.mgm$points))
rownames(mds.data.scores.mgm) == rownames(bact_mgm_taxa0)
mds.data.scores.mgm<-cbind(mds.data.scores.mgm,metadata)

#extract envfit scores
mds.en_coord_cont.mgm = as.data.frame(scores(en.mgm, "vectors")) * (ordiArrowMul(en.mgm)*0.5)
mds.en_coord_cont.mgm$envfactor<-rownames(mds.en_coord_cont.mgm)

#Extract vectors (loadings and significance)
ef<-en.mgm
ef_df <- as.data.frame(ef$vectors$arrows * sqrt(ef$vectors$r))  # scaled arrows
ef_df$Dim1 <- ef$vectors$arrows[, 1]
ef_df$Dim2 <- ef$vectors$arrows[, 2]
ef_df$r2   <- ef$vectors$r
ef_df$pval <- ef$vectors$pvals

#Round values for neatness
ef_df <- ef_df %>% 
  dplyr::select(Dim1, Dim2, r2, pval) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

#add star
ef_df <- ef_df %>%
  mutate(Significance = case_when(
    pval <= 0.001 ~ "***",
    pval <= 0.01  ~ "**",
    pval <= 0.05  ~ "*",
    pval <= 0.1   ~ ".",
    TRUE ~ ""
  ))

ef_df.mgm<-ef_df

rownames(ef_df.mgm)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#TSCP
#nmds analysis
library(vegan)
set.seed(999)
otu<-decostand(bact_tsp_taxa1,method = "total")
nmds.tsp<-metaMDS(otu,distance = "bray")
nmds.tsp

env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:5,7:23)]<-log(env.sub[c(2:5,7:23)]+1)
#env.sub<-data.frame(scale(env.sub))

colnames(env.sub)<-c("MAT","MAP",
                     "Temp Seasonality","Precip Seasonality","Soil Moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","P",
                     "S","K","Ca","Mg",
                     "Al","Fe","Mn")

en.tsp<-envfit(nmds.tsp,env.sub,permutations = 999, na.rm = TRUE)
en.tsp
#plot(nmds.tsp)
#plot(en.tsp)

#extract scores and add color var
mds.data.scores.tsp = as.data.frame(scores(nmds.tsp$points))
rownames(mds.data.scores.tsp) == rownames(fungi_tsp_taxa0)
mds.data.scores.tsp<-cbind(mds.data.scores.tsp,metadata)
mds.data.scores.tsp<-mds.data.scores.tsp[mds.data.scores.tsp$MDS1 < 2,]

#extract envfit scores
mds.en_coord_cont.tsp = as.data.frame(scores(en.tsp, "vectors")) * (ordiArrowMul(en.tsp)*0.08)
mds.en_coord_cont.tsp$envfactor<-rownames(mds.en_coord_cont.tsp)
mds.en_coord_cont.tsp<-mds.en_coord_cont.tsp[mds.en_coord_cont.tsp$NMDS1 < 2,]

#Extract vectors (loadings and significance)
ef<-en.tsp
ef_df <- as.data.frame(ef$vectors$arrows * sqrt(ef$vectors$r))  # scaled arrows
ef_df$Dim1 <- ef$vectors$arrows[, 1]
ef_df$Dim2 <- ef$vectors$arrows[, 2]
ef_df$r2   <- ef$vectors$r
ef_df$pval <- ef$vectors$pvals

#Round values for neatness
ef_df <- ef_df %>% 
  dplyr::select(Dim1, Dim2, r2, pval) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

#add star
ef_df <- ef_df %>%
  mutate(Significance = case_when(
    pval <= 0.001 ~ "***",
    pval <= 0.01  ~ "**",
    pval <= 0.05  ~ "*",
    pval <= 0.1   ~ ".",
    TRUE ~ ""
  ))

ef_df.tsp<-ef_df

rownames(ef_df.tsp)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#combine envfit results
ef_df.16s<-ef_df.16s %>%
  mutate(Method = "Metabarcoding",
         Taxa = "Bacteria",
         env = rownames(.))

ef_df.mgm<-ef_df.mgm %>%
  mutate(Method = "Metagenomic",
         Taxa = "Bacteria",
         env = rownames(.))

ef_df.tsp<-ef_df.tsp %>%
  mutate(Method = "Metatranscriptomic",
         Taxa = "Bacteria",
         env = rownames(.))

bact_taxa_envfit<-rbind(ef_df.16s,ef_df.mgm,ef_df.tsp)
#write.csv(bact_taxa_envfit,file = "submission2/data/envfit/bact_taxa_envfit.csv")

bact_taxa_envfit0 <- bact_taxa_envfit %>%
  filter(
    env %in% c(
      "MAT", "MAP", "Temp.season", "Perc.season",
      "pH", "Extractable Ca", "Extractable Al",
      "Extractable P", "Extractable S"
    )
  )

bact_taxa_envfit0 <- bact_taxa_envfit0 %>%
  mutate(env=str_replace(env,"Extractable Ca","Ca")) %>%
  mutate(env=str_replace(env,"Extractable Al","Al")) %>%
  mutate(env=str_replace(env,"Extractable P","P")) %>%
  mutate(env=str_replace(env,"Extractable S","S"))

data <- bact_taxa_envfit0

env_levels <- unique(data$env)
n_env <- length(env_levels)

data <- data %>%
  mutate(
    env = factor(env, levels = env_levels),
    angle = 2 * pi * (as.numeric(env) - 1) / n_env
  )

data <- data %>%
  mutate(
    x = r2 * sin(angle),
    y = r2 * cos(angle)
  )

df_polygon <- data %>%
  arrange(Method, angle) %>%
  group_by(Method) %>%
  slice(c(1:n(), 1)) %>%
  ungroup()

max_value <- 1
radii <- seq(0.2, 1, by = 0.2)

ring_polygons <- lapply(radii, function(r){
  a <- seq(0, 2*pi, length.out = 200)
  data.frame(
    x = r * sin(a),
    y = r * cos(a),
    r = r
  )
}) |> bind_rows()

df_segments <- data %>%
  distinct(env, angle) %>%
  mutate(
    xend = sin(angle) * max_value,
    yend = cos(angle) * max_value
  )

label_df <- data %>%
  distinct(env, angle) %>%
  mutate(
    x = sin(angle) * 1.1,
    y = cos(angle) * 1.1
  )

axis_labels <- data.frame(x= radii,
                          y=0,
                          label = radii)

library(ggplot2)

outer_r <- max(ring_polygons$r, na.rm = TRUE)

p2 <- ggplot() +
  
  # grid rings
  geom_polygon(
    data = subset(ring_polygons, r < outer_r),
    aes(x = x, y = y, group = r),
    color = "grey70",
    fill = NA,
    linewidth = 0.4,
    linetype = "dashed"
  ) +
  
  # outer grid ring (black solid)
  geom_polygon(
    data = subset(ring_polygons, r == outer_r),
    aes(x = x, y = y, group = r),
    color = "black",
    fill = NA,
    linewidth = 0.4
  ) +
  
  # radial lines
  geom_segment(
    data = df_segments,
    aes(x = 0, y = 0, xend = xend, yend = yend),
    color = "grey75"
  ) +
  
  # method polygons
  geom_polygon(
    data = df_polygon,
    aes(x = x, y = y, group = Method, fill = Method),
    alpha = 0.35,
    linewidth = 1
  ) +
  
  geom_point(
    data = df_polygon,
    aes(x = x, y = y, colour = Method),
    size = 2.5,
    stroke = 0.4
  ) +
  
  # labels
  geom_text(
    data = label_df,
    aes(x = sin(angle)*(max_value+max_value*0.08),
        y = cos(angle)*(max_value+max_value*0.08),
        label = env),
    size = 5,hjust = 0.5,vjust = 0.5,
  ) +
  geom_text(data = axis_labels, 
            aes(x=x,y=y, label = label),
            color ="grey50", size =3, vjust = -0.5)+
  scale_fill_manual(values = my_method_col) +
  scale_colour_manual(values = my_method_col) +
  coord_equal() +
  theme_void() +
  ggtitle("Envfit (R²)-Bacterial taxonomic composition") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 15),
    legend.title = element_text(size = 15),
    legend.text  = element_text(size = 15)
  )

p2

