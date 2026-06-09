
library(tidyverse)
#####Fig.S1#####
#####ENV density####

#density
env.cor<-metadata[,c("lat","log","alt",
                     "MAT","MAP","Temp.season","Perc.season","water_content","pH","EC",
                     "TC","TN","TP","C_N","C_P","N_P",
                     "NH4","NO3","AP","AS","AK","Ca","Mg","Al","Fe","Mn")]

colnames(env.cor)<-c("Latitude","Longitude","Altitude",
                     "MAT","MAP","Temp. Seasonality","Precip. Seasonality",
                     "Soil Moisture","pH","Electrical Conductivity","TC","TN","TP","C_N",
                     "C_P","N_P","Ammonium","Nitrate",
                     "Extractable P","Extractable S","Extractable K",
                     "Extractable Ca","Extractable Mg","Extractable Al",
                     "Extractable Fe","Extractable Mn")

env_cor0<-gather(env.cor,"Env","Value")

env_cor0$Env<-factor(env_cor0$Env,levels = c("Latitude","Longitude","Altitude",
                                             "MAT","MAP","Temp. Seasonality","Precip. Seasonality",
                                             "Soil Moisture","pH","Electrical Conductivity","TC","TN","TP","C_N",
                                             "C_P","N_P","Ammonium","Nitrate",
                                             "Extractable P","Extractable S","Extractable K",
                                             "Extractable Ca","Extractable Mg","Extractable Al",
                                             "Extractable Fe","Extractable Mn"))

library(ggpubr)
p1<-ggdensity(env_cor0,x="Value",fill = "#00AFBB")+
  facet_wrap(~Env,scales = "free")+
  labs(y="Density",x="Environmental factors")+
  theme(strip.text = element_text(size = 12),
        strip.background = element_rect(linetype = 0),
        axis.title = element_text(size = 15))
p1

####Env cor####
library(GGally)

env.cor<-metadata[,c("lat","log","alt",
                     "MAT","MAP","Temp.season","Perc.season","water_content","pH","EC",
                     "TC","TN","TP","C_N","C_P","N_P",
                     "NH4","NO3","AP","AS","AK","Ca","Mg","Al","Fe","Mn")]

colnames(env.cor)<-c("Latitude","Longitude","Altitude",
                     "MAT","MAP","Temp. Seasonality","Precip. Seasonality",
                     "Soil Moisture","pH","Electrical Conductivity","TC","TN","TP","C_N",
                     "C_P","N_P","Ammonium","Nitrate",
                     "Extractable P","Extractable S","Extractable K",
                     "Extractable Ca","Extractable Mg","Extractable Al",
                     "Extractable Fe","Extractable Mn")

library(dplyr)
library(tidyr)
library(ggplot2)
library(Hmisc)

x <- as.matrix(env.cor)

rc <- Hmisc::rcorr(x, type = "spearman")
R  <- rc$r
P  <- rc$P

df <- as.data.frame(as.table(R)) %>%
  rename(var1 = Var1, var2 = Var2, rho = Freq) %>%
  left_join(
    as.data.frame(as.table(P)) %>%
      rename(var1 = Var1, var2 = Var2, p = Freq),
    by = c("var1","var2")
  ) %>%
  # keep lower triangle only, drop diag
  mutate(var1 = factor(var1, levels = colnames(R)),
         var2 = factor(var2, levels = colnames(R))) %>%
  filter(as.integer(var1) > as.integer(var2))

df <- df %>%
  mutate(star = case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ""
  ))

p <- ggplot(df, aes(var2, var1, fill = rho)) +
  geom_tile() +
  geom_text(
    aes(label = sprintf("%.2f\n%s", rho, star)),
    size = 3,
    lineheight = 0.9
  ) +
  scale_fill_gradient2(
    low = "#7F3C8D", mid = "white", high = "#11A579",
    limits = c(-1, 1),
    name = "rho"
  ) +
  coord_equal() +
  theme_classic() +
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.line  = element_blank(),
    panel.border = element_blank(),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 13),
    legend.position = "top",
    axis.text.y = element_text(size = 13),
    axis.text.x = element_text(angle = 90, size = 13,
                               vjust = 0.5, hjust = 1)
  )

p

#Env by forest_type####
library(ggplot2)

p1<-ggplot(data=metadata,aes(x=Forest_type,y=MAT,color = Forest_type))+
  stat_boxplot(geom = "errorbar")+
  geom_boxplot()+
  geom_jitter(aes(color=Forest_type),alpha=0.8)+
  scale_colour_manual(values = my_col2,name = "Forest type")+
  theme_bw()+
  labs(y="MAT (℃)",x="Forest type")+
  theme(#axis.text.x = element_text(size = 12,angle = 15,hjust = 1,color = "black"),
    axis.text.x.bottom = element_blank(),
    axis.text.y = element_text(size = 15,color = "black"),
    axis.title = element_text(size = 15,color = "black"),
    axis.title.x = element_blank(),
    legend.text = element_text(size = 15,color = "black"),
    legend.title = element_text(size = 15,color = "black"),
    legend.position = "none")
p1

p1.1<-ggplot(data=metadata,aes(x=Forest_type,y=Temp.season,color = Forest_type))+
  stat_boxplot(geom = "errorbar")+
  geom_boxplot()+
  geom_jitter(aes(color=Forest_type),alpha=0.8)+
  scale_colour_manual(values = my_col2,name = "Forest type")+
  theme_bw()+
  labs(y="Temperature seasonality",x="Forest type")+
  theme(#axis.text.x = element_text(size = 12,angle = 15,hjust = 1,color = "black"),
    axis.text.x.bottom = element_blank(),
    axis.text.y = element_text(size = 15,color = "black"),
    axis.title = element_text(size = 15,color = "black"),
    axis.title.x = element_blank(),
    legend.text = element_text(size = 15,color = "black"),
    legend.title = element_text(size = 15,color = "black"),
    legend.position = "none")
p1.1

p2<-ggplot(data=metadata,aes(x=Forest_type,y=MAP,color = Forest_type))+
  stat_boxplot(geom = "errorbar")+
  geom_boxplot()+
  geom_jitter(aes(color=Forest_type),alpha=0.8)+
  scale_colour_manual(values = my_col2,name = "Forest type")+
  theme_bw()+
  labs(y="MAP (mm)",x="Forest type")+
  theme(#axis.text.x = element_text(size = 12,angle = 15,hjust = 1,color = "black"),
    axis.text.x.bottom = element_blank(),
    axis.text.y = element_text(size = 15,color = "black"),
    axis.title = element_text(size = 15,color = "black"),
    axis.title.x = element_blank(),
    legend.text = element_text(size = 15,color = "black"),
    legend.title = element_text(size = 15,color = "black"),
    legend.position = "none")
p2

p2.1<-ggplot(data=metadata,aes(x=Forest_type,y=Perc.season,color = Forest_type))+
  stat_boxplot(geom = "errorbar")+
  geom_boxplot()+
  geom_jitter(aes(color=Forest_type),alpha=0.8)+
  scale_colour_manual(values = my_col2,name = "Forest type")+
  theme_bw()+
  labs(y="Precipitation seasonality",x="Forest type")+
  theme(axis.text.x = element_text(size = 12,angle = 15,hjust = 1,color = "black"),
    #axis.text.x.bottom = element_blank(),
    axis.text.y = element_text(size = 15,color = "black"),
    axis.title = element_text(size = 15,color = "black"),
    #axis.title.x = element_blank(),
    legend.text = element_text(size = 15,color = "black"),
    legend.title = element_text(size = 15,color = "black"),
    legend.position = "none")
p2.1

p3<-ggplot(data=metadata,aes(x=Forest_type,y=log(1+Al),color = Forest_type))+
  stat_boxplot(geom = "errorbar")+
  geom_boxplot()+
  geom_jitter(aes(color=Forest_type),alpha=0.8)+
  scale_colour_manual(values = my_col2,name = "Forest type")+
  theme_bw()+
  labs(y="Extractable Al (log[mg kg-1])",x="Forest type")+
  theme(axis.text.x = element_text(size = 12,angle = 15,hjust = 1,color = "black"),
        axis.text.x.bottom = element_blank(),
        axis.text.y = element_text(size = 15,color = "black"),
        axis.title = element_text(size = 15,color = "black"),
        axis.title.x = element_blank(),
        legend.text = element_text(size = 15,color = "black"),
        legend.title = element_text(size = 15,color = "black"),
        legend.position = "none")

p3

p4<-ggplot(data=metadata,aes(x=Forest_type,y=log(1+AP),color = Forest_type))+
  stat_boxplot(geom = "errorbar")+
  geom_boxplot()+
  geom_jitter(aes(color=Forest_type),alpha=0.8)+
  scale_colour_manual(values = my_col2,name = "Forest type")+
  theme_bw()+
  labs(y="Extractable P (log[mg kg-1])",x="Forest type")+
  theme(axis.text.x = element_text(size = 12,angle = 15,hjust = 1,color = "black"),
        #axis.text.x.bottom = element_blank(),
        axis.text.y = element_text(size = 15,color = "black"),
        axis.title = element_text(size = 15,color = "black"),
        #axis.title.x = element_blank(),
        legend.text = element_text(size = 15,color = "black"),
        legend.title = element_text(size = 15,color = "black"),
        legend.position = "none")
p4

p5<-ggplot(data=metadata,aes(x=Forest_type,y=pH,color = Forest_type))+
  stat_boxplot(geom = "errorbar")+
  geom_boxplot()+
  geom_jitter(aes(color=Forest_type),alpha=0.8)+
  scale_colour_manual(values = my_col2,name = "Forest type")+
  theme_bw()+
  labs(y="pH",x="Forest type")+
  theme(axis.text.x = element_text(size = 12,angle = 15,hjust = 1,color = "black"),
        axis.text.x.bottom = element_blank(),
        axis.text.y = element_text(size = 15,color = "black"),
        axis.title = element_text(size = 15,color = "black"),
        axis.title.x = element_blank(),
        legend.text = element_text(size = 15,color = "black"),
        legend.title = element_text(size = 15,color = "black"),
        legend.position = "none")

p5

p6<-ggplot(data=metadata,aes(x=Forest_type,y=log(1+Ca),color = Forest_type))+
  stat_boxplot(geom = "errorbar")+
  geom_boxplot()+
  geom_jitter(aes(color=Forest_type),alpha=0.8)+
  scale_colour_manual(values = my_col2,name = "Forest type")+
  theme_bw()+
  labs(y="Extactable Ca (log[mg kg-1])",x="Forest type")+
  theme(axis.text.x = element_text(size = 12,angle = 15,hjust = 1,color = "black"),
        axis.text.x.bottom = element_blank(),
        axis.text.y = element_text(size = 15,color = "black"),
        axis.title = element_text(size = 15,color = "black"),
        axis.title.x = element_blank(),
        legend.text = element_text(size = 15,color = "black"),
        legend.title = element_text(size = 15,color = "black"),
        legend.position = "none")
p6

library(patchwork)

(p1 / p1.1 / p2 / p2.1) | (p5 / p6 / p3 / p4 )

#Fig.S2####
library(readxl)
metagene_taxa<-read_excel("data/metagenome/taxonomy/taxa_table_s_abundance.xlsx",sheet = "Sheet6")
str(metagene_taxa)
metagene_taxa<-tibble::column_to_rownames(metagene_taxa,var = "Taxon")
metagene_taxa<-data.frame(t(metagene_taxa))
metagene_taxa<-metagene_taxa[order(rownames(metagene_taxa)),]

euk_tsp_taxa<-read_excel("data/euk_transcriptome/taxonomy/taxa_table_s_abundance.xlsx",sheet = "Sheet6")
euk_tsp_taxa<-tibble::column_to_rownames(euk_tsp_taxa,var = "Taxon")
euk_tsp_taxa<-data.frame(t(euk_tsp_taxa))
euk_tsp_taxa<-euk_tsp_taxa[order(rownames(euk_tsp_taxa)),]

prok_tsp_taxa<-read_excel("data/prok_transcriptome/taxonomy/taxa_table_s_abundance.xlsx",sheet = "Sheet6")
prok_tsp_taxa<-tibble::column_to_rownames(prok_tsp_taxa,var = "Taxon")
prok_tsp_taxa<-data.frame(t(prok_tsp_taxa))
prok_tsp_taxa<-prok_tsp_taxa[order(rownames(prok_tsp_taxa)),]

rownames(metagene_taxa) == rownames(euk_tsp_taxa)
rownames(metagene_taxa) == rownames(prok_tsp_taxa)
rownames(metagene_taxa) == rownames(metadata)

#Combine
metagene_taxa$sample_name<-rownames(metagene_taxa)
metagene_taxa$method<-"Metagenomic"
metagene_taxa$Site<-metadata$Site

prok_tsp_taxa$sample_name<-rownames(prok_tsp_taxa)
prok_tsp_taxa$method<-"Metatranscriptomic"
prok_tsp_taxa$Site<-metadata$Site

euk_tsp_taxa$sample_name<-rownames(euk_tsp_taxa)
euk_tsp_taxa$method<-"Euk metatranscriptomic"
euk_tsp_taxa$Site<-metadata$Site

colnames(prok_tsp_taxa) == colnames(metagene_taxa)
colnames(euk_tsp_taxa) == colnames(metagene_taxa)

euk_reads<-rbind(metagene_taxa,prok_tsp_taxa,euk_tsp_taxa)
euk_reads$method<-factor(euk_reads$method,levels = c("Metagenomic",
                                                     "Metatranscriptomic",
                                                     "Euk metatranscriptomic"))

str(euk_reads)

#
library(ggplot2)
library(gghalves)
library(ggbeeswarm)
library(ggbreak)
library(cols4all)
library(ggpubr)
#c4a_gui()

my_col4<-c("Metagenomic" = "#A4455D",
           "Euk metatranscriptomic" = "#6FA44E",
           "Metatranscriptomic" = "#B9B23A")

p1<-ggplot(data=euk_reads,aes(x=Site,y=Fungi_perc*100,color=method,fill = method))+
  stat_boxplot(geom = "errorbar")+
  geom_boxplot(outliers = FALSE)+
  scale_fill_manual(values = my_col4,name = "Method")+
  scale_color_manual(values = my_col4,name = "Method")+
  scale_y_break(c(2,3),scales = 1)+
  theme_bw()+
  labs(y="Fungal reads (%)")+
  theme(axis.text.x = element_text(size = 12,angle = 45,hjust = 1,color = "black"),
        axis.text.y = element_text(size = 15,color = "black"),
        axis.title = element_text(size = 15,color = "black"),
        legend.text = element_text(size = 15,color = "black"),
        legend.title = element_text(size = 15,color = "black"),
        legend.position = "none")

p1

library(FSA)       
library(dunn.test) 

kruskal.test(Fungi_perc ~ method, data = euk_reads)

library(dunn.test)
dunn.test(
  x = euk_reads$Fungi_perc,
  g = euk_reads$method,
  method = "bh",   # Benjamini-Hochberg FDR correction
  alpha = 0.05,
  altp = TRUE
)

my_comp <- list(
  c("Metagenomic", "Metatranscriptomic"),
  c("Metatranscriptomic", "Euk metatranscriptomic")
)

p4<-ggplot(data=euk_reads,aes(x=method,y=Fungi_perc*100,color = method))+
  stat_boxplot(geom = "errorbar")+
  geom_boxplot()+
  geom_jitter(aes(color=method),alpha=0.8)+
  scale_y_continuous(limits = c(0,35))+
  scale_y_break(c(2,3),scales = 1)+
  scale_colour_manual(values = my_col4,name = "Method")+
  stat_compare_means(
    comparisons = my_comp,
    method = "wilcox.test",
    label = "p.signif",      # shows ***, **, *
    tip.length = 0.01,
    size = 5
  ) +
  theme_bw()+
  labs(y="Fungal reads (%)",x="Method")+
  theme(axis.text.x = element_text(size = 15,angle = 15,hjust = 1,color = "black"),
        #axis.text.x.bottom = element_blank(),
        axis.text.y = element_text(size = 15,color = "black"),
        axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank(),
        axis.title = element_text(size = 15,color = "black"),
        legend.text = element_text(size = 15,color = "black"),
        legend.title = element_text(size = 15,color = "black"),
        legend.position = "none")
p4

#Reads~Env####
library(dplyr)

metadata_reads <- metadata %>%
  left_join(
    metagene_taxa %>%
      select(sample_name,
             fungi_perc_mgm  = Fungi_perc,
             fungi_reads_mgm = Fungi),
    by = "sample_name"
  ) %>%
  left_join(
    prok_tsp_taxa %>%
      select(sample_name,
             fungi_perc_prok  = Fungi_perc,
             fungi_reads_prok = Fungi),
    by = "sample_name"
  ) %>%
  left_join(
    euk_tsp_taxa %>%
      select(sample_name,
             fungi_perc_euk  = Fungi_perc,
             fungi_reads_euk = Fungi),
    by = "sample_name"
  )

env.cor<-metadata_reads[,c("Site","Forest_type","lat","log","alt",
                           "MAT","MAP","Temp.season","Perc.season",
                           "water_content","pH","EC","TC","TN","TP",
                           "C_N","C_P","N_P","NH4","NO3","AP","AS",
                           "AK","Ca","Mg","Al","Fe","Mn",
                           "fungi_perc_mgm","fungi_reads_mgm",
                           "fungi_perc_prok","fungi_reads_prok",
                           "fungi_perc_euk","fungi_reads_euk")]

colnames(env.cor)<-c("Site","Forest type","Latitude","Longitude","Altitude",
                     "MAT","MAP","Temp. seasonality","Precip. seasonality",
                     "Soil moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","Extractable P",
                     "Extractable S","Extractable K","Extractable Ca","Extractable Mg",
                     "Extractable Al","Extractable Fe","Extractable Mn",
                     "metaG Reads Percent","metaG Reads Count",
                     "metaT Reads Percent","metaT Reads Count",
                     "eukmetaT Reads Percent","eukmetaT Reads Count")

t4<-env.cor[,c("MAT","MAP","Temp. seasonality","Precip. seasonality",
               "Soil moisture",
               "pH","EC","TC","TN","TP","C_N","C_P","N_P",
               "Ammonium","Nitrate","Extractable P",
               "Extractable S","Extractable K","Extractable Ca","Extractable Mg",
               "Extractable Al","Extractable Fe","Extractable Mn",
               "metaG Reads Percent",
               "metaT Reads Percent",
               "eukmetaT Reads Percent")]

library(Hmisc)
library(reshape2)
library(tidyverse)

df.cor<-rcorr(as.matrix(t4),type = c("spearman"))
df_r<-df.cor$r
df_p<-df.cor$P
df_r<-as.data.frame(df_r[1:23,24:26])
df_p<-as.data.frame(df_p[1:23,24:26])

df_r$env<-rownames(df_r)
df_R<-melt(df_r,id="env",value.name = "r.value")
df_p$env<-rownames(df_p)
df_P<-melt(df_p,id="env",value.name = "p.value")
df_cor<-df_R %>% left_join(df_P)

cor_data<-df_cor %>% mutate(sig=insight::format_p(p.value,stars_only=TRUE))%>%
  mutate(r.value=ifelse(env==variable,NA,r.value))%>%
  mutate(r_label=paste0(sprintf("%.3f",r.value),sig))%>%
  mutate(r_label2=ifelse(env==variable,NA,r_label)) %>%
  mutate(r.value2=sprintf("%.3f",r.value))

cor_data$env<-factor(cor_data$env,
                     levels = c("MAT","MAP","Temp. seasonality","Precip. seasonality",
                                "Soil moisture",
                                "pH","EC","TC","TN","TP","C_N",
                                "C_P","N_P","Ammonium","Nitrate",
                                "Extractable P","Extractable S","Extractable K",
                                "Extractable Ca","Extractable Mg","Extractable Al",
                                "Extractable Fe","Extractable Mn"))

p5<-ggplot(cor_data,aes(env,variable))+
  #热图
  geom_tile(aes(fill=r.value),color="grey90",width=0.9,height=0.9)+
  geom_text(aes(label = sig),color="white",size = 3.5,nudge_y = 0.2)+
  geom_text(aes(label = r.value2),color="white",size = 3.5)+
  theme_bw()+
  theme(panel.grid=element_blank(),
        axis.text.y=element_text(size=15,color="black"),
        axis.text.x=element_text(size=15,color="black",angle=45,hjust=1,vjust=1),
        legend.position = "none")+
  labs(x=NULL,y=NULL,fill="Correlation",size="Importance(%)")+
  scale_fill_gradientn(colours = c("#7F3C8D", "white","#11A579"),name = "Spearman's rho") +
  scale_size_continuous(range=c(2,7))
p5

#Fig.S3####
#Bacteria taxa####

library(ggrepel)
library(colorRamps)
library(RColorBrewer)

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

#nmds####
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
                     "Temp seasonality","Precip seasonality","Soil moisture",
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

bact.taxa<-ggplot(data = mds.data.scores.16s, aes(x = MDS1, y = MDS2)) + 
  geom_jitter(size=5,mapping = aes(color=Forest_type))+
  scale_colour_manual(values = my_col2,name="Forest type")+ 
  geom_segment(aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.03, "npc")),
               data = mds.en_coord_cont.16s, size =0.6, colour = "grey")+
  geom_text_repel(data = mds.en_coord_cont.16s, aes(x=NMDS1,y=NMDS2,label = envfactor),
                  colour="black",size=3)+
  annotate("text",x=1.35,y=-1.0, label="Stress = 0.1063",size=3)+
  xlab("NMDS1")+ylab("NMDS2")+
  ggtitle("Bacterial taxonomic composition-Metabarcoding")+
  theme_bw()+theme(axis.text.x = element_text(size = 15,color = "black"),
                   axis.title.x = element_text(size = 15,color = "black"),
                   axis.text.y = element_text(size = 15,color = "black",),
                   axis.title.y = element_text(size = 15,color = "black"),
                   panel.grid = element_blank(),
                   legend.title = element_text(size=15),
                   legend.text = element_text(size = 15))
bact.taxa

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

rownames(ef_df.16s)<-c("MAT","MAP","Temp.season","Perc.season","Soil moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#plot
p6<-ggplot(ef_df.16s,
           aes(y = reorder(rownames(ef_df.16s), r2),x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100))+
  labs(y = "Environmental variable", x = expression(R^2),
       title = "Envfit analysis-Metabarcoding")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15))
p6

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
                     "Temp seasonality","Precip seasonality","Soil moisture",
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

mgm.taxa<-ggplot(data = mds.data.scores.mgm, aes(x = MDS1, y = MDS2)) + 
  geom_jitter(size=5,mapping = aes(color=Forest_type))+
  scale_colour_manual(values = my_col2,name="Forest type")+ 
  geom_segment(aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.03, "npc")),
               data = mds.en_coord_cont.mgm, size =0.6, colour = "grey")+
  geom_text_repel(data = mds.en_coord_cont.mgm, aes(x=NMDS1,y=NMDS2,label = envfactor),
                  colour="black",size=3)+
  annotate("text",x=0.4,y=-0.5, label="Stress = 0.0949",size=3)+
  xlab("NMDS1")+ylab("NMDS2")+
  ggtitle("Bacterial Taxonomic Composition-Metagenomic")+
  theme_bw()+theme(axis.text.x = element_text(size = 15,color = "black"),
                   axis.title.x = element_text(size = 15,color = "black"),
                   axis.text.y = element_text(size = 15,color = "black",),
                   axis.title.y = element_text(size = 15,color = "black"),
                   panel.grid = element_blank(),
                   legend.title = element_text(size=15),
                   legend.text = element_text(size = 15))
mgm.taxa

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

rownames(ef_df.mgm)<-c("MAT","MAP","Temp.season","Perc.season","Soil moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#plot
p7<-ggplot(ef_df.mgm,
           aes(y = reorder(rownames(ef_df.mgm), r2),x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100))+
  labs(y = "Environmental variable", x = expression(R^2),
       title = "Envfit analysis-Metagenomic")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15))
p7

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
                     "Temp seasonality","Precip seasonality","Soil moisture",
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

tsp.taxa<-ggplot(data = mds.data.scores.tsp, aes(x = MDS1, y = MDS2)) + 
  geom_jitter(size=5,mapping = aes(color=Forest_type))+
  scale_colour_manual(values = my_col2,name="Forest type")+ 
  geom_segment(aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.03, "npc")),
               data = mds.en_coord_cont.tsp, size =0.6, colour = "grey")+
  geom_text_repel(data = mds.en_coord_cont.tsp, aes(x=NMDS1,y=NMDS2,label = envfactor),
                  colour="black",size=3)+
  annotate("text",x=0.05,y=-0.1, label="Stress = 0.1641",size=3)+
  xlab("NMDS1")+ylab("NMDS2")+
  ggtitle("Bacterial Taxonomic Composition-Metatranscriptomic")+
  theme_bw()+theme(axis.text.x = element_text(size = 15,color = "black"),
                   axis.title.x = element_text(size = 15,color = "black"),
                   axis.text.y = element_text(size = 15,color = "black",),
                   axis.title.y = element_text(size = 15,color = "black"),
                   panel.grid = element_blank(),
                   legend.title = element_text(size=15),
                   legend.text = element_text(size = 15))
tsp.taxa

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

rownames(ef_df.tsp)<-c("MAT","MAP","Temp.season","Perc.season","Soil moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")


#plot
p8<-ggplot(ef_df.tsp,
           aes(y = reorder(rownames(ef_df.tsp), r2),x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100))+
  labs(y = "Environmental variable", x = expression(R^2),
       title = "Envfit analysis-Metatranscriptomic")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15))
p8

#barplot####
####Metabarcoding
relabu<-decostand(bac_asv1,method = "total")
relabu<-data.frame(t(relabu))
relabu$sign<-bac_asv1_id$Phylum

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
relabu.mean.combine$Taxonomy[
  relabu.mean.combine$Taxonomy == "Candidatus.Rokubacteria"
] <- "Candidatus.Rokuibacteriota"

p4<-ggplot(relabu.mean.combine, aes( x = Site,y=100 * Abundance,fill = Taxonomy))+#geom_col和geom_bar这两条命令都可以绘制堆叠柱形图
  geom_col(position = 'stack',width = 0.8)+
  facet_wrap(~Method)+
  #geom_bar(position = "stack", stat = "identity", width = 0.6) 
  scale_y_continuous(expand = c(0,0))+# 调整y轴属性，使柱子与X轴坐标接触
  labs(x=NULL,y="Relative Abundance(%)",#设置X轴和Y轴的名称以及添加标题
       fill="Taxonomy")+
  guides(fill=guide_legend(keywidth = 1, keyheight = 1))+
  #coord_flip()+
  theme(#axis.text.y = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_blank())+
  scale_fill_manual(values = my_col3)+
  theme(axis.text.x = element_text(color = "black",size = 15,angle = 90,hjust = 1,vjust = 0.5),
        axis.text.y = element_text(color = "black",size = 15),
        axis.title = element_text(color = "black",size = 15),
        strip.text.x = element_text(color = "black",size = 15),
        legend.text = element_text(color="black",size = 12),
        legend.title = element_text(color = "black",size = 15))+
  guides(fill = guide_legend(ncol = 1))
p4

library(ggplot2)

ph_cols <- c(
  "#F03B20",  # strong acid (red)
  "#FED976",  # yellow
  "#EDF8B1",  # pale yellow-green
  "#7FCDBB",  # cyan-green
  "#2C7FB8"   # near neutral (blue)
)

p4.1 <- ggplot(relabu.mean.combine, aes(x = Site, y = 1, fill = pH)) +
  geom_tile() +
  scale_fill_gradientn(
    colours = ph_cols,
    limits = c(3.84, 7.97),
    name = "pH"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  #theme_classic(base_size = 12) +
  theme(
    axis.title.y = element_blank(),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x  = element_blank(),   # remove if you actually want Site labels
    axis.line    = element_blank(),
    panel.border = element_blank(),
    legend.position  = "right",
    legend.direction = "horizontal",
    legend.title = element_text(size = 15),
    legend.text  = element_text(size = 12)
  ) +
  labs(x = "Sites")

p4.1

library(patchwork)

p4.2<-p4.1+theme(legend.position = "none")
p4.2

layout <- c(
  area(1, 1, 14, 12),
  area(15, 1, 15, 4),
  area(15, 5, 15, 8),
  area(15, 9, 15, 12)
)

p4+theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())+
  p4.2+p4.2+p4.1+plot_layout(design = layout)

#phylum~pH####
#combine
relabu.mean.metaB1$Method <- "Metabarcoding"
relabu.mean.metaG1$Method <- "Metagenomic"
relabu.mean.metaT1$Method <- "Metatranscriptomic"

relabu.mean.combine1<-rbind(relabu.mean.metaB1,relabu.mean.metaG1,relabu.mean.metaT1)
relabu.mean.combine1<-relabu.mean.combine1[relabu.mean.combine1$Taxonomy != "Others",]
relabu.mean.combine1<-relabu.mean.combine1[relabu.mean.combine1$Taxonomy != "Unassigned",]
relabu.mean.combine1$Taxonomy[
  relabu.mean.combine1$Taxonomy == "Candidatus.Rokubacteria"
] <- "Candidatus.Rokuibacteriota"

library(ggplot2)
library(ggpubr)

ggplot(data = relabu.mean.combine1,
       aes(x=pH,y=Abundance*100))+
  facet_wrap(~Taxonomy,scales="free_y")+
  #geom_star(aes(fill = Method,starshape = Forest_type),size=3,alpha=0.6)+
  #geom_point(aes(colour = Method),size=3,alpha=0.6)+
  #scale_starshape_manual(values = c(15,13,16,11,1),name="Forest Type")+
  #scale_fill_manual(values =c("#7F3C8D","#11A579"))+
  scale_colour_manual(values = my_method_col,name="Method")+
  geom_smooth(aes(colour = Method),method = "lm",se=FALSE)+
  theme_bw()+
  stat_cor(aes(colour = Method),method = "spearman")+
  scale_colour_manual(values = my_method_col,name="Method")+
  labs(x="pH",y="Relative abundance (%)")+
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 15),
        strip.text = element_text(size = 15),
        panel.grid = element_blank())

#Fig.S4####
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

#nmds####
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
                     "Temp seasonality","Precip seasonality","Soil moisture",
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

its.taxa<-ggplot(data = mds.data.scores.its, aes(x = MDS1, y = MDS2)) + 
  geom_jitter(size=5,mapping = aes(color=Forest_type))+
  scale_colour_manual(values = my_col2,name="Forest type")+ 
  geom_segment(aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.03, "npc")),
               data = mds.en_coord_cont.its, size =0.6, colour = "grey")+
  geom_text_repel(data = mds.en_coord_cont.its, aes(x=NMDS1,y=NMDS2,label = envfactor),
                  colour="black",size=3)+
  annotate("text",x=1,y=-1.25, label="Stress = 0.1995",size=3)+
  xlab("NMDS1")+ylab("NMDS2")+
  ggtitle("Fungal taxonomic composition-Metabarcoding")+
  theme_bw()+theme(axis.text.x = element_text(size = 15,color = "black"),
                   axis.title.x = element_text(size = 15,color = "black"),
                   axis.text.y = element_text(size = 15,color = "black",),
                   axis.title.y = element_text(size = 15,color = "black"),
                   panel.grid = element_blank(),
                   legend.title = element_text(size=15),
                   legend.text = element_text(size = 15),
                   legend.position = "none")
its.taxa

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

rownames(ef_df.its)<-c("MAT","MAP","Temp.season","Perc.season","Soil moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

library(RColorBrewer)
p6<-ggplot(ef_df.its,
           aes(y = reorder(rownames(ef_df.its), r2),x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100))+
  labs(y = "Environmental variable", x = expression(R^2),
       title = "Envfit analysis-Metabarcoding")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15),
        legend.position = "none")
p6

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
                     "Temp seasonality","Precip seasonality","Soil moisture",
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

mgm.taxa<-ggplot(data = mds.data.scores.mgm, aes(x = MDS1, y = MDS2)) + 
  geom_jitter(size=5,mapping = aes(color=Forest_type))+
  scale_colour_manual(values = my_col2,name="Forest type")+ 
  geom_segment(aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.03, "npc")),
               data = mds.en_coord_cont.mgm, size =0.6, colour = "grey")+
  geom_text_repel(data = mds.en_coord_cont.mgm, aes(x=NMDS1,y=NMDS2,label = envfactor),
                  colour="black",size=3)+
  annotate("text",x=-0.6,y=-0.5, label="Stress = 0.1483",size=3)+
  xlab("NMDS1")+ylab("NMDS2")+
  ggtitle("Fungal taxonomic composition-Metagenomic")+
  theme_bw()+theme(axis.text.x = element_text(size = 15,color = "black"),
                   axis.title.x = element_text(size = 15,color = "black"),
                   axis.text.y = element_text(size = 15,color = "black",),
                   axis.title.y = element_text(size = 15,color = "black"),
                   panel.grid = element_blank(),
                   legend.title = element_text(size=15),
                   legend.text = element_text(size = 15),
                   legend.position = "none")
mgm.taxa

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

rownames(ef_df.mgm)<-c("MAT","MAP","Temp.season","Perc.season","Soil moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#plot
p7<-ggplot(ef_df.mgm,
           aes(y = reorder(rownames(ef_df.mgm), r2),x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100))+
  labs(y = "Environmental variable", x = expression(R^2),
       title = "Envfit analysis-Metagenomic")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15),
        legend.position = "none")
p7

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
                     "Temp seasonality","Precip seasonality","Soil moisture",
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

tsp.taxa<-ggplot(data = mds.data.scores.tsp, aes(x = MDS1, y = MDS2)) + 
  geom_jitter(size=5,mapping = aes(color=Forest_type))+
  scale_colour_manual(values = my_col2,name="Forest type")+ 
  geom_segment(aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.03, "npc")),
               data = mds.en_coord_cont.tsp, size =0.6, colour = "grey")+
  geom_text_repel(data = mds.en_coord_cont.tsp, aes(x=NMDS1,y=NMDS2,label = envfactor),
                  colour="black",size=3)+
  annotate("text",x=1,y=-0.8, label="Stress = 0.1641",size=3)+
  xlab("NMDS1")+ylab("NMDS2")+
  ggtitle("Fungal taxonomic composition-Metatranscriptomic")+
  theme_bw()+theme(axis.text.x = element_text(size = 15,color = "black"),
                   axis.title.x = element_text(size = 15,color = "black"),
                   axis.text.y = element_text(size = 15,color = "black",),
                   axis.title.y = element_text(size = 15,color = "black"),
                   panel.grid = element_blank(),
                   legend.title = element_text(size=15),
                   legend.text = element_text(size = 15))
tsp.taxa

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

rownames(ef_df.tsp)<-c("MAT","MAP","Temp.season","Perc.season","Soil moisture",
                       "pH","EC","TC","TN","TP",
                       "C_N","C_P","N_P","Ammonium","Nitrate",
                       "Extractable P","Extractable S","Extractable K","Extractable Ca",
                       "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")


#plot
p8<-ggplot(ef_df.tsp,
           aes(y = reorder(rownames(ef_df.tsp), r2),x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100))+
  labs(y = "Environmental variable", x = expression(R^2),
       title = "Envfit analysis-Metatranscriptomic")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15))
p8


library(patchwork)

its.taxa1<-its.taxa+theme(legend.position = "none")
p6.1<-p6+theme(legend.position = "none")
mgm.taxa1<-mgm.taxa+theme(legend.position = "none")
p7.1<-p7+theme(legend.position = "none")

(its.taxa1 / p6.1) | (mgm.taxa1 / p7.1) | (tsp.taxa / p8)

#barplot####
library(tidyverse)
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

relabu.mean.combine.fungi<-rbind(relabu.mean.metaB.fungi,
                                 relabu.mean.metaG.fungi,
                                 relabu.mean.metaT.fungi)

p4<-ggplot(relabu.mean.combine.fungi,
           aes( x = Site,y=100 * Abundance,fill = Taxonomy))+#geom_col和geom_bar这两条命令都可以绘制堆叠柱形图
  geom_col(position = 'stack',width = 0.8)+
  facet_wrap(~Method)+
  #geom_bar(position = "stack", stat = "identity", width = 0.6) 
  scale_y_continuous(expand = c(0,0))+# 调整y轴属性，使柱子与X轴坐标接触
  labs(x=NULL,y="Relative Abundance(%)",#设置X轴和Y轴的名称以及添加标题
       fill="Taxonomy")+
  guides(fill=guide_legend(keywidth = 1, keyheight = 1))+
  #coord_flip()+
  theme(#axis.text.y = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_blank())+
  scale_fill_manual(values = my_col3)+
  theme(axis.text.x = element_text(color = "black",size = 15,angle = 90,hjust = 1,vjust = 0.5),
        axis.text.y = element_text(color = "black",size = 15),
        axis.title = element_text(color = "black",size = 15),
        strip.text.x = element_text(color = "black",size = 15),
        legend.text = element_text(color="black",size = 12),
        legend.title = element_text(color = "black",size = 15))+
  guides(fill = guide_legend(ncol = 1))
p4

#
mat_cols <- c("#2C7FB8", "#7FCDBB", "#EDF8B1", "#FED976", "#F03B20")  

p4.1 <- ggplot(relabu.mean.combine.fungi, aes(x = Site, y = 1, fill = MAT)) +
  geom_tile() +
  scale_fill_gradientn(
    colours = mat_cols,
    limits = c(-4.59, 22.24),
    name = "MAT"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  #theme_classic(base_size = 12) +
  theme(
    axis.title.y = element_blank(),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x  = element_blank(),   # remove if you actually want Site labels
    axis.line    = element_blank(),
    panel.border = element_blank(),
    legend.position  = "right",
    legend.direction = "horizontal",
    legend.title = element_text(size = 15),
    legend.text  = element_text(size = 12)
  ) +
  labs(x = "Sites")

p4.1

library(patchwork)

p4.2<-p4.1+theme(legend.position = "none")
p4.2

layout <- c(
  area(1, 1, 14, 12),
  area(15, 1, 15, 4),
  area(15, 5, 15, 8),
  area(15, 9, 15, 12)
)

p4+theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())+
  p4.2+p4.2+p4.1+plot_layout(design = layout)

#class~MAT####
#combine
relabu.mean.metaB1.fungi$Method <- "Metabarcoding"
relabu.mean.metaG1.fungi$Method <- "Metagenomic"
relabu.mean.metaT1.fungi$Method <- "Metatranscriptomic"

relabu.mean.combine1<-rbind(relabu.mean.metaB1.fungi,
                            relabu.mean.metaG1.fungi,
                            relabu.mean.metaT1.fungi)
relabu.mean.combine1<-relabu.mean.combine1[relabu.mean.combine1$Taxonomy != "Others",]
relabu.mean.combine1<-relabu.mean.combine1[relabu.mean.combine1$Taxonomy != "Unassigned",]

library(ggplot2)
library(ggpubr)

ggplot(data = relabu.mean.combine1,
       aes(x=MAT,y=Abundance*100))+
  facet_wrap(~Taxonomy,scales="free_y")+
  #geom_star(aes(fill = Method,starshape = Forest_type),size=3,alpha=0.6)+
  #geom_point(aes(colour = Method),size=3,alpha=0.6)+
  #scale_starshape_manual(values = c(15,13,16,11,1),name="Forest Type")+
  #scale_fill_manual(values =c("#7F3C8D","#11A579"))+
  scale_colour_manual(values = my_method_col,name="Method")+
  geom_smooth(aes(colour = Method),method = "lm",se=FALSE)+
  theme_bw()+
  stat_cor(aes(colour = Method),method = "spearman")+
  scale_colour_manual(values = my_method_col,name="Method")+
  labs(x="MAT",y="Relative abundance (%)")+
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 15),
        strip.text = element_text(size = 15),
        panel.grid = element_blank())

#Fig.S5####
fungi_tsp.prok_taxa<-data.frame(read_excel("data/prok_transcriptome/taxonomy/taxa_table_s_abundance.xlsx",
                                           sheet = "Fungi"))
rownames(fungi_tsp.prok_taxa)<-paste("OTU",seq(from=1,to=nrow(fungi_tsp.prok_taxa)),sep = "")

fungi_tsp.prok_taxa_id<-data.frame(ID=rownames(fungi_tsp.prok_taxa),
                                   Taxon=fungi_tsp.prok_taxa$Taxon)
fungi_tsp.prok_taxa_id<-separate(data = fungi_tsp.prok_taxa_id,
                                 col = Taxon,
                                 into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"),
                                 sep = ";")
fungi_tsp.prok_taxa_id<-fungi_tsp.prok_taxa_id %>% 
  mutate(Kingdom=str_replace(Kingdom,"k__Eukaryota","Fungi")) %>%
  mutate(Phylum=str_remove(Phylum,"p__")) %>%
  mutate(Class=str_remove(Class,"c__")) %>%
  mutate(Order=str_remove(Order,"o__")) %>%
  mutate(Family=str_remove(Family,"f__")) %>%
  mutate(Genus=str_remove(Genus,"g__")) %>%
  mutate(Species=str_remove(Genus,"s__"))

fungal_traits<-read_excel("data/FungalTraits 1.2_ver_16Dec_2020.xlsx",sheet = "V.1.2")
fungal_traits0<-data.frame(Genus=fungal_traits$GENUS,
                           primary_lifestyle=fungal_traits$primary_lifestyle,
                           secondary_lifestyle=fungal_traits$Secondary_lifestyle)
fungal_traits0[is.na(fungal_traits0)]<-"Unassigned"

fungi_tsp.prok_taxa_id<-merge(fungi_tsp.prok_taxa_id,fungal_traits0,by="Genus",all.x = TRUE,all.y = FALSE)
fungi_tsp.prok_taxa_id[is.na(fungi_tsp.prok_taxa_id)]<-"Unassigned"
fungi_tsp.prok_taxa_id<-fungi_tsp.prok_taxa_id[!duplicated(fungi_tsp.prok_taxa_id$ID),]

fungi_tsp.prok_taxa_id$Guild<-"Others"
fungi_tsp.prok_taxa_id$Guild[fungi_tsp.prok_taxa_id$primary_lifestyle == "Unassigned"]<-"Unassigned"
fungi_tsp.prok_taxa_id$Guild[fungi_tsp.prok_taxa_id$primary_lifestyle == "arbuscular_mycorrhizal"]<-"Arbuscular_mycorrhizal"
fungi_tsp.prok_taxa_id$Guild[fungi_tsp.prok_taxa_id$primary_lifestyle == "ectomycorrhizal"]<-"Ectomycorrhizal"
fungi_tsp.prok_taxa_id$Guild[fungi_tsp.prok_taxa_id$primary_lifestyle == "plant_pathogen"]<-"Plant_pathogen"
fungi_tsp.prok_taxa_id$Guild[fungi_tsp.prok_taxa_id$primary_lifestyle == "soil_saprotroph"]<-"Saprotroph"
fungi_tsp.prok_taxa_id$Guild[fungi_tsp.prok_taxa_id$primary_lifestyle == "wood_saprotroph"]<-"Saprotroph"
fungi_tsp.prok_taxa_id$Guild[fungi_tsp.prok_taxa_id$primary_lifestyle == "unspecified_saprotroph"]<-"Saprotroph"
fungi_tsp.prok_taxa_id$Guild[fungi_tsp.prok_taxa_id$primary_lifestyle == "litter_saprotroph"]<-"Saprotroph"
fungi_tsp.prok_taxa_id$Guild[fungi_tsp.prok_taxa_id$primary_lifestyle == "dung_saprotroph"]<-"Saprotroph"

fungi_tsp.prok_taxa<-fungi_tsp.prok_taxa[-1]
fungi_tsp.prok_taxa<-data.frame(t(fungi_tsp.prok_taxa))

#filter by otu abundance
df.sum<-data.frame(sum=colSums(fungi_tsp.prok_taxa),
                   ID=colnames(fungi_tsp.prok_taxa))
df.sum<-df.sum[df.sum$sum >= 10,]

fungi_tsp.prok_taxa<-fungi_tsp.prok_taxa[,colnames(fungi_tsp.prok_taxa) %in% df.sum$ID]
fungi_tsp.prok_taxa_id<-fungi_tsp.prok_taxa_id[fungi_tsp.prok_taxa_id$ID %in% df.sum$ID,]

fungi_tsp.prok_taxa<-fungi_tsp.prok_taxa[order(rownames(fungi_tsp.prok_taxa)),
                                         order(colnames(fungi_tsp.prok_taxa))]
fungi_tsp.prok_taxa_id<-fungi_tsp.prok_taxa_id[order(fungi_tsp.prok_taxa_id$ID),]

rownames(fungi_tsp.prok_taxa) == metadata$sample_name
sum(colnames(fungi_tsp.prok_taxa) != fungi_tsp.prok_taxa_id$ID)
rm(fungal_traits,fungal_traits0,df.sum)

sort(rowSums(fungi_tsp.prok_taxa))
fungi_tsp.prok_taxa0<-data.frame(rrarefy(fungi_tsp.prok_taxa,sample = 26912))
sort(rowSums(fungi_tsp_taxa0))

#barplot###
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

df.sum<-data.frame(sum=colSums(fungi_tsp.prok_taxa0),
                   id=colnames(fungi_tsp.prok_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
fungi_tsp.prok_taxa1<-fungi_tsp.prok_taxa0[colnames(fungi_tsp.prok_taxa0) %in% df.sum$id]
fungi_tsp.prok_taxa1_id<-fungi_tsp.prok_taxa_id[fungi_tsp.prok_taxa_id$ID %in% colnames(fungi_tsp.prok_taxa1),]
sum(fungi_tsp.prok_taxa1_id$ID == colnames(fungi_tsp.prok_taxa1))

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
relabu.aggre1$Forest_type<-metadata$Forest_type
relabu.aggre1$sample_name<-rownames(relabu.aggre1)

relabu.aggre.tsp.euk<-relabu.aggre1

####prok transcriptome
relabu<-decostand(fungi_tsp.prok_taxa1,method = "total")
relabu<-data.frame(t(relabu))
relabu$sign<-fungi_tsp.prok_taxa1_id$Class
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:9,11:12,38)]
relabu.aggre2<-relabu.aggre0[,c(10,13:37,39:ncol(relabu.aggre0))]
relabu.aggre1$Others<-rowSums(relabu.aggre2)

relabu.aggre1<-relabu.aggre1[order(rownames(relabu.aggre1)),]
rownames(relabu.aggre1) == metadata$sample_name
relabu.aggre1$MAT<-metadata$MAT
relabu.aggre1$Site <- metadata$Site
relabu.aggre1$Forest_type<-metadata$Forest_type
relabu.aggre1$sample_name<-rownames(relabu.aggre1)

relabu.aggre.tsp.prok<-relabu.aggre1

#
str(relabu.aggre.tsp.euk)
str(relabu.aggre.tsp.prok)

library(tidyverse)

#correlation
library(tidyverse)
library(ggpubr)

fungal_classes <- c(
  "Agaricomycetes", "Eurotiomycetes", "Glomeromycetes",
  "Sordariomycetes", "Chytridiomycetes", "Dothideomycetes",
  "Mucoromycetes", "Leotiomycetes", "Mortierellomycetes",
  "Tremellomycetes", "Saccharomycetes", "Atractiellomycetes"
)

df_cor <- relabu.aggre.tsp.prok %>%
  select(sample_name, all_of(fungal_classes)) %>%
  pivot_longer(
    cols = all_of(fungal_classes),
    names_to = "Class",
    values_to = "rRNA_depleted"
  ) %>%
  left_join(
    relabu.aggre.tsp.euk %>%
      select(sample_name, all_of(fungal_classes)) %>%
      pivot_longer(
        cols = all_of(fungal_classes),
        names_to = "Class",
        values_to = "polyA_enriched"
      ),
    by = c("sample_name", "Class")
  )

library(ggplot2)
library(ggpubr)
library(dplyr)
library(forcats)

# Order Class by mean polyA_enriched abundance
df_cor <- df_cor %>%
  group_by(Class) %>%
  mutate(mean_polyA = mean(polyA_enriched*100, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(Class = fct_reorder(Class, mean_polyA, .desc = TRUE))

# Plot
ggplot(df_cor, aes(x = rRNA_depleted*100, y = polyA_enriched*100)) +
  geom_point(size = 3, alpha = 0.7,color="grey60") +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7, color="red") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",color="blue") +
  stat_cor(
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 3.5
  ) +
  facet_wrap(~ Class, scales = "free") +
  theme_bw(base_size = 15) +   # set default font size for axis/text
  labs(
    x = "Relative abundance in rRNA-depleted metatranscriptome (%)",
    y = "Relative abundance in polyA-enriched metatranscriptome (%)"
  ) +
  theme(
    axis.title = element_text(size = 15),
    axis.text  = element_text(size = 15),
    strip.text = element_text(size = 15),
    strip.background = element_rect(color = "grey90")
  )

#
cor_result <- df_cor %>%
  group_by(Class) %>%
  summarise(
    spearman_r = cor(rRNA_depleted, polyA_enriched, method = "spearman"),
    pearson_r = cor(rRNA_depleted, polyA_enriched, method = "pearson"),
    mean_rRNA = mean(rRNA_depleted, na.rm = TRUE),
    mean_polyA = mean(polyA_enriched, na.rm = TRUE),
    mean_log2_bias = mean(log2((polyA_enriched + 1e-6) / 
                                 (rRNA_depleted + 1e-6)), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(spearman_r))

cor_result

#Fig.S6####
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

####prok metatranscriptome
relabu<-fungi_tsp.prok_taxa1
relabu<-data.frame(t(relabu))
relabu$sign<-fungi_tsp.prok_taxa1_id$Class
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:9,11:12,38)]
relabu.aggre2<-relabu.aggre0[,c(10,13:37,39:ncol(relabu.aggre0))]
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

group_list <- factor(c(rep("its",180),rep("mgm", 180), rep("tsp", 180)))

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

#plot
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

####prok transcriptome
relabu<-decostand(fungi_tsp.prok_taxa1,method = "total")
relabu<-data.frame(t(relabu))
relabu$sign<-fungi_tsp.prok_taxa1_id$Class
#relabu$sign<-gsub("\\/","",relabu$sign)
#relabu$sign[relabu$sign == "_"]<-"Undefined"

relabu.aggre<-aggregate(relabu[1:180],by=list(relabu$sign),sum)
relabu.aggre<-tibble::column_to_rownames(relabu.aggre,var = "Group.1")

relabu.aggre0<-data.frame(t(relabu.aggre))

relabu.aggre0<-relabu.aggre0[,order(-colSums(relabu.aggre0))]

relabu.aggre1<-relabu.aggre0[,c(1:9,11:12,38)]
relabu.aggre2<-relabu.aggre0[,c(10,13:37,39:ncol(relabu.aggre0))]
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
  "#B15928",  # rust
  "#8DA0CB",  # soft blue
  "#FC8D62",  # salmon
  "#B2DF8A",  # light green
  "#CAB2D6"   # lavender
)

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


#Fig.S7####
#pcoa and envfit####
#fungi####

library(ggplot2)
library(ggpubr)
library(ggrepel)
library(tidyverse)

###############################   KO
#Metatgenome
#calculate distance matrix
#otu<-decostand(bact_tsp.ko,method = "total")
#otu<-bact_tsp.ko
otu<-fungi_mgm.ko
set.seed(315)
taxa.dist<-vegdist(data.frame(otu),method = 'bray')

#cmdscale function
taxa.pc<-cmdscale(taxa.dist,k=(nrow(otu)-1),eig = TRUE)
eig<-taxa.pc$eig
taxa.pc1<-(eig[1]*100/sum(eig))
taxa.pc2<-(eig[2]*100/sum(eig))

#subset environmental data table
#subset environmental data table
env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:4,7:23)]<-log(env.sub[c(2:4,7:23)]+1)

colnames(env.sub)<-c("MAT","MAP",
                     "Temp seasonality","Precip seasonality","Soil moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","P",
                     "S","K","Ca","Mg",
                     "Al","Fe","Mn")
#envfit analysis
ef<-envfit(taxa.pc,env.sub,permutations=999,na.rm=TRUE)
ef

#extract scores and add color var
pcoa.scores.taxa<-data.frame(taxa.pc$points)[1:35]
pcoa.scores.taxa$Site.Latitude<-metadata$Site
pcoa.scores.taxa$Forest_type<-metadata$Forest_type
m1<-max(abs(pcoa.scores.taxa$X1)); m2<-max(abs(pcoa.scores.taxa$X2))

#extract envfit result
#en_coord_cont.taxa<-as.data.frame(scores(ef,"vectors"))*ordiArrowMul(ef)
en_coord_cont.taxa<-as.data.frame(scores(ef,"vectors"))
en_coord_cont.taxa
en_coord_cont.taxa$envfactor<-rownames(en_coord_cont.taxa)

#
sig_vecs <- which(ef$vectors$pvals < 0.05)
en_coord_cont.taxa.sig <- as.data.frame(scores(ef, "vectors")[sig_vecs, ])
en_coord_cont.taxa.sig$envfactor <- rownames(en_coord_cont.taxa.sig)

pcoa.scores.ko.metaG.fungi<-pcoa.scores.taxa
en_coord_cont.ko.metaG.fungi<-en_coord_cont.taxa.sig
m1_metaG.ko.fungi<-m1
m2_metaG.ko.fungi<-m2
pc1_metaG.ko.fungi<-taxa.pc1
pc2_metaG.ko.fungi<-taxa.pc2

p3<-ggplot(data = pcoa.scores.ko.metaG.fungi, aes(x = X1, y = X2)) + 
  geom_jitter(size=5,mapping = aes(color=Forest_type))+
  scale_colour_manual(values= my_col2,name="Forest type")+
  geom_segment(aes(x = 0, y = 0, 
                   xend = Dim1*m1_metaG.ko.fungi,
                   yend = Dim2*m2_metaG.ko.fungi),
               arrow = arrow(length = unit(0.02, "npc")),
               data = en_coord_cont.ko.metaG.fungi, size =0.6, colour = "grey")+
  geom_text_repel(data = en_coord_cont.ko.metaG.fungi,
                  aes(x=Dim1*m1_metaG.ko.fungi,
                      y=Dim2*m2_metaG.ko.fungi,
                      label = envfactor),colour="black",size=3)+
  ggtitle("Fungal KO composition-Metagenomic")+
  labs(x = sprintf("PCo1 (%.1f%%)", pc1_metaG.ko.fungi), 
       y = sprintf("PCo2 (%.1f%%)", pc2_metaG.ko.fungi))+
  theme_bw()+theme(axis.text.x = element_text(size = 15,color = "black"),
                   axis.title.x = element_text(size = 15,color = "black"),
                   axis.text.y = element_text(size = 15,color = "black",),
                   axis.title.y = element_text(size = 15,color = "black"),
                   panel.grid = element_blank(),
                   legend.title = element_text(size=15),
                   legend.text = element_text(size = 15))
p3

#Extract vectors (loadings and significance)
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

ef_df.metaG.ko.fungi<-ef_df

rownames(ef_df.metaG.ko.fungi)<-c("MAT","MAP","Temp.season","Perc.season","Soil moisture",
                                  "pH","EC","TC","TN","TP",
                                  "C_N","C_P","N_P","Ammonium","Nitrate",
                                  "Extractable P","Extractable S","Extractable K","Extractable Ca",
                                  "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#plot

library(RColorBrewer)

p4<-ggplot(ef_df.metaG.ko.fungi,
           aes(y = reorder(rownames(ef_df.metaG.ko.fungi), r2),
               x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1),
                        name = expression(R^2))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100),
    name = "-log10(pvalue)")+
  labs(y = "Environmental variable", x = expression(Envfit~R^2),
       title = "Fungal KO - Metagenomic")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15),
        legend.position = "none")
p4

#Metatranscriptome
#calculate distance matrix
#otu<-decostand(bact_tsp.ko,method = "total")
#otu<-bact_tsp.ko
otu<-fungi_tsp.ko
set.seed(315)
taxa.dist<-vegdist(data.frame(otu),method = 'bray')

#cmdscale function
taxa.pc<-cmdscale(taxa.dist,k=(nrow(otu)-1),eig = TRUE)
eig<-taxa.pc$eig
taxa.pc1<-(eig[1]*100/sum(eig))
taxa.pc2<-(eig[2]*100/sum(eig))

#subset environmental data table
#subset environmental data table
env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:4,7:23)]<-log(env.sub[c(2:4,7:23)]+1)

colnames(env.sub)<-c("MAT","MAP",
                     "Temp seasonality","Precip seasonality","Soil moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","P",
                     "S","K","Ca","Mg",
                     "Al","Fe","Mn")
#envfit analysis
ef<-envfit(taxa.pc,env.sub,permutations=999,na.rm=TRUE)
ef

#extract scores and add color var
pcoa.scores.taxa<-data.frame(taxa.pc$points)[1:35]
pcoa.scores.taxa$Site.Latitude<-metadata$Site
pcoa.scores.taxa$Forest_type<-metadata$Forest_type
m1<-max(abs(pcoa.scores.taxa$X1)); m2<-max(abs(pcoa.scores.taxa$X2))

#extract envfit result
#en_coord_cont.taxa<-as.data.frame(scores(ef,"vectors"))*ordiArrowMul(ef)
en_coord_cont.taxa<-as.data.frame(scores(ef,"vectors"))
en_coord_cont.taxa
en_coord_cont.taxa$envfactor<-rownames(en_coord_cont.taxa)

#
sig_vecs <- which(ef$vectors$pvals < 0.05)
en_coord_cont.taxa.sig <- as.data.frame(scores(ef, "vectors")[sig_vecs, ])
en_coord_cont.taxa.sig$envfactor <- rownames(en_coord_cont.taxa.sig)

pcoa.scores.ko.metaT.fungi<-pcoa.scores.taxa
en_coord_cont.ko.metaT.fungi<-en_coord_cont.taxa.sig
m1_metaT.ko.fungi<-m1
m2_metaT.ko.fungi<-m2
pc1_metaT.ko.fungi<-taxa.pc1
pc2_metaT.ko.fungi<-taxa.pc2

p5<-ggplot(data = pcoa.scores.ko.metaT.fungi, aes(x = X1, y = X2)) + 
  geom_jitter(size=5,mapping = aes(color=Forest_type))+
  scale_colour_manual(values= my_col2,name="Forest type")+
  geom_segment(aes(x = 0, y = 0, 
                   xend = Dim1*m1_metaT.ko.fungi,
                   yend = Dim2*m2_metaT.ko.fungi),
               arrow = arrow(length = unit(0.02, "npc")),
               data = en_coord_cont.ko.metaT.fungi, size =0.6, colour = "grey")+
  geom_text_repel(data = en_coord_cont.ko.metaT.fungi,
                  aes(x=Dim1*m1_metaT.ko.fungi,
                      y=Dim2*m2_metaT.ko.fungi,
                      label = envfactor),colour="black",size=3)+
  ggtitle("Fungal KO composition-Metatranscriptomic")+
  labs(x = sprintf("PCo1 (%.1f%%)", pc1_metaT.ko.fungi), 
       y = sprintf("PCo2 (%.1f%%)", pc2_metaT.ko.fungi))+
  theme_bw()+theme(axis.text.x = element_text(size = 15,color = "black"),
                   axis.title.x = element_text(size = 15,color = "black"),
                   axis.text.y = element_text(size = 15,color = "black",),
                   axis.title.y = element_text(size = 15,color = "black"),
                   panel.grid = element_blank(),
                   legend.title = element_text(size=15),
                   legend.text = element_text(size = 15))
p5

#Extract vectors (loadings and significance)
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

ef_df.metaT.ko.fungi<-ef_df

rownames(ef_df.metaT.ko.fungi)<-c("MAT","MAP","Temp.season","Perc.season","Soil moisture",
                                  "pH","EC","TC","TN","TP",
                                  "C_N","C_P","N_P","Ammonium","Nitrate",
                                  "Extractable P","Extractable S","Extractable K","Extractable Ca",
                                  "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#plot

library(RColorBrewer)

p6<-ggplot(ef_df.metaT.ko.fungi,
           aes(y = reorder(rownames(ef_df.metaT.ko.fungi), r2),
               x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1),
                        name = expression(R^2))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100),
    name = "-log10(pvalue)")+
  labs(y = "Environmental variable", x = expression(Envfit~R^2),
       title = "Fungal KO - Metatranscriptomic")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15))
p6

library(patchwork)

p3.1<-p3+theme(legend.position = "none")

(p3.1 / p4) | (p5 / p6)

#ggsave("plot_omics2/Fungi_function_envfit-20251225.pdf",width = 14,height = 10)

#bacteria####
library(ggplot2)
library(ggpubr)
library(ggrepel)
###############################   KO
#Metagenome
#calculate distance matrix
otu<-bact_mgm.ko
set.seed(315)
taxa.dist<-vegdist(data.frame(otu),method = 'bray')

#cmdscale function
taxa.pc<-cmdscale(taxa.dist,k=(nrow(otu)-1),eig = TRUE)
eig<-taxa.pc$eig
taxa.pc1<-(eig[1]*100/sum(eig))
taxa.pc2<-(eig[2]*100/sum(eig))

#subset environmental data table
#subset environmental data table
env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:4,7:23)]<-log(env.sub[c(2:4,7:23)]+1)

colnames(env.sub)<-c("MAT","MAP",
                     "Temp seasonality","Precip seasonality","Soil moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","P",
                     "S","K","Ca","Mg",
                     "Al","Fe","Mn")

#envfit analysis
ef<-envfit(taxa.pc,env.sub,permutations=999,na.rm=TRUE)
ef

#extract scores and add color var
pcoa.scores.taxa<-data.frame(taxa.pc$points)[1:35]
pcoa.scores.taxa$Site.Latitude<-metadata$Site
pcoa.scores.taxa$Forest_type<-metadata$Forest_type
m1<-max(abs(pcoa.scores.taxa$X1)); m2<-max(abs(pcoa.scores.taxa$X2))

#extract envfit result
#en_coord_cont.taxa<-as.data.frame(scores(ef,"vectors"))*ordiArrowMul(ef)
en_coord_cont.taxa<-as.data.frame(scores(ef,"vectors"))
en_coord_cont.taxa
en_coord_cont.taxa$envfactor<-rownames(en_coord_cont.taxa)

#
sig_vecs <- which(ef$vectors$pvals < 0.05)
en_coord_cont.taxa.sig <- as.data.frame(scores(ef, "vectors")[sig_vecs, ])
en_coord_cont.taxa.sig$envfactor <- rownames(en_coord_cont.taxa.sig)

pcoa.scores.ko.metaG<-pcoa.scores.taxa
en_coord_cont.ko.metaG<-en_coord_cont.taxa.sig
m1_metaG.ko<-m1
m2_metaG.ko<-m2
pc1_metaG.ko.bact<-taxa.pc1
pc2_metaG.ko.bact<-taxa.pc2

p7<-ggplot(data = pcoa.scores.ko.metaG, aes(x = X1, y = X2)) + 
  geom_jitter(size=5,mapping = aes(color=Forest_type))+
  scale_colour_manual(values= my_col2,name="Forest type")+
  geom_segment(aes(x = 0, y = 0, xend = Dim1*m1_metaG.ko, yend = Dim2*m2_metaG.ko),arrow = arrow(length = unit(0.02, "npc")),
               data = en_coord_cont.ko.metaG, size =0.6, colour = "grey")+
  geom_text_repel(data = en_coord_cont.ko.metaG, aes(x=Dim1*m1_metaG.ko,y=Dim2*m2_metaG.ko,label = envfactor),colour="black",size=3)+
  ggtitle("Bacterial KO composition-Metagenomic")+
  labs(x = sprintf("PCo1 (%.1f%%)", pc1_metaG.ko.bact),
       y = sprintf("PCo2 (%.1f%%)", pc2_metaG.ko.bact))+
  theme_bw()+theme(axis.text.x = element_text(size = 15,color = "black"),
                   axis.title.x = element_text(size = 15,color = "black"),
                   axis.text.y = element_text(size = 15,color = "black",),
                   axis.title.y = element_text(size = 15,color = "black"),
                   panel.grid = element_blank(),
                   legend.title = element_text(size=15),
                   legend.text = element_text(size = 15))
p7

#Extract vectors (loadings and significance)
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

ef_df.metaG.ko<-ef_df

rownames(ef_df.metaG.ko)<-c("MAT","MAP","Temp.season","Perc.season","Soil moisture",
                            "pH","EC","TC","TN","TP",
                            "C_N","C_P","N_P","Ammonium","Nitrate",
                            "Extractable P","Extractable S","Extractable K","Extractable Ca",
                            "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#plot
library(RColorBrewer)
p8<-ggplot(ef_df.metaG.ko,
           aes(y = reorder(rownames(ef_df.metaG.ko), r2),x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1),
                        name = expression(R^2))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100),
    name = "-log10(pvalue)")+
  labs(y = "Environmental variable", x = expression(Envfit~R^2),
       title = "Bacterial KO - Metagenomic")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15))
p8

#Metatranscriptome
#calculate distance matrix
#otu<-decostand(bact_tsp.ko,method = "total")
#otu<-bact_tsp.ko
otu<-log1p(bact_tsp.ko)
set.seed(315)
taxa.dist<-vegdist(data.frame(otu),method = 'bray')

#cmdscale function
taxa.pc<-cmdscale(taxa.dist,k=(nrow(otu)-1),eig = TRUE)
eig<-taxa.pc$eig
taxa.pc1<-(eig[1]*100/sum(eig))
taxa.pc2<-(eig[2]*100/sum(eig))

#subset environmental data table
#subset environmental data table
env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:4,7:23)]<-log(env.sub[c(2:4,7:23)]+1)

colnames(env.sub)<-c("MAT","MAP",
                     "Temp seasonality","Precip seasonality","Soil moisture",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                     "Ammonium","Nitrate","P",
                     "S","K","Ca","Mg",
                     "Al","Fe","Mn")
#envfit analysis
ef<-envfit(taxa.pc,env.sub,permutations=999,na.rm=TRUE)
ef

#extract scores and add color var
pcoa.scores.taxa<-data.frame(taxa.pc$points)[1:35]
pcoa.scores.taxa$Site.Latitude<-metadata$Site
pcoa.scores.taxa$Forest_type<-metadata$Forest_type
m1<-max(abs(pcoa.scores.taxa$X1)); m2<-max(abs(pcoa.scores.taxa$X2))

#extract envfit result
#en_coord_cont.taxa<-as.data.frame(scores(ef,"vectors"))*ordiArrowMul(ef)
en_coord_cont.taxa<-as.data.frame(scores(ef,"vectors"))
en_coord_cont.taxa
en_coord_cont.taxa$envfactor<-rownames(en_coord_cont.taxa)

#
sig_vecs <- which(ef$vectors$pvals < 0.05)
en_coord_cont.taxa.sig <- as.data.frame(scores(ef, "vectors")[sig_vecs, ])
en_coord_cont.taxa.sig$envfactor <- rownames(en_coord_cont.taxa.sig)

pcoa.scores.ko.metaT<-pcoa.scores.taxa
en_coord_cont.ko.metaT<-en_coord_cont.taxa.sig
m1_metaT.ko<-m1
m2_metaT.ko<-m2
pc1_metaG.ko.bact<-taxa.pc1
pc2_metaG.ko.bact<-taxa.pc2

p9<-ggplot(data = pcoa.scores.ko.metaT, aes(x = X1, y = X2)) + 
  geom_jitter(size=5,mapping = aes(color=Forest_type))+
  scale_colour_manual(values= my_col2,name="Forest type")+
  geom_segment(aes(x = 0, y = 0, xend = Dim1*m1_metaT.ko, yend = Dim2*m2_metaT.ko),arrow = arrow(length = unit(0.02, "npc")),
               data = en_coord_cont.ko.metaT, size =0.6, colour = "grey")+
  geom_text_repel(data = en_coord_cont.ko.metaT, aes(x=Dim1*m1_metaT.ko,y=Dim2*m2_metaT.ko,label = envfactor),colour="black",size=3)+
  ggtitle("Bacterial KO composition-Metatranscriptomic")+
  labs(x = sprintf("PCo1 (%.1f%%)", pc1_metaG.ko.bact), 
       y = sprintf("PCo2 (%.1f%%)", pc2_metaG.ko.bact))+
  theme_bw()+theme(axis.text.x = element_text(size = 15,color = "black"),
                   axis.title.x = element_text(size = 15,color = "black"),
                   axis.text.y = element_text(size = 15,color = "black",),
                   axis.title.y = element_text(size = 15,color = "black"),
                   panel.grid = element_blank(),
                   legend.title = element_text(size=15),
                   legend.text = element_text(size = 15))
p9

#Extract vectors (loadings and significance)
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

ef_df.metaT.ko<-ef_df

rownames(ef_df.metaT.ko)<-c("MAT","MAP","Temp.season","Perc.season","Soil moisture",
                            "pH","EC","TC","TN","TP",
                            "C_N","C_P","N_P","Ammonium","Nitrate",
                            "Extractable P","Extractable S","Extractable K","Extractable Ca",
                            "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#plot

p10<-ggplot(ef_df.metaT.ko,
            aes(y = reorder(rownames(ef_df.metaT.ko), r2),x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1),
                        name = expression(R^2))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100),
    name = "-log10(pvalue)")+
  labs(y = "Environmental variable", x = expression(Envfit~R^2),
       title = "Bacterial KO - Metatranscriptomic")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15))
p10

#diff analysis####
library(limma)
library(ggplot2)
library(pheatmap)

#bacteria####
df.sum<-data.frame(sum=colSums(bact_mgm.cog),
                   id=colnames(bact_mgm.cog))
df.sum<-df.sum[df.sum$sum>0,]
bact_mgm.cog1<-bact_mgm.cog[colnames(bact_mgm.cog) %in% df.sum$id]
cog_mgm<-data.frame(t(bact_mgm.cog1))
colnames(cog_mgm)<-paste(colnames(cog_mgm),"_mgm",sep = "")
cog_mgm$COG<-rownames(cog_mgm)

df.sum<-data.frame(sum=colSums(bact_tsp.cog),
                   id=colnames(bact_tsp.cog))
df.sum<-df.sum[df.sum$sum>0,]
bact_tsp.cog1<-bact_tsp.cog[colnames(bact_tsp.cog) %in% df.sum$id]
cog_tsp<-data.frame(t(bact_tsp.cog1))
colnames(cog_tsp)<-paste(colnames(cog_tsp),"_tsp",sep = "")
cog_tsp$COG<-rownames(cog_tsp)

cog_bact<-merge(cog_mgm,cog_tsp,by="COG",all = FALSE)

library(tidyverse)
cog_matrix <- cog_bact %>%
  tibble::column_to_rownames("COG") %>%
  t() %>%
  as.data.frame()

library(dplyr)
library(stringr)

cog_meta <- cog_matrix %>%
  tibble::rownames_to_column("sample_name") %>%
  dplyr::select(sample_name) %>%
  mutate(group = case_when(
    str_detect(sample_name, "_mgm$") ~ "mgm",
    str_detect(sample_name, "_tsp$") ~ "tsp"
  )) 

rownames(cog_meta)<-cog_meta$sample_name

cog_matrix<-cog_matrix[order(rownames(cog_matrix)),]

cog_meta <- cog_meta[order(rownames(cog_meta)), ]

cog_meta$sample_name == rownames(cog_matrix)

cog_log <- log2(cog_matrix + 1e-6)

cog_meta$group <- factor(cog_meta$group,
                         levels = c("mgm","tsp"))

design <- model.matrix(~ group, data = cog_meta)

fit <- lmFit(t(cog_log), design)
fit <- eBayes(fit)

res <- topTable(
  fit,
  coef = "grouptsp",
  number = Inf,
  adjust.method = "BH"
)

sig_cog <- res[res$adj.P.Val < 0.05, ]

res$Significant <- res$adj.P.Val < 0.05

ggplot(res, aes(logFC, -log10(adj.P.Val), color = Significant)) +
  geom_point(alpha = 0.6) +
  theme_classic() +
  labs(
    x = "log2 Fold Change (MT vs MG)",
    y = "-log10(FDR)",
    title = "Differential COG Categories"
  )

cog_bact1<-cog_bact %>%
  tibble::column_to_rownames(var = "COG")

df <- data.frame(
  mgm_mean = rowMeans(cog_bact1[1:180]),
  tsp_mean = rowMeans(cog_bact1[181:360])
)

df$COG<-rownames(df)
df$diff<-df$mgm_mean-df$tsp_mean

df2<-res %>%
  tibble::rownames_to_column(var = "COG")

df3<-merge(df,df2,by="COG")

library(tidyverse)

df4<-gather(df3[c(1:4,11)],key = "method",value = "value",-COG,-diff,-Significant)
df4<-df4[order(df4$diff),]

df4[which(df4$method == "mgm_mean"),"method2"] <- "Metagenomic"
df4[which(df4$method == "tsp_mean"),"method2"] <- "Metatranscriptomic"

df4_bact<-df4

cog_id<- bact_mgm.cog_id %>%
  select(ID,Level2)

df4_bact1<-merge(df4_bact,cog_id,by.x = "COG",by.y = "ID",all.x = TRUE)

library(ggplot2)
p1 <- ggplot(df4_bact1,
             aes(x = log2(value),
                 y = reorder(Level2, diff))) +
  
  geom_point(aes(shape = method2,
                 fill = Significant),
             size = 3,
             stroke = 0.8,
             colour = "black") +
  
  theme_bw() +
  
  labs(x = expression(Log[2]~"(Count)"),
       y = "COGs",
       title = "Bacteria") +
  
  scale_shape_manual(values = c(24,22), name = "Method") +
  
  scale_fill_manual(
    values = c("TRUE" = "#D55E00",
               "FALSE" = "grey80"),
    name = "Significant"
  ) +
  
  guides(
    shape = guide_legend(order = 1),
    fill = guide_legend(order = 2,
                        override.aes = list(shape = 21,
                                            colour = "black"))
  ) +
  
  scale_x_continuous(limits = c(4,18))+
  
  theme(axis.text.x = element_text(angle = 45,hjust = 1,vjust = 1),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        legend.position = "right",
        legend.title = element_text(size = 15),
        legend.text = element_text(size = 15))

p1

#fungi####
df.sum<-data.frame(sum=colSums(fungi_mgm.cog),
                   id=colnames(fungi_mgm.cog))
df.sum<-df.sum[df.sum$sum>0,]
fungi_mgm.cog1<-fungi_mgm.cog[colnames(fungi_mgm.cog) %in% df.sum$id]
cog_mgm<-data.frame(t(fungi_mgm.cog1))
colnames(cog_mgm)<-paste(colnames(cog_mgm),"_mgm",sep = "")
cog_mgm$COG<-rownames(cog_mgm)

df.sum<-data.frame(sum=colSums(fungi_tsp.cog),
                   id=colnames(fungi_tsp.cog))
df.sum<-df.sum[df.sum$sum>0,]
fungi_tsp.cog1<-fungi_tsp.cog[colnames(fungi_tsp.cog) %in% df.sum$id]
cog_tsp<-data.frame(t(fungi_tsp.cog1))
colnames(cog_tsp)<-paste(colnames(cog_tsp),"_tsp",sep = "")
cog_tsp$COG<-rownames(cog_tsp)

cog_fungi<-merge(cog_mgm,cog_tsp,by="COG",all = FALSE)

library(tidyverse)
cog_matrix <- cog_fungi %>%
  tibble::column_to_rownames("COG") %>%
  t() %>%
  as.data.frame()

library(dplyr)
library(stringr)

cog_meta <- cog_matrix %>%
  tibble::rownames_to_column("sample_name") %>%
  dplyr::select(sample_name) %>%
  mutate(group = case_when(
    str_detect(sample_name, "_mgm$") ~ "mgm",
    str_detect(sample_name, "_tsp$") ~ "tsp"
  )) 

rownames(cog_meta)<-cog_meta$sample_name

cog_matrix<-cog_matrix[order(rownames(cog_matrix)),]

cog_meta <- cog_meta[order(rownames(cog_meta)), ]

cog_meta$sample_name == rownames(cog_matrix)

cog_log <- log2(cog_matrix + 1e-6)

cog_meta$group <- factor(cog_meta$group,
                         levels = c("mgm","tsp"))

design <- model.matrix(~ group, data = cog_meta)

fit <- lmFit(t(cog_log), design)
fit <- eBayes(fit)

res <- topTable(
  fit,
  coef = "grouptsp",
  number = Inf,
  adjust.method = "BH"
)

sig_cog <- res[res$adj.P.Val < 0.05, ]

res$Significant <- res$adj.P.Val < 0.05

ggplot(res, aes(logFC, -log10(adj.P.Val), color = Significant)) +
  geom_point(alpha = 0.6) +
  theme_classic() +
  labs(
    x = "log2 Fold Change (MT vs MG)",
    y = "-log10(FDR)",
    title = "Differential COG Categories"
  )

cog_fungi1<-cog_fungi %>%
  tibble::column_to_rownames(var = "COG")

df <- data.frame(
  mgm_mean = rowMeans(cog_fungi1[1:180]),
  tsp_mean = rowMeans(cog_fungi1[181:360])
)

df$COG<-rownames(df)
df$diff<-df$mgm_mean-df$tsp_mean

df2<-res %>%
  tibble::rownames_to_column(var = "COG")

df3<-merge(df,df2,by="COG")

library(tidyverse)

df4<-gather(df3[c(1:4,11)],key = "method",value = "value",-COG,-diff,-Significant)
df4<-df4[order(df4$diff),]

df4[which(df4$method == "mgm_mean"),"method2"] <- "Metagenomic"
df4[which(df4$method == "tsp_mean"),"method2"] <- "Metatranscriptomic"

df4_fungi<-df4

cog_id<- fungi_mgm.cog_id %>%
  select(ID,Level2)

df4_fungi1<-merge(df4_fungi,cog_id,by.x = "COG",by.y = "ID",all.x = TRUE)

library(ggplot2)

p2 <- ggplot(df4_fungi1,
             aes(x = log2(value),
                 y = reorder(Level2, diff))) +
  
  geom_point(aes(shape = method2,
                 fill = Significant),
             size = 3,
             stroke = 0.8,
             colour = "black") +
  
  theme_bw() +
  
  labs(x = expression(Log[2]~"(Count)"),
       y = "COGs",
       title = "Fungi") +
  
  scale_shape_manual(values = c(24,22), name = "Method") +
  
  scale_fill_manual(
    values = c("TRUE" = "#D55E00",
               "FALSE" = "grey80"),
    name = "Significant"
  ) +
  
  guides(
    shape = guide_legend(order = 1),
    fill = guide_legend(order = 2,
                        override.aes = list(shape = 21,
                                            colour = "black"))
  ) +
  
  scale_x_continuous(limits = c(4,18))+
  
  theme(axis.text.x = element_text(angle = 45,hjust = 1,vjust = 1),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 15),
        legend.position = "right",
        legend.title = element_text(size = 15),
        legend.text = element_text(size = 15))

p2

#heatmap####
#fungi####
library(psych)
library(tidyverse)

env.tmp1<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                      "pH","EC",
                      "TC","TN","TP","C_N","C_P","N_P",
                      "NH4","NO3","AP","AS","AK","Ca","Mg","Al","Fe","Mn")]

env.tmp2 <- fungi_mgm.ko

spman.d12 = corr.test(env.tmp1, env.tmp2,use="pairwise",method="spearman",adjust="fdr",alpha=.05,ci=FALSE)

r<-data.frame(spman.d12$r)
r[is.na(r)] <-0
r$X<-row.names(r)

r.long <- gather(r, Y, r, 1 : ncol(r)-1,  factor_key=TRUE)
p<-data.frame(spman.d12$p)
p$X<-row.names(p)
p.long <- gather(p, Y, p, 1 : ncol(p)-1, factor_key=TRUE)
cor.out<-cbind(r.long,p.long$p)
cor.out$r <- round(as.numeric(cor.out$r), 2)
str(cor.out$r)

library(splitstackshape)
cor.out<-cSplit(cor.out, "Y", "_")

cor.out0<-cor.out

cor.out0$X<- factor(cor.out0$X, 
                    levels = c("MAT","MAP","Temp.season","Perc.season","water_content",
                               "pH","EC",
                               "TC","TN","TP","C_N","C_P","N_P",
                               "NH4","NO3","AP","AS","AK","Ca","Mg","Al","Fe","Mn"))

cor.out0$X<- factor(cor.out0$X, 
                    labels = c("MAT","MAP","Temp. Seasonality","Precip. Seasonality",
                               "Soil Moisture","pH","EC","TC","TN","TP","C_N",
                               "C_P","N_P","Ammonium","Nitrate",
                               "Extractable P","Extractable S","Extractable K",
                               "Extractable Ca","Extractable Mg","Extractable Al",
                               "Extractable Fe","Extractable Mn"))

cor.out0$Y_2 <- "KO"

cor.out0$Y_2 <- factor(cor.out0$Y_2,labels = c("KO"))

library(dplyr)
library(tidyr)
library(ggplot2)

cor.out0 <- cor.out0 %>%
  unite(Y, Y_1, Y_2, remove = FALSE)

mat <- cor.out0 %>%
  select(X, Y, r) %>%
  pivot_wider(names_from = Y, values_from = r, values_fill = 0)

mat_r <- as.data.frame(mat)
rownames(mat_r) <- mat_r$X
mat_r <- mat_r[,-1]

row_order <- hclust(dist(mat_r))$order
ordered_X <- rownames(mat_r)[row_order]

col_order <- hclust(dist(t(mat_r)))$order
ordered_Y <- colnames(mat_r)[col_order]

cor.out0$X <- factor(cor.out0$X, levels = ordered_X)
cor.out0$Y <- factor(cor.out0$Y, levels = ordered_Y)

cor.out0$r[cor.out0$`p.long$p` >= 0.05] <- 0

p<- ggplot(cor.out0, aes(Y,X)) +
  facet_grid(.~ Y_2,  scales = "free", space = "free" )+
  geom_tile(aes(fill = r), linewidth = 0)+
  #geom_hline(yintercept = c(8.5,9.5), color = "yellow")+
  #scale_fill_gradient(guide = "legend", high='green', low='blue',name="rho")+
  scale_fill_gradient2(
    limits = c(-1,1),
    midpoint = 0,
    low = '#7F3C8D', mid = "white", high = '#11A579',
    name = "rho"
  ) +
  labs(title = "Fungal Metagenome")+
  theme(strip.text = element_text(size = 15,
                                  #face="bold",
                                  color = c("black")),
        strip.background = element_rect(fill = "lightgrey"),
        panel.spacing = unit(0.1, "lines"),
        axis.title= element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y=element_text(colour="black",
                                 size=13),
        title = element_text(size = 15),
        legend.title = element_text(size = 15),
        legend.text = element_text(size = 12))
p

#Metatranscriptome####
#KO heatmap###
library(psych)
library(tidyverse)

env.tmp1<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                      "pH","EC",
                      "TC","TN","TP","C_N","C_P","N_P",
                      "NH4","NO3","AP","AS","AK","Ca","Mg","Al","Fe","Mn")]

env.tmp2 <- fungi_tsp.ko
#env.tmp2 <- fungi_mgm.ko

spman.d12 = corr.test(env.tmp1, env.tmp2,use="pairwise",method="spearman",adjust="fdr",alpha=.05,ci=FALSE)

r<-data.frame(spman.d12$r)
r[is.na(r)] <-0
r$X<-row.names(r)

r.long <- gather(r, Y, r, 1 : ncol(r)-1,  factor_key=TRUE)
p<-data.frame(spman.d12$p)
p$X<-row.names(p)
p.long <- gather(p, Y, p, 1 : ncol(p)-1, factor_key=TRUE)
cor.out<-cbind(r.long,p.long$p)
cor.out$r <- round(as.numeric(cor.out$r), 2)
str(cor.out$r)

library(splitstackshape)
cor.out<-cSplit(cor.out, "Y", "_")

cor.out0<-cor.out

cor.out0$X<- factor(cor.out0$X, 
                    levels = c("MAT","MAP","Temp.season","Perc.season","water_content",
                               "pH","EC",
                               "TC","TN","TP","C_N","C_P","N_P",
                               "NH4","NO3","AP","AS","AK","Ca","Mg","Al","Fe","Mn"))

cor.out0$X<- factor(cor.out0$X, 
                    labels = c("MAT","MAP","Temp. Seasonality","Precip. Seasonality",
                               "Soil Moisture","pH","EC","TC","TN","TP","C_N",
                               "C_P","N_P","Ammonium","Nitrate",
                               "Extractable P","Extractable S","Extractable K",
                               "Extractable Ca","Extractable Mg","Extractable Al",
                               "Extractable Fe","Extractable Mn"))

cor.out0$Y_2 <- "KO"

cor.out0$Y_2 <- factor(cor.out0$Y_2,labels = c("KO"))

library(dplyr)
library(tidyr)
library(ggplot2)

cor.out0 <- cor.out0 %>%
  unite(Y, Y_1, Y_2, remove = FALSE)

mat <- cor.out0 %>%
  select(X, Y, r) %>%
  pivot_wider(names_from = Y, values_from = r, values_fill = 0)

mat_r <- as.data.frame(mat)
rownames(mat_r) <- mat_r$X
mat_r <- mat_r[,-1]

row_order <- hclust(dist(mat_r))$order
ordered_X <- rownames(mat_r)[row_order]

col_order <- hclust(dist(t(mat_r)))$order
ordered_Y <- colnames(mat_r)[col_order]

cor.out0$X <- factor(cor.out0$X, levels = ordered_X)
cor.out0$Y <- factor(cor.out0$Y, levels = ordered_Y)

cor.out0$r[cor.out0$`p.long$p` >= 0.05] <- 0

p<- ggplot(cor.out0, aes(Y,X)) +
  facet_grid(.~ Y_2,  scales = "free", space = "free" )+
  geom_tile(aes(fill = r), linewidth = 0)+
  #geom_hline(yintercept = c(8.5,9.5), color = "yellow")+
  #scale_fill_gradient(guide = "legend", high='green', low='blue',name="rho")+
  scale_fill_gradient2(
    limits = c(-1,1),
    midpoint = 0,
    low = '#7F3C8D', mid = "white", high = '#11A579',
    name = "rho"
  ) +
  labs(title = "Fungal Metatranscriptome")+
  theme(strip.text = element_text(size = 15,
                                  #face="bold",
                                  color = c("black")),
        strip.background = element_rect(fill = "lightgrey"),
        panel.spacing = unit(0.1, "lines"),
        axis.title= element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y=element_text(colour="black",
                                 size=13),
        title = element_text(size = 15),
        legend.title = element_text(size = 15),
        legend.text = element_text(size = 12))
p


#Fig.S8####
library(tidyverse)
metadata_cor<-read.csv("plot_omics/data/metadata_cor.csv",row.names = 1)

metadata_cor0<- metadata_cor %>%
  mutate(bact_C = MurN * 460/(20.9*plfa_GP_per+28.4*plfa_actin_per+3.3*plfa_GN_per)/1000,
         bactC_TC = bact_C  / (TC*10) * 100,
         fung_C = F_GluN * 10.8/1000,
         fungC_TC = F_GluN/ (TC*10) * 100,
         micro_C = bact_C + fung_C,
         microC_TC = micro_C / (TC*10) * 100,
         plfaC = plfa_total*0.056,
         plfaC_TC = plfa_total*0.056/(TC*10)*100,
         maoc_per = maoc*maom_perc*10,
         maoc_TC = maoc*maom_perc/TC*100,
         poc_per = poc*pom_per*10,
         poc_TC = poc*pom_per/TC*100
  )

colnames(metadata_cor0)

metadata_cor0<- metadata_cor0 %>%
  mutate(Forest_type=factor(Forest_type,levels = c("Tropical forest",
                                                   "Subtropical forest",
                                                   "Karst forest",
                                                   "Montane forest",
                                                   "Temperate forest")))

#
env_cor<-metadata_cor0[,c("MAT","MAP","Temp.season","Perc.season",
                          "water_content","pH","EC","TC","TN","TP",
                          "C_N","C_P","N_P",
                          "NH4","NO3","AP","AS",
                          "AK","Ca","Mg","Al","Fe","Mn",
                          "fungi_rib_ENc","fungi_tsp_ENc",
                          "fungi_rib_cost","fungi_tsp_cost",
                          "fungi_rib_length","fungi_tsp_length",
                          "fungi_rib_GC","fungi_tsp_GC", 
                          #"fungi_GC","fungi_AGS",
                          "bact_rib_ENc","bact_tsp_ENc",
                          "bact_rib_cost","bact_tsp_cost",
                          "bact_rib_length","bact_tsp_length",
                          "bact_rib_GC","bact_tsp_GC", 
                          #"bact_GC","bact_AGS",
                          "plfa_total","plfa_fungi",
                          "plfa_baceria","plfa_FB",
                          "Total_AS","MurN","F_GluN",
                          "F_GluN_MurN","GalN_GluN",
                          "poc_per","maoc_per","poc_TC",
                          "maoc_TC"
                          )]

t4<-env_cor

df.cor<-rcorr(as.matrix(t4),type = c("spearman"))
df_r<-df.cor$r
df_p<-df.cor$P
df_r<-as.data.frame(df_r[1:23,24:52])
df_p<-as.data.frame(df_p[1:23,24:52])

df_r$env<-rownames(df_r)
df_R<-melt(df_r,id="env",value.name = "r.value")
df_p$env<-rownames(df_p)
df_P<-melt(df_p,id="env",value.name = "p.value")
df_cor<-df_R %>% left_join(df_P)

cor_data<-df_cor %>% mutate(sig=insight::format_p(p.value,stars_only=TRUE))%>%
  mutate(r.value=ifelse(env==variable,NA,r.value))%>%
  mutate(r_label=paste0(sprintf("%.3f",r.value),sig))%>%
  mutate(r_label2=ifelse(env==variable,NA,r_label)) %>%
  mutate(r.value2=sprintf("%.3f",r.value))

cor_data$env<-factor(cor_data$env,
                     levels = c("MAT","MAP","Temp.season","Perc.season",
                                "water_content","pH","EC","TC","TN","TP",
                                "C_N","C_P","N_P",
                                "NH4","NO3","AP","AS",
                                "AK","Ca","Mg","Al","Fe","Mn"),
                     labels = c("MAT","MAP","Temp. seasonality","Precip. seasonality",
                                "Soil moisture","pH","EC","TC","TN","TP",
                                "C_N","C_P","N_P",
                                "Ammonium","Nitrate","Extractable P",
                                "Extractable S","Extractable K","Extractable Ca","Extractable Mg",
                                "Extractable Al","Extractable Fe","Extractable Mn"))

cor_data$variable<-factor(cor_data$variable,
                          levels = c( "fungi_rib_ENc","fungi_tsp_ENc",
                                      "fungi_rib_cost","fungi_tsp_cost",
                                      "fungi_rib_length","fungi_tsp_length",
                                      "fungi_rib_GC","fungi_tsp_GC", 
                                      #"fungi_GC","fungi_AGS",
                                      "bact_rib_ENc","bact_tsp_ENc",
                                      "bact_rib_cost","bact_tsp_cost",
                                      "bact_rib_length","bact_tsp_length",
                                      "bact_rib_GC","bact_tsp_GC", 
                                      #"bact_GC","bact_AGS",
                                      "plfa_total","plfa_baceria",
                                      "plfa_fungi","plfa_FB",
                                      "Total_AS","MurN","F_GluN",
                                      "F_GluN_MurN","GalN_GluN",
                                      "poc_per","maoc_per","poc_TC",
                                      "maoc_TC"),
                          labels = c("Fungi Ribosome ENC","Fungi Transcript ENC",
                                     "Fungi Ribosome cost","Fungi Transcript cost",
                                     "Fungi Ribosome length","Fungi Transcript length",
                                     "Fungi Ribosome GC","Fungi Transcript GC", 
                                     #"Fungi Genome GC","Fungi Genome size",
                                     "Bact Ribosome ENC","Bact Transcript ENC",
                                     "Bact Ribosome cost","Bact Transcript cost",
                                     "Bact Ribosome length","Bact Transcript length",
                                     "Bact Ribosome GC","Bact Transcript GC", 
                                     #"Bact Genome GC","Bact Genome size",
                                     "PLFA total","PLFA bacteria",
                                     "PLFA fungi","PLFA F/B",
                                     "Necromass total","Necromass bacteria","Necromass fungi",
                                     "Necromass F/B","Necromass GalN/GluN",
                                     "POC content","MAOC content","POC/TC",
                                     "MAOC/TC"))

p1<-ggplot(cor_data,aes(x=env,y=variable))+
  #热图
  geom_tile(aes(fill=r.value),color="grey90",width=0.9,height=0.9)+
  geom_text(aes(label = sig),color="white",size = 3.5,nudge_y = 0.2)+
  geom_text(aes(label = r.value2),color="white",size = 3.5)+
  theme_bw()+
  theme(panel.grid=element_blank(),
        axis.title = element_text(size = 15),
        axis.text.y=element_text(size=15,color="black"),
        axis.text.x=element_text(size=15,color="black",
                                 angle=45,hjust=1,vjust=1),
        legend.position = "none")+
  labs(x="Environmental factors",y="",
       fill="Correlation",size="Importance(%)")+
  scale_fill_gradientn(colours = c("#7F3C8D", "white","#11A579"),
                       name = "Spearman's rho") +
  scale_size_continuous(range=c(2,7))
p1


#Fig.S9####
library(tidyverse)
metadata_cor<-read.csv("plot_omics/data/metadata_cor.csv",row.names = 1)

metadata_cor0<- metadata_cor %>%
  mutate(bact_C = MurN * 460/(20.9*plfa_GP_per+28.4*plfa_actin_per+3.3*plfa_GN_per)/1000,
         bactC_TC = bact_C  / (TC*10) * 100,
         fung_C = F_GluN * 10.8/1000,
         fungC_TC = F_GluN/ (TC*10) * 100,
         micro_C = bact_C + fung_C,
         microC_TC = micro_C / (TC*10) * 100,
         plfaC = plfa_total*0.056,
         plfaC_TC = plfa_total*0.056/(TC*10)*100,
         maoc_per = maoc*maom_perc*10,
         maoc_TC = maoc*maom_perc/TC*100,
         poc_per = poc*pom_per*10,
         poc_TC = poc*pom_per/TC*100
  )

colnames(metadata_cor0)

metadata_cor0<- metadata_cor0 %>%
  mutate(Forest_type=factor(Forest_type,levels = c("Tropical forest",
                                                   "Subtropical forest",
                                                   "Karst forest",
                                                   "Montane forest",
                                                   "Temperate forest")))

library(tidyverse)
#mgm
fungi_mgm.ko0<-data.frame(t(fungi_mgm.ko))
fungi_mgm.ko0$KO<-rownames(fungi_mgm.ko0)
ko_id<-read_excel("data/kegg/ko_pathways.xlsx",sheet = "Sheet6")
ko_id<-ko_id %>%
  filter(Taxa == "Fungi")
fungi_mgm.ko1<-merge(ko_id,fungi_mgm.ko0,by="KO")
fungi_mgm.ko2<-aggregate(fungi_mgm.ko1[6:ncol(fungi_mgm.ko1)],
                         by=list(KO_level=fungi_mgm.ko1$Level1),
                         FUN="sum")
fungi_mgm.ko2<-tibble::column_to_rownames(fungi_mgm.ko2,var = "KO_level")
pathway_mgm<-data.frame(t(fungi_mgm.ko2))
colnames(pathway_mgm)<-paste0(colnames(pathway_mgm),"_mgm_fungi")

#tsp
fungi_tsp.ko0<-data.frame(t(fungi_tsp.ko))
fungi_tsp.ko0$KO<-rownames(fungi_tsp.ko0)
ko_id<-read_excel("data/kegg/ko_pathways.xlsx",sheet = "Sheet6")
ko_id<-ko_id %>%
  filter(Taxa == "Fungi")
fungi_tsp.ko1<-merge(ko_id,fungi_tsp.ko0,by="KO")
fungi_tsp.ko2<-aggregate(fungi_tsp.ko1[6:ncol(fungi_tsp.ko1)],
                         by=list(KO_level=fungi_tsp.ko1$Level1),
                         FUN="sum")
fungi_tsp.ko2<-tibble::column_to_rownames(fungi_tsp.ko2,var = "KO_level")
pathway_tsp<-data.frame(t(fungi_tsp.ko2))
colnames(pathway_tsp)<-paste0(colnames(pathway_tsp),"_tsp_fungi",sep = "")

#mgm
bact_mgm.ko0<-data.frame(t(bact_mgm.ko))
bact_mgm.ko0$KO<-rownames(bact_mgm.ko0)
ko_id<-read_excel("data/kegg/ko_pathways.xlsx",sheet = "Sheet6")
ko_id<-ko_id %>%
  filter(Taxa == "Bacteria")
bact_mgm.ko1<-merge(ko_id,bact_mgm.ko0,by="KO")
bact_mgm.ko2<-aggregate(bact_mgm.ko1[6:ncol(bact_mgm.ko1)],
                        by=list(KO_level=bact_mgm.ko1$Level1),
                        FUN="sum")
bact_mgm.ko2<-tibble::column_to_rownames(bact_mgm.ko2,var = "KO_level")
pathway_mgm_bact<-data.frame(t(bact_mgm.ko2))
colnames(pathway_mgm_bact)<-paste0(colnames(pathway_mgm_bact),"_mgm_bact")

#tsp
bact_tsp.ko0<-data.frame(t(bact_tsp.ko))
bact_tsp.ko0$KO<-rownames(bact_tsp.ko0)
ko_id<-read_excel("data/kegg/ko_pathways.xlsx",sheet = "Sheet6")
ko_id<-ko_id %>%
  filter(Taxa == "Bacteria")
bact_tsp.ko1<-merge(ko_id,bact_tsp.ko0,by="KO")
bact_tsp.ko2<-aggregate(bact_tsp.ko1[6:ncol(bact_tsp.ko1)],
                        by=list(KO_level=bact_tsp.ko1$Level1),
                        FUN="sum")
bact_tsp.ko2<-tibble::column_to_rownames(bact_tsp.ko2,var = "KO_level")
pathway_tsp_bact<-data.frame(t(bact_tsp.ko2))
colnames(pathway_tsp_bact)<-paste(colnames(pathway_tsp_bact),"_tsp_bact",sep = "")

rownames(pathway_mgm) == rownames(pathway_tsp)
rownames(pathway_mgm) == rownames(pathway_mgm_bact)
rownames(pathway_mgm) == rownames(pathway_tsp_bact)

pathway_combine<-cbind(pathway_mgm,
                       pathway_tsp,
                       pathway_mgm_bact,
                       pathway_tsp_bact)

#
rownames(pathway_combine) == rownames(metadata_cor0)

metadata_cor1<-cbind(metadata_cor0,pathway_combine)
colnames(metadata_cor1)

library(Hmisc)
library(reshape2)
library(tidyverse)

t4<-metadata_cor1[,c("fungi_rib_ENc","fungi_tsp_ENc",
                     "fungi_rib_cost","fungi_tsp_cost",
                     "fungi_rib_length","fungi_tsp_length",
                     "fungi_rib_GC","fungi_tsp_GC", 
                     #"fungi_GC","fungi_AGS",
                     "bact_rib_ENc","bact_tsp_ENc",
                     "bact_rib_cost","bact_tsp_cost",
                     "bact_rib_length","bact_tsp_length",
                     "bact_rib_GC","bact_tsp_GC", 
                     #"bact_GC","bact_AGS",
                     "Cell.wall_mgm_fungi","Cell.wall_tsp_fungi",
                     "Decomposition_mgm_fungi","Decomposition_tsp_fungi",
                     "Growth.efficiency_mgm_fungi","Growth.efficiency_tsp_fungi",
                     "Membrane_mgm_fungi","Membrane_tsp_fungi",
                     "Stress_mgm_fungi","Stress_tsp_fungi",
                     "Cell.wall_mgm_bact","Cell.wall_tsp_bact",
                     "Decomposition_mgm_bact","Decomposition_tsp_bact",     
                     "EPS_mgm_bact","EPS_tsp_bact",
                     "Growth.efficiency_mgm_bact","Growth.efficiency_tsp_bact",
                     "Membrane_mgm_bact", "Membrane_tsp_bact",         
                     "Stress_mgm_bact","Stress_tsp_bact",
                     "plfa_total","plfa_fungi",
                     "plfa_baceria","plfa_FB",
                     "Total_AS","MurN","F_GluN",
                     "F_GluN_MurN",
                     "maoc_per",
                     "maoc_TC")]

df.cor<-rcorr(as.matrix(t4),type = c("spearman"))
df_r<-df.cor$r
df_p<-df.cor$P
df_r<-as.data.frame(df_r[1:46,39:48])
df_p<-as.data.frame(df_p[1:46,39:48])

df_r$env<-rownames(df_r)
df_R<-melt(df_r,id="env",value.name = "r.value")
df_p$env<-rownames(df_p)
df_P<-melt(df_p,id="env",value.name = "p.value")
df_cor<-df_R %>% left_join(df_P)

cor_data<-df_cor %>% mutate(sig=insight::format_p(p.value,stars_only=TRUE))%>%
  mutate(r.value=ifelse(env==variable,NA,r.value))%>%
  mutate(r_label=paste0(sprintf("%.3f",r.value),sig))%>%
  mutate(r_label2=ifelse(env==variable,NA,r_label)) %>%
  mutate(r.value2=sprintf("%.3f",r.value))

cor_data$env<-factor(cor_data$env,
                     levels = c("fungi_rib_ENc","fungi_tsp_ENc",
                                "fungi_rib_cost","fungi_tsp_cost",
                                "fungi_rib_length","fungi_tsp_length",
                                "fungi_rib_GC","fungi_tsp_GC", 
                                #"fungi_GC","fungi_AGS",
                                "bact_rib_ENc","bact_tsp_ENc",
                                "bact_rib_cost","bact_tsp_cost",
                                "bact_rib_length","bact_tsp_length",
                                "bact_rib_GC","bact_tsp_GC", 
                                #"bact_GC","bact_AGS",
                                "Cell.wall_mgm_fungi","Cell.wall_tsp_fungi",
                                "Decomposition_mgm_fungi","Decomposition_tsp_fungi",
                                "Growth.efficiency_mgm_fungi","Growth.efficiency_tsp_fungi",
                                "Membrane_mgm_fungi","Membrane_tsp_fungi",
                                "Stress_mgm_fungi","Stress_tsp_fungi",
                                "Cell.wall_mgm_bact","Cell.wall_tsp_bact",
                                "Decomposition_mgm_bact","Decomposition_tsp_bact",     
                                "EPS_mgm_bact","EPS_tsp_bact",
                                "Growth.efficiency_mgm_bact","Growth.efficiency_tsp_bact",
                                "Membrane_mgm_bact", "Membrane_tsp_bact",         
                                "Stress_mgm_bact","Stress_tsp_bact",
                                "plfa_total","plfa_fungi",
                                "plfa_baceria","plfa_FB",
                                "Total_AS","MurN","F_GluN",
                                "F_GluN_MurN"),
                     labels = c("Fungi Ribosome ENC","Fungi Transcript ENC",
                                "Fungi Ribosome cost","Fungi Transcript cost",
                                "Fungi Ribosome length","Fungi Transcript length",
                                "Fungi Ribosome GC","Fungi Transcript GC", 
                                #"Fungi Genome GC","Fungi Genome size",
                                "Bact Ribosome ENC","Bact Transcript ENC",
                                "Bact Ribosome cost","Bact Transcript cost",
                                "Bact Ribosome length","Bact Transcript length",
                                "Bact Ribosome GC","Bact Transcript GC", 
                                #"Bact Genome GC","Bact Genome size",
                                
                                "Fungi Cell.wall_metaG","Fungi Cell.wall_metaT",
                                "Fungi Decomposition_metaG","Fungi Decomposition_metaT",
                                "Fungi Growth.efficiency_metaG","Fungi Growth.efficiency_metaT",
                                "Fungi Membrane_metaG","Fungi Membrane_metaT",
                                "Fungi Stress_metaG","Fungi Stress_metaT",
                                "Bacteria Cell.wall_metaG","Bacteria Cell.wall_metaT",
                                "Bacteria Decomposition_metaG","Bacteria Decomposition_metaT",     
                                "Bacteria EPS_metaG","Bacteria EPS_metaT",
                                "Bacteria Growth.efficiency_metaG","Bacteria Growth.efficiency_metaT",
                                "Bacteria Membrane_metaG", "Bacteria Membrane_metaT",         
                                "Bacteria Stress_metaG","Bacteria Stress_metaT",
                                
                                "PLFA total","PLFA fungi",
                                "PLFA bacteria","PLFA F/B",
                                "Necromass total","Necromass bacteria","Necromass fungi",
                                "Necromass F/B")
)


cor_data$variable<-factor(cor_data$variable,
                          levels = c("plfa_total","plfa_fungi",
                                     "plfa_baceria","plfa_FB",
                                     "Total_AS","MurN","F_GluN",
                                     "F_GluN_MurN",
                                     "maoc_per",
                                     "maoc_TC"),
                          labels = c("PLFA total","PLFA fungi",
                                     "PLFA bacteria","PLFA F/B",
                                     "Necromass total","Necromass bacteria",
                                     "Necromass fungi","Necromass F/B",
                                     "MAOC content","MAOC/TC")
)
p1<-ggplot(cor_data,aes(y=env,x=variable))+
  #热图
  geom_tile(aes(fill=r.value),color="grey90",width=0.9,height=0.9)+
  geom_text(aes(label = sig),color="white",size = 3.5,nudge_y = 0.2)+
  geom_text(aes(label = r.value2),color="white",size = 3.5)+
  theme_bw()+
  theme(panel.grid=element_blank(),
        axis.text.y=element_text(size=15,color="black"),
        axis.text.x=element_text(size=15,color="black",
                                 angle=90,
                                 hjust=1,vjust=0.5),
        legend.position = "none")+
  labs(x=NULL,y=NULL,fill="Correlation",size="Importance(%)")+
  scale_fill_gradientn(colours = c("#7F3C8D", "white","#11A579"),name = "Spearman's rho") +
  scale_size_continuous(range=c(2,7))
p1

#Fig.S10####
#variance partitioning####
library(vegan)
library(dplyr)

#load data
library(tidyverse)
metadata_cor<-read.csv("data/metadata_cor.csv",row.names = 1)

# TC C%, 
metadata_cor0<- metadata_cor %>%
  mutate(bact_C = MurN * 460/(20.9*plfa_GP_per+28.4*plfa_actin_per+3.3*plfa_GN_per)/1000,
         bactC_TC = bact_C  / (TC*10) * 100,
         fung_C = F_GluN * 10.8/1000,
         fungC_TC = fung_C / (TC*10) * 100,
         micro_C = bact_C + fung_C,
         microC_TC = micro_C / (TC*10) * 100,
         plfaC = plfa_total/130,
         plfaC_TC = plfa_total/130/(TC*10)*100,
         maoc_per = maoc*maom_perc*10,
         maoc_TC = maoc*maom_perc/TC*100,
         poc_per = poc*pom_per*10,
         poc_TC = poc*pom_per/TC*100
  )

colnames(metadata_cor0)

metadata_cor0<- metadata_cor0 %>%
  mutate(Forest_type=factor(Forest_type,levels = c("Tropical forest",
                                                   "Subtropical forest",
                                                   "Karst forest",
                                                   "Montane forest",
                                                   "Temperate forest")))

#Membrane ~ PLFA F/B
library(tidyverse)
#pathway-level1
#fungi#
#mgm
fungi_mgm.ko0<-data.frame(t(fungi_mgm.ko))
fungi_mgm.ko0$KO<-rownames(fungi_mgm.ko0)
ko_id<-read_excel("data/kegg/ko_pathways.xlsx",sheet = "Sheet6")
ko_id<-ko_id %>%
  filter(Taxa == "Fungi")
fungi_mgm.ko1<-merge(ko_id,fungi_mgm.ko0,by="KO")
fungi_mgm.ko2<-aggregate(fungi_mgm.ko1[6:ncol(fungi_mgm.ko1)],
                         by=list(KO_level=fungi_mgm.ko1$Level1),
                         FUN="sum")

fungi_mgm.ko2<-tibble::column_to_rownames(fungi_mgm.ko2,var = "KO_level")
pathway_mgm<-data.frame(t(fungi_mgm.ko2))
colnames(pathway_mgm)<-paste0(colnames(pathway_mgm),"_mgm_fungi")

#tsp
fungi_tsp.ko0<-data.frame(t(fungi_tsp.ko))
fungi_tsp.ko0$KO<-rownames(fungi_tsp.ko0)
ko_id<-read_excel("data/kegg/ko_pathways.xlsx",sheet = "Sheet6")
ko_id<-ko_id %>%
  filter(Taxa == "Fungi")
fungi_tsp.ko1<-merge(ko_id,fungi_tsp.ko0,by="KO")
fungi_tsp.ko2<-aggregate(fungi_tsp.ko1[6:ncol(fungi_tsp.ko1)],
                         by=list(KO_level=fungi_tsp.ko1$Level1),
                         FUN="sum")
fungi_tsp.ko2<-tibble::column_to_rownames(fungi_tsp.ko2,var = "KO_level")
pathway_tsp<-data.frame(t(fungi_tsp.ko2))
colnames(pathway_tsp)<-paste0(colnames(pathway_tsp),"_tsp_fungi",sep = "")

#bacteria#
#mgm
bact_mgm.ko0<-data.frame(t(bact_mgm.ko))
bact_mgm.ko0$KO<-rownames(bact_mgm.ko0)
ko_id<-read_excel("data/kegg/ko_pathways.xlsx",sheet = "Sheet6")
ko_id<-ko_id %>%
  filter(Taxa == "Bacteria")
bact_mgm.ko1<-merge(ko_id,bact_mgm.ko0,by="KO")

bact_mgm.ko2<-aggregate(bact_mgm.ko1[6:ncol(bact_mgm.ko1)],
                        by=list(KO_level=bact_mgm.ko1$Level1),
                        FUN="sum")
bact_mgm.ko2<-tibble::column_to_rownames(bact_mgm.ko2,var = "KO_level")
pathway_mgm_bact<-data.frame(t(bact_mgm.ko2))
colnames(pathway_mgm_bact)<-paste0(colnames(pathway_mgm_bact),"_mgm_bact")

#tsp
bact_tsp.ko0<-data.frame(t(bact_tsp.ko))
bact_tsp.ko0$KO<-rownames(bact_tsp.ko0)
ko_id<-read_excel("data/kegg/ko_pathways.xlsx",sheet = "Sheet6")
ko_id<-ko_id %>%
  filter(Taxa == "Bacteria")

bact_tsp.ko1<-merge(ko_id,bact_tsp.ko0,by="KO")
bact_tsp.ko2<-aggregate(bact_tsp.ko1[6:ncol(bact_tsp.ko1)],
                        by=list(KO_level=bact_tsp.ko1$Level1),
                        FUN="sum")
bact_tsp.ko2<-tibble::column_to_rownames(bact_tsp.ko2,var = "KO_level")
pathway_tsp_bact<-data.frame(t(bact_tsp.ko2))
colnames(pathway_tsp_bact)<-paste(colnames(pathway_tsp_bact),"_tsp_bact",sep = "")

rownames(pathway_mgm) == rownames(pathway_tsp)
rownames(pathway_mgm) == rownames(pathway_mgm_bact)
rownames(pathway_mgm) == rownames(pathway_tsp_bact)

pathway_combine<-cbind(pathway_mgm,
                       pathway_tsp,
                       pathway_mgm_bact,
                       pathway_tsp_bact)

#
rownames(pathway_combine) == rownames(metadata_cor0)

metadata_cor1<-cbind(metadata_cor0,pathway_combine)
colnames(metadata_cor1)

# Response variable
y <- metadata_cor1$maoc_TC

climate <- metadata_cor1 %>% select(MAT, MAP, Temp.season, Perc.season)

soil <- metadata_cor1 %>%
  select(
    pH, EC,
    TC, TN, TP,C_N,C_P,N_P,
    NH4, NO3,
    AP, AS, Ca, AK, Mg,
    Fe, Al, Mn,
    water_content
  )

Biomass <- metadata_cor1 %>% select(plfa_total,plfa_fungi,plfa_baceria,Total_AS,F_GluN,MurN,plfa_FB,F_GluN_MurN)

Gene <- metadata_cor1 %>% select(#Cell.wall_mgm_fungi,
  Cell.wall_tsp_fungi,
  #Cell.wall_mgm_bact,
  Cell.wall_tsp_bact,
  #Membrane_mgm_fungi,
  Membrane_tsp_fungi,
  #Membrane_mgm_bact,
  Membrane_tsp_bact,
  #Growth.efficiency_tsp_fungi,
  #Growth.efficiency_tsp_bact,
  Decomposition_tsp_fungi,
  Decomposition_tsp_bact,
  fungi_tsp_ENc,
  #fungi_tsp_GC,
  fungi_tsp_length,
  bact_tsp_ENc,
  #bact_tsp_GC,
  bact_tsp_length)

varpart_res <- varpart(y, climate, soil, Biomass, Gene)

library(vegan)
library(RColorBrewer)

cols <- c(
  Climate = "#6BAED6",
  Soil    = "#FD8D3C",
  Biomass = "#74C476",
  Gene    = "#E78AC3"
)

cols_alpha <- adjustcolor(cols, alpha.f = 0.55)

plot(
  varpart_res,
  Xnames = names(cols),
  bg = cols_alpha,
  digits = 2,
  cex = 1.25,
  lwd = 2,
  border = NA
)

#PCA####
env.pc<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                    "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                    "Ca","Mg","Al","Fe","Mn")]

env.pc[c(2:5,7:23)]<-log(env.pc[c(2:5,7:23)]+1)

colnames(env.pc)<-c("MAT","MAP",
                    "Temp. seasonality","Precip. seasonality","Soil moisture",
                    "pH","EC","TC","TN","TP","C_N","C_P","N_P",
                    "Ammonium","Nitrate","P",
                    "S","K","Ca","Mg",
                    "Al","Fe","Mn")

#Climatic factors
env.pc1<-env.pc[1:4]
env.pca<-prcomp(env.pc1,center = TRUE,scale. = TRUE)
summary(env.pca)
df.pca_climate<-data.frame(env.pca$x)
colnames(df.pca_climate) <- paste(colnames(df.pca_climate),"climate",sep = "_")

loading_climate <- data.frame(
  variable = rownames(env.pca$rotation),
  env.pca$rotation
)

loading_climate

loading_climate_PC1 <- loading_climate %>%
  select(variable, PC1) %>%
  mutate(
    direction = ifelse(PC1 >= 0, "Positive", "Negative"),
    variable = fct_reorder(variable, PC1, .desc = TRUE)  # reorder factor by PC1 descending
  )

cor_color1<-c("#c69519","#00c16e")

p1.1<-ggplot(data = loading_climate_PC1,aes(x=variable,y=PC1))+
  geom_col(aes(fill = direction),width = 0.8,color=NA)+
  scale_fill_manual(values=cor_color1)+
  labs(title = "Climate PC1",
       x="Environmental factors",
       y="PCA loading",fill=NULL)+
  theme(panel.grid = element_blank(), panel.background = element_blank(), 
        axis.line = element_line(colour = 'black'),
        axis.text = element_text(size = 15,colour = "black"),
        axis.title = element_text(size = 15,colour = "black"),
        legend.position = "none",
        plot.title = element_text(size = 15)) +
  scale_y_continuous(expand = c(0, 0), limit = c(-0.65, 0.65))+
  coord_flip()
p1.1

#Soil
##soil properties
env.pc2<-env.pc[5:23]
env.pca<-prcomp(env.pc2,center = TRUE,scale. = TRUE)
summary(env.pca)

df.pca_soil<-data.frame(env.pca$x)
#rownames(env.pc)==rownames(df.pca)==metadata$sample_name
colnames(df.pca_soil) <- paste(colnames(df.pca_soil),"soil",sep = "_")

loading_soil <- data.frame(
  variable = rownames(env.pca$rotation),
  env.pca$rotation
)

loading_soil
loading_soil$variable <- c(
  "Soil moisture", "pH", "EC", "TC", "TN",
  "TP", "C_N", "C_P", "N_P", "Ammonium",
  "Nitrate", "Extractable P", "Extractable S", "Extractable K", "Extractable Ca",
  "Extractable Mg", "Extractable Al", "Extractable Fe", "Extractable Mn"
)

loading_soil_PC1 <- loading_soil %>%
  select(variable, PC1) %>%
  mutate(
    direction = ifelse(PC1 >= 0, "Positive", "Negative"),
    variable = fct_reorder(variable, PC1, .desc = TRUE)  # reorder factor by PC1 descending
  )

cor_color1<-c("#c69519","#00c16e")

p1.2<-ggplot(data = loading_soil_PC1,aes(x=variable,y=PC1))+
  geom_col(aes(fill = direction),width = 0.8,color=NA)+
  scale_fill_manual(values=cor_color1)+
  labs(title = "Soil PC1",
       x="Environmental factors",
       y="PCA loading",fill=NULL)+
  theme(panel.grid = element_blank(), panel.background = element_blank(), 
        axis.line = element_line(colour = 'black'),
        axis.text = element_text(size = 15,colour = "black"),
        axis.title = element_text(size = 15,colour = "black"),
        legend.position = "none",
        plot.title = element_text(size = 15)) +
  scale_y_continuous(expand = c(0, 0), limit = c(-0.55, 0.55))+
  coord_flip()
p1.2

loading_soil_PC2 <- loading_soil %>%
  select(variable, PC2) %>%
  mutate(
    direction = ifelse(PC2 >= 0, "Positive", "Negative"),
    variable = fct_reorder(variable, PC2, .desc = TRUE)  
  )

cor_color1<-c("#c69519","#00c16e")

p1.3<-ggplot(data = loading_soil_PC2,aes(x=variable,y=PC2))+
  geom_col(aes(fill = direction),width = 0.8,color=NA)+
  scale_fill_manual(values=cor_color1)+
  labs(title = "Soil PC2",
       x="Environmental factors",
       y="PCA loading",fill=NULL)+
  theme(panel.grid = element_blank(), panel.background = element_blank(), 
        axis.line = element_line(colour = 'black'),
        axis.text = element_text(size = 15,colour = "black"),
        axis.title = element_text(size = 15,colour = "black"),
        legend.position = "none",
        plot.title = element_text(size = 15)) +
  scale_y_continuous(expand = c(0, 0), limit = c(-0.55, 0.55))+
  coord_flip()
p1.3

library(patchwork)

p_final <- (
  p1.1 + plot_spacer()    # top row: p1.1 left-aligned, empty space to the right
) / (
  p1.2 + p1.3            # bottom row: keep original layout
) +
  plot_layout(
    heights = c(0.4, 0.6),          # relative heights of top vs bottom rows
    widths = c(1, 1)            # columns: first = p1.1 / p1.2, second = spacer / p1.3
  )

p_final

