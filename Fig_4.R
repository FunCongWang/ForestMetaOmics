
#Traits####
#load data####

#fungi####
library(readxl)
tsp_traits<-read_excel("data/euk_transcriptome/traits2/tsp_traits2.xlsx",sheet = "Cost")
tsp_traits0<-read_excel("data/euk_transcriptome/traits2/tsp_traits2.xlsx",sheet = "ENC")
tsp_traits1<-read_excel("data/euk_transcriptome/traits2/rib_traits2/tsp_traits_rib.xlsx")
tsp_traits<-merge(tsp_traits,tsp_traits0,by="sample_name")
tsp_traits<-merge(tsp_traits,tsp_traits1,by="sample_name")
str(tsp_traits)

tsp_traits<-tsp_traits[order(tsp_traits$sample_name),]

tsp_traits$sample_name == metadata$sample_name

fungi_g_traits<-cbind(tsp_traits[2:9],metadata)
rownames(fungi_g_traits)<-fungi_g_traits$sample_name

#bacteria####
bact_tsp_traits<-read_excel("data/prok_transcriptome/traits/traits.xlsx")
bact_tsp_traits<-bact_tsp_traits[order(bact_tsp_traits$sample_name),]

bact_tsp_traits$sample_name == metadata$sample_name

bact_traits<-cbind(metadata,bact_tsp_traits[2:10])

#rda#####
#fungi####
library(vegan)

env.cor<-fungi_g_traits[,c("MAT","MAP","Temp.season","Perc.season",
                           "water_content","pH","EC","TC","TN","TP",
                           "C_N","C_P","N_P",
                           "NH4","NO3","AP","AS",
                           "AK","Ca","Mg","Al","Fe","Mn",
                           "rib_ENc","tsp_ENc",
                           "rib_cost_per_aa","tsp_cost_per_aa",
                           "rib_length","tsp_length",
                           # "rib_GC3s","tsp_GC3s",
                           "rib_GC_per","tsp_GC_per"
                           #"fungi_gc_genome","fungi_gs"
)]

colnames(env.cor)

env.cor[c(2:5,7:23)]<-log(env.cor[c(2:5,7:23)]+1)

rda.traits<-rda(env.cor[,c(24:31)]~.,env.cor[,1:23],scale=TRUE)
anova.cca(rda.traits,step=1000)
anova(rda.traits,by="term",permutations=999)

rda.data.traits<-data.frame(rda.traits$CCA$u[,1:2])
head(rda.data.traits)
rownames(rda.data.traits) == metadata$sample_name
rda.data.traits$Forest_type<-metadata$Forest_type

rda.spe.traits<-data.frame(rda.traits$CCA$v[,1:2])
head(rda.spe.traits)
rownames(rda.spe.traits)
rownames(rda.spe.traits)<-c("Ribosome ENC","Transcript ENC",
                            "Ribosome cost","Transcript cost",
                            "Ribosome length","Transcript length",
                            #"Ribosome GC3s","Transcript GC3s",
                            "Ribosome GC","Transcript GC"
                            #"Genome GC","Genome Size"
)

#envfit
ef.traits<-envfit(rda.traits,env.cor[,1:23],permutations  = 999)
ef.traits
sig_vecs <- data.frame(which(ef.traits$vectors$pvals < 0.05))
rda.env.traits<-data.frame(rda.traits$CCA$biplot[,1:2])
rda.env.traits.sig<-rda.env.traits[rownames(sig_vecs),]
rownames(rda.env.traits.sig)
rownames(rda.env.traits.sig)<-c("MAT","MAP",
                                "Temp. seasonality",
                                #"Precip. Seasonality",
                                #"EC",
                                "Soil moisture",
                                "pH",
                                "EC",
                                "TP",
                                "C_N",
                                "C_P",
                                "N_P",
                                "Ammonium",
                                "Nitrate",
                                "P","S",
                                "K",
                                "Ca",
                                "Mg","Al",
                                "Fe","Mn")

rda1.traits<-round(rda.traits$CCA$eig[1]/sum(rda.traits$CCA$eig)*100,2)
rda2.traits<-round(rda.traits$CCA$eig[2]/sum(rda.traits$CCA$eig)*100,2)
rda1.traits
rda2.traits
rda.data.traits.fungi<-rda.data.traits
rda1.traits.fungi<-rda1.traits
rda2.traits.fungi<-rda2.traits
rda.env.traits.sig.fungi<-rda.env.traits.sig
rda.spe.traits.fungi<-rda.spe.traits

library(ggplot2)
library(ggrepel)
library(tidyverse)

p3<-ggplot(data = rda.data.traits.fungi,aes(RDA1,RDA2))+
  labs(x=paste("RDA1","(",rda1.traits.fungi,"%",")"),
       y=paste("RDA2","(",rda2.traits.fungi,"%",")"),
       title = "Fungal transcriptomic traits")+
  theme_bw()+
  geom_hline(yintercept = 0,linetype=4,color="grey")+
  geom_vline(xintercept = 0,linetype=4,color="grey")+
  geom_point(data = rda.data.traits.fungi,
             aes(x=RDA1*1.2,y=RDA2*1.2,color=Forest_type),
             size=5,alpha=0.85)+
  scale_color_manual(values = my_col2,name="Forest type")+
  geom_segment(data = rda.env.traits.sig.fungi,
               aes(x=0,y=0,
                   xend=rda.env.traits.sig.fungi[,1]*0.5,
                   yend=rda.env.traits.sig.fungi[,2]*0.5),
               colour="grey",arrow=arrow(angle = 35,length=unit(0.2,"cm")))+
  geom_text(data = rda.env.traits.sig.fungi,
            aes(x=rda.env.traits.sig.fungi[,1]*0.52,
                y=rda.env.traits.sig.fungi[,2]*0.52,
                label=rownames(rda.env.traits.sig.fungi)),
            colour="black")+
  geom_segment(data = rda.spe.traits.fungi,
               aes(x=0,y=0,xend=rda.spe.traits.fungi[,1]*0.6,
                   yend=rda.spe.traits.fungi[,2]*0.6),
               colour="blue",arrow=arrow(angle = 35,length=unit(0.2,"cm")))+
  geom_text_repel(data = rda.spe.traits.fungi,
                  aes(x=rda.spe.traits.fungi[,1]*0.62,
                      y=rda.spe.traits.fungi[,2]*0.62,
                      label=rownames(rda.spe.traits.fungi)),
                  colour="blue")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        title = element_text(size = 15),
        legend.title = element_text(size = 15),
        legend.text = element_text(size = 15),
        #legend.position = "none",
        panel.grid = element_blank())
p3

#Extract vectors (loadings and significance)
ef<-ef.traits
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

ef_df.traits.fungi<-ef_df

rownames(ef_df.traits.fungi)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                                "pH","EC","TC","TN","TP",
                                "C_N","C_P","N_P","Ammonium","Nitrate",
                                "Extractable P","Extractable S","Extractable K","Extractable Ca",
                                "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")
#bacteria####
library(vegan)

env.cor<-bact_traits[,c("MAT","MAP","Temp.season","Perc.season",
                        "water_content","pH","EC","TC","TN","TP",
                        "C_N","C_P","N_P","NH4","NO3","AP","AS",
                        "AK","Ca","Mg","Al","Fe","Mn",
                        #"AGS","GC_metaG",
                        "GC_per","rib_GC_per",
                        "Cost","rib_Cost","Nc","rib_Nc",
                        "length","rib_length")]

colnames(env.cor)

env.cor[c(2:5,7:23)]<-log(env.cor[c(2:5,7:23)]+1)

rda.traits<-rda(env.cor[,c(24:31)]~.,env.cor[,1:23],scale=TRUE)
anova.cca(rda.traits,step=1000)
anova(rda.traits,by="term",permutations=999)

rda.data.traits<-data.frame(rda.traits$CCA$u[,1:2])
head(rda.data.traits)
rownames(rda.data.traits) == metadata$sample_name
rda.data.traits$Forest_type<-metadata$Forest_type

rda.spe.traits<-data.frame(rda.traits$CCA$v[,1:2])
head(rda.spe.traits)
rownames(rda.spe.traits)
rownames(rda.spe.traits)<-c(#"Genome Size","Genome GC",
  "Transcript GC","Ribosome GC",
  "Transcript cost","Ribosome cost",
  "Transcript ENC","Ribosome ENC",
  "Transcript length","Ribosome length")

#envfit
ef.traits<-envfit(rda.traits,env.cor[,1:23],permutations  = 999)
ef.traits
sig_vecs <- data.frame(which(ef.traits$vectors$pvals < 0.05))
rda.env.traits<-data.frame(rda.traits$CCA$biplot[,1:2])
rda.env.traits.sig<-rda.env.traits[rownames(sig_vecs),]
rownames(rda.env.traits.sig)
rownames(rda.env.traits.sig)<-c("MAT",
                                "MAP",
                                "Temp. seasonality",
                                "Perc. seasonality",
                                "Soil moisture",
                                "pH",
                                "EC",
                                "TN",
                                "TP",
                                "C_N",
                                "C_P",
                                "N_P",
                                "Ammonium",
                                "Nitrate",
                                "P","S","K",
                                "Ca","Mg","Al","Fe","Mn")

rda1.traits<-round(rda.traits$CCA$eig[1]/sum(rda.traits$CCA$eig)*100,2)
rda2.traits<-round(rda.traits$CCA$eig[2]/sum(rda.traits$CCA$eig)*100,2)
rda1.traits
rda2.traits

p5<-ggplot(data = rda.data.traits,aes(RDA1,RDA2))+
  labs(x=paste("RDA1","(",rda1.traits,"%",")"),y=paste("RDA2","(",rda2.traits,"%",")"),
       title = "Bacterial transcriptomic traits")+
  theme_bw()+
  geom_hline(yintercept = 0,linetype=4,color="grey")+
  geom_vline(xintercept = 0,linetype=4,color="grey")+
  geom_point(data = rda.data.traits,
             aes(x=RDA1*1.2,y=RDA2*1.2,color=Forest_type),
             size=5,alpha=0.85)+
  scale_color_manual(values = my_col2,name="Forest type")+
  geom_segment(data = rda.env.traits.sig,
               aes(x=0,y=0,xend=rda.env.traits.sig[,1]*0.5,yend=rda.env.traits.sig[,2]*0.5),
               colour="grey",arrow=arrow(angle = 35,length=unit(0.2,"cm")))+
  geom_text(data = rda.env.traits.sig,
            aes(x=rda.env.traits.sig[,1]*0.52,y=rda.env.traits.sig[,2]*0.52,label=rownames(rda.env.traits.sig)),
            colour="black")+
  geom_segment(data = rda.spe.traits,
               aes(x=0,y=0,xend=rda.spe.traits[,1]*0.6,yend=rda.spe.traits[,2]*0.6),
               colour="blue",arrow=arrow(angle = 35,length=unit(0.2,"cm")))+
  geom_text_repel(data = rda.spe.traits,
                  aes(x=rda.spe.traits[,1]*0.62,y=rda.spe.traits[,2]*0.62,label=rownames(rda.spe.traits)),
                  colour="blue")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        title = element_text(size = 15),
        legend.title = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.position = "right",
        panel.grid = element_blank())
p5

#Extract vectors (loadings and significance)
ef<-ef.traits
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

ef_df.traits<-ef_df

rownames(ef_df.traits)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                          "pH","EC","TC","TN","TP",
                          "C_N","C_P","N_P","Ammonium","Nitrate",
                          "Extractable P","Extractable S","Extractable K","Extractable Ca",
                          "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

library(colorRamps)
library(RColorBrewer)
#Combine envfit R2 plot
p4.1<-ggplot(ef_df.traits.fungi,
             aes(y = reorder(rownames(ef_df.traits.fungi), r2),x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1),name = expression(R^2))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100),
    name = "-log10(p-value)")+
  labs(y = "Environmental variable", x = expression("Envfit " * R^2),
       title = "Fungal transcriptomic traits")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",hjust = 0.5),
        #axis.title.y = element_text(size = 15,color = "black"),
        axis.title.y = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15),
        title = element_text(size = 15),
        legend.position = "inside",
        legend.justification.inside = c(0.96,0.5))

p4.1

p6.1<-ggplot(ef_df.traits,
             aes(y = reorder(rownames(ef_df.traits), r2),x = r2))+
  geom_segment(aes(x = 0, xend = r2))+
  geom_point(aes(size = r2,color = -log10(pval)))+
  scale_y_discrete(position = "right")+
  scale_x_reverse(limits=c(1,0)) +
  #scale_x_continuous(limits = c(0,1))+
  scale_size_continuous(limits = c(0,1),name = expression(R^2))+
  theme_bw() +
  #scale_color_gradient(low = "#7F3C8D", high = "#11A579", name = "-log10(pvalue)") +
  scale_color_gradientn(
    colours = colorRampPalette(brewer.pal(9,"YlOrBr")[3:8])(100),
    name = "-log10(p-value)")+
  labs(y = "Environmental variable", x = expression("Envfit " * R^2),
       title = "Bacterial transcriptomic traits")+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title = element_text(size=15),
        title = element_text(size = 15),
        legend.position = "none")

p6.1

library(aplot)

p6.1 %>% insert_right(p4.1)

#correlation####
fungi_traits0<-fungi_g_traits[,c("rib_ENc","tsp_ENc",
                                 "rib_cost_per_aa","tsp_cost_per_aa",
                                 "rib_length","tsp_length",
                                 "rib_GC_per","tsp_GC_per"
                                 #"fungi_gc_genome","fungi_gs"
                                 )]

bact_traits0<-bact_traits[,c("rib_Nc","Nc",
                             "rib_Cost","Cost",
                             "rib_length","length",
                             "rib_GC_per","GC_per"
                             #"GC_metaG","AGS"
)]

colnames(fungi_traits0)<-c("rib_ENc","tsp_ENc",
                           "rib_cost","tsp_cost",
                           "rib_length","tsp_length",
                           "rib_GC","tsp_GC"
                           #"GC","AGS"
                           )
colnames(fungi_traits0)<-paste("fungi_",colnames(fungi_traits0),sep = "")

colnames(bact_traits0)<-c("rib_ENc","tsp_ENc",
                          "rib_cost","tsp_cost",
                          "rib_length","tsp_length",
                          "rib_GC","tsp_GC"
                          #"GC","AGS"
                          )
colnames(bact_traits0)<-paste("bact_",colnames(bact_traits0),sep = "")

rownames(fungi_traits0) == rownames(bact_traits0)

traits_combine<-cbind(fungi_traits0,bact_traits0)

library(Hmisc)
library(reshape2)

t4<-traits_combine

df.cor<-rcorr(as.matrix(t4),type = c("spearman"))
df_r<-df.cor$r
df_p<-df.cor$P
df_r<-as.data.frame(df_r[1:8,9:16])
df_p<-as.data.frame(df_p[1:8,9:16])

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
                                "fungi_rib_GC","fungi_tsp_GC" 
                                #"fungi_GC","fungi_AGS"
                                ),
                     labels = c("Ribosome ENC","Transcript ENC",
                                "Ribosome cost","Transcript cost",
                                "Ribosome length","Transcript length",
                                "Ribosome GC","Transcript GC" 
                                #"Genome GC","Genome Size"
                                ))

cor_data$variable<-factor(cor_data$variable,
                          levels = c("bact_rib_ENc","bact_tsp_ENc",
                                     "bact_rib_cost","bact_tsp_cost",
                                     "bact_rib_length","bact_tsp_length",
                                     "bact_rib_GC","bact_tsp_GC" 
                                     #"bact_GC","bact_AGS"
                                     ),
                          labels = c("Ribosome ENC","Transcript ENC",
                                     "Ribosome cost","Transcript cost",
                                     "Ribosome length","Transcript length",
                                     "Ribosome GC","Transcript GC" 
                                     #"Genome GC","Genome Size"
                                     ))

p1<-ggplot(cor_data,aes(env,variable))+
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
  labs(x="Fungal transcriptomic traits",y="Bacterial transcriptomic traits",
       fill="Correlation",size="Importance(%)")+
  scale_fill_gradientn(colours = c("#7F3C8D", "white","#11A579"),name = "Spearman's rho") +
  scale_size_continuous(range=c(2,7))
p1

#density####
fungi_traits0<-fungi_g_traits[,c("rib_ENc","tsp_ENc",
                                 "rib_cost_per_aa","tsp_cost_per_aa",
                                 "rib_length","tsp_length",
                                 "rib_GC_per","tsp_GC_per"
                                 #"fungi_gc_genome","fungi_gs"
                                 )]

bact_traits0<-bact_traits[,c("rib_Nc","Nc",
                             "rib_Cost","Cost",
                             "rib_length","length",
                             "rib_GC_per","GC_per"
                             #"GC_metaG","AGS"
)]

colnames(fungi_traits0)<-c("Ribosome ENC","Transcript ENC",
                           "Ribosome cost","Transcript cost",
                           "Ribosome length","Transcript length",
                           "Ribosome GC","Transcript GC" 
                           #"Genome GC","Genome Size"
                           )
#colnames(fungi_traits0)<-paste("fungi_",colnames(fungi_traits0),sep = "")

colnames(bact_traits0)<-c("Ribosome ENC","Transcript ENC",
                          "Ribosome cost","Transcript cost",
                          "Ribosome length","Transcript length",
                          "Ribosome GC","Transcript GC" 
                          #"Genome GC","Genome Size"
                          )
#colnames(bact_traits0)<-paste("bact_",colnames(bact_traits0),sep = "")

library(tidyverse)

fungi_trait1<-fungi_traits0 %>% 
  mutate(sample_name=rownames(.)) %>%
  pivot_longer(
    -sample_name,
    names_to = "type",
    values_to = "traits"
  ) %>%
  mutate(Taxa="Fungi")

bact_trait1<-bact_traits0 %>%
  mutate(sample_name=rownames(.)) %>%
  pivot_longer(
    -sample_name,
    names_to = "type",
    values_to = "traits"
  ) %>%
  mutate(Taxa="Bacteria")

fungi_bact_trait<-rbind(fungi_trait1,bact_trait1)

fungi_bact_trait$type<-factor(fungi_bact_trait$type,
                              levels = c("Ribosome ENC","Transcript ENC",
                                         "Ribosome cost","Transcript cost",
                                         "Ribosome length","Transcript length",
                                         "Ribosome GC","Transcript GC" 
                                         #"Genome GC","Genome Size"
                                         ))

library(ggpubr)
library(ggsci)
library(dplyr)
library(rstatix)

stat_df <- fungi_bact_trait %>%
  group_by(type) %>%
  wilcox_test(traits ~ Taxa) %>%         # fungi vs bacteria
  adjust_pvalue(method = "BH") %>%        # FDR correction
  mutate(p_label = paste0("p = ", signif(p.adj, 3))) %>%
  mutate(p_label2 = paste0("italic(p) == ", signif(p.adj, 3)))

max_y <- 1.05 * max(density(fungi_bact_trait$traits)$y)

ggdensity(fungi_bact_trait, x = "traits", fill = "Taxa") +
  facet_wrap(~ type, scales = "free", ncol = 4, nrow = 2) +
  scale_fill_npg() +   # Nature Publishing Group palette
  labs(y = "Density", x = "Transcriptomic traits") +
  geom_text(
    data = stat_df,
    aes(x = -Inf, y = Inf, label = p_label2),
    hjust = -0.1, vjust = 1.5,
    size = 4,
    parse = TRUE
  )+
  theme_bw() +
  theme(
    strip.text = element_text(size = 15),
    strip.background = element_rect(fill = "grey95",linetype = 0),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 15),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 15),
    panel.grid = element_blank(),
    legend.position = "top"
  )
