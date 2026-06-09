
#load data####
#plfa####
plfa<-read_excel("data/plfa/plfa.xlsx",sheet = "Sheet2")
rownames(plfa)<-plfa$sample_name

plfa<-plfa[order(plfa$sample_name),]

plfa$sample_name == metadata$sample_name

metadata_plfa<-cbind(metadata,plfa[2:14])

#soil carbon####
soil_moam<-read_excel("data/soil/soil_pom.xlsx",sheet = "Sheet1")
#str(soil_moam)
soil_moam<-soil_moam[order(soil_moam$sample_name),]
soil_moam<-soil_moam %>% mutate(pom_moam=poc/maoc)
rownames(metadata_plfa) == soil_moam$sample_name
metadata_plfa_carbon<-cbind(metadata_plfa,soil_moam[,2:ncol(soil_moam)])

#traits####
traits_combine<-read.csv("plot_omics/data/traits_combine.csv")
traits_combine<-tibble::column_to_rownames(traits_combine,var = "X")
rownames(metadata_plfa_carbon) == rownames(traits_combine)
metadata_cor<-cbind(metadata_plfa_carbon,traits_combine)
colnames(metadata_cor)
#write.csv(metadata_cor,"data/metadata_cor.csv")

library(tidyverse)
metadata_cor<-read.csv("plot_omics/data/metadata_cor.csv",row.names = 1)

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

#rda####
library(vegan)

#colnames(metadata_cor0)
env.cor<-metadata_cor0[,c("MAT","MAP","Temp.season","Perc.season",
                         "water_content","pH","EC","TC","TN","TP",
                         "C_N","C_P","N_P",
                         "NH4","NO3","AP","AS",
                         "AK","Ca","Mg","Al","Fe","Mn",
                         "plfa_total","plfa_fungi",
                         "plfa_baceria",
                         #"stress_ratio",
                         "plfa_FB",
                         "Total_AS",
                         "MurN",
                         #"GalN_GluN",
                         "F_GluN",
                         "F_GluN_MurN"
)]

colnames(env.cor)

env.cor[c(2:5,7:23)]<-log(env.cor[c(2:5,7:23)]+1)

rda.traits<-rda(env.cor[,c(24:ncol(env.cor))]~.,env.cor[,1:23],scale=TRUE)
anova.cca(rda.traits,step=1000)
anova(rda.traits,by="term",permutations=999)

rda.data.traits<-data.frame(rda.traits$CCA$u[,1:2])
head(rda.data.traits)
rownames(rda.data.traits) == metadata$sample_name
rda.data.traits$Forest_type<-metadata$Forest_type

rda.spe.traits<-data.frame(rda.traits$CCA$v[,1:2])
head(rda.spe.traits)
rownames(rda.spe.traits)
rownames(rda.spe.traits)<-c("Total PLFA","Fungal PLFA",
                            "Bacterial PLFA",
                            #"PLFA stress (cy/pre)",
                            "PLFA F/B",
                            "Total necromass",
                            "Bacterial necromass",
                            #"Necromass GalN/GluN",
                            "Fungal necromass",
                            "Necromass F/B"
)

#envfit
ef.traits<-envfit(rda.traits,env.cor[,1:23],permutations  = 999)
ef.traits
sig_vecs <- data.frame(which(ef.traits$vectors$pvals < 0.05))
rda.env.traits<-data.frame(rda.traits$CCA$biplot[,1:2])
rda.env.traits.sig<-rda.env.traits[rownames(sig_vecs),]

rownames(rda.env.traits)<-c("MAT","MAP",
                            "Temp. Seasonality",
                            "Precip. Seasonality",
                            "Soil moisture",
                            "pH",
                            "EC",
                            "TC","TN","TP",
                            "C_N",
                            "C_P",
                            "N_P",
                            "Ammonium","Nitrate",
                            "P",
                            "S",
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
rda.env.traits.sig.fungi<-rda.env.traits
#rda.env.traits.sig.fungi<-rda.env.traits.sig
rda.spe.traits.fungi<-rda.spe.traits

library(ggrepel)
p1<-ggplot(data = rda.data.traits.fungi,aes(RDA1,RDA2))+
  labs(x=paste("RDA1","(",rda1.traits.fungi,"%",")"),
       y=paste("RDA2","(",rda2.traits.fungi,"%",")"),
       title = "Microbial standing and residual biomass")+
  theme_bw()+
  geom_hline(yintercept = 0,linetype=4,color="grey")+
  geom_vline(xintercept = 0,linetype=4,color="grey")+
  geom_point(data = rda.data.traits.fungi,
             aes(x=RDA1*1.2,y=RDA2*1.2,color=Forest_type),
             size=5,alpha=0.8)+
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
p1

#boxplot####
df_biomass<- metadata_cor0 %>%
  mutate(MurN = MurN /1000,
         F_GluN =  F_GluN/1000) %>%
  select("sample_name","Forest_type",
         "plfa_fungi","plfa_baceria","MurN","F_GluN") %>%
  pivot_longer(names_to = "var",
               cols = c("plfa_fungi","plfa_baceria","MurN","F_GluN")) %>%
  mutate(
    method = case_when(
      var %in% c("plfa_fungi", "plfa_baceria") ~ "PLFA",
      var %in% c("MurN", "F_GluN") ~ "Necromass"
    )
  ) %>%
  mutate(
    taxa = case_when(
      var %in% c("plfa_fungi", "F_GluN") ~ "Fungi",
      var %in% c("MurN", "plfa_baceria") ~ "Bacteria"
    )
  ) %>%
  mutate(
    method_lab = recode(method,
                        "PLFA"      = "PLFA (nmol g\u207B\u00B9)",
                        "Necromass" = "Necromass (g kg\u207B\u00B9)")
  ) %>%
  mutate(method_lab = factor(method_lab,levels = c("PLFA (nmol g\u207B\u00B9)",
                                                   "Necromass (g kg\u207B\u00B9)")))

df_biomass <- metadata_cor0 %>%
  mutate(MurN = MurN / 1000,
         F_GluN = F_GluN / 1000) %>%
  select(sample_name, Forest_type, plfa_fungi, plfa_baceria, MurN, F_GluN) %>%
  pivot_longer(
    cols = c(plfa_fungi, plfa_baceria, MurN, F_GluN),
    names_to = "var"
  ) %>%
  mutate(
    method = case_when(
      var %in% c("plfa_fungi", "plfa_baceria") ~ "PLFA",
      var %in% c("MurN", "F_GluN") ~ "Necromass"
    ),
    taxa = case_when(
      var %in% c("plfa_fungi", "F_GluN") ~ "Fungi",
      var %in% c("MurN", "plfa_baceria") ~ "Bacteria"
    ),
    method_lab = recode(
      method,
      "PLFA" = "PLFA (nmol g-1)",
      "Necromass" = "Necromass (g kg-1)"
    )
  ) %>%
  mutate(
    method_lab = factor(
      method_lab,
      levels = c("PLFA (nmol g-1)", "Necromass (g kg-1)")
    )
  )

my_taxa_col<-c("Bacteria"="#E64B35FF",
               "Fungi"="#4DBBD5FF")

str(df_biomass)
library(ggpubr)
p3<-ggplot(df_biomass, aes(x = taxa, y = value, color = taxa)) +
  stat_boxplot(geom = "errorbar") +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(size =2.5,alpha = 0.8, width = 0.25) +
  scale_color_manual(values = my_taxa_col, name = "Taxa") +
  facet_wrap(~ method_lab, scales = "free_y") +
  stat_compare_means(
    label = "p.format",
    #parse = TRUE,
    method = "wilcox.test",
    label.y.npc = "top"
  )+
  theme_bw() +
  labs(y = NULL, x = NULL) +
  theme(
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title  = element_text(size = 15, color = "black"),
    legend.text = element_text(size = 15, color = "black"),
    legend.title= element_text(size = 15, color = "black"),
    strip.text  = element_text(size = 15, color = "black"),
    legend.position = "right"
  )
p3

#pieplot####

library(dplyr)
library(tidyr)
library(scales)

mean_prop_by_method <- df_biomass %>%
  filter(taxa %in% c("Fungi", "Bacteria")) %>%
  group_by(sample_name, method, taxa) %>%
  summarise(value_taxa = sum(value, na.rm = TRUE), .groups = "drop_last") %>%
  mutate(total_fb = sum(value_taxa, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(prop = if_else(total_fb > 0, value_taxa / total_fb, NA_real_)) %>%
  group_by(method, taxa) %>%
  summarise(
    mean_prop = mean(prop, na.rm = TRUE),
    sd_prop   = sd(prop, na.rm = TRUE),
    n         = sum(!is.na(prop)),
    .groups   = "drop"
  )

mean_prop_by_method

donut_df <- mean_prop_by_method %>%
  mutate(
    method = factor(method, levels = c("PLFA", "Necromass")),
    taxa   = factor(taxa, levels = c("Fungi", "Bacteria")),
    pct    = mean_prop,
    lab    = percent(pct, accuracy = 0.1)
  ) %>%
  group_by(method) %>%
  arrange(method, taxa) %>%
  mutate(ypos = cumsum(pct) - 0.5 * pct) %>%
  ungroup()

#PLFA
donut_df2 <- donut_df %>%
  filter(method == "PLFA") %>%
  arrange(taxa) %>%
  mutate(
    frac = pct / sum(pct),
    ymax = cumsum(frac),
    ymin = ymax - frac,
    ypos = (ymax + ymin) / 2
  )

p4<-ggplot(donut_df2) +
  geom_rect(
    aes(
      xmin = 1.2,   # ⬅️ inner radius → hole size
      xmax = 2.2,   # ⬅️ outer radius
      ymin = ymin,
      ymax = ymax,
      fill = taxa
    ),
    color = "white",
    linewidth = 1
  ) +
  coord_polar(theta = "y") +
  
  geom_text(
    aes(x = 1.7, y = ypos, label = lab),
    size = 5
  ) +
  annotate(
    "text",
    x = 0.6,
    y = 0.5,
    label = "",
    size = 6,
    fontface = "bold"
  )+

  scale_fill_manual(values = my_taxa_col) +
  theme_void() +
  theme(legend.position = "none")
p4

#Necromass
donut_df3 <- donut_df %>%
  filter(method == "Necromass") %>%
  arrange(taxa) %>%
  mutate(
    frac = pct / sum(pct),
    ymax = cumsum(frac),
    ymin = ymax - frac,
    ypos = (ymax + ymin) / 2
  )

p5<-ggplot(donut_df3) +
  geom_rect(
    aes(
      xmin = 1.2,   # ⬅️ inner radius → hole size
      xmax = 2.2,   # ⬅️ outer radius
      ymin = ymin,
      ymax = ymax,
      fill = taxa
    ),
    color = "white",
    linewidth = 1
  ) +
  coord_polar(theta = "y") +
  
  geom_text(
    aes(x = 1.7, y = ypos, label = lab),
    size = 5
  ) +
  annotate(
    "text",
    x = 0.6,
    y = 0.5,
    label = "",
    size = 6,
    fontface = "bold"
  )+
  
  scale_fill_manual(values = my_taxa_col) +
  theme_void() +
  theme(legend.position = "none")
p5

library(patchwork)

p_final <-
  p3 +
  inset_element(
    p4,
    left   = 0.15,
    bottom = 0.55,
    right  = 0.45,
    top    = 0.95,
    align_to = "panel"
  ) +
  inset_element(
    p5,
    left   = 0.55,
    bottom = 0.55,
    right  = 0.85,
    top    = 0.95,
    align_to = "panel"
  )

p_final

#carbon####
#cor
biomass_carbon <- metadata_cor0 %>%
  select(Forest_type, maoc_TC, microC_TC, plfaC_TC) %>%
  pivot_longer(cols = c(microC_TC, plfaC_TC), names_to = "Metric", values_to = "Value") %>%
  mutate(
    type = case_when(
      Metric == "microC_TC" ~ "Necromass C",
      Metric == "plfaC_TC" ~ "PLFA C",
      TRUE ~ NA_character_  
    ),
    type = factor(type, levels = c("PLFA C", "Necromass C"))  
  )

library(ggplot2)

p6<-ggplot(data = biomass_carbon, aes(x = Value, y = maoc_TC)) +
  facet_grid(~type, scales = "free_x") + 
  geom_point(aes(color=Forest_type),
             size = 2) +
  scale_color_manual(values = my_col2)+
  geom_smooth(method = "lm", 
              formula = y~poly(x,2,raw = TRUE),
              se = FALSE) +
  labs(x = "Proportion to total C (%)", y = "MAOC: TC (%)") +
  stat_cor(method = "spearman",
           cor.coef.name = "rho",
           label.x.npc = 0.25,
           label.y.npc = 0.2)+
  theme_bw()+
  theme(legend.position = "none",
        axis.title = element_text(size = 15),
        axis.text = element_text(size = 15),
        strip.background = element_rect(fill = "grey95",
                                        linetype = 0),
        strip.text = element_text(size = 15))
p6

#density####
library(ggpubr)
library(ggsci)

df_CN<- metadata_cor0 %>%
  select("sample_name","Forest_type",
         "maom_cn","pom_cn") %>%
  pivot_longer(names_to = "var",
               cols = c("maom_cn","pom_cn")) %>%
  mutate(
    var2 = case_when(
      var %in% c("maom_cn") ~ "MAOM",
      var %in% c("pom_cn") ~ "POM"
    )
  )

library(geomtextpath)
library(ggsci)
library(ggplot2)
library(ggpubr)
library(gghalves)

p7 <- ggplot(
  df_CN,
  aes(x = var2, y = value, fill = var2)
) +
  geom_half_violin(
    side = "r",
    adjust = 1.2,
    alpha = 0.8,
    color = NA
  ) +
  geom_jitter(
    #aes(color = var2),
    width = 0.1,
    size = 1,
    alpha = 0.5,
    show.legend = FALSE
  ) +
  geom_boxplot(
    width = 0.15,
    outlier.shape = NA,
    position = position_nudge(x = -0.1)
  ) +
  scale_fill_manual(values = c("#F8B62D","#9DCD82"))+
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format"
  ) +
  labs(y = "C: N ratio", x = NULL) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 15),
    strip.background = element_rect(linetype = 0),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 15),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 15),
    legend.position = "none"
  )
p7

#cor####
#Membrane ~ PLFA F/B
library(tidyverse)
#pathway-level1####
#fungi####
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

#bacteria####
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

#Cellwall ~ Necromass F/B####
#mgm
df_cellwall<- metadata_cor1 %>%
  select("sample_name","Forest_type",
         "Cell.wall_mgm_bact","Cell.wall_mgm_fungi",
         "F_GluN_MurN") %>%
  pivot_longer(names_to = "var",
               cols = c("Cell.wall_mgm_bact",
                        "Cell.wall_mgm_fungi")) %>%
  mutate(
    var2 = case_when(
      var %in% c("Cell.wall_mgm_fungi") ~ "Fungi",
      var %in% c("Cell.wall_mgm_bact") ~ "Bacteria"
    )
  )

library(ggpubr)

p9<-ggplot(df_cellwall,
            aes(x = value, y = F_GluN_MurN)) +
  
  ## points
  geom_point(
    aes(color = var2),
    size = 3,
    alpha = 0.85
  ) +
  
  ## linear fit
  geom_smooth(
    aes(color = var2),
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    linewidth = 0.9
  ) +
  
  ## correlation statistics
  stat_cor(
    aes(color = var2),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 4
  ) +
  
  ## facet by fraction
  facet_grid(~ var2, scales = "free_x") +
  
  ## restrained Nature-style palette
  scale_color_manual(
    values = my_taxa_col
  ) +
  
  labs(
    x = "Cell wall synthesis - Metagenomic",
    y = "Necromass F/B"
  ) +
  
  theme_classic() +
  theme(
    axis.text  = element_text(size = 15, color = "black"),
    axis.title = element_text(size = 15, color = "black"),
    strip.text = element_text(size = 15, color = "black"),
    strip.background = element_blank(),
    legend.position = "none"
  )
p9

#tsp
df_cellwall1<- metadata_cor1 %>%
  select("sample_name","Forest_type",
         "Cell.wall_tsp_bact","Cell.wall_tsp_fungi",
         "F_GluN_MurN") %>%
  pivot_longer(names_to = "var",
               cols = c("Cell.wall_tsp_bact",
                        "Cell.wall_tsp_fungi")) %>%
  mutate(
    var2 = case_when(
      var %in% c("Cell.wall_tsp_fungi") ~ "Fungi",
      var %in% c("Cell.wall_tsp_bact") ~ "Bacteria"
    )
  )

library(ggpubr)

p9.2<-ggplot(df_cellwall1,
           aes(x = value, y = F_GluN_MurN)) +
  
  ## points
  geom_point(
    aes(color = var2),
    size = 3,
    alpha = 0.85
  ) +
  
  ## linear fit
  geom_smooth(
    aes(color = var2),
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    linewidth = 0.9
  ) +
  
  ## correlation statistics
  stat_cor(
    aes(color = var2),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 4
  ) +
  
  ## facet by fraction
  facet_grid(~ var2, scales = "free_x") +
  
  ## restrained Nature-style palette
  scale_color_manual(
    values = my_taxa_col
  ) +
  
  labs(
    x = "Cell wall synthesis - Metatranscriptomic",
    y = "Necromass F/B"
  ) +
  
  theme_classic() +
  theme(
    axis.text  = element_text(size = 15, color = "black"),
    axis.title = element_text(size = 15, color = "black"),
    strip.text = element_text(size = 15, color = "black"),
    strip.background = element_blank(),
    legend.position = "none"
  )
p9.2

#Membrane ~ PLFA F/B####
#mgm
df_membrane<- metadata_cor1 %>%
  select("sample_name","Forest_type",
         "Membrane_mgm_bact","Membrane_mgm_fungi",
         "plfa_FB") %>%
  pivot_longer(names_to = "var",
               cols = c("Membrane_mgm_bact",
                        "Membrane_mgm_fungi")) %>%
  mutate(
    var2 = case_when(
      var %in% c("Membrane_mgm_fungi") ~ "Fungi",
      var %in% c("Membrane_mgm_bact") ~ "Bacteria"
    )
  )

library(ggpubr)

p11<-ggplot(df_membrane,
       aes(x = value, y = plfa_FB)) +
  
  ## points
  geom_point(
    aes(color = var2),
    size = 3,
    alpha = 0.85
  ) +
  
  ## linear fit
  geom_smooth(
    aes(color = var2),
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    linewidth = 0.9
  ) +
  
  ## correlation statistics
  stat_cor(
    aes(color = var2),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 4
  ) +
  
  ## facet by fraction
  facet_grid(~ var2, scales = "free_x") +
  
  ## restrained Nature-style palette
  scale_color_manual(
    values = my_taxa_col
  ) +
  
  labs(
    x = "Membrane synthesis - Metagenomic",
    y = "PLFA F/B"
  ) +
  
  theme_classic() +
  theme(
    axis.text  = element_text(size = 15, color = "black"),
    axis.title = element_text(size = 15, color = "black"),
    strip.text = element_text(size = 15, color = "black"),
    strip.background = element_blank(),
    legend.position = "none"
  )
p11

#tsp
df_membrane1<- metadata_cor1 %>%
  select("sample_name","Forest_type",
         "Membrane_tsp_bact","Membrane_tsp_fungi",
         "plfa_FB") %>%
  pivot_longer(names_to = "var",
               cols = c("Membrane_tsp_bact",
                        "Membrane_tsp_fungi")) %>%
  mutate(
    var2 = case_when(
      var %in% c("Membrane_tsp_fungi") ~ "Fungi",
      var %in% c("Membrane_tsp_bact") ~ "Bacteria"
    )
  )

library(ggpubr)

p12<-ggplot(df_membrane1,
       aes(x = value, y = plfa_FB)) +
  
  ## points
  geom_point(
    aes(color = var2),
    size = 3,
    alpha = 0.85
  ) +
  
  ## linear fit
  geom_smooth(
    aes(color = var2),
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    linewidth = 0.9
  ) +
  
  ## correlation statistics
  stat_cor(
    aes(color = var2),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 4
  ) +
  
  ## facet by fraction
  facet_grid(~ var2, scales = "free_x") +
  
  ## restrained Nature-style palette
  scale_color_manual(
    values = my_taxa_col
  ) +
  
  labs(
    x = "Membrane synthesis - Metaranscriptomic",
    y = "PLFA F/B"
  ) +
  
  theme_classic() +
  theme(
    axis.text  = element_text(size = 15, color = "black"),
    axis.title = element_text(size = 15, color = "black"),
    strip.text = element_text(size = 15, color = "black"),
    strip.background = element_blank(),
    legend.position = "none"
  )
p12

#PLFA ~ maoc
p13<-ggplot(metadata_cor0,
           aes(x = plfa_FB, y = maoc_TC)) +
  
  ## points
  geom_point(
    aes(color = Forest_type),
    size = 3,
    alpha = 0.85
  ) +
  scale_color_manual(values = my_col2)+
  ## linear fit
  geom_smooth(
    #aes(color = var2),
    method = "lm",
    #formula = y ~ poly(x,2,raw = TRUE),
    se = FALSE,
    linewidth = 0.9
  ) +
  
  ## correlation statistics
  stat_cor(
    #aes(color = var2),
    method = "spearman",
    label.x.npc = "middle",
    label.y.npc = "top",
    size = 4
  ) +
  
  labs(
    x = "PLFA F/B",
    y = "MAOC relative to total C (%)"
  ) +
  
  theme_classic() +
  theme(
    axis.text  = element_text(size = 15, color = "black"),
    axis.title = element_text(size = 15, color = "black"),
    strip.text = element_text(size = 15, color = "black"),
    strip.background = element_blank(),
    legend.position = "none"
  )
p13

#necromass ~ maoc
p14<-ggplot(metadata_cor0,
            aes(x = F_GluN_MurN, y = maoc_TC)) +
  
  ## points
  geom_point(
    aes(color = Forest_type),
    size = 3,
    alpha = 0.85
  ) +
  scale_color_manual(values = my_col2)+
  ## linear fit
  geom_smooth(
    #aes(color = var2),
    method = "lm",
    formula = y ~ poly(x,2,raw = TRUE),
    se = FALSE,
    linewidth = 0.9
  ) +
  
  ## correlation statistics
  stat_cor(
    #aes(color = var2),
    method = "spearman",
    label.x.npc = "middle",
    label.y.npc = "top",
    size = 4
  ) +
  
  labs(
    x = "Necromass F/B",
    y = "MAOC relative to total C (%)"
  ) +
  
  theme_classic() +
  theme(
    axis.text  = element_text(size = 15, color = "black"),
    axis.title = element_text(size = 15, color = "black"),
    strip.text = element_text(size = 15, color = "black"),
    strip.background = element_blank(),
    legend.position = "right"
  )
p14

#sem####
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

#Soil
##soil properties
env.pc2<-env.pc[5:23]
env.pca<-prcomp(env.pc2,center = TRUE,scale. = TRUE)
summary(env.pca)
df.pca_soil<-data.frame(env.pca$x)
colnames(df.pca_soil) <- paste(colnames(df.pca_soil),"soil",sep = "_")

rownames(df.pca_climate) == rownames(metadata_cor1)
rownames(df.pca_soil) == rownames(metadata_cor1)

metadata_cor1<-cbind(metadata_cor1,df.pca_climate,df.pca_soil)
colnames(metadata_cor1)

env.cor<-metadata_cor1 %>%
  dplyr::select("pH","MAT","maom_perc","AP","AS",
                "bact_AGS","fungi_tsp_length","bact_tsp_GC",
                "Membrane_mgm_bact","Membrane_tsp_bact",
                "Membrane_mgm_fungi","Membrane_tsp_fungi",
                "Cell.wall_mgm_bact","Cell.wall_tsp_bact",
                "Cell.wall_mgm_fungi","Cell.wall_tsp_fungi",
                "plfa_FB","F_GluN_MurN","maoc_TC",
                "PC1_climate","PC1_soil","PC2_soil")

lipid_vars <- env.cor[, c(
  "Membrane_mgm_bact",
  "Membrane_tsp_bact",
  "Membrane_mgm_fungi",
  "Membrane_tsp_fungi"
)]

lipid_pca <- prcomp(scale(lipid_vars))
env.cor$Membrane_PC1 <- lipid_pca$x[,1]

env.sem <- env.cor %>%
  mutate(across(
    where(is.numeric),
    ~ as.numeric(scale(.x))
  ))

sapply(env.sem, class)

#baseline model####

library(tidyverse)
library(piecewiseSEM)
library(lme4)      # 如果后面需要混合效应
library(dplyr)

sem_env2 <- psem(
  lm(maoc_TC ~ PC1_climate + PC1_soil + PC2_soil, data = env.sem)
)

summary(sem_env2)

#microbe traits model####
sem_mod_final6 <- psem(
  
  # 环境 → 细菌策略
  lm(Cell.wall_tsp_bact ~ PC1_climate + PC1_soil + PC2_soil + fungi_tsp_length, data = env.sem),
  
  # 细菌 + 环境 → 真菌
  lm(fungi_tsp_length ~ PC1_climate + PC1_soil + PC2_soil, data = env.sem),
  
  # 膜脂：微生物耦合 + 温度 + pH
  lm(Membrane_tsp_fungi ~ fungi_tsp_length + PC1_climate + PC1_soil + PC2_soil,
     data = env.sem),
  
  # 群落结构
  lm(plfa_FB ~ Membrane_tsp_fungi + fungi_tsp_length + PC1_climate + PC1_soil + PC2_soil ,
     data = env.sem),
  
  # 微生物残体
  lm(F_GluN_MurN ~ Cell.wall_tsp_bact + fungi_tsp_length +  PC1_climate + PC1_soil + PC2_soil,
     data = env.sem),
  
  # MAOC：微生物 + 气候 + pH
  lm(maoc_TC ~ plfa_FB + F_GluN_MurN + PC1_climate + Cell.wall_tsp_bact + Membrane_tsp_fungi+ fungi_tsp_length + PC1_soil + PC2_soil ,
     data = env.sem)
)

summary(sem_mod_final6)
dSep(sem_mod_final6)
