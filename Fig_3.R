
#MCOA####
library(ggplot2)
library(ggpubr)
library(ggrepel)
#fungi####
df.sum<-data.frame(sum=colSums(fungi_mgm.ko),
                   id=colnames(fungi_mgm.ko))
df.sum<-df.sum[df.sum$sum>0,]
fungi_mgm.ko1<-fungi_mgm.ko[colnames(fungi_mgm.ko) %in% df.sum$id]
otu0<-fungi_mgm.ko1

df.sum<-data.frame(sum=colSums(fungi_tsp.ko),
                   id=colnames(fungi_tsp.ko))
df.sum<-df.sum[df.sum$sum>0,]
fungi_tsp.ko1<-fungi_tsp.ko[colnames(fungi_tsp.ko) %in% df.sum$id]
otu1<-fungi_tsp.ko1

load("submission2/data/mcoa/fungi_function_Mcoa.Rdata")

df4_function.fungi<-df4_function.fungi[df4_function.fungi$Axis2 > -2,]

#add contour line
library(mgcv)
library(metR)
fit_MAT <- gam(MAT ~ s(Axis1, Axis2), data = df4_function.fungi)

# Predict over a grid
grid <- expand.grid(
  Axis1 = seq(min(df4_function.fungi$Axis1), 
              max(df4_function.fungi$Axis1), length = 100),
  Axis2 = seq(min(df4_function.fungi$Axis2), 
              max(df4_function.fungi$Axis2), length = 100)
)
grid$MAT <- predict(fit_MAT, newdata = grid)

p1 <- ggplot(df4_function.fungi) +
  geom_point(
    aes(x = Axis1, y = Axis2, 
        colour = Forest_type, 
        shape = type_2),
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
  scale_shape_manual(values = c(17,15),name = "Method") +
  labs(x = "MCOA1(24.13%)",y = "MCOA2(17.97%)",
       title = "Fungal functional composition") +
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
df.sum<-data.frame(sum=colSums(bact_mgm.ko),
                   id=colnames(bact_mgm.ko))
df.sum<-df.sum[df.sum$sum>0,]
bact_mgm.ko1<-bact_mgm.ko[colnames(bact_mgm.ko) %in% df.sum$id]
otu0<-bact_mgm.ko1

df.sum<-data.frame(sum=colSums(bact_tsp.ko),
                   id=colnames(bact_tsp.ko))
df.sum<-df.sum[df.sum$sum>0,]
bact_tsp.ko1<-bact_tsp.ko[colnames(bact_tsp.ko) %in% df.sum$id]
otu1<-bact_tsp.ko1

load("submission2/data/mcoa/bact_function_Mcoa.Rdata")

df4_function.bact<-df4_function.bact[df4_function.bact$Axis1 < 3,]

##add contour lin
library(mgcv)
library(metR)
fit_pH <- gam(pH ~ s(Axis1, Axis2), data = df4_function.bact)

grid <- expand.grid(
  Axis1 = seq(min(df4_function.bact$Axis1), 
              max(df4_function.bact$Axis1), length = 100),
  Axis2 = seq(min(df4_function.bact$Axis2),
              max(df4_function.bact$Axis2), length = 100)
)
grid$pH <- predict(fit_pH, newdata = grid)

p2 <- ggplot(df4_function.bact) +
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
  scale_shape_manual(values = c(17,15),name = "Method") +
  labs(x = "MCOA1(41.04%)",
       y = "MCOA2(15.29%)",
       title = "Bacterial functional composition"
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

#Radarplot#####
#pcoa and envfit####
#fungi####

library(ggplot2)
library(ggpubr)
library(ggrepel)
library(tidyverse)

###############################   KO
#Metatgenome
#calculate distance matrix
otu<-fungi_mgm.ko
set.seed(315)
taxa.dist<-vegdist(data.frame(otu),method = 'bray')

#cmdscale function
taxa.pc<-cmdscale(taxa.dist,k=(nrow(otu)-1),eig = TRUE)
eig<-taxa.pc$eig
taxa.pc1<-(eig[1]*100/sum(eig))
taxa.pc2<-(eig[2]*100/sum(eig))

#subset environmental data table
env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:4,7:23)]<-log(env.sub[c(2:4,7:23)]+1)

colnames(env.sub)<-c("MAT","MAP",
                     "Temp Seasonality","Precip Seasonality","Soil Moisture",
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

rownames(ef_df.metaG.ko.fungi)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                                  "pH","EC","TC","TN","TP",
                                  "C_N","C_P","N_P","Ammonium","Nitrate",
                                  "Extractable P","Extractable S","Extractable K","Extractable Ca",
                                  "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#Metatranscriptome
#calculate distance matrix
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
                     "Temp Seasonality","Precip Seasonality","Soil Moisture",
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

rownames(ef_df.metaT.ko.fungi)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                                  "pH","EC","TC","TN","TP",
                                  "C_N","C_P","N_P","Ammonium","Nitrate",
                                  "Extractable P","Extractable S","Extractable K","Extractable Ca",
                                  "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#combine envfit results

ef_df.metaG.ko.fungi<-ef_df.metaG.ko.fungi %>%
  mutate(Method = "Metagenomic",
         Taxa = "Fungi",
         env = rownames(.))

ef_df.metaT.ko.fungi<-ef_df.metaT.ko.fungi %>%
  mutate(Method = "Metatranscriptomic",
         Taxa = "Fungi",
         env = rownames(.))

fungi_ko_envfit<-rbind(ef_df.metaG.ko.fungi,ef_df.metaT.ko.fungi)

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
                     "Temp Seasonality","Precip Seasonality","Soil Moisture",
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

rownames(ef_df.metaG.ko)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                            "pH","EC","TC","TN","TP",
                            "C_N","C_P","N_P","Ammonium","Nitrate",
                            "Extractable P","Extractable S","Extractable K","Extractable Ca",
                            "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#Metatranscriptome
#calculate distance matrix
otu<-log1p(bact_tsp.ko)
set.seed(315)
taxa.dist<-vegdist(data.frame(otu),method = 'bray')

#cmdscale function
taxa.pc<-cmdscale(taxa.dist,k=(nrow(otu)-1),eig = TRUE)
eig<-taxa.pc$eig
taxa.pc1<-(eig[1]*100/sum(eig))
taxa.pc2<-(eig[2]*100/sum(eig))

#subset environmental data table
env.sub<-metadata[,c("MAT","MAP","Temp.season","Perc.season","water_content",
                     "pH","EC","TC","TN","TP","C_N","C_P","N_P","NH4","NO3","AP","AS","AK",
                     "Ca","Mg","Al","Fe","Mn")]

env.sub[c(2:4,7:23)]<-log(env.sub[c(2:4,7:23)]+1)

colnames(env.sub)<-c("MAT","MAP",
                     "Temp Seasonality","Precip Seasonality","Soil Moisture",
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

rownames(ef_df.metaT.ko)<-c("MAT","MAP","Temp.season","Perc.season","Soil Moisture",
                            "pH","EC","TC","TN","TP",
                            "C_N","C_P","N_P","Ammonium","Nitrate",
                            "Extractable P","Extractable S","Extractable K","Extractable Ca",
                            "Extractable Mg","Extractable Al","Extractable Fe","Extractable Mn")

#combine envfit results

ef_df.metaG.ko<-ef_df.metaG.ko %>%
  mutate(Method = "Metagenomic",
         Taxa = "Bacteria",
         env = rownames(.))

ef_df.metaT.ko<-ef_df.metaT.ko %>%
  mutate(Method = "Metatranscriptomic",
         Taxa = "Bacteria",
         env = rownames(.))

bact_ko_envfit<-rbind(ef_df.metaG.ko,ef_df.metaT.ko)

#save(fungi_ko_envfit,bact_ko_envfit,file = "submission2/data/envfit/ko_envfit2.Rdata")

#fungi####
library(dplyr)
library(tidyverse)

load("submission2/data/envfit/ko_envfit2.Rdata")

fungi_ko_envfit0 <- fungi_ko_envfit %>%
  filter(
    env %in% c(
      "MAT", "MAP", "Temp.season", "Perc.season",
      "pH", "Extractable Ca", "Extractable Al",
      "Extractable P", "Extractable S"
    )
  )

fungi_ko_envfit0 <- fungi_ko_envfit0 %>%
  mutate(env=str_replace(env,"Extractable Ca","Ca")) %>%
  mutate(env=str_replace(env,"Extractable Al","Al")) %>%
  mutate(env=str_replace(env,"Extractable P","P")) %>%
  mutate(env=str_replace(env,"Extractable S","S"))

data <- fungi_ko_envfit0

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

p3 <- ggplot() +
  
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
  ggtitle("Envfit (R²)-Fungal functional composition") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 15),
    legend.title = element_text(size = 15),
    legend.text  = element_text(size = 15)
  )

p3

#bacteria####
bact_ko_envfit0 <- bact_ko_envfit %>%
  filter(
    env %in% c(
      "MAT", "MAP", "Temp.season", "Perc.season",
      "pH", "Extractable Ca", "Extractable Al",
      "Extractable P", "Extractable S"
    )
  )

bact_ko_envfit0 <- bact_ko_envfit0 %>%
  mutate(env=str_replace(env,"Extractable Ca","Ca")) %>%
  mutate(env=str_replace(env,"Extractable Al","Al")) %>%
  mutate(env=str_replace(env,"Extractable P","P")) %>%
  mutate(env=str_replace(env,"Extractable S","S"))

data <- bact_ko_envfit0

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

p4 <- ggplot() +
  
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
  ggtitle("Envfit (R²)-Bacterial functional composition") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 15),
    legend.title = element_text(size = 15),
    legend.text  = element_text(size = 15)
  )

p4

#Heatmap####

#bacteria####
#metagenome####
#KO heatmap###
library(psych)
library(tidyverse)

env.tmp1<-metadata[,c("MAT","MAP","Temp.season","Perc.season",
                      "pH","AP","Ca","AS","Al")]

env.tmp2 <- bact_mgm.cog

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
                    levels = c("MAT","MAP","Temp.season","Perc.season",
                               "pH","AP","Ca","AS","Al"))

cor.out0$X<- factor(cor.out0$X, 
                    labels = c("MAT","MAP","Temp. Seasonality","Perc. Seasonality",
                               "pH","Extractable P",
                               "Extractable Ca","Extractable S","Extractable Al"))

cor.out0$Y_2 <- "COGs"

cor.out0$Y_2 <- factor(cor.out0$Y_2,labels = c("COGs"))

library(dplyr)
library(tidyr)
library(ggplot2)

cor.out0 <- cor.out0 %>%
  unite(Y, Y_1, remove = FALSE)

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

p5<- ggplot(cor.out0, aes(Y,X)) +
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
  labs(title = "Bacteria-Metagenomic")+
  theme_bw(base_size = 15) +
  theme(
    strip.text = element_text(size = 15),
    strip.background = element_rect(fill = "grey95", color = NA),
    panel.spacing = unit(0.08, "lines"),
    
    axis.title = element_blank(),
    axis.text.x = element_text(size = 15, angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 15),
    axis.ticks = element_blank(),
    
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
    panel.grid = element_blank(),
    
    plot.title = element_text(size = 15,
                              #face = "bold",
                              hjust = 0),
    
    legend.title = element_text(size = 15),
    legend.text  = element_text(size = 15),
    legend.position = "right"
  )
p5

#metatranscriptome####
library(psych)
library(tidyverse)

env.tmp1<-metadata[,c("MAT","MAP","Temp.season","Perc.season",
                      "pH","AP","Ca","AS","Al")]

env.tmp2 <- bact_tsp.cog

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
                    levels = c("MAT","MAP","Temp.season","Perc.season",
                               "pH","AP","Ca","AS","Al"))

cor.out0$X<- factor(cor.out0$X, 
                    labels = c("MAT","MAP","Temp. Seasonality","Perc. Seasonality",
                               "pH","Extractable P",
                               "Extractable Ca","Extractable S","Extractable Al"))


cor.out0$Y_2 <- "COGs"

cor.out0$Y_2 <- factor(cor.out0$Y_2,labels = c("COGs"))

library(dplyr)
library(tidyr)
library(ggplot2)

cor.out0 <- cor.out0 %>%
  unite(Y, Y_1, remove = FALSE)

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

p6<- ggplot(cor.out0, aes(Y,X)) +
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
  labs(title = "Bacteria-Metatranscriptomic")+
  theme_bw(base_size = 15) +
  theme(
    strip.text = element_text(size = 15),
    strip.background = element_rect(fill = "grey95", color = NA),
    panel.spacing = unit(0.08, "lines"),
    
    axis.title = element_blank(),
    axis.text.x = element_text(size = 15, angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 15),
    axis.ticks = element_blank(),
    
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
    panel.grid = element_blank(),
    
    plot.title = element_text(size = 15,
                              #face = "bold",
                              hjust = 0),
    
    legend.title = element_text(size = 15),
    legend.text  = element_text(size = 15),
    legend.position = "right"
  )
p6

#fungi####
#Metagenome####
library(psych)
library(tidyverse)

env.tmp1<-metadata[,c("MAT","MAP","Temp.season","Perc.season",
                      "pH","AP","Ca","AS","Al")]

env.tmp2 <- fungi_mgm.cog

spman.d12 = fungi_mgm.cogspman.d12 = corr.test(env.tmp1, env.tmp2,use="pairwise",method="spearman",adjust="fdr",alpha=.05,ci=FALSE)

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
                    levels = c("MAT","MAP","Temp.season","Perc.season",
                               "pH","AP","Ca","AS","Al"))

cor.out0$X<- factor(cor.out0$X, 
                    labels = c("MAT","MAP","Temp. Seasonality","Perc. Seasonality",
                               "pH","Extractable P",
                               "Extractable Ca","Extractable S","Extractable Al"))

cor.out0$Y_2 <- "COGs"

cor.out0$Y_2 <- factor(cor.out0$Y_2,labels = c("COGs"))

library(dplyr)
library(tidyr)
library(ggplot2)

cor.out0 <- cor.out0 %>%
  unite(Y, Y_1, remove = FALSE)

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

p7<- ggplot(cor.out0, aes(Y,X)) +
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
  labs(title = "Fungi-Metagenomic")+
  theme_bw(base_size = 15) +
  theme(
    strip.text = element_text(size = 15),
    strip.background = element_rect(fill = "grey95", color = NA),
    panel.spacing = unit(0.08, "lines"),
    
    axis.title = element_blank(),
    axis.text.x = element_text(size = 15, angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 15),
    axis.ticks = element_blank(),
    
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
    panel.grid = element_blank(),
    
    plot.title = element_text(size = 15,
                              #face = "bold",
                              hjust = 0),
    
    legend.title = element_text(size = 15),
    legend.text  = element_text(size = 15),
    legend.position = "right"
  )
p7

#Metatranscriptome####
library(psych)
library(tidyverse)

env.tmp1<-metadata[,c("MAT","MAP","Temp.season","Perc.season",
                      "pH","AP","Ca","AS","Al")]

env.tmp2 <- fungi_tsp.cog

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
                    levels = c("MAT","MAP","Temp.season","Perc.season",
                               "pH","AP","Ca","AS","Al"))

cor.out0$X<- factor(cor.out0$X, 
                    labels = c("MAT","MAP","Temp. Seasonality","Perc. Seasonality",
                               "pH","Extractable P",
                               "Extractable Ca","Extractable S","Extractable Al"))

cor.out0$Y_2 <- "COGs"

cor.out0$Y_2 <- factor(cor.out0$Y_2,labels = c("COGs"))

library(dplyr)
library(tidyr)
library(ggplot2)

cor.out0 <- cor.out0 %>%
  unite(Y, Y_1, remove = FALSE)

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

p8<- ggplot(cor.out0, aes(Y,X)) +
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
  labs(title = "Fungi-Metatranscriptomic")+
  theme_bw(base_size = 15) +
  theme(
    strip.text = element_text(size = 15),
    strip.background = element_rect(fill = "grey95", color = NA),
    panel.spacing = unit(0.08, "lines"),
    
    axis.title = element_blank(),
    axis.text.x = element_text(size = 15, angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 15),
    axis.ticks = element_blank(),
    
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
    panel.grid = element_blank(),
    
    plot.title = element_text(size = 15,
                              #face = "bold",
                              hjust = 0),
    
    legend.title = element_text(size = 15),
    legend.text  = element_text(size = 15),
    legend.position = "right"
  )
p8

library(patchwork)

p5 / p6 / p7 / p8

#Function####

library(rcompanion)

#Fungi
load("data/mcoa/fungi_function_Mcoa.Rdata")

df4_function.fungi<-df4_function.fungi[df4_function.fungi$Axis2 > -2,]

scheirerRayHare(Axis1 ~ type_2 + Forest_type + type_1:Forest_type,
                data = df4_function.fungi)

scheirerRayHare(Axis2 ~ type_2 + Forest_type + type_1:Forest_type,
                data = df4_function.fungi)

#Bacteria
load("data/mcoa/bact_function_Mcoa.Rdata")

df4_function.bact<-df4_function.bact[df4_function.bact$Axis1 < 3,]

scheirerRayHare(Axis1 ~ type_2 + Forest_type + type_1:Forest_type,
                data = df4_function.bact)

scheirerRayHare(Axis2 ~ type_2 + Forest_type + type_1:Forest_type,
                data = df4_function.bact)
