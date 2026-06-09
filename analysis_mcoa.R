
#Taxonomy####
#fungi####
#mcoa####
df.sum<-data.frame(sum=colSums(fungi_asv0),
                   id=colnames(fungi_asv0))
df.sum<-df.sum[df.sum$sum>0,]
fungi_asv1<-fungi_asv0[colnames(fungi_asv0) %in% df.sum$id]
otu0<-decostand(fungi_asv1,method = "total")

df.sum<-data.frame(sum=colSums(fungi_mgm_taxa0),
                   id=colnames(fungi_mgm_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
fungi_mgm_taxa1<-fungi_mgm_taxa0[colnames(fungi_mgm_taxa0) %in% df.sum$id]
otu1<-decostand(fungi_mgm_taxa1,method = "total")

df.sum<-data.frame(sum=colSums(fungi_tsp_taxa0),
                   id=colnames(fungi_tsp_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
fungi_tsp_taxa1<-fungi_tsp_taxa0[colnames(fungi_tsp_taxa0) %in% df.sum$id]
otu2<-decostand(fungi_tsp_taxa1,method = "total")

otu0<-data.frame(t(otu0))
otu1<-data.frame(t(otu1))
otu2<-data.frame(t(otu2))

SA<-list("Metabarcoding" = otu0,
         "Metagenomic" = otu1,
         "Metatranscriptomic" = otu2)

#####   Cluster
layout(matrix(1:5, 1, 5))
par(mar = c(2, 1, 0.1, 5))
for (df in SA) {
  d <- dist(t(df))
  hcl <- hclust(d)
  dend <- as.dendrogram(hcl)
  plot(dend, horiz = TRUE)
}

#####MCOA  
library(omicade4)
library(splitstackshape)
mcoin <- mcia(SA, cia.nf = 2, cia.scan = FALSE, nsc = TRUE)
mcoin

summary(mcoin)

mcoin$mcoa

names(mcoin$mcoa)

mcoin$mcoa$pseudoeig

mcoin$mcoa$RV

#
type <- colnames(SA$ko)
type

plot(mcoin, axes = 1:2, phenovec = type, sample.lab = FALSE, df.color = 1:3)

# 
df1 <- as.data.frame(mcoin$mcoa$pseudoeig)
names(df1) <- "eig"
df1$relative <- df1$eig/sum(df1$eig)
df1$number <- 1:nrow(df1)

#
df2 <- as.data.frame(mcoin$mcoa$cov2)
df2$type <- rownames(df2)

#
df3 <- as.data.frame(mcoin$mcoa$Tli)
df3$type <- rownames(df3)
df3 <- cSplit(df3,"type", sep = ".")
df3$sample_name <- df3$type_1
df3$dataset <- df3$type_2

df4 <- merge(df3, metadata, by = "sample_name")

df5 <- as.data.frame(mcoin$mcoa$SynVar)
rownames(df5)==metadata$sample_name
df5<-cbind(df5,metadata)

save(df4,file = "submission2/data/mcoa/fungi_com_Mcoa.Rdata")

#bacteria####
df.sum<-data.frame(sum=colSums(bac_asv0_gtdb),
                   id=colnames(bac_asv0_gtdb))
df.sum<-df.sum[df.sum$sum>0,]
bac_asv1<-bac_asv0_gtdb[colnames(bac_asv0_gtdb) %in% df.sum$id]
otu0<-decostand(bac_asv1,method = "total")

df.sum<-data.frame(sum=colSums(bact_mgm_taxa0),
                   id=colnames(bact_mgm_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
bact_mgm_taxa1<-bact_mgm_taxa0[colnames(bact_mgm_taxa0) %in% df.sum$id]
otu1<-decostand(bact_mgm_taxa1,method = "total")

df.sum<-data.frame(sum=colSums(bact_tsp_taxa0),
                   id=colnames(bact_tsp_taxa0))
df.sum<-df.sum[df.sum$sum>0,]
bact_tsp_taxa1<-bact_tsp_taxa0[colnames(bact_tsp_taxa0) %in% df.sum$id]
otu2<-decostand(bact_tsp_taxa1,method = "total")

otu0<-data.frame(t(otu0))
otu1<-data.frame(t(otu1))
otu2<-data.frame(t(otu2))

SA<-list("Metabarcoding" = otu0,
         "Metagenomic" = otu1,
         "Metatranscriptomic" = otu2)

#Cluster
layout(matrix(1:5, 1, 5))
par(mar = c(2, 1, 0.1, 5))
for (df in SA) {
  d <- dist(t(df))
  hcl <- hclust(d)
  dend <- as.dendrogram(hcl)
  plot(dend, horiz = TRUE)
}

#mcoa####
library(omicade4)
library(splitstackshape)
mcoin <- mcia(SA, cia.nf = 2, cia.scan = FALSE, nsc = TRUE) 
mcoin

summary(mcoin)

mcoin$mcoa

names(mcoin$mcoa)

mcoin$mcoa$pseudoeig

mcoin$mcoa$RV

#
type <- colnames(SA$ko)
type

plot(mcoin, axes = 1:2, phenovec = type, sample.lab = FALSE, df.color = 1:3)

# 
df1 <- as.data.frame(mcoin$mcoa$pseudoeig)
names(df1) <- "eig"
df1$relative <- df1$eig/sum(df1$eig)
df1$number <- 1:nrow(df1)

#
df2 <- as.data.frame(mcoin$mcoa$cov2)
df2$type <- rownames(df2)

#
df3 <- as.data.frame(mcoin$mcoa$Tli)
df3$type <- rownames(df3)
df3 <- cSplit(df3,"type", sep = ".")
df3$sample_name <- df3$type_1
df3$dataset <- df3$type_2

df4 <- merge(df3, metadata, by = "sample_name")

df5 <- as.data.frame(mcoin$mcoa$SynVar)
rownames(df5)==metadata$sample_name
df5<-cbind(df5,metadata)

df1_bac<-df1
df2_bac<-df2
df3_bac<-df3
df4_bac<-df4
df5_bac<-df5

mcoin_bac<-mcoin

save(df4_bac,file = "submission2/data/mcoa/bac_com_Mcoa-20260609.Rdata")

#Functions####
#fungi####
#mcoa####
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

otu0<-data.frame(t(otu0))
otu1<-data.frame(t(otu1))

SA<-list("Metagenomic" = otu0,
         "Metatranscriptomic" = otu1)

#####   Cluster
layout(matrix(1:5, 1, 5))
par(mar = c(2, 1, 0.1, 5))
for (df in SA) {
  d <- dist(t(df))
  hcl <- hclust(d)
  dend <- as.dendrogram(hcl)
  plot(dend, horiz = TRUE)
}

#####MCOA  
library(omicade4)
library(splitstackshape)
mcoin <- mcia(SA, cia.nf = 2, cia.scan = FALSE, nsc = TRUE) 
mcoin

summary(mcoin)

mcoin$mcoa

names(mcoin$mcoa)

mcoin$mcoa$pseudoeig

mcoin$mcoa$RV

#
type <- colnames(SA$ko)
type

plot(mcoin, axes = 1:2, phenovec = type, sample.lab = FALSE, df.color = 1:2)

# 
df1 <- as.data.frame(mcoin$mcoa$pseudoeig)
names(df1) <- "eig"
df1$relative <- df1$eig/sum(df1$eig)
df1$number <- 1:nrow(df1)

#
df2 <- as.data.frame(mcoin$mcoa$cov2)
df2$type <- rownames(df2)

#
df3 <- as.data.frame(mcoin$mcoa$Tli)
df3$type <- rownames(df3)
df3 <- cSplit(df3,"type", sep = ".")
df3$sample_name <- df3$type_1
df3$dataset <- df3$type_2

df4 <- merge(df3, metadata, by = "sample_name")

df5 <- as.data.frame(mcoin$mcoa$SynVar)
rownames(df5)==metadata$sample_name
df5<-cbind(df5,metadata)

df1_function.fungi<-df1
df2_function.fungi<-df2
df3_function.fungi<-df3
df4_function.fungi<-df4
df5_function.fungi<-df5
mcoin_function.fungi<-mcoin

save(df4_function.fungi,
     file = "submission2/data/mcoa/fungi_function_Mcoa.Rdata")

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

otu0<-data.frame(t(otu0))
otu1<-data.frame(t(otu1))

SA<-list("Metagenomic" = otu0,
         "Metatranscriptomic" = otu1)

#Cluster
layout(matrix(1:5, 1, 5))
par(mar = c(2, 1, 0.1, 5))
for (df in SA) {
  d <- dist(t(df))
  hcl <- hclust(d)
  dend <- as.dendrogram(hcl)
  plot(dend, horiz = TRUE)
}

#mcoa####
library(omicade4)
library(splitstackshape)
mcoin <- mcia(SA, cia.nf = 2, cia.scan = FALSE, nsc = TRUE) 
summary(mcoin)
mcoin$mcoa

names(mcoin$mcoa)

mcoin$mcoa$pseudoeig

mcoin$mcoa$RV

#
type <- colnames(SA$ko)
type

plot(mcoin, axes = 1:2, phenovec = type, sample.lab = FALSE, df.color = 1:2)

# 
df1 <- as.data.frame(mcoin$mcoa$pseudoeig)
names(df1) <- "eig"
df1$relative <- df1$eig/sum(df1$eig)
df1$number <- 1:nrow(df1)

#
df2 <- as.data.frame(mcoin$mcoa$cov2)
df2$type <- rownames(df2)

#
df3 <- as.data.frame(mcoin$mcoa$Tli)
df3$type <- rownames(df3)
df3 <- cSplit(df3,"type", sep = ".")
df3$sample_name <- df3$type_1
df3$dataset <- df3$type_2

df4 <- merge(df3, metadata, by = "sample_name")

df5 <- as.data.frame(mcoin$mcoa$SynVar)
rownames(df5)==metadata$sample_name
df5<-cbind(df5,metadata)

df1_function.bact<-df1
df2_function.bact<-df2
df3_function.bact<-df3
df4_function.bact<-df4
df5_function.bact<-df5
mcoin_function.bact<-mcoin

save(df4_function.bact,
     file = "submission2/data/mcoa/bact_function_Mcoa.Rdata")

