
#Site Map
library(terra)
library(sf)
library(ggplot2)
library(tidyverse)
library(rnaturalearth)
library(raster)
library(spatial)
library(ggspatial)
library(cowplot)

library(cols4all)
#c4a_gui()
my_col2 <- c("#E64B35","#C9A24D","#F4A582","#8491B4","#3C5488")

site.CFB<-aggregate(metadata[c(3:5,32:33)],by=list(metadata$Site),FUN="mean")
site.CFB2<-st_as_sf(site.CFB,coords=c("log","lat"),crs=4326)
colnames(site.CFB2)[1:2]<-c("Site","Altitude")

library(readxl)
forest_type<-read_excel("data/group.xlsx",sheet = "Sheet2")
site.CFB2<-merge(site.CFB2,forest_type,by="Site")
site.CFB2$Forest_type<-factor(site.CFB2$Forest_type,levels = c("Tropical forest","Subtropical forest",
                                                   "Karst forest","Montane forest",
                                                   "Temperate forest"))

modis_raster<-rast("data/site_map/modis_landcover_chn.tif")

china_boundary<-st_read("data/site_map/china/china.shp")

china_boundary <- st_transform(china_boundary, crs(modis_raster))

modis_china <- crop(modis_raster, ext(china_boundary))
modis_china <- terra::mask(modis_china, vect(china_boundary))

# Forest classes: 1 = Evergreen Needleleaf Forest, 2 = Evergreen Broadleaf Forest,
# 3 = Deciduous Needleleaf Forest, 4 = Deciduous Broadleaf Forest, 5 = Mixed Forest
forest_classes <- c(1, 2, 3, 4, 5)
forest_raster <- classify(modis_china, cbind(forest_classes, 1), others = NA)

forest_df <- as.data.frame(forest_raster, xy = TRUE, na.rm = TRUE)
names(forest_df) <- c("x", "y", "forest")

mapCN<-ggplot() +
  geom_tile(data = forest_df, aes(x = x, y = y),
            fill = "#C9DBC8") +
  geom_sf(data = china_boundary, fill = NA, 
          color = "grey50", size = 0.15) +
  geom_sf(data=site.CFB2,
          aes(size=Altitude,fill=Forest_type),
          #color="red",
          shape = 21,
          color = "black",
          stroke = 0.4
          #size=2
  )+
  scale_fill_manual(values = my_col2,name = "Forest type")+
  scale_size_area(
    name = "Altitude (m)",
    max_size = 7,
    breaks = c(500, 1500, 2500, 3500),
    labels = c("500", "1500", "2500", "3500")
  ) +
  coord_sf(ylim = c(15,55),xlim = c(75,160))+
  theme_bw() +
  labs(x = "Longitude",y = "Latitude") +
  ggtitle("Site map")+
  guides(fill = guide_legend(position = "inside",
                             override.aes=list(size = 3)),
         size = guide_legend(position = "inside"))+
  theme(
    plot.title = element_text(size = 15),
    legend.justification.inside = c(0.96,0.5),
    legend.box = "vertical",
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 15),
    panel.grid = element_blank(),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 15)
  )
mapCN

mapCN_nineline<-ggplot() +
  geom_tile(data = forest_df, aes(x = x, y = y),
            fill = "#C9DBC8") +
  scale_fill_manual(values = my_col2,name = "Forest type")+
  geom_sf(data = china_boundary,
          fill = NA,
          color = "grey50", size = 0.15) +
  coord_sf(ylim = c(3,22),xlim = c(107,120))+
  scale_x_continuous(breaks = seq(108,120,4))+
  theme_bw()+
  theme(aspect.ratio = 1.5,plot.margin=unit(c(0,0,0,0),"mm"),
        legend.position = "none",axis.title = element_blank(),
        axis.text.x = element_text(angle = 45,hjust = 1),
        panel.grid = element_blank())
mapCN_nineline

mapCN_yunnan<-ggplot() +
  geom_tile(data = forest_df, 
            aes(x = x, y = y),
            fill = "#C9DBC8") +
  geom_sf(data=site.CFB2,
          aes(size=Altitude,fill=Forest_type),
          #color="red",
          shape = 21,
          color = "black",
          stroke = 0.4
          #size=2
  )+
  scale_color_manual(values = my_col2,name = "Forest Type")+
  scale_size_continuous(range = c(1,6),name = "Altitude (m)")+
  scale_fill_manual(values = my_col2,name = "Forest type")+
  geom_sf(data = china_boundary, fill = NA,
          color = "grey50", size = 0.15) +
  coord_sf(ylim = c(21,23),xlim = c(100,102))+
  theme_bw()+
  theme(panel.border = element_rect(colour = "grey"),
        axis.title = element_blank(),
        axis.text = element_blank(),
        panel.grid = element_blank(),
        legend.position = "none",
        axis.ticks = element_blank())

mapCN_yunnan

ggdraw()+
  draw_plot(mapCN)+
  draw_plot(mapCN_nineline,x = 0.48, y = 0.12, width = 0.25, height = 0.25)+
  draw_plot(mapCN_yunnan,x=0.20,y=0.12,width = 0.2, height = 0.2)

####Environmental Factors####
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
df.pca<-data.frame(env.pca$x)
#rownames(env.pc)==rownames(df.pca)==metadata$sample_name

df.pca$Site<-metadata$Site
df.pca$Forest_type<-metadata$Forest_type

sum.pca<-summary(env.pca)
xlab=paste0("PC1(",round(sum.pca$importance[2,1]*100,2),"%)")
ylab=paste0("PC2(",round(sum.pca$importance[2,2]*100,2),"%)")

# Extract loadings (coefficients) of the principal components
loadings <- env.pca$rotation

# Calculate scaling factor for arrow lengths
scale_factor <- sqrt(env.pca$sdev)

# Scale loadings to adjust arrow lengths
scaled_loadings <- loadings * scale_factor

scaled_loadings_df<-as.data.frame(scaled_loadings)
scaled_loadings_df$Variable <- rownames(scaled_loadings_df)

df.pca.clim<-df.pca
scaled_loadings_df.clim<-scaled_loadings_df
xlab.clim<-xlab
ylab.clim<-ylab

clim.p<-ggplot(data = df.pca.clim,aes(x=PC1,y=PC2))+
  geom_jitter(mapping=aes(colour =Forest_type),size=5)+
  scale_colour_manual(values = my_col2,name="Forest Type")+
  geom_segment(data = scaled_loadings_df.clim,aes(x = 0, y = 0, xend = PC1*10, yend = PC2*10),
               arrow = arrow(length = unit(0.03, "npc")),
               size =0.5, colour = "grey")+
  geom_text_repel(data = scaled_loadings_df.clim, aes(x=PC1*10,y=PC2*10,label = Variable),
                  colour="black",size=4)+
  labs(x=xlab.clim,y=ylab.clim)+theme_bw()+
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1))+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        title = element_text(size = 12,color = "black"),
        legend.title = element_text(size=15),
        legend.text = element_text(size = 12),
        panel.grid = element_blank())+
  ggtitle("Climatic factors")

clim.p

#Soil
##soil properties
env.pc2<-env.pc[5:23]
env.pca<-prcomp(env.pc2,center = TRUE,scale. = TRUE)
summary(env.pca)

df.pca<-data.frame(env.pca$x)
#rownames(env.pc)==rownames(df.pca)==metadata$sample_name

df.pca$Site<-metadata$Site
df.pca$Forest_type<-metadata$Forest_type

sum.pca<-summary(env.pca)
xlab=paste0("PC1(",round(sum.pca$importance[2,1]*100,2),"%)")
ylab=paste0("PC2(",round(sum.pca$importance[2,2]*100,2),"%)")

# Extract loadings (coefficients) of the principal components
loadings <- env.pca$rotation

# Calculate scaling factor for arrow lengths
scale_factor <- sqrt(env.pca$sdev)

# Scale loadings to adjust arrow lengths
scaled_loadings <- loadings * scale_factor

scaled_loadings_df<-as.data.frame(scaled_loadings)
scaled_loadings_df$Variable <- rownames(scaled_loadings_df)

df.pca.soil<-df.pca
scaled_loadings_df.soil<-scaled_loadings_df
xlab.soil<-xlab
ylab.soil<-ylab

soil.p<-ggplot(data = df.pca.soil,aes(x=PC1,y=PC2))+
  geom_jitter(mapping=aes(colour =Forest_type),size=5)+
  scale_colour_manual(values = my_col2,name="Forest Type")+
  geom_segment(data = scaled_loadings_df.soil,aes(x = 0, y = 0, xend = PC1*10, yend = PC2*10),
               arrow = arrow(length = unit(0.03, "npc")),
               size =0.5, colour = "grey")+
  geom_text_repel(data = scaled_loadings_df.soil, aes(x=PC1*10,y=PC2*10,label = Variable),
                  colour="black",size=4)+
  labs(x=xlab.soil,y=ylab.soil)+theme_bw()+
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1))+
  theme(axis.text.x = element_text(size = 15,color = "black"),
        axis.title.x = element_text(size = 15,color = "black"),
        axis.text.y = element_text(size = 15,color = "black",),
        axis.title.y = element_text(size = 15,color = "black"),
        title = element_text(size = 12,color = "black"),
        legend.title = element_text(size=15),
        legend.text = element_text(size = 12),
        panel.grid = element_blank())+
  ggtitle("Soil factors")

soil.p