library(circlize)
library(grid)
library(gridBase)
library(ComplexHeatmap)

source("C:/Users/Dawid/Downloads/DoRaportu/heatmap.3.R")


table(res_sig_DESeq_EV$gene_biotype)

DEGs <- res_sig_DESeq_EV[res_sig_DESeq_EV$gene_biotype %in% "protein_coding",]
DEGs$Co <- "DEGs"
DEGs <- DEGs[!duplicated(DEGs$ID),]



# elementy regulacyje
LNC <- res_sig_DESeq_EV[res_sig_DESeq_EV$gene_biotype != "protein_coding",]
LNC$Co <- "LNC"
LNC <- LNC[!duplicated(LNC$ID),]



colnames(gene_FPKM_12) <- gsub("FPKM\\.", "",colnames(gene_FPKM_12)) #usuwanie przedrostka
colnames(gene_FPKM_24) <- gsub("FPKM\\.", "",colnames(gene_FPKM_24))


gene_FPKM <- cbind(gene_FPKM_12,gene_FPKM_24) # łączenie danych FPKM wszystkich prób
gene_FPKM_EV <- gene_FPKM[,colnames(gene_FPKM) %in% rownames(pheno_data_EV)] # wybór prób tylko z indeksem EV 


DEGs_gene_FPKM_EV <- gene_FPKM_EV[rownames(gene_FPKM_EV) %in% DEGs$ID, ] #wybieranie z id
LNC_gene_FPKM_EV <- gene_FPKM_EV[rownames(gene_FPKM_EV) %in% LNC$ID, ]


All <- rbind(DEGs_gene_FPKM_EV, LNC_gene_FPKM_EV)
map <- setNames(res_sig_DESeq_EV$Gene, res_sig_DESeq_EV$ID)

# podmień rownames w All
All$ENSEMBL <- rownames(All)
All$GeneS <- map[rownames(All)]
rownames(All) <- 1:255
All$ENSEMBL <- NULL



DE_all_FPKM <- All[,1:8]
DE_all_FPKM <- DE_all_FPKM[,]
DE_all_FPKM <- as.data.frame(DE_all_FPKM)

#class(DE_all_FPKM$FPKM.T_3_1)

for (i in 1:ncol(DE_all_FPKM)) {
  DE_all_FPKM[,i] <- as.numeric(DE_all_FPKM[,i])
}

DE_all_FPKM_null_log = log2(DE_all_FPKM[,c(5:8,1:4)] +1)
DE_all_FPKM_null_log1 = DE_all_FPKM_null_log[c(236:255),] #LNC
DE_all_FPKM_null_log2 = DE_all_FPKM_null_log[c(1:235),] #DEGs
DE_all_FPKM_null_log2 = t(scale(t(DE_all_FPKM_null_log2), scale=F))
DE_all_FPKM_null_log1 = t(scale(t(DE_all_FPKM_null_log1), scale=F))

DE_all_FPKM_null_log1 <- ifelse(DE_all_FPKM_null_log1>0,DE_all_FPKM_null_log1 +300, DE_all_FPKM_null_log1 - 300)


DE_all_FPKM_null_vol <- rbind(DE_all_FPKM_null_log2,DE_all_FPKM_null_log1) 
head(DE_all_FPKM_null_vol)
split = rep(c("DEGs","DElncRNAs"), c(235,20))
split
split = factor(split, levels = c("DEGs","DElncRNAs")) #równanie w tablicy


col_fun3 = colorRamp2(c(-301,-300,-201,-200,-1,0,1,200,201,300,301), c("blue","white","blue","white","darkblue","white","red","white","yellow","white","red" ))

#### LINKI
head(DE_all_FPKM)
DE_all_FPKM[rownames(DE_all_FPKM) %in% c(168,240),]

cordist <- function(dat) {
  cor_matrix  <- cor(t(dat)) #koleracja
  dist_matrix <- as.matrix(dist(dat, diag=TRUE, upper=TRUE))
  dist_matrix <- log1p(dist_matrix)
  dist_matrix <- 1 - (dist_matrix / max(dist_matrix))
  sign(cor_matrix) * ((abs(cor_matrix) + dist_matrix)/ 2)
}


DE_all_FPKM2 <- DE_all_FPKM
rownames(DE_all_FPKM2) <- 1:255
sim_matrix <- cordist(DE_all_FPKM2)
{
  sim_matrix2<- sim_matrix[1:235,]
  sim_matrix2 <- sim_matrix2[,236:255]
}
 #sprawdzanie korelacji
dim(sim_matrix2)
head(sim_matrix2)
BiocManager::install("reshape2")
library(reshape2)
sim_matrix3 = melt(as.matrix(sim_matrix2))
head(sim_matrix3)
sim_matrix3<-sim_matrix3[order(sim_matrix3$Var1),]
sim_matrix4<- sim_matrix3[sim_matrix3$value < -0.95,]
head(sim_matrix4)
sim_matrix5<- sim_matrix3[abs(sim_matrix3$value) > 0.95,]
sim_matrix5_unique <- sim_matrix5[sim_matrix5$value %!in% 1.0,]

df_link = data.frame(
  from_index = sim_matrix5_unique$Var1,
  to_index = sim_matrix5_unique$Var2,
  value = sim_matrix5_unique$value
)

pairs_df <- data.frame(
  Gene1 = All$GeneS[df_link$from_index],
  Gene2 = All$GeneS[df_link$to_index],
  Correlation = df_link$value,
  stringsAsFactors = FALSE
)

pairs_df$Pair <- paste0(
  pairs_df$Gene1,
  " ↔ ",
  pairs_df$Gene2,
  " (",
  sprintf("%.2f", pairs_df$Correlation),
  ")"
)

positive_pairs <- pairs_df[pairs_df$Correlation > 0, ]
negative_pairs <- pairs_df[pairs_df$Correlation < 0, ]

positive_pairs <- positive_pairs[
  order(positive_pairs$Pair),
]

negative_pairs <- negative_pairs[
  order(negative_pairs$Pair),
]

circos.clear()
tiff("circos.EV.tiff", width = 355, height = 420, units = 'mm', res = 600, compression = "lzw")
plot.new()
circle_size = unit(1, "snpc")
pushViewport(viewport(x = 0.5, y = 1, width = circle_size, height = circle_size,
                      just = c("center", "top")))
par(omi = gridOMI(), new = TRUE)

circos.par(gap.after = c(15,15),track.margin=c(0.02, 0.01))
circos.heatmap(DE_all_FPKM_null_vol, split = split, rownames.side = "outside", col = col_fun3, dend.side = NULL, track.height = 0.3,cell.border ="black" ,rownames.cex = 0.85)


circos.track(track.index = 2, panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 1) {
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
                CELL_META$cell.xlim[2] + convert_x(6.5, "mm"), 4,
                col = "white", border = "black")
    circos.text(CELL_META$cell.xlim[2] + convert_x(3.5, "mm"), 2,
                "EV_12h", cex = 1, facing = "clockwise")
    
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 4,
                CELL_META$cell.xlim[2] + convert_x(6.5, "mm"), 8,
                col = "white", border = "black")
    circos.text(CELL_META$cell.xlim[2] + convert_x(3.5, "mm"), 6,
                "EV_24h", cex = 1, facing = "clockwise")
  }
}, bg.border = NA)

circos.track(track.index = 2, panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 2) {
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
                CELL_META$cell.xlim[2] + convert_x(6.5, "mm"), 4,
                col = "white", border = "black")
    circos.text(CELL_META$cell.xlim[2] + convert_x(3.5, "mm"), 2,
                "EV_12h", cex = 1, facing = "clockwise")
    
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 4,
                CELL_META$cell.xlim[2] + convert_x(6.5, "mm"), 8,
                col = "white", border = "black")
    circos.text(CELL_META$cell.xlim[2] + convert_x(3.5, "mm"), 6,
                "EV_24h", cex = 1, facing = "clockwise")
  }
}, bg.border = NA)

df_link
for(i in seq_len(nrow(df_link))) {
  circos.heatmap.link(df_link$from_index[i],
                      df_link$to_index[i],
                      col = ifelse(df_link$value[i] < -0.95, "blue", "red"))
}


lgd_De_all_FPKM_null =  ComplexHeatmap::Legend(title = "Expression DEGs", col_fun = col_fun1,direction = "horizontal",labels_gp = gpar(fontsize=12),title_gp = gpar(fontsize=16), grid_width = unit(3, "cm"), grid_height = unit(5,"mm"))
lgd_De_all_FPKM_null_lnc =  ComplexHeatmap::Legend(title = "Expression DElncRNAs", col_fun = col_fun2,direction = "horizontal",labels_gp = gpar(fontsize=12),title_gp = gpar(fontsize=16), grid_width = unit(3, "cm"), grid_height = unit(5,"mm"))
#lgd_De_all_FPKM_null_nienazwane =  ComplexHeatmap::Legend(title = "Other DE-RNAs", col_fun = col_fun4,direction = "horizontal",labels_gp = gpar(fontsize=12),title_gp = gpar(fontsize=16), grid_width = unit(3, "cm"), grid_height = unit(5,"mm"))
lgd_kola = Legend(at = c("Down", "Up"), type = "points", legend_gp = gpar(col = c("blue","red")), title = "log2FC",labels_gp = gpar(fontsize=12),title_gp = gpar(fontsize=16), grid_width = unit(0.5, "cm"), grid_height = unit(5,"mm"),background = "white")
lgd_link = Legend(at = c("negative","positive"), type = "lines", legend_gp = gpar(col =c("blue", "red"), lwd = 2), title = "DEGs and lncRNAs correlation links",labels_gp = gpar(fontsize=12),title_gp = gpar(fontsize=16), grid_width = unit(0.5, "cm"), grid_height = unit(5,"mm"),background = "white")
lgd_pairs_pos <- Legend(
  labels = positive_pairs$Pair,
  title = "Positive correlations",
  type = "points",
  pch = NA,
  ncol = 2,
  labels_gp = gpar(fontsize = 7),
  title_gp = gpar(fontsize = 10)
)

lgd_pairs_neg <- Legend(
  labels = negative_pairs$Pair,
  title = "Negative correlations",
  type = "points",
  pch = NA,
  ncol = 1,
  labels_gp = gpar(fontsize = 7),
  title_gp = gpar(fontsize = 10)
)
upViewport()


#lgd_list = packLegend(lgd_De_all_FPKM_null,lgd_De_all_FPKM_null_lnc,lgd_kola,lgd_link,direction = "horizontal")
#draw(lgd_list,y=unit(1,"npc") - circle_size, just = "top")



#upViewport()
left_legends <- packLegend(
  lgd_De_all_FPKM_null,
  lgd_De_all_FPKM_null_lnc,
  lgd_link,
  direction = "vertical"
)
right_legends <- packLegend(
  lgd_pairs_neg
  lgd_pairs_pos,
  direction = "horizontal"
)


draw(
  left_legends,
  x = unit(0.02, "npc"),
  y = unit(0.02, "npc"),
  just = c("left", "bottom")
)

draw(
  right_legends,
  x = unit(0.98, "npc"),
  y = unit(0.02, "npc"),
  just = c("right", "bottom")
)
#draw(lgd_list, y = unit(0, "npc") + unit(5, "mm"), just = "bottom")  # 5mm odstępu od dołu

dev.off()


