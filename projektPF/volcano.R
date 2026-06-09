
Volcano <- res
Volcano <- as.data.frame(Volcano)
head(Volcano)
Volcano$padj <- as.numeric(Volcano$padj)
Volcano <- Volcano[!is.na(Volcano$padj),]
Volcano$log2FC <- -(Volcano$log2FoldChange)
Volcano$log2FoldChange <- as.numeric(Volcano$log2FoldChange)
Volcano$Expression <- "No significant"
table(Volcano$Expression)
Volcano$Expression <- ifelse(Volcano$log2FoldChange < -1 & Volcano$padj <= 0.001,  "Downregulated" , Volcano$Expression)
Volcano$Expression <- ifelse(Volcano$log2FoldChange > 1 & Volcano$padj <= 0.001,  "Upregulated" , Volcano$Expression)
Volcano$Transcripts <- "No significant"
Volcano$Transcripts <- ifelse(Volcano$log2FoldChange > 1 & Volcano$padj <= 0.001,  "DEGs" , Volcano$Transcripts)
Volcano$Transcripts <- ifelse(Volcano$log2FoldChange < -1 & Volcano$padj <= 0.001,  "DEGs" , Volcano$Transcripts)
table(Volcano$Transcripts)
head(Volcano)
Volcano$qval2 <- Volcano$padj
Volcano$qval2 <- as.numeric(Volcano$qval2)
Volcano$qval2 <- -log10(Volcano$qval2)
head(Volcano)
head(Volcano[Volcano$Transcripts %in% "DEGs",])

Volcano$log2FC2 <- Volcano$log2FoldChange
head(Volcano)
Volcano$log2FC2 <- ifelse(Volcano$log2FC2 >10, 10, Volcano$log2FC2)
Volcano$log2FC2 <- ifelse(Volcano$log2FC2 < -10, -10, Volcano$log2FC2)
Volcano$order <- ifelse(Volcano$Transcripts %in% "No significant", 0, 1)
Volcano$Symbol <- NA
table(Volcano$order)
#max(Volcano$log2FoldChange)
#o <- order(Volcano$log2FoldChange, decreasing = TRUE)
#Volcano <- Volcano[o,]
#head(Volcano)
head(Volcano[Volcano$Transcripts != "No significant",])
head(Volcano[Volcano$Transcripts %in% "DEGs",])
# tu należy wybrać jakieś dwa geny z procedury:
# head(Volcano[Volcano$Transcripts %in% "DEGs",])
# i wstawić w miejsce poniżej w pierwszym cudzysłowiu, natomiast w drugim tylko nazwę genu, która będzie wyświetlana.
# To pozwoli na Volcano plocie wyświetlić te dwa geny
Volcano$Symbol <- ifelse(rownames(Volcano) %in% "ENSG00000187634|SAMD11","SAMD11", 
                         Volcano$Symbol)
Volcano$Symbol <- ifelse(rownames(Volcano) %in% "ENSG00000103184|SEC14L5","SEC14L5", 
                         Volcano$Symbol)

Volcano$Symbol <- ifelse(rownames(Volcano) %in% "ENSG00000174343|CHRNA9","CHRNA9", 
                         Volcano$Symbol)
table(Volcano$Symbol)

head(Volcano)

head(Volcano)
tiff("volcano.tiff",  width = 5030, height = 3700, compression = "lzw", res = 600)
options(ggrepel.max.overlaps = Inf)
table(Volcano$Expression)
p <- ggplot(Volcano, aes(x=log2FC2, y=qval2, color=Expression, order=order, add="jitter", shape=Expression,fill=Expression))
p + geom_point(alpha=0.5) +
  geom_vline(xintercept=c(-1,1), linetype="dotted", size=.5) +
  geom_hline(yintercept=3,linetype="dotted", size=0.4) +
  xlab(expression("log2FoldChange")) + ylab("-log10(qval)") +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_text(size=20),
    axis.title.y = element_text(size=20, angle = 90),
    axis.text.y = element_text(size = 20),
    axis.text.x = element_text(size = 20)) +
  theme(legend.position = "right",plot.title = element_text(hjust = 0.5, size = 27),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        legend.text.align = 0,
        legend.title.align = 0,
        axis.title = element_text(size = rel(4.0))) +
  scale_color_manual(values=c("Downregulated" = "green4","Upregulated"="red4" ,"No significant" = "grey25" )) +
  scale_shape_manual(values = c(21,22,24))+
  scale_fill_manual(values = c("Downregulated" = "green1","Upregulated"="red1" ,"No significant" = "grey50"))+
  #scale_x_continuous(breaks=pretty_breaks(n=5), limits = c(-10, 10)) +
  #scale_y_continuous(breaks=pretty_breaks(n=5),limits = c(0,5)) +
  guides(fill = guide_legend(reverse = FALSE))+
  theme_bw()+
  guides(color = guide_legend(override.aes=list(shape = 15, size=4)))+
  geom_text_repel(show.legend = F,aes(label=Symbol),force = 2, nudge_y = 1,nudge_x = -0.25,color="black")
dev.off()

head(Volcano$Symbol)

table(Volcano$Transcripts)
