MA_plot <- Volcano
head(MA_plot)
ncol(MA_plot)
ncol(count_table)
MA_plot<- merge(MA_plot,count_table_EV, by=0)
which(colnames(MA_plot) %in% "EV1_12h")

for (i in 14:ncol(MA_plot)) {
  MA_plot[,i] <- as.numeric(MA_plot[,i])
}
head(MA_plot)

MA_plot <- MA_plot %>%
  mutate(Row_Sums = rowSums((MA_plot[14:ncol(MA_plot)])),
         Row_Sums = log2(Row_Sums))
head(MA_plot)
MA_plot <- MA_plot[MA_plot$Expression != "No significant",]
MA_plot$Symbol <- NA
#MA_plot$Row_Sums <- log2(MA_plot$Row_Sums)

MA_plot$Symbol <- ifelse(MA_plot$Row.names %in% "ENSG00000103184|SEC14L5","SEC14L5", 
                         MA_plot$Symbol)
MA_plot$Symbol <- ifelse(MA_plot$Row.names %in% "ENSG00000133794|BMAL1","BMAL1", 
                         MA_plot$Symbol)


png("MA_plot_all2.png", width=10, height=6, units = "in", res = 300)
p <- ggplot(MA_plot, aes(x=log2(Row_Sums), y=log2FC2, color=Expression, order=order, add="jitter", shape=Expression,fill=Expression))
p  +geom_point(alpha=0.5) + xlab(expression("log2(Mean of normalized counts)")) + ylab("log2FoldChange") +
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
  scale_color_manual(values=c("Downregulated" = "green4","Upregulated"="red4" )) +
  scale_shape_manual(values = c(21,22,24))+
  scale_fill_manual(values = c("Downregulated" = "green1","Upregulated"="red1"))+
  #scale_x_continuous(breaks=pretty_breaks(n=5), limits = c(0, 20)) +
  #scale_y_continuous(breaks=pretty_breaks(n=5),limits = c(-2, 8.1)) +
  guides(fill = guide_legend(reverse = FALSE))+geom_text_repel(show.legend = F,aes(label=Symbol),force = 2, nudge_y = 1,nudge_x = -0.25,color="black")+
  theme_bw()+
  guides(color = guide_legend(override.aes=list(shape = 15, size=4)))
dev.off()


head(res_sig_DESeq_EV)

