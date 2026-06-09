tiff("20_GO_EV.tiff", width = 400, height = 500, units = 'mm', res = 600, compression = "lzw")
ggplot(data = circ_dw2, aes(x = enrichment, y = reorder(term, enrichment), 
                            color = `pvalue`, size = count)) + 
  geom_point() +
  scale_color_gradient(low = "red", high = "blue") +
  theme_bw() + 
  ylab("GO terms") + 
  xlab("enrichment zscore") + 
  ggtitle("GO enrichment analysis")+
  theme(text = element_text(size = 20))+
  scale_size(range = c(5,11))
dev.off()

