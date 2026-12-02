# Figura 3: genes diferencialmente expresados por via KEGG
# Entrada: data/kegg_vias.tsv (conteos de KEGG Mapper Search, sin uma01100)
# Salida:  figuras/kegg_vias_DEGs.png
# Uso:     Rscript R/fig3_kegg_vias.R   (desde la raiz del repositorio)

library(ggplot2)

kegg <- read.delim("data/kegg_vias.tsv", check.names = FALSE)
kegg$valor <- ifelse(kegg$grupo == "Subexpresados", -kegg$n, kegg$n)

# ordenar vias por total de genes (empates en orden alfabetico de arriba abajo)
tot <- aggregate(n ~ via, data = kegg, sum)
orden <- order(tot$n, -rank(tolower(tot$via)))
kegg$via <- factor(kegg$via, levels = tot$via[orden])

lim <- max(tot$n) + 0.5

p <- ggplot(kegg, aes(x = valor, y = via, fill = grupo)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, colour = "black") +
  scale_fill_manual(values = c(Sobreexpresados = "#C0392B", Subexpresados = "#2471A3")) +
  scale_x_continuous(labels = abs, breaks = -floor(lim):floor(lim), limits = c(-lim, lim)) +
  labs(x = "Número de genes", y = NULL, fill = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top")

dir.create("figuras", showWarnings = FALSE)
ggsave("figuras/kegg_vias_DEGs.png", p, width = 8, height = 5, dpi = 300)
