# Figura 2: grafico de volcan
# Entrada: data/DifDEG_Usty_dispersion0.1134815.txt (incluida en el repositorio)
# Salida:  figuras/volcano.png
# Uso:     Rscript R/fig2_volcano.R

library(ggplot2)

f_deg <- "data/DifDEG_Usty_dispersion0.1134815.txt"
if (!file.exists(f_deg)) {
  stop("No encuentro ", f_deg, ". Copia ahi la tabla de edgeR o corre R/01_expresion_diferencial.R")
}
deg <- read.delim(f_deg)
deg$nlogFDR <- -log10(deg$FDR)

deg$grupo <- "No significativo"
deg$grupo[deg$FDR < 0.05 & deg$logFC >  1] <- "Sobreexpresado"
deg$grupo[deg$FDR < 0.05 & deg$logFC < -1] <- "Subexpresado"

n <- table(factor(deg$grupo, levels = c("No significativo", "Sobreexpresado", "Subexpresado")))
etiquetas <- paste0(names(n), " (", prettyNum(as.numeric(n), big.mark = ","), ")")
deg$grupo <- factor(deg$grupo, levels = names(n), labels = etiquetas)

# los no significativos se dibujan primero para que queden abajo
deg <- deg[order(deg$grupo), ]

p <- ggplot(deg, aes(x = logFC, y = nlogFDR, colour = grupo)) +
  geom_point(size = 1.2, alpha = 0.85, stroke = 0) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
  scale_colour_manual(values = setNames(c("grey70", "#D62728", "#3A62BF"), etiquetas)) +
  scale_x_continuous(breaks = seq(-8, 8, 2)) +
  labs(x = expression(log[2]~"(fold change), muestra 36 / muestra 35"),
       y = expression(-log[10]~"(FDR)"), colour = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2.5))) +
  theme_classic(base_size = 12, base_family = "serif") +
  theme(legend.position = "top")

dir.create("figuras", showWarnings = FALSE)
ggsave("figuras/volcano.png", p, width = 6.5, height = 4.8, dpi = 300)
