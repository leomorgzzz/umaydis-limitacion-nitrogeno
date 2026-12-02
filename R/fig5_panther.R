# Figura 5: clasificacion funcional PANTHER en tres ontologias
# Entrada: data/panther_clasificacion.tsv (conteos de PANTHER 19.0)
# Salida:  figuras/panther_3ontologias.png
# Uso:     Rscript R/fig5_panther.R   (desde la raiz del repositorio)

library(ggplot2)

# genes reconocidos por PANTHER en cada lista (van en la leyenda)
n_sobre <- 28
n_sub   <- 24
lab_sobre <- paste0("Sobreexpresados (", n_sobre, ")")
lab_sub   <- paste0("Subexpresados (", n_sub, ")")

tab <- read.delim("data/panther_clasificacion.tsv", check.names = FALSE)

# formato largo: una fila por categoria y grupo
pan <- rbind(
  data.frame(ontologia = tab$ontologia, cat = tab$categoria,
             n = tab$sobreexpresados, grupo = lab_sobre),
  data.frame(ontologia = tab$ontologia, cat = tab$categoria,
             n = tab$subexpresados, grupo = lab_sub))

# quitar los ceros para que no dejen un hueco junto a la barra
pan <- pan[pan$n > 0, ]

pan$cat <- factor(pan$cat, levels = rev(unique(tab$categoria)))
pan$ontologia <- factor(pan$ontologia,
  levels = c("Molecular Function", "Biological Process", "Protein Class"))
# en barras horizontales el primer nivel queda abajo, asi Sobreexpresados va arriba
pan$grupo <- factor(pan$grupo, levels = c(lab_sub, lab_sobre))

dodge <- position_dodge2(width = 0.8, preserve = "single", padding = 0.15)
colores <- setNames(c("#C0392B", "#2471A3"), c(lab_sobre, lab_sub))

p <- ggplot(pan, aes(x = n, y = cat, fill = grupo)) +
  geom_col(position = dodge, width = 0.8) +
  geom_text(aes(label = n), position = dodge, hjust = -0.4, size = 3.3) +
  facet_wrap(~ ontologia, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = colores) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08)),
                     breaks = seq(0, 20, 5)) +
  guides(fill = guide_legend(reverse = TRUE)) +
  labs(x = "Número de genes", y = NULL, fill = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 13, hjust = 0,
                                  margin = margin(t = 4, b = 8)),
        strip.placement = "outside",
        panel.spacing = unit(1.6, "lines"),
        panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.4),
        axis.ticks.y = element_blank())

dir.create("figuras", showWarnings = FALSE)
ggsave("figuras/panther_3ontologias.png", p, width = 8.5, height = 10, dpi = 300)
