# 1. Expresion diferencial con edgeR, muestra 36 (limitacion de N) vs 35 (control)
# Entrada: data/conteos/matriz-usty-35ctrl36trat.txt (matriz de conteos de
#          htseq-count, 6,758 genes, sin las categorias especiales de HTSeq)
# Salida:  data/DifDEG_Usty_dispersion0.1134815.txt
#          (tabla completa de edgeR, la usa fig2_volcano.R)
# Uso:     Rscript R/01_expresion_diferencial.R   (desde la raiz del repositorio)

library(edgeR)

f_conteos <- "data/conteos/matriz-usty-35ctrl36trat.txt"
if (!file.exists(f_conteos)) {
  stop("No encuentro ", f_conteos, ". Copia ahi la matriz de conteos.")
}

counts <- as.matrix(read.delim(f_conteos, row.names = 1))
cat("Genes en la matriz:", nrow(counts), "\n")

grp <- factor(c("m35", "m36"))
dgeUsty <- DGEList(counts = counts, group = grp)
dgeUsty <- calcNormFactors(dgeUsty)               # normalizacion TMM

# sin replicas: dispersion fija (BCV aprox. 0.34)
et <- exactTest(dgeUsty, dispersion = 0.1134815, pair = c("m35", "m36"))
dgeTabUsty <- topTags(et, n = Inf)$table

dgeGenesUsty <- rownames(dgeTabUsty)[dgeTabUsty$FDR < 0.05 &
                                     abs(dgeTabUsty$logFC) > 1]
cat("DEGs (FDR < 0.05 y |logFC| > 1):", length(dgeGenesUsty),
    "| arriba:", sum(dgeTabUsty[dgeGenesUsty, "logFC"] > 0),
    "| abajo:",  sum(dgeTabUsty[dgeGenesUsty, "logFC"] < 0), "\n")

write.table(dgeTabUsty, "data/DifDEG_Usty_dispersion0.1134815.txt",
            sep = "\t", quote = TRUE)
