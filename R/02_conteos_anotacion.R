# 2. Indicadores de anotacion de UniProt (Tabla 3)
# Entrada: data/uniprot_inducidos.tsv y data/uniprot_reprimidos.tsv, descargados
#          de UniProt ID mapping (ver README). Se leen por nombre de columna.
# Salida:  resultados/tabla3_uniprot.tsv
# Uso:     Rscript R/02_conteos_anotacion.R

leer <- function(f) read.delim(f, check.names = FALSE, quote = "")

resumen <- function(tab, n_total) {
  col_bp    <- grep("biological process", names(tab), value = TRUE)[1]
  col_score <- grep("^Annotation", names(tab), value = TRUE)[1]
  pct <- function(k) sprintf("%d (%.1f)", k, 100 * k / n_total)
  scores <- table(factor(tab[[col_score]], levels = 1:5))
  c("Uncharacterized protein"      = pct(sum(grepl("Uncharacterized", tab[["Protein names"]]))),
    "Revisadas en Swiss-Prot"      = pct(sum(tab[["Reviewed"]] == "reviewed")),
    "Sin GO de proceso biologico"  = pct(sum(is.na(tab[[col_bp]]) | tab[[col_bp]] == "")),
    "Puntaje de anotacion 1/2/3/4/5" = paste(scores, collapse = " / "))
}

ind <- leer("data/uniprot_inducidos.tsv")
rep <- leer("data/uniprot_reprimidos.tsv")

tabla <- data.frame(Indicador = names(resumen(ind, nrow(ind))),
                    Sobreexpresados = resumen(ind, nrow(ind)),
                    Subexpresados   = resumen(rep, nrow(rep)),
                    row.names = NULL)
print(tabla, right = FALSE)

dir.create("resultados", showWarnings = FALSE)
write.table(tabla, "resultados/tabla3_uniprot.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE)
