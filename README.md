# Expresión diferencial y anotación funcional de *Ustilago maydis* en limitación de nitrógeno

Código del trabajo *La escasez de nitrógeno altera la expresión de 54 genes en
Ustilago maydis* (Transcriptómica, Licenciatura en Ciencias Genómicas,
Universidad de Sonora, 2026).

Se compararon dos muestras de RNA-seq, control (35) y limitación de nitrógeno
(36), con edgeR y una dispersión fija de 0.1134815, ya que no hay réplicas
biológicas. Con FDR < 0.05 se obtuvieron 54 genes diferencialmente expresados,
30 sobreexpresados y 24 subexpresados, que se anotaron con KEGG Mapper, UniProt
y PANTHER 19.0.

## Estructura

```
R/
  01_expresion_diferencial.R   edgeR con dispersión fija
  02_conteos_anotacion.R       indicadores de anotación de UniProt (Tabla 3)
  fig2_volcano.R               gráfico de volcán
  fig3_kegg_vias.R             genes por vía KEGG
  fig4_mapas_kegg.R            une los mapas KEGG coloreados uma00910 y uma00250
  fig5_panther.R               clasificación PANTHER en tres ontologías
data/
  DifDEG_Usty_dispersion0.1134815.txt   tabla completa de edgeR (6,758 genes)
  conteos/                     matriz de conteos de htseq-count (no incluida, ver Datos)
  mapas_kegg/                  mapas guardados desde KEGG Mapper Color
  uniprot_inducidos.tsv        anotación de UniProt de los sobreexpresados
  uniprot_reprimidos.tsv       anotación de UniProt de los subexpresados
  kegg_vias.tsv                conteos de KEGG Mapper Search (sin uma01100)
  panther_clasificacion.tsv    conteos de PANTHER (GO-slim MF, BP y Protein Class)
figuras/                       figuras finales a 300 dpi
resultados/                    archivos intermedios (se generan con los scripts)
```

## Requisitos

R (≥ 4.3) con los paquetes edgeR (Bioconductor), ggplot2, openxlsx y magick.

```r
install.packages(c("ggplot2", "openxlsx", "magick", "BiocManager"))
BiocManager::install("edgeR")
```

En Fedora, magick necesita `sudo dnf install ImageMagick-c++-devel`.

## Flujo de trabajo

Todos los scripts se corren desde la raíz del repositorio.

**1. Expresión diferencial**

```bash
Rscript R/01_expresion_diferencial.R   # solo si tienes la matriz en data/conteos/
Rscript R/fig2_volcano.R
```

`01_expresion_diferencial.R` guarda la tabla de edgeR en `data/`. Como esa
tabla ya viene en el repositorio, el volcán se puede generar sin los conteos.

Las listas de sobreexpresados (30) y subexpresados (24) se obtuvieron filtrando
esa tabla en LibreOffice Calc por FDR < 0.05 y por el signo del logFC, y se
ordenaron por logFC.

**2. Anotación en las páginas web**

Con las listas de IDs de cada grupo:

- **KEGG Mapper Search** (<https://www.genome.jp/kegg/mapper/search.html>): pegar
  la lista de sobreexpresados, elegir *other org* y escribir `uma`, Exec.
  Repetir con la de subexpresados. Los conteos por vía van en
  `data/kegg_vias.tsv`.
- **KEGG Mapper Color** (<https://www.genome.jp/kegg/mapper/color.html>): escribir
  `uma` y pegar una línea por gen con su color, `#ff8080,black` para los
  sobreexpresados y `#80b3ff,black` para los subexpresados (por ejemplo,
  `UMAG_05889 #ff8080,black`), Exec. Abrir uma00910 y uma00250 y
  guardar cada mapa en versión 2x (clic derecho, *Guardar imagen como*) en
  `data/mapas_kegg/` como `uma00910.png` y `uma00250.png`.
- **UniProt ID mapping** (<https://www.uniprot.org/id-mapping>): *From* Gene Name,
  *To* UniProtKB, organismo *Mycosarcoma maydis* (taxId 5270). En *Customize
  columns* agregar Gene Names (ordered locus), Protein names, Function [CC],
  Gene Ontology (biological process), Gene Ontology (molecular function),
  Subcellular location [CC], Annotation y Pfam. Descargar en TSV como
  `data/uniprot_inducidos.tsv` y `data/uniprot_reprimidos.tsv`. El trabajo de
  los sobreexpresados se quedó en *Running* en la página y se envió por la API
  REST (`https://rest.uniprot.org/idmapping/run`) con la misma configuración.
- **PANTHER 19.0** (<https://www.pantherdb.org/>): pegar los números de acceso de
  UniProt, organismo *Ustilago maydis*, *Functional classification viewed in
  graphic charts*. Los conteos de cada ontología van en
  `data/panther_clasificacion.tsv`.

**3. Tabla de anotación y figuras**

```bash
Rscript R/02_conteos_anotacion.R
Rscript R/fig3_kegg_vias.R
Rscript R/fig4_mapas_kegg.R
Rscript R/fig5_panther.R
```

`fig4_mapas_kegg.R` recorta uma00910 a la parte de arriba más la fila de
reducción asimilatoria de nitrato, y uma00250 a la mitad de abajo, donde están
la GDH y la GABA aminotransferasa. Las coordenadas de recorte son para los
mapas 2x incluidos. Si se descargan de nuevo con otro tamaño, hay que
ajustarlas.

## Datos

Las lecturas y los conteos de htseq-count provienen del material del curso y
no se incluyen. Sí se incluyen la tabla de resultados de edgeR, la anotación de
UniProt, los conteos de KEGG y PANTHER y los mapas coloreados. Para correr
`01_expresion_diferencial.R`, copiar `matriz-usty-35ctrl36trat.txt` (columnas
`m35.1` y `m36.1`) a `data/conteos/`.

## Referencias

- Kanehisa, M., & Sato, Y. (2020). KEGG Mapper for inferring cellular functions from protein sequences. *Protein Science, 29*(1), 28–35.
- Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: A Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics, 26*(1), 139–140.
- Thomas, P. D., et al. (2022). PANTHER: Making genome-scale phylogenetics accessible to all. *Protein Science, 31*(1), 8–22.
- UniProt Consortium. (2025). UniProt: The Universal Protein Knowledgebase in 2025. *Nucleic Acids Research, 53*(D1), D609–D617.

Los mapas de KEGG se usan con fines académicos y deben citarse como Kanehisa y Sato (2020).
