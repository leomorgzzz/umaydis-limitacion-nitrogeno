# Figura 4: mapas KEGG coloreados, (a) uma00910 y (b) uma00250
# Entrada: data/mapas_kegg/uma00910.png y uma00250.png, guardados desde KEGG
#          Mapper Color (rojo claro = sobreexpresados, azul claro =
#          subexpresados), en version 2x (2120 x 1902 y 2272 x 2050 px)
# Salida:  figuras/mapas_kegg.png
# Uso:     Rscript R/fig4_mapas_kegg.R
#
# Las coordenadas de recorte (en pixeles, desde arriba) son para esas imagenes.
# Si se descargan de nuevo con otro tamano, hay que ajustarlas.

library(magick)

leer <- function(f) image_flatten(image_background(image_read(f), "white"))
recortar <- function(img, y0, y1) {
  image_crop(img, geometry_area(image_info(img)$width, y1 - y0, 0, y0))
}

# (a) uma00910: parte de arriba (hasta la fila de estados de oxidacion) mas la
#     fila "Assimilatory nitrate reduction". Se quitan la reduccion
#     desasimilatoria, desnitrificacion, fijacion, nitrificacion y anammox.
n910 <- leer("data/mapas_kegg/uma00910.png")
a <- image_append(c(recortar(n910, 0, 975),
                    recortar(n910, 1095, 1243)), stack = TRUE)

# (b) uma00250: mitad de abajo, con el glutamato, la GDH (1.4.1.4) y la
#     GABA aminotransferasa (2.6.1.19)
n250 <- leer("data/mapas_kegg/uma00250.png")
b <- recortar(n250, 1030, image_info(n250)$height)

# mismo ancho para los dos paneles
ancho <- min(image_info(a)$width, image_info(b)$width)
a <- image_scale(a, as.character(ancho))
b <- image_scale(b, as.character(ancho))

# franja blanca con la letra del panel encima de cada mapa
etiquetar <- function(img, letra) {
  franja <- image_blank(image_info(img)$width, 90, "white")
  franja <- image_annotate(franja, letra, size = 72, weight = 700,
                           gravity = "northwest", location = "+10+5")
  image_append(c(franja, img), stack = TRUE)
}

separador <- image_blank(ancho, 50, "white")
fig <- image_append(c(etiquetar(a, "a"), separador, etiquetar(b, "b")), stack = TRUE)

dir.create("figuras", showWarnings = FALSE)
image_write(fig, "figuras/mapas_kegg.png", format = "png", density = 300)
cat("Guardado figuras/mapas_kegg.png:", image_info(fig)$width, "x",
    image_info(fig)$height, "px\n")
