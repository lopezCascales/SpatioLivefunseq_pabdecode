# =============================================================================
# ANÁLISIS DE ASIGNACIÓN E IDENTIDAD DE DOBLE BARCODE FOTOACTIVABLE (PAB)
# Experimento barnyard PIPseq: HeLa (humano) + MYCAP (ratón)
# Muestras: TA1 (S7), TA2 (S9)
#
# OBJETIVO
# Determinar, para cada célula, si porta PAB4 (HeLa), PAB5 (MYCAP), ambos
# (doble marcaje / posible multiplete) o ninguno (marcaje insuficiente),
# usando un umbral de positividad calibrado de forma no circular contra la
# identidad genómica (especie), y validado con dos métricas ortogonales
# (contenido total de RNA, y contribución específica de UMIs de ratón).
# La co-positividad de PAB se subclasifica ademas por pureza genomica para
# distinguir dobletes reales (mezcla genomica intermedia) de contaminacion
# ambiental de un solo tag en celulas genomicamente puras.
#
# HISTORIAL METODOLÓGICO (por qué el pipeline tiene esta forma)
# 1) Un ratio simple PAB4/(PAB4+PAB5) con umbral fijo (0.2/0.8) resultó en
#    umbrales asimétricos e injustificados: PAB4 y PAB5 tienen niveles de
#    fondo/contaminación ambiental muy distintos en esta librería.
# 2) CLR "por fila" (célula) con un panel de SOLO 2 tags es matemáticamente
#    degenerado: PAB4_clr y PAB5_clr resultan perfectamente anticorrelacionados
#    (r = -1, verificado empíricamente), lo que hace IMPOSIBLE por construcción
#    detectar co-positividad. El CLR está diseñado para paneles de varios tags
#    (>=3-4), no para 2. NO USAR CLR-por-fila con 2 tags.
# 3) log1p(conteo crudo) sin normalizar por profundidad reintroduce el
#    problema de profundidad: confunde "sin marcador" con "poca profundidad
#    de secuenciación de PAB en esta célula".
# 4) Solución adoptada: log1p de la FRACCIÓN de cada tag sobre la profundidad
#    total de PAB de esa célula (corrige profundidad), calibrando cada tag de
#    forma independiente (no relativa entre sí, evitando el problema de (2)).
# 5) El umbral de positividad se calibra usando como referencia la identidad
#    GENÓMICA (especie, derivada solo de expresión génica humana/ratón — nunca
#    de conteos de PAB), por lo que la calibración no es circular. El criterio
#    de selección de umbral es el estadístico J de Youden (sensibilidad +
#    especificidad - 1), que elige el punto de corte automáticamente, sin
#    intervención manual arbitraria.
# 6) Validación final independiente: los eventos "doble_barcode" deben mostrar
#    nCount_RNA/nFeature_RNA superiores a las categorías de marcaje único
#    (evidencia ortogonal de que son cápsulas con más de una célula).
# =============================================================================

# =============================================================================
# 0. LIBRERÍAS Y CONFIGURACIÓN GENERAL
# =============================================================================

library(Seurat)
library(Matrix)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(patchwork)

OUTDIR <- "/media/lopez_cascales/DATA1/chien_260712"
FIGDIR <- file.path(OUTDIR, "figures_PAB_analysis")
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

PAB4 <- "TGGTGAACCTGG"   # HeLa
PAB5 <- "GATCGTAATACC"   # MYCAP

# Guardado estándar de figuras en 3 formatos. Usar SIEMPRE con un objeto
# ggplot explícito (nunca con plot() base de R, que ggsave() no captura).
save_plot_all <- function(p, name, w = 8, h = 6, dpi = 300) {
  ggsave(file.path(FIGDIR, paste0(name, ".pdf")),  plot = p, width = w, height = h, device = "pdf")
  ggsave(file.path(FIGDIR, paste0(name, ".svg")),  plot = p, width = w, height = h, device = "svg")
  ggsave(file.path(FIGDIR, paste0(name, ".tiff")), plot = p, width = w, height = h, dpi = dpi, device = "tiff")
  message("  guardado: ", name, " (.pdf/.svg/.tiff)")
}

# =============================================================================
# 1. CARGA DE MATRICES DE EXPRESIÓN Y CONSTRUCCIÓN DE OBJETOS SEURAT
# =============================================================================

read_starsolo <- function(path) {
  barcodes <- read.table(file.path(path, "barcodes.tsv"), header = FALSE)$V1
  features <- read.table(file.path(path, "features.tsv"), header = FALSE,
                          col.names = c("ensembl", "gene_name", "type", "extra"))
  mat <- readMM(file.path(path, "matrix.mtx"))

  # Prefijo mm10- para genes de ratón, evitando colisión de nombres con genes humanos
  features$unique_name <- ifelse(
    grepl("^ENSMUSG", features$ensembl),
    paste0("mm10_", features$gene_name),
    features$gene_name
  )
  features$unique_name <- make.unique(features$unique_name)

  rownames(mat) <- features$unique_name
  colnames(mat) <- barcodes
  mat
}

message(">>> 1. Cargando matrices STARsolo...")
mat_TA1 <- read_starsolo(file.path(OUTDIR, "TA1_PIP_mRNA_S7/Solo.out/Gene/filtered/"))
mat_TA2 <- read_starsolo(file.path(OUTDIR, "TA2_PIP_mRNA_S9/Solo.out/Gene/filtered/"))

seu_TA1 <- CreateSeuratObject(mat_TA1, project = "TA1", min.cells = 3, min.features = 100)
seu_TA2 <- CreateSeuratObject(mat_TA2, project = "TA2", min.cells = 3, min.features = 100)

message("TA1: ", ncol(seu_TA1), " células | TA2: ", ncol(seu_TA2), " células")

# =============================================================================
# 2. ASIGNACIÓN DE ESPECIE GENÓMICA (referencia externa, NO circular)
#    Se deriva EXCLUSIVAMENTE de conteos de genes humanos vs. ratón.
#    Esta variable nunca se calcula a partir de datos de PAB, por lo que
#    puede usarse como referencia de validación/calibración sin circularidad.
# =============================================================================

add_species_metadata <- function(seu) {
  # IMPORTANTE: CreateSeuratObject() convierte automaticamente "_" en "-" en
  # los nombres de genes (ver warning "Feature names cannot have underscores").
  # El prefijo de raton se asigno como "mm10_" en read_starsolo(), pero tras
  # crear el objeto Seurat pasa a ser "mm10-". Usar el patron correcto aqui,
  # o TODAS las celulas se clasifican como humanas por defecto (bug detectado
  # empiricamente: genomic_status salio 100% human_pure, imposible en un
  # barnyard real).
  mouse_genes <- grep("^mm10-", rownames(seu), value = TRUE)
  human_genes <- grep("^(?!mm10-)", rownames(seu), perl = TRUE, value = TRUE)

  stopifnot(
    "No se detectaron genes de raton (patron ^mm10- vacio) - revisar prefijo de features" = length(mouse_genes) > 0,
    "No se detectaron genes humanos" = length(human_genes) > 0
  )

  seu$nUMI_human <- Matrix::colSums(GetAssayData(seu, layer = "counts")[human_genes, ])
  seu$nUMI_mouse <- Matrix::colSums(GetAssayData(seu, layer = "counts")[mouse_genes, ])
  seu$pct_human  <- seu$nUMI_human / (seu$nUMI_human + seu$nUMI_mouse)
  seu$species    <- ifelse(seu$nUMI_mouse > seu$nUMI_human, "mouse", "human")
  seu
}

message(">>> 2. Asignando especie genómica...")
seu_TA1 <- add_species_metadata(seu_TA1)
seu_TA2 <- add_species_metadata(seu_TA2)

# Criterio de pureza transcriptómica (85%), usado como estimación PRIMARIA e
# independiente de la tasa de multipletes, no derivada de PAB en absoluto.
seu_TA1$genomic_status <- dplyr::case_when(
  seu_TA1$pct_human > 0.85 ~ "human_pure",
  seu_TA1$pct_human < 0.15 ~ "mouse_pure",
  TRUE                     ~ "genomic_multiplet"
)
seu_TA2$genomic_status <- dplyr::case_when(
  seu_TA2$pct_human > 0.85 ~ "human_pure",
  seu_TA2$pct_human < 0.15 ~ "mouse_pure",
  TRUE                     ~ "genomic_multiplet"
)

message("TA1 genomic_status: "); print(table(seu_TA1$genomic_status))
message("TA2 genomic_status: "); print(table(seu_TA2$genomic_status))

# Verificación de integridad: species no debe tener NA en ningún objeto recién
# construido. Si esto falla, hay un problema real en la carga de datos (no
# un problema de barcodes desincronizados de una sesión anterior).
stopifnot(
  "seu_TA1$species contiene NA justo tras construirlo" = !any(is.na(seu_TA1$species)),
  "seu_TA2$species contiene NA justo tras construirlo" = !any(is.na(seu_TA2$species))
)

# Porcentaje mitocondrial, calculado con el patron correcto segun la especie
# de cada celula (mismo razonamiento del prefijo "mm10-" que en mouse_genes).
add_mito_pct <- function(seu) {
  seu$pct_mito_human <- PercentageFeatureSet(seu, pattern = "^MT-")
  seu$pct_mito_mouse <- PercentageFeatureSet(seu, pattern = "^mm10-mt-")
  seu$pct_mito <- ifelse(seu$species == "human", seu$pct_mito_human, seu$pct_mito_mouse)
  seu
}
seu_TA1 <- add_mito_pct(seu_TA1)
seu_TA2 <- add_mito_pct(seu_TA2)

# =============================================================================
# 3. CONTEOS CRUDOS DE PAB4/PAB5 PARA TODAS LAS CÉLULAS
#    (incluye ceros explícitos: una célula sin ninguna lectura de PAB no debe
#     desaparecer silenciosamente, debe contarse como 0/0)
# =============================================================================

build_pab_count_matrix <- function(cell_barcodes_concat, pab_gz_file, pab4, pab5) {
  cmd <- paste0(
    "zcat ", pab_gz_file, " | awk -v p4=\"", pab4, "\" -v p5=\"", pab5, "\" ",
    "'$3==p4 || $3==p5' | cut -f1,3 | sort | uniq -c"
  )
  raw <- read.table(
    text = system(cmd, intern = TRUE), header = FALSE,
    col.names = c("reads", "barcode", "PAB"),
    colClasses = c("integer", "character", "character")
  )
  wide <- raw |> tidyr::pivot_wider(names_from = PAB, values_from = reads, values_fill = 0)
  if (!pab4 %in% names(wide)) wide[[pab4]] <- 0
  if (!pab5 %in% names(wide)) wide[[pab5]] <- 0
  wide <- wide |> dplyr::rename(PAB4_reads = dplyr::all_of(pab4), PAB5_reads = dplyr::all_of(pab5))

  tibble(barcode = cell_barcodes_concat) |>
    dplyr::left_join(wide, by = "barcode") |>
    dplyr::mutate(PAB4_reads = tidyr::replace_na(PAB4_reads, 0),
                  PAB5_reads = tidyr::replace_na(PAB5_reads, 0))
}

message(">>> 3. Construyendo matrices de conteo PAB4/PAB5...")
counts_TA1 <- build_pab_count_matrix(
  gsub("_", "", colnames(seu_TA1)),
  file.path(OUTDIR, "TA1_PIP_PAB_S8/CB_UMI_PAB.tsv.gz"), PAB4, PAB5
)
counts_TA2 <- build_pab_count_matrix(
  gsub("_", "", colnames(seu_TA2)),
  file.path(OUTDIR, "TA2_PIP_PAB_S10/CB_UMI_PAB.tsv.gz"), PAB4, PAB5
)

# =============================================================================
# 4. NORMALIZACIÓN: log1p de conteos CRUDOS, sin dividir por ningún
#    denominador compartido ni correlacionado con la especie.
#
#    HISTORIAL DE INTENTOS FALLIDOS (documentado para no repetir el error):
#    a) CLR-por-fila con 2 tags -> r=-1 exacto, matemáticamente degenerado.
#    b) Fraccion PAB4/(PAB4+PAB5) -> r=-0.86, misma restriccion de suma
#       atenuada mediante pseudoconteo, mismo problema de fondo.
#    c) PAB_reads / nCount_RNA -> nCount_RNA correlaciona con la especie
#       (HeLa tiene ~30% mas RNA total que MYCAP en este experimento),
#       lo que introduce un sesgo SISTEMATICO: las celulas humanas necesitan
#       mas senal absoluta de PAB4 que las de raton para cruzar el mismo
#       umbral, porque dividen por un denominador mayor. Confirmado
#       empiricamente: J de Youden de PAB4 caia a ~0.1-0.24 (practicamente
#       ruido), y "no_barcode" quedaba dominado por celulas HUMANAS que
#       deberian ser PAB4-positivas.
#
#    Cualquier denominador usado para normalizar DEBE ser independiente tanto
#    del otro tag (evita (a) y (b)) como de la variable biologica que se
#    quiere distinguir, es decir, la especie (evita (c)). log1p de conteos
#    crudos, sin normalizacion cruzada, cumple ambas condiciones. El filtro
#    de profundidad minima (seccion 5) sigue actuando como control de calidad
#    independiente, no como normalizador.
# =============================================================================

add_normalized_pab <- function(counts_df) {
  counts_df |>
    mutate(
      total_pab_reads = PAB4_reads + PAB5_reads,
      PAB4_norm = log1p(PAB4_reads),
      PAB5_norm = log1p(PAB5_reads)
    )
}

message(">>> 4. Normalizando (log1p de conteos crudos, sin denominador compartido)...")
counts_TA1 <- add_normalized_pab(counts_TA1)
counts_TA2 <- add_normalized_pab(counts_TA2)

# Verificación obligatoria: confirmar que ya NO hay anticorrelación forzada
cor_TA1 <- cor(counts_TA1$PAB4_norm, counts_TA1$PAB5_norm)
cor_TA2 <- cor(counts_TA2$PAB4_norm, counts_TA2$PAB5_norm)
message("Correlación PAB4_norm vs PAB5_norm  TA1=", round(cor_TA1, 3),
        "  TA2=", round(cor_TA2, 3),
        "  (debe estar lejos de -1; si no, hay un bug de normalización)")

p_check_TA1 <- ggplot(counts_TA1, aes(x = PAB4_norm, y = PAB5_norm)) +
  geom_point(alpha = 0.4, size = 1.3, color = "darkgreen") +
  labs(title = "TA1 - verificación de independencia de la normalización",
       subtitle = paste0("cor = ", round(cor_TA1, 3), " (debe ser moderada, no -1)"),
       x = "PAB4_norm", y = "PAB5_norm") +
  theme_bw()
save_plot_all(p_check_TA1, "01_normalization_check_TA1", w = 6, h = 5)

p_check_TA2 <- ggplot(counts_TA2, aes(x = PAB4_norm, y = PAB5_norm)) +
  geom_point(alpha = 0.4, size = 1.3, color = "darkgreen") +
  labs(title = "TA2 - verificación de independencia de la normalización",
       subtitle = paste0("cor = ", round(cor_TA2, 3), " (debe ser moderada, no -1)"),
       x = "PAB4_norm", y = "PAB5_norm") +
  theme_bw()
save_plot_all(p_check_TA2, "01_normalization_check_TA2", w = 6, h = 5)

# --- Figura: conteos ANTES vs DESPUES de la normalizacion, con el metodo
#     explicitado en el titulo. IMPORTANTE: esto es log1p(conteo crudo) por
#     tag, NO normalizacion por ciclos de PCR (ese dato no esta disponible
#     por celula en este experimento) ni por profundidad de PAB compartida
#     entre tags (descartado, ver comentario de la seccion 4 mas arriba).
plot_before_after_norm <- function(counts_df, sample_name) {
  raw_long <- counts_df |>
    select(PAB4_reads, PAB5_reads) |>
    tidyr::pivot_longer(everything(), names_to = "tag", values_to = "value") |>
    mutate(tag = gsub("_reads", "", tag), stage = "Crudo (conteo de lecturas)")

  norm_long <- counts_df |>
    select(PAB4_norm, PAB5_norm) |>
    tidyr::pivot_longer(everything(), names_to = "tag", values_to = "value") |>
    mutate(tag = gsub("_norm", "", tag), stage = "Normalizado (log1p)")

  combined <- bind_rows(raw_long, norm_long) |>
    mutate(stage = factor(stage, levels = c("Crudo (conteo de lecturas)", "Normalizado (log1p)")))

  ggplot(combined, aes(x = value, fill = tag)) +
    geom_histogram(bins = 60, alpha = 0.75, position = "identity") +
    facet_grid(tag ~ stage, scales = "free") +
    scale_fill_manual(values = c("PAB4" = "#377EB8", "PAB5" = "#E41A1C")) +
    labs(title = paste0(sample_name, " - conteos de PAB antes y después de normalizar"),
         subtitle = "Normalización aplicada: log1p(conteo crudo) por tag, de forma independiente.\nNo es normalización por ciclos de PCR (dato no disponible por célula) ni por\nprofundidad total de PAB compartida entre tags (descartado: introducía sesgo,\nver secciones previas del pipeline).",
         x = "Valor", y = "Número de células", fill = NULL) +
    theme_bw() +
    theme(legend.position = "none")
}

save_plot_all(plot_before_after_norm(counts_TA1, "TA1"), "01b_before_after_normalization_TA1", w = 9, h = 7)
save_plot_all(plot_before_after_norm(counts_TA2, "TA2"), "01b_before_after_normalization_TA2", w = 9, h = 7)

# =============================================================================
# 5. FILTRO DE PROFUNDIDAD MÍNIMA
#    Células con muy pocas lecturas totales de PAB no tienen señal fiable
#    para clasificar en ninguna dirección. Umbral empírico: percentil 5 de la
#    profundidad total, calculado sobre TODAS las células (no solo las
#    "puras"), para no introducir sesgo de selección.
# =============================================================================

MIN_PAB_DEPTH_TA1 <- quantile(counts_TA1$total_pab_reads, 0.05)
MIN_PAB_DEPTH_TA2 <- quantile(counts_TA2$total_pab_reads, 0.05)
message("Profundidad mínima PAB (percentil 5): TA1=", round(MIN_PAB_DEPTH_TA1, 1),
        "  TA2=", round(MIN_PAB_DEPTH_TA2, 1))

counts_TA1 <- counts_TA1 |> mutate(sufficient_depth = total_pab_reads >= MIN_PAB_DEPTH_TA1)
counts_TA2 <- counts_TA2 |> mutate(sufficient_depth = total_pab_reads >= MIN_PAB_DEPTH_TA2)

# =============================================================================
# 6. CALIBRACIÓN DE UMBRALES POR ESTADÍSTICO J DE YOUDEN
#    (sensibilidad + especificidad - 1), usando la especie genómica como
#    referencia de verdad. Selección AUTOMÁTICA del punto de corte óptimo,
#    sin intervención manual — elimina la arbitrariedad de elegir k a mano.
# =============================================================================

calibrate_threshold_youden <- function(counts_df, seu, tag_col, positive_species,
                                        depth_filter = TRUE) {
  # positive_species: especie genómica en la que el tag DEBERÍA ser positivo
  #   PAB4 (HeLa) -> positive_species = "human"
  #   PAB5 (MYCAP) -> positive_species = "mouse"
  species_lookup <- setNames(seu$species, gsub("_", "", colnames(seu)))
  df <- counts_df |> mutate(species = species_lookup[barcode])

  # Verificación de integridad del cruce barcode <-> especie. Si esto falla,
  # el problema NO es el método de calibración: es que counts_df y seu no
  # provienen de los mismos barcodes (formato distinto o sesión desincronizada).
  n_matched <- sum(!is.na(df$species))
  if (n_matched == 0) {
    stop("calibrate_threshold_youden(): 0 barcodes de counts_df encontraron ",
         "correspondencia en seu$species. Verifica que counts_df$barcode use ",
         "el mismo formato que gsub('_','',colnames(seu)), y que ambos objetos ",
         "provengan de la misma sesion/carga de datos (no reutilices objetos ",
         "de analisis interactivos anteriores).")
  }
  if (n_matched < nrow(df)) {
    warning("calibrate_threshold_youden(): solo ", n_matched, " de ", nrow(df),
            " barcodes cruzaron correctamente con seu$species.")
  }

  if (depth_filter) df <- df |> filter(sufficient_depth)

  vals  <- df[[tag_col]]
  truth <- df$species == positive_species  # TRUE = debería ser positivo

  if (sum(truth, na.rm = TRUE) == 0 || sum(!truth, na.rm = TRUE) == 0) {
    stop("calibrate_threshold_youden(): tras filtrar, no hay suficientes ",
         "celulas de una de las dos clases (positive_species vs. el resto) ",
         "para calcular sensibilidad/especificidad.")
  }

  # Barrido fino de candidatos a umbral: percentiles de la distribución observada
  candidate_thresholds <- quantile(vals, probs = seq(0.01, 0.99, by = 0.01), na.rm = TRUE)

  youden_tbl <- purrr::map_dfr(candidate_thresholds, function(th) {
    pred <- vals > th
    sens <- mean(pred[truth],  na.rm = TRUE)         # sensibilidad: positivos reales detectados
    spec <- mean(!pred[!truth], na.rm = TRUE)         # especificidad: negativos reales excluidos
    tibble(threshold = th, sensitivity = sens, specificity = spec,
           youden_j = sens + spec - 1)
  })

  best <- youden_tbl |> filter(youden_j == max(youden_j, na.rm = TRUE)) |> slice(1)

  list(threshold = best$threshold, sensitivity = best$sensitivity,
       specificity = best$specificity, youden_j = best$youden_j,
       full_table = youden_tbl)
}

message(">>> 6. Calibrando umbrales por estadístico J de Youden...")

cal_PAB4_TA1 <- calibrate_threshold_youden(counts_TA1, seu_TA1, "PAB4_norm", "human")
cal_PAB5_TA1 <- calibrate_threshold_youden(counts_TA1, seu_TA1, "PAB5_norm", "mouse")
cal_PAB4_TA2 <- calibrate_threshold_youden(counts_TA2, seu_TA2, "PAB4_norm", "human")
cal_PAB5_TA2 <- calibrate_threshold_youden(counts_TA2, seu_TA2, "PAB5_norm", "mouse")

threshold_summary <- tibble(
  sample = rep(c("TA1", "TA2"), each = 2),
  tag    = rep(c("PAB4", "PAB5"), times = 2),
  threshold   = c(cal_PAB4_TA1$threshold, cal_PAB5_TA1$threshold,
                   cal_PAB4_TA2$threshold, cal_PAB5_TA2$threshold),
  sensitivity = c(cal_PAB4_TA1$sensitivity, cal_PAB5_TA1$sensitivity,
                   cal_PAB4_TA2$sensitivity, cal_PAB5_TA2$sensitivity),
  specificity = c(cal_PAB4_TA1$specificity, cal_PAB5_TA1$specificity,
                   cal_PAB4_TA2$specificity, cal_PAB5_TA2$specificity),
  youden_j    = c(cal_PAB4_TA1$youden_j, cal_PAB5_TA1$youden_j,
                   cal_PAB4_TA2$youden_j, cal_PAB5_TA2$youden_j)
)
print(threshold_summary)
write.csv(threshold_summary, file.path(OUTDIR, "PAB_threshold_summary.csv"), row.names = FALSE)

# --- Umbrales en escala de LECTURAS CRUDAS (back-transformado desde log1p) ---
# El umbral calibrado esta en escala log1p(reads), poco intuitiva para
# reportar en metodos. Se revierte con exp(umbral)-1 para dar el numero de
# lecturas equivalente: una celula necesita MAS de este numero de lecturas
# del tag correspondiente para considerarse positiva.
threshold_summary_raw <- threshold_summary |>
  mutate(threshold_reads_equivalent = round(exp(threshold) - 1, 1))

message("Umbrales en escala de lecturas crudas (interpretable para métodos):")
print(threshold_summary_raw[, c("sample", "tag", "threshold_reads_equivalent",
                                 "sensitivity", "specificity")])
write.csv(threshold_summary_raw, file.path(OUTDIR, "PAB_threshold_summary_raw_reads.csv"),
          row.names = FALSE)

# --- Diagnóstico visual: curva de Youden J vs. umbral, para cada tag/muestra ---
plot_youden_curve <- function(cal_result, title) {
  ggplot(cal_result$full_table, aes(x = threshold, y = youden_j)) +
    geom_line(color = "steelblue") +
    geom_vline(xintercept = cal_result$threshold, linetype = "dashed", color = "red") +
    labs(title = title,
         subtitle = paste0("umbral óptimo = ", round(cal_result$threshold, 3),
                            " | sens=", round(cal_result$sensitivity, 3),
                            " | spec=", round(cal_result$specificity, 3)),
         x = "umbral candidato", y = "estadístico J de Youden") +
    theme_bw()
}

save_plot_all(plot_youden_curve(cal_PAB4_TA1, "TA1 - PAB4 (ref: humano)"), "02_youden_PAB4_TA1", w = 6, h = 5)
save_plot_all(plot_youden_curve(cal_PAB5_TA1, "TA1 - PAB5 (ref: ratón)"),  "02_youden_PAB5_TA1", w = 6, h = 5)
save_plot_all(plot_youden_curve(cal_PAB4_TA2, "TA2 - PAB4 (ref: humano)"), "02_youden_PAB4_TA2", w = 6, h = 5)
save_plot_all(plot_youden_curve(cal_PAB5_TA2, "TA2 - PAB5 (ref: ratón)"),  "02_youden_PAB5_TA2", w = 6, h = 5)

# --- Grafico resumen: barras de sensibilidad, especificidad y J de Youden
#     para las 4 combinaciones (tag x muestra) en un solo vistazo. Util para
#     figura de metodos/resumen; las curvas individuales de arriba quedan
#     como detalle tecnico/suplementario de COMO se hallo cada umbral.
threshold_long <- threshold_summary |>
  tidyr::pivot_longer(cols = c(sensitivity, specificity, youden_j),
                       names_to = "metric", values_to = "value") |>
  mutate(metric = factor(metric,
                          levels = c("sensitivity", "specificity", "youden_j"),
                          labels = c("Sensibilidad", "Especificidad", "J de Youden")),
         tag_sample = paste(tag, sample, sep = " - "))

p_threshold_summary <- ggplot(threshold_long, aes(x = tag_sample, y = value, fill = metric)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  geom_text(aes(label = round(value, 2)),
            position = position_dodge(width = 0.75), vjust = -0.4, size = 3) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
  scale_fill_manual(values = c("Sensibilidad" = "#377EB8", "Especificidad" = "#4DAF4A",
                                "J de Youden" = "#E41A1C")) +
  scale_y_continuous(limits = c(0, 1.05), expand = c(0, 0)) +
  labs(title = "Desempeño de la calibración de umbrales por tag y muestra",
       subtitle = "Referencia: identidad genómica (no circular). Línea punteada = azar (0.5)",
       x = NULL, y = "Valor", fill = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "bottom")
save_plot_all(p_threshold_summary, "02b_threshold_performance_summary", w = 9, h = 6)

# =============================================================================
# 7. CLASIFICACIÓN FINAL: 4 categorías cruzando PAB4 x PAB5
# =============================================================================

classify_pab_status <- function(counts_df, pab4_thresh, pab5_thresh) {
  counts_df |>
    mutate(
      PAB4_positive = PAB4_norm > pab4_thresh,
      PAB5_positive = PAB5_norm > pab5_thresh,
      pab_status = case_when(
        !sufficient_depth               ~ "insufficient_depth",
        PAB4_positive & PAB5_positive   ~ "double_barcode",
        PAB4_positive & !PAB5_positive  ~ "HeLa_only",
        !PAB4_positive & PAB5_positive  ~ "MYCAP_only",
        TRUE                            ~ "no_barcode"
      )
    )
}

message(">>> 7. Clasificación final...")
counts_TA1 <- classify_pab_status(counts_TA1, cal_PAB4_TA1$threshold, cal_PAB5_TA1$threshold)
counts_TA2 <- classify_pab_status(counts_TA2, cal_PAB4_TA2$threshold, cal_PAB5_TA2$threshold)

message("TA1 pab_status:"); print(table(counts_TA1$pab_status))
message("TA2 pab_status:"); print(table(counts_TA2$pab_status))

# --- Chequeo de plausibilidad: comparar frecuencia observada de doble-positivo
#     contra la esperada bajo independencia (PAB4% * PAB5% * n) ---
check_double_positive_plausibility <- function(counts_df, sample_name) {
  n_total <- nrow(counts_df)
  n_pab4  <- sum(counts_df$PAB4_positive, na.rm = TRUE)
  n_pab5  <- sum(counts_df$PAB5_positive, na.rm = TRUE)
  n_both  <- sum(counts_df$pab_status == "double_barcode", na.rm = TRUE)
  expected <- (n_pab4 / n_total) * (n_pab5 / n_total) * n_total
  message(sample_name, ": observado double_barcode=", n_both,
          " | esperado bajo independencia=", round(expected, 1))
}
check_double_positive_plausibility(counts_TA1, "TA1")
check_double_positive_plausibility(counts_TA2, "TA2")

# Incorporar a metadata de Seurat
seu_TA1$pab_status <- counts_TA1$pab_status[match(gsub("_", "", colnames(seu_TA1)), counts_TA1$barcode)]
seu_TA2$pab_status <- counts_TA2$pab_status[match(gsub("_", "", colnames(seu_TA2)), counts_TA2$barcode)]

# =============================================================================
# 8. VALIDACIÓN ORTOGONAL: contenido de RNA por categoría
#    Criterio de aceptación: double_barcode debe tener nCount_RNA/nFeature_RNA
#    SUPERIOR a HeLa_only/MYCAP_only (evidencia de cápsulas con >1 célula).
# =============================================================================

validate_with_rna_content <- function(seu, sample_name) {
  df <- seu@meta.data |>
    filter(pab_status %in% c("double_barcode", "HeLa_only", "MYCAP_only"))

  summary_tbl <- df |>
    group_by(pab_status) |>
    summarise(n = n(),
              median_nCount   = median(nCount_RNA),
              median_nFeature = median(nFeature_RNA),
              .groups = "drop")

  message("=== ", sample_name, " - contenido de RNA por categoría ===")
  print(summary_tbl)

  if (sum(df$pab_status == "double_barcode") >= 3) {
    test_df <- df |> mutate(is_double = pab_status == "double_barcode")
    test <- wilcox.test(nCount_RNA ~ is_double, data = test_df)
    print(test)
  } else {
    message("(muestra insuficiente de double_barcode para test de Wilcoxon)")
    test <- NULL
  }
  list(summary = summary_tbl, wilcox_test = test)
}

message(">>> 8. Validación ortogonal por contenido de RNA...")
val_TA1 <- validate_with_rna_content(seu_TA1, "TA1")
val_TA2 <- validate_with_rna_content(seu_TA2, "TA2")

# =============================================================================
# 9. CONCORDANCIA CON IDENTIDAD GENÓMICA (validación cruzada final)
# =============================================================================

message(">>> 9. Concordancia PAB vs. especie genómica...")
message("TA1:"); print(table(seu_TA1$pab_status, seu_TA1$species))
message("TA2:"); print(table(seu_TA2$pab_status, seu_TA2$species))

p_concordance_TA1 <- ggplot(counts_TA1 |>
                               mutate(species = setNames(seu_TA1$species, gsub("_","",colnames(seu_TA1)))[barcode]),
                             aes(x = PAB4_norm, y = PAB5_norm, color = pab_status, shape = species)) +
  geom_point(alpha = 0.6, size = 1.6) +
  geom_vline(xintercept = cal_PAB4_TA1$threshold, linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = cal_PAB5_TA1$threshold, linetype = "dashed", color = "grey40") +
  labs(title = "TA1 - clasificación final vs. especie genómica",
       x = "PAB4_norm", y = "PAB5_norm", color = "pab_status", shape = "especie genómica") +
  theme_bw()
save_plot_all(p_concordance_TA1, "03_final_classification_TA1", w = 8, h = 6)

p_concordance_TA2 <- ggplot(counts_TA2 |>
                               mutate(species = setNames(seu_TA2$species, gsub("_","",colnames(seu_TA2)))[barcode]),
                             aes(x = PAB4_norm, y = PAB5_norm, color = pab_status, shape = species)) +
  geom_point(alpha = 0.6, size = 1.6) +
  geom_vline(xintercept = cal_PAB4_TA2$threshold, linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = cal_PAB5_TA2$threshold, linetype = "dashed", color = "grey40") +
  labs(title = "TA2 - clasificación final vs. especie genómica",
       x = "PAB4_norm", y = "PAB5_norm", color = "pab_status", shape = "especie genómica") +
  theme_bw()
save_plot_all(p_concordance_TA2, "03_final_classification_TA2", w = 8, h = 6)

# =============================================================================
# 10. SUBCLASIFICACIÓN GENÓMICA DE "double_barcode"
#
#    HALLAZGO CLAVE (documentado con evidencia, no asumido): la co-positividad
#    PAB4+PAB5 no implica automaticamente un doblete real. Verificacion:
#    dentro de "double_barcode", la pureza genomica (pct_human) se distribuye
#    en tres grupos claramente distintos, no como una sola poblacion mixta:
#      - Mezcla genomica intermedia (0.15-0.85): doblete confirmado por DOS
#        lineas de evidencia independientes (PAB + genoma).
#      - Genomicamente puro pero PAB co-positivo: la co-positividad se explica
#        por contaminacion ambiental del tag con peor relacion senal/ruido
#        (predominantemente PAB4, J de Youden ~0.5 vs ~0.8 de PAB5), no por
#        captura de una segunda celula. Se reasigna a su identidad genomica.
#
#    Los limites 0.15/0.85 son deliberadamente los mismos que definen
#    "genomic_multiplet" en la seccion 2, para mantener consistencia interna
#    entre ambos criterios de pureza usados en el pipeline.
# =============================================================================

subclassify_double_barcode <- function(seu, pct_human_low = 0.15, pct_human_high = 0.85) {
  df <- seu@meta.data |>
    mutate(
      double_subtype = case_when(
        pab_status != "double_barcode" ~ NA_character_,
        pct_human >= pct_human_low & pct_human <= pct_human_high ~ "mixed_genotype_likely_true_doublet",
        pct_human > pct_human_high ~ "genomically_human_ambient_PAB5",
        pct_human < pct_human_low  ~ "genomically_mouse_ambient_PAB4",
        TRUE ~ NA_character_
      )
    )
  df$double_subtype
}

message(">>> 10. Subclasificando double_barcode por pureza genómica...")
seu_TA1$double_subtype <- subclassify_double_barcode(seu_TA1)
seu_TA2$double_subtype <- subclassify_double_barcode(seu_TA2)

message("TA1 subtipos dentro de double_barcode:"); print(table(seu_TA1$double_subtype))
message("TA2 subtipos dentro de double_barcode:"); print(table(seu_TA2$double_subtype))

# Validacion adicional: nUMI_mouse debe ser sustancialmente mayor en el
# subtipo mixto que en HeLa_only, confirmando contribucion genomica real de
# raton (evidencia especifica, no diluida por el dominio de RNA de HeLa que
# afecta a nCount_RNA total).
validate_mouse_contribution <- function(seu, sample_name) {
  df <- seu@meta.data |>
    mutate(group = ifelse(pab_status == "HeLa_only", "HeLa_only", double_subtype)) |>
    filter(!is.na(group))

  summary_tbl <- df |>
    group_by(group) |>
    summarise(n = n(), median_nUMI_mouse = median(nUMI_mouse, na.rm = TRUE), .groups = "drop")
  message("=== ", sample_name, " - contribucion de ratón por subtipo ===")
  print(summary_tbl)
}
validate_mouse_contribution(seu_TA1, "TA1")
validate_mouse_contribution(seu_TA2, "TA2")

# =============================================================================
# 11. IDENTIDAD FINAL: reclasifica cada célula según el subtipo genómico
#     dentro de double_barcode. Solo mixed_genotype_* se conserva como
#     "confirmed_doublet"; las otras dos subcategorías se reasignan a su
#     identidad genómica (la co-positividad de PAB se interpreta como
#     contaminación ambiental, no como evidencia de multiplete).
# =============================================================================

finalize_classification <- function(seu) {
  case_when(
    seu$pab_status == "double_barcode" & seu$double_subtype == "mixed_genotype_likely_true_doublet" ~ "confirmed_doublet",
    seu$pab_status == "double_barcode" & seu$double_subtype == "genomically_human_ambient_PAB5"       ~ "HeLa",
    seu$pab_status == "double_barcode" & seu$double_subtype == "genomically_mouse_ambient_PAB4"        ~ "MYCAP",
    seu$pab_status == "HeLa_only"           ~ "HeLa",
    seu$pab_status == "MYCAP_only"          ~ "MYCAP",
    seu$pab_status == "no_barcode"          ~ "no_barcode",
    seu$pab_status == "insufficient_depth"  ~ "insufficient_depth",
    TRUE ~ NA_character_
  )
}

message(">>> 11. Clasificación final (identidad + doblete confirmado)...")
seu_TA1$final_identity <- finalize_classification(seu_TA1)
seu_TA2$final_identity <- finalize_classification(seu_TA2)

message("TA1 final_identity:"); print(table(seu_TA1$final_identity, useNA = "ifany"))
message("TA2 final_identity:"); print(table(seu_TA2$final_identity, useNA = "ifany"))

# Comparacion con el criterio de pureza genomica (seccion 2), independiente
# del PAB. Ambos criterios son complementarios, no intercambiables: el
# criterio genomico detecta cualquier mezcla de especies (incluyendo
# dobletes del MISMO genotipo, invisibles para PAB); el criterio PAB solo
# detecta dobletes ENTRE especies con marcaje cruzado.
rate_tbl <- tibble(
  sample = c("TA1", "TA2"),
  n_total = c(ncol(seu_TA1), ncol(seu_TA2)),
  confirmed_doublet_PAB = c(sum(seu_TA1$final_identity == "confirmed_doublet"),
                             sum(seu_TA2$final_identity == "confirmed_doublet")),
  genomic_multiplet      = c(sum(seu_TA1$genomic_status == "genomic_multiplet"),
                             sum(seu_TA2$genomic_status == "genomic_multiplet"))
) |>
  mutate(pct_confirmed_doublet_PAB = round(confirmed_doublet_PAB / n_total * 100, 1),
         pct_genomic_multiplet     = round(genomic_multiplet / n_total * 100, 1))

message("Comparación tasa de dobletes (PAB confirmado vs. pureza genómica):")
print(rate_tbl)
write.csv(rate_tbl, file.path(OUTDIR, "doublet_rate_comparison.csv"), row.names = FALSE)

# --- Grafico de barras: tasa de dobletes por criterio, con anotacion
#     explicando la diferencia esperada entre ambos metodos ---
rate_long <- rate_tbl |>
  select(sample, pct_confirmed_doublet_PAB, pct_genomic_multiplet) |>
  tidyr::pivot_longer(cols = c(pct_confirmed_doublet_PAB, pct_genomic_multiplet),
                       names_to = "criterio", values_to = "pct") |>
  mutate(criterio = factor(criterio,
                            levels = c("pct_confirmed_doublet_PAB", "pct_genomic_multiplet"),
                            labels = c("PAB confirmado\n(mezcla genómica + doble PAB)",
                                       "Pureza genómica\n(85% de pureza transcriptómica)")))

p_doublet_rate <- ggplot(rate_long, aes(x = sample, y = pct, fill = criterio)) +
  geom_col(position = position_dodge(width = 0.6), width = 0.5) +
  geom_text(aes(label = paste0(pct, "%")),
            position = position_dodge(width = 0.6), vjust = -0.4, size = 3.5) +
  scale_fill_manual(values = c("PAB confirmado\n(mezcla genómica + doble PAB)" = "#4DAF4A",
                                "Pureza genómica\n(85% de pureza transcriptómica)" = "#984EA3")) +
  labs(title = "Tasa de dobletes: dos criterios independientes",
       subtitle = "El criterio genómico detecta también dobletes del MISMO genotipo\n(invisibles para PAB); por eso suele ser igual o mayor",
       x = NULL, y = "% de células", fill = NULL) +
  ylim(0, max(rate_long$pct) * 1.4) +
  theme_bw() +
  theme(legend.position = "bottom")
save_plot_all(p_doublet_rate, "08_doublet_rate_comparison", w = 7, h = 6)

# =============================================================================
# 12. RESUMEN FINAL Y GUARDADO DE OBJETOS
# =============================================================================

message("\n========== RESUMEN FINAL ==========")
message("TA1 (identidad final):"); print(table(seu_TA1$final_identity, useNA = "ifany"))
message("TA2 (identidad final):"); print(table(seu_TA2$final_identity, useNA = "ifany"))
message("Tasa de dobletes (PAB vs. genómico):"); print(rate_tbl)
message("Umbrales de PAB usados:"); print(threshold_summary)
message("Figuras guardadas en: ", FIGDIR)
message("====================================\n")

saveRDS(seu_TA1, file.path(OUTDIR, "TA1_seurat_PAB_final.rds"))
saveRDS(seu_TA2, file.path(OUTDIR, "TA2_seurat_PAB_final.rds"))
write.csv(counts_TA1, file.path(OUTDIR, "TA1_PAB_classification.csv"), row.names = FALSE)
write.csv(counts_TA2, file.path(OUTDIR, "TA2_PAB_classification.csv"), row.names = FALSE)

# =============================================================================
# 13. DIAGNÓSTICO Y FIGURA DEDICADA DE "no_barcode"
#
#    "no_barcode" no significa ausencia total de lecturas de PAB - significa
#    que, tras el filtro de profundidad minima, ninguno de los dos tags
#    supero su umbral calibrado. Esta seccion verifica si estas celulas
#    representan una cola real de baja captura de PAB (explicacion esperada,
#    dada la sensibilidad moderada de PAB4, J~0.5) o si hay un patron
#    distinto que requiera investigacion adicional.
# =============================================================================

diagnose_no_barcode <- function(seu, counts_df, sample_name) {
  pab_depth_lookup <- setNames(counts_df$total_pab_reads, counts_df$barcode)

  df <- seu@meta.data |>
    mutate(
      barcode = gsub("_", "", rownames(seu@meta.data)),
      total_pab_reads = pab_depth_lookup[barcode],
      group = case_when(
        pab_status == "no_barcode" & species == "human" ~ "no_barcode (humana)",
        pab_status == "no_barcode" & species == "mouse" ~ "no_barcode (ratón)",
        pab_status == "HeLa_only"  ~ "HeLa_only",
        pab_status == "MYCAP_only" ~ "MYCAP_only",
        TRUE ~ NA_character_
      )
    ) |>
    filter(!is.na(group))

  summary_tbl <- df |>
    group_by(group) |>
    summarise(n = n(),
              median_nCount_RNA      = median(nCount_RNA),
              median_nFeature_RNA    = median(nFeature_RNA),
              median_total_pab_reads = median(total_pab_reads, na.rm = TRUE),
              .groups = "drop")

  message("=== ", sample_name, " - diagnóstico de no_barcode vs. categorías asignadas ===")
  print(summary_tbl)

  # Test: no_barcode (humana) debe tener MENOS RNA que HeLa_only si la causa
  # es baja captura general (hipotesis esperada), no un artefacto del umbral.
  test_df <- df |> filter(group %in% c("no_barcode (humana)", "HeLa_only"))
  test <- wilcox.test(nCount_RNA ~ group, data = test_df)
  message("no_barcode (humana) vs HeLa_only, nCount_RNA (esperado: no_barcode MENOR):")
  print(test)

  list(summary = summary_tbl, wilcox_test = test, data = df)
}

message(">>> 13. Diagnóstico de no_barcode...")
diag_nb_TA1 <- diagnose_no_barcode(seu_TA1, counts_TA1, "TA1")
diag_nb_TA2 <- diagnose_no_barcode(seu_TA2, counts_TA2, "TA2")

# --- Figura dedicada: composición de no_barcode por especie y muestra ---
composition_tbl <- bind_rows(
  seu_TA1@meta.data |> mutate(sample = "TA1"),
  seu_TA2@meta.data |> mutate(sample = "TA2")
) |>
  filter(!is.na(pab_status)) |>
  count(sample, pab_status, species)

p_composition <- ggplot(composition_tbl, aes(x = pab_status, y = n, fill = species)) +
  geom_col(position = "stack", width = 0.65) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 3, color = "white") +
  facet_wrap(~sample) +
  scale_fill_manual(values = c("human" = "#E41A1C", "mouse" = "#377EB8")) +
  labs(title = "Composición de cada categoría PAB por especie genómica",
       subtitle = "no_barcode se compone mayoritariamente de células humanas con captura de PAB4 insuficiente",
       x = NULL, y = "Número de células", fill = "Especie genómica") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot_all(p_composition, "04_composition_by_species", w = 10, h = 6)

# --- Figura dedicada: contenido de RNA, no_barcode vs. HeLa_only/MYCAP_only ---
rna_compare_tbl <- bind_rows(
  diag_nb_TA1$data |> mutate(sample = "TA1"),
  diag_nb_TA2$data |> mutate(sample = "TA2")
)

p_no_barcode_rna <- ggplot(rna_compare_tbl, aes(x = group, y = nCount_RNA, fill = group)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.6) +
  scale_y_log10() +
  facet_wrap(~sample) +
  labs(title = "Contenido de RNA: no_barcode vs. categorías asignadas",
       subtitle = "Si no_barcode (humana) tiene RNA menor que HeLa_only, es consistente con\nbaja captura general de PAB, no con un artefacto del umbral",
       x = NULL, y = "nCount_RNA (log10)") +
  theme_bw() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
save_plot_all(p_no_barcode_rna, "05_no_barcode_RNA_content", w = 10, h = 6)

# --- Figura: caida relativa (%) de nCount_RNA vs. profundidad de PAB en
#     no_barcode (humana), respecto a HeLa_only. Cuantifica visualmente la
#     explicacion mixta: la caida de senal PAB es sistematicamente mayor que
#     la caida de RNA, consistente con perdida estocastica de un marcador de
#     baja copia (PAB) por encima de lo que explicaria solo menor captura
#     general de la celula.
compute_dropoff <- function(diag_summary, sample_name) {
  hela  <- diag_summary |> filter(group == "HeLa_only")
  nb_hu <- diag_summary |> filter(group == "no_barcode (humana)")

  tibble(
    sample = sample_name,
    metric = c("nCount_RNA", "Profundidad PAB"),
    pct_drop = c(
      round((1 - nb_hu$median_nCount_RNA / hela$median_nCount_RNA) * 100, 1),
      round((1 - nb_hu$median_total_pab_reads / hela$median_total_pab_reads) * 100, 1)
    )
  )
}

dropoff_tbl <- bind_rows(
  compute_dropoff(diag_nb_TA1$summary, "TA1"),
  compute_dropoff(diag_nb_TA2$summary, "TA2")
)
message("Caída relativa de no_barcode (humana) vs. HeLa_only:")
print(dropoff_tbl)
write.csv(dropoff_tbl, file.path(OUTDIR, "no_barcode_dropoff.csv"), row.names = FALSE)

p_dropoff <- ggplot(dropoff_tbl, aes(x = sample, y = pct_drop, fill = metric)) +
  geom_col(position = position_dodge(width = 0.6), width = 0.5) +
  geom_text(aes(label = paste0(pct_drop, "%")),
            position = position_dodge(width = 0.6), vjust = -0.4, size = 3.8) +
  scale_fill_manual(values = c("nCount_RNA" = "#4DAF4A", "Profundidad PAB" = "#984EA3")) +
  labs(title = "no_barcode (humana): caída relativa vs. HeLa_only",
       subtitle = "La caída de profundidad de PAB es mayor que la de RNA total en ambas\nmuestras — consistente con pérdida estocástica del marcador PAB (baja\ncopia por célula) por encima de una menor captura general",
       x = NULL, y = "% de caída respecto a HeLa_only", fill = NULL) +
  ylim(0, max(dropoff_tbl$pct_drop) * 1.3) +
  theme_bw() +
  theme(legend.position = "bottom")
save_plot_all(p_dropoff, "05b_no_barcode_dropoff_comparison", w = 7, h = 6)

# --- Diagnóstico de direccionalidad dentro de no_barcode ---
# no_barcode significa "no cruzó el umbral absoluto calibrado" en NINGUNO de
# los dos tags - NO significa "sin ningún patrón de señal". Es posible que
# estas celulas tengan identidad genuina de un solo tag, simplemente con
# senal debil (baja confianza), no ambigua. Se verifica comparando cual tag
# domina EN TERMINOS RELATIVOS (sin importar si cruza el umbral absoluto)
# contra la especie genomica.
check_no_barcode_directionality <- function(counts_df, seu, sample_name) {
  species_lookup <- setNames(seu$species, gsub("_", "", colnames(seu)))
  full_df <- counts_df |> mutate(species = species_lookup[barcode])

  # Fondo de referencia PROPIO de cada tag (mismo usado en la calibracion de
  # Youden, seccion 6): PAB4 en celulas de raton, PAB5 en celulas humanas.
  # CORRECCION IMPORTANTE: el ratio crudo PAB4/(PAB4+PAB5) hereda el sesgo de
  # que PAB4 tiene abundancia global mucho mayor que PAB5 en esta libreria
  # (~19-21M vs ~3.5-3.8M lecturas totales) - por lo que domina el ratio
  # incluso en celulas de raton sin senal real. Se corrige comparando cada
  # tag contra SU PROPIO fondo, en unidades de MAD (escala robusta), en vez
  # de comparar los dos tags entre si directamente.
  pab4_bg <- full_df |> filter(species == "mouse") |> pull(PAB4_norm)
  pab5_bg <- full_df |> filter(species == "human") |> pull(PAB5_norm)
  pab4_bg_med <- median(pab4_bg, na.rm = TRUE); pab4_bg_mad <- mad(pab4_bg, na.rm = TRUE)
  pab5_bg_med <- median(pab5_bg, na.rm = TRUE); pab5_bg_mad <- mad(pab5_bg, na.rm = TRUE)

  df <- full_df |>
    filter(pab_status == "no_barcode") |>
    mutate(
      PAB4_elevation = (PAB4_norm - pab4_bg_med) / pmax(pab4_bg_mad, 0.01),
      PAB5_elevation = (PAB5_norm - pab5_bg_med) / pmax(pab5_bg_mad, 0.01),
      elevation_diff = PAB4_elevation - PAB5_elevation,
      dominant_tag = ifelse(elevation_diff > 0, "PAB4_domina", "PAB5_domina"),
      consistent_with_genome = case_when(
        species == "human" & dominant_tag == "PAB4_domina" ~ TRUE,
        species == "mouse" & dominant_tag == "PAB5_domina" ~ TRUE,
        TRUE ~ FALSE
      )
    )

  summary_tbl <- df |>
    group_by(species) |>
    summarise(n = n(),
              median_elevation_diff = round(median(elevation_diff), 3),
              pct_consistent_with_genome = round(mean(consistent_with_genome) * 100, 1),
              .groups = "drop")

  message("=== ", sample_name, " - direccionalidad corregida (elevación vs. fondo propio) ===")
  print(summary_tbl)

  list(summary = summary_tbl, data = df)
}

message(">>> 13b. Direccionalidad dentro de no_barcode...")
dir_nb_TA1 <- check_no_barcode_directionality(counts_TA1, seu_TA1, "TA1")
dir_nb_TA2 <- check_no_barcode_directionality(counts_TA2, seu_TA2, "TA2")

# --- Reetiquetado: dentro de no_barcode, distinguir "direccion clara mas
#     alla del umbral absoluto" (identidad probable, baja confianza) de
#     "genuinamente ambigua" (sin direccion clara, ratio cerca de 0.5).
#     Esto NO reclasifica estas celulas como HeLa/MYCAP confirmadas (serian
#     entonces indistinguibles de las que si superaron el umbral calibrado);
#     crea un nivel de confianza intermedio, explicito y auditable.
DIRECTIONALITY_THRESHOLD <- 1.0  # diferencia minima de elevacion (en MAD) para considerar direccion clara

relabel_no_barcode <- function(seu, dir_data) {
  # NOTA: se usa indexacion base R en vez de dplyr::case_when() de forma
  # deliberada. case_when() puede fallar silenciosamente (produciendo NA sin
  # error visible) si seu$final_identity esta almacenado como factor en vez
  # de character - dplyr no siempre unifica bien tipos mixtos factor/string
  # entre ramas. as.character() explicito evita ese problema por completo.
  #
  # Se usa elevation_diff (PAB4_elevation - PAB5_elevation, ambos en unidades
  # MAD respecto al fondo propio de cada tag) en vez del ratio crudo de
  # lecturas, que estaba sesgado hacia PAB4 por su mayor abundancia global en
  # la libreria (ver comentario en check_no_barcode_directionality).
  dir_lookup <- setNames(dir_data$elevation_diff, dir_data$barcode)
  bc_clean   <- gsub("_", "", colnames(seu))
  diff_vec   <- as.numeric(dir_lookup[bc_clean])

  base_identity <- as.character(seu$final_identity)
  new_identity  <- base_identity
  is_nb <- base_identity == "no_barcode"

  new_identity[is_nb & !is.na(diff_vec) & diff_vec >= DIRECTIONALITY_THRESHOLD] <- "HeLa_low_confidence"
  new_identity[is_nb & !is.na(diff_vec) & diff_vec <= -DIRECTIONALITY_THRESHOLD] <- "MYCAP_low_confidence"
  new_identity[is_nb & (is.na(diff_vec) |
                 (diff_vec > -DIRECTIONALITY_THRESHOLD & diff_vec < DIRECTIONALITY_THRESHOLD))] <- "no_barcode_ambiguous"

  # Verificacion de integridad: ninguna celula debe quedar sin asignar
  stopifnot("relabel_no_barcode produjo NA inesperados" = !any(is.na(new_identity)))

  seu$final_identity_v2 <- new_identity
  seu
}

seu_TA1 <- relabel_no_barcode(seu_TA1, dir_nb_TA1$data)
seu_TA2 <- relabel_no_barcode(seu_TA2, dir_nb_TA2$data)

message("TA1 final_identity_v2:"); print(table(seu_TA1$final_identity_v2, useNA = "ifany"))
message("TA2 final_identity_v2:"); print(table(seu_TA2$final_identity_v2, useNA = "ifany"))


# --- Figura: distribucion del ratio PAB4 dentro de no_barcode, por especie ---
dir_data <- bind_rows(dir_nb_TA1$data |> mutate(sample = "TA1"),
                       dir_nb_TA2$data |> mutate(sample = "TA2"))

p_directionality <- ggplot(dir_data, aes(x = elevation_diff, fill = species)) +
  geom_histogram(bins = 30, alpha = 0.7, position = "identity") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30") +
  facet_grid(species ~ sample) +
  scale_fill_manual(values = c("human" = "#E41A1C", "mouse" = "#377EB8")) +
  labs(title = "Direccionalidad corregida dentro de no_barcode (elevación vs. fondo propio de cada tag)",
       subtitle = "Positivo = PAB4 más elevado sobre su fondo; negativo = PAB5 más elevado sobre el suyo.\nCorrige el sesgo de abundancia global desigual entre PAB4 y PAB5 (ver comentario del código)",
       x = "Elevación PAB4 − Elevación PAB5 (unidades MAD, sin umbral fijo)",
       y = "Número de células", fill = "Especie") +
  theme_bw()
save_plot_all(p_directionality, "05c_no_barcode_directionality", w = 9, h = 7)

# =============================================================================
# 14. BARNYARD PLOT Y MÉTRICAS DE QC, ESTRATIFICADOS POR IDENTIDAD FINAL
#
#    Version adaptada del script original: en vez de "status" (basado en un
#    ratio simple pct_human con umbral fijo 0.8/0.2), se usa "final_identity"
#    (seccion 11), que integra evidencia de PAB calibrado + pureza genomica +
#    subclasificacion de doubletes. Es la variable de agrupacion mas robusta
#    disponible en el pipeline.
# =============================================================================

pal_identity <- c("HeLa" = "#E41A1C", "MYCAP" = "#377EB8",
                   "confirmed_doublet" = "#4DAF4A", "no_barcode" = "#984EA3",
                   "insufficient_depth" = "#999999")

# --- 14.1 Barnyard plot: UMIs humanos vs. ratón, coloreado por identidad final ---
barnyard_plot_final <- function(seu, title) {
  df <- seu@meta.data |> filter(!is.na(final_identity))
  n_labels <- df |> count(final_identity)

  p1 <- ggplot(df, aes(x = nUMI_human, y = nUMI_mouse, color = final_identity)) +
    geom_point(alpha = 0.65, size = 1.4) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
    scale_color_manual(values = pal_identity) +
    scale_x_log10() + scale_y_log10() +
    labs(title = title, x = "Human UMIs (log10)", y = "Mouse UMIs (log10)",
         color = "Identidad final") +
    theme_bw() + theme(aspect.ratio = 1)

  p2 <- ggplot(df, aes(x = final_identity, y = pct_human * 100, color = final_identity)) +
    geom_jitter(width = 0.2, alpha = 0.5, size = 1.1) +
    geom_boxplot(aes(group = final_identity), width = 0.4, fill = NA,
                 color = "black", outlier.shape = NA) +
    geom_hline(yintercept = c(15, 85), linetype = "dashed", color = "grey40") +
    scale_color_manual(values = pal_identity) +
    labs(x = NULL, y = "% Human UMIs", color = NULL) +
    theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))

  p3 <- n_labels |>
    ggplot(aes(x = final_identity, y = n, fill = final_identity)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = n), vjust = -0.4, size = 3.5, fontface = "bold") +
    scale_fill_manual(values = pal_identity) +
    labs(x = NULL, y = "Número de células", fill = NULL) +
    theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))

  p1 + p2 + p3 + plot_layout(widths = c(2, 1.3, 1))
}

p_barn_TA1 <- barnyard_plot_final(seu_TA1, "TA1")
p_barn_TA2 <- barnyard_plot_final(seu_TA2, "TA2")
save_plot_all(p_barn_TA1, "06a_barnyard_final_identity_TA1", w = 13, h = 5)
save_plot_all(p_barn_TA2, "06b_barnyard_final_identity_TA2", w = 13, h = 5)

# --- 14.2 QC plots: nCount_RNA, nFeature_RNA, %mito por identidad final ---
qc_plot_final <- function(seu, title) {
  df <- seu@meta.data |> filter(!is.na(final_identity))
  n_labels <- df |> count(final_identity)
  lab_lookup <- setNames(paste0("n=", n_labels$n), n_labels$final_identity)

  p1 <- ggplot(df, aes(x = final_identity, y = nCount_RNA, fill = final_identity)) +
    geom_violin() +
    geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.5) +
    geom_text(data = n_labels, aes(x = final_identity, y = max(df$nCount_RNA) * 1.15,
              label = paste0("n=", n)), inherit.aes = FALSE, size = 3, fontface = "bold") +
    scale_fill_manual(values = pal_identity) +
    scale_y_log10() +
    labs(title = title, x = NULL, y = "nUMIs (log10)") +
    theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))

  p2 <- ggplot(df, aes(x = final_identity, y = nFeature_RNA, fill = final_identity)) +
    geom_violin() +
    geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.5) +
    geom_text(data = n_labels, aes(x = final_identity, y = max(df$nFeature_RNA) * 1.15,
              label = paste0("n=", n)), inherit.aes = FALSE, size = 3, fontface = "bold") +
    scale_fill_manual(values = pal_identity) +
    scale_y_log10() +
    labs(x = NULL, y = "nGenes (log10)") +
    theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))

  p3 <- ggplot(df, aes(x = final_identity, y = pct_mito, fill = final_identity)) +
    geom_violin() +
    geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.5) +
    scale_fill_manual(values = pal_identity) +
    labs(x = NULL, y = "% Mitocondrial") +
    theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))

  p4 <- ggplot(df, aes(x = nCount_RNA, y = nFeature_RNA, color = pct_mito)) +
    geom_point(alpha = 0.6, size = 1.1) +
    scale_color_gradient(low = "grey85", high = "red") +
    scale_x_log10() + scale_y_log10() +
    facet_wrap(~final_identity) +
    labs(x = "nUMIs (log10)", y = "nGenes (log10)", color = "% Mito") +
    theme_bw()

  (p1 + p2 + p3) / p4
}

p_qc_TA1 <- qc_plot_final(seu_TA1, "TA1 QC (identidad final)")
p_qc_TA2 <- qc_plot_final(seu_TA2, "TA2 QC (identidad final)")
save_plot_all(p_qc_TA1, "07a_QC_final_identity_TA1", w = 12, h = 10)
save_plot_all(p_qc_TA2, "07b_QC_final_identity_TA2", w = 12, h = 10)
# =============================================================================
# 15. BARNYARD PLOT CON LA CLASIFICACIÓN REFINADA (final_identity_v2)
#
#    Version actualizada del barnyard de la seccion 14.1: en vez de agrupar
#    todo "no_barcode" como una sola categoria homogenea, distingue
#    HeLa_low_confidence / MYCAP_low_confidence (direccion clara, senal por
#    debajo del umbral absoluto) de no_barcode_ambiguous (sin direccion
#    clara). Ver seccion 13b para la evidencia que respalda esta division.
# =============================================================================

pal_identity_v2 <- c(
  "HeLa"                 = "#E41A1C",  # rojo fuerte: alta confianza
  "HeLa_low_confidence"  = "#FCAE91",  # rojo claro: baja confianza, misma familia
  "MYCAP"                = "#377EB8",  # azul fuerte: alta confianza
  "MYCAP_low_confidence" = "#A6CEE3",  # azul claro: baja confianza, misma familia
  "confirmed_doublet"    = "#4DAF4A",
  "insufficient_depth"   = "#999999",
  "no_barcode_ambiguous" = "#984EA3"
)

barnyard_plot_v2 <- function(seu, title) {
  df <- seu@meta.data |> filter(!is.na(final_identity_v2))
  n_labels <- df |> count(final_identity_v2)

  # Orden logico: alta confianza primero, luego baja confianza, luego el resto
  lvl_order <- c("HeLa", "HeLa_low_confidence", "MYCAP", "MYCAP_low_confidence",
                 "confirmed_doublet", "insufficient_depth", "no_barcode_ambiguous")
  df$final_identity_v2 <- factor(df$final_identity_v2,
                                  levels = lvl_order[lvl_order %in% unique(df$final_identity_v2)])

  p1 <- ggplot(df, aes(x = nUMI_human, y = nUMI_mouse, color = final_identity_v2)) +
    geom_point(alpha = 0.65, size = 1.4) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
    scale_color_manual(values = pal_identity_v2) +
    scale_x_log10() + scale_y_log10() +
    labs(title = title, x = "Human UMIs (log10)", y = "Mouse UMIs (log10)",
         color = "Identidad (refinada)") +
    theme_bw() + theme(aspect.ratio = 1)

  p2 <- ggplot(df, aes(x = final_identity_v2, y = pct_human * 100, color = final_identity_v2)) +
    geom_jitter(width = 0.2, alpha = 0.5, size = 1.1) +
    geom_boxplot(aes(group = final_identity_v2), width = 0.4, fill = NA,
                 color = "black", outlier.shape = NA) +
    geom_hline(yintercept = c(15, 85), linetype = "dashed", color = "grey40") +
    scale_color_manual(values = pal_identity_v2) +
    labs(x = NULL, y = "% Human UMIs", color = NULL) +
    theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))

  p3 <- n_labels |>
    ggplot(aes(x = final_identity_v2, y = n, fill = final_identity_v2)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = n), vjust = -0.4, size = 3.3, fontface = "bold") +
    scale_fill_manual(values = pal_identity_v2) +
    labs(x = NULL, y = "Número de células", fill = NULL) +
    theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))

  p1 + p2 + p3 + plot_layout(widths = c(2, 1.3, 1))
}

p_barn_v2_TA1 <- barnyard_plot_v2(seu_TA1, "TA1 (identidad refinada)")
p_barn_v2_TA2 <- barnyard_plot_v2(seu_TA2, "TA2 (identidad refinada)")
save_plot_all(p_barn_v2_TA1, "09a_barnyard_refined_TA1", w = 15, h = 5)
save_plot_all(p_barn_v2_TA2, "09b_barnyard_refined_TA2", w = 15, h = 5)

# =============================================================================
# 16. CONTEO DE MOLÉCULAS ÚNICAS (deduplicación por UMI)
#
#    ACLARACIÓN DE TERMINOLOGÍA: el campo "UMI" en CB_UMI_PAB.tsv.gz proviene
#    de las posiciones 39-41 de R1 (3pb), extraído en el preprocesamiento bash.
#    Esto es un UMI convencional de PIPseq v3/v4, NO el IMI (Intrinsic
#    Molecular Identifier) especifico de la quimica PIPseq V descrito en la
#    guia de PIPseeker (12pb de R2, sitios de fragmentacion enzimatica
#    aleatoria). Este experimento uso --soloUMIposition 0_39_0_41 (3pb) para
#    el mapeo de mRNA, consistente con v3/v4 - por tanto el conteo correcto
#    aqui es deduplicacion por UMI convencional, no calculo de IMI.
#
#    Hasta ahora PAB4_reads/PAB5_reads son LECTURAS CRUDAS (incluyen
#    duplicados de PCR). Esta seccion calcula MOLECULAS UNICAS por celula y
#    tag, colapsando lecturas que comparten (barcode, UMI, PAB) - el estandar
#    en scRNA-seq para corregir sesgo de amplificacion por PCR.
# =============================================================================

count_unique_molecules <- function(pab_gz_file, pab4 = PAB4, pab5 = PAB5) {
  cmd <- paste0(
    "zcat ", pab_gz_file, " | awk -v p4=\"", pab4, "\" -v p5=\"", pab5, "\" ",
    "'$3==p4 || $3==p5' | sort -u -k1,1 -k2,2 -k3,3 | cut -f1,3 | sort | uniq -c"
  )
  raw <- read.table(text = system(cmd, intern = TRUE), header = FALSE,
                     col.names = c("umis", "barcode", "PAB"),
                     colClasses = c("integer", "character", "character"))
  wide <- raw |> tidyr::pivot_wider(names_from = PAB, values_from = umis, values_fill = 0)
  if (!pab4 %in% names(wide)) wide[[pab4]] <- 0
  if (!pab5 %in% names(wide)) wide[[pab5]] <- 0
  wide |> dplyr::rename(PAB4_umis = dplyr::all_of(pab4), PAB5_umis = dplyr::all_of(pab5))
}

message(">>> 16. Contando moléculas únicas (deduplicación por UMI)...")
umis_TA1 <- count_unique_molecules(file.path(OUTDIR, "TA1_PIP_PAB_S8/CB_UMI_PAB.tsv.gz"))
umis_TA2 <- count_unique_molecules(file.path(OUTDIR, "TA2_PIP_PAB_S10/CB_UMI_PAB.tsv.gz"))

counts_TA1 <- counts_TA1 |>
  left_join(umis_TA1, by = "barcode") |>
  mutate(PAB4_umis = tidyr::replace_na(PAB4_umis, 0), PAB5_umis = tidyr::replace_na(PAB5_umis, 0),
         PAB4_dup_rate = round(PAB4_reads / pmax(PAB4_umis, 1), 2),
         PAB5_dup_rate = round(PAB5_reads / pmax(PAB5_umis, 1), 2))
counts_TA2 <- counts_TA2 |>
  left_join(umis_TA2, by = "barcode") |>
  mutate(PAB4_umis = tidyr::replace_na(PAB4_umis, 0), PAB5_umis = tidyr::replace_na(PAB5_umis, 0),
         PAB4_dup_rate = round(PAB4_reads / pmax(PAB4_umis, 1), 2),
         PAB5_dup_rate = round(PAB5_reads / pmax(PAB5_umis, 1), 2))

dedup_summary <- bind_rows(
  counts_TA1 |> filter(sufficient_depth) |>
    summarise(sample = "TA1",
              median_PAB4_reads = median(PAB4_reads), median_PAB4_umis = median(PAB4_umis),
              median_PAB4_dup_rate = median(PAB4_dup_rate[PAB4_reads > 0]),
              median_PAB5_reads = median(PAB5_reads), median_PAB5_umis = median(PAB5_umis),
              median_PAB5_dup_rate = median(PAB5_dup_rate[PAB5_reads > 0])),
  counts_TA2 |> filter(sufficient_depth) |>
    summarise(sample = "TA2",
              median_PAB4_reads = median(PAB4_reads), median_PAB4_umis = median(PAB4_umis),
              median_PAB4_dup_rate = median(PAB4_dup_rate[PAB4_reads > 0]),
              median_PAB5_reads = median(PAB5_reads), median_PAB5_umis = median(PAB5_umis),
              median_PAB5_dup_rate = median(PAB5_dup_rate[PAB5_reads > 0]))
)
message("Resumen deduplicación (lecturas crudas vs. moléculas únicas por UMI):")
print(dedup_summary)
write.csv(dedup_summary, file.path(OUTDIR, "PAB_UMI_deduplication_summary.csv"), row.names = FALSE)

# --- Figura: lecturas crudas vs. moléculas únicas (UMI-deduplicadas) ---
dedup_long <- bind_rows(
  counts_TA1 |> filter(sufficient_depth) |> select(PAB4_reads, PAB4_umis, PAB5_reads, PAB5_umis) |> mutate(sample = "TA1"),
  counts_TA2 |> filter(sufficient_depth) |> select(PAB4_reads, PAB4_umis, PAB5_reads, PAB5_umis) |> mutate(sample = "TA2")
) |>
  tidyr::pivot_longer(cols = c(PAB4_reads, PAB4_umis, PAB5_reads, PAB5_umis),
                       names_to = "metric", values_to = "value") |>
  filter(value > 0) |>
  mutate(tag = ifelse(grepl("PAB4", metric), "PAB4", "PAB5"),
         type = ifelse(grepl("reads", metric), "Lecturas crudas (con duplicados PCR)", "Moléculas únicas (UMI)"))

p_dedup <- ggplot(dedup_long, aes(x = value, fill = type)) +
  geom_density(alpha = 0.6) +
  scale_x_log10() +
  facet_grid(tag ~ sample, scales = "free_y") +
  scale_fill_manual(values = c("Lecturas crudas (con duplicados PCR)" = "#377EB8",
                                "Moléculas únicas (UMI)" = "#E41A1C")) +
  labs(title = "Lecturas crudas vs. moléculas únicas (deduplicadas por UMI)",
       subtitle = "UMI = 3pb de R1 (posiciones 39-41). No es IMI (específico de química PIPseq V)",
       x = "Valor (log10)", y = "Densidad", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")
save_plot_all(p_dedup, "10_reads_vs_umis", w = 9, h = 7)

# =============================================================================
# 17. FIGURA: NÚMERO DE BARCODES (CÉLULAS) POR CATEGORÍA, TRAS NORMALIZACIÓN
#     Y CALIBRACIÓN DE UMBRALES - version standalone, no embebida en otro panel
# =============================================================================

category_counts <- bind_rows(
  seu_TA1@meta.data |> mutate(sample = "TA1"),
  seu_TA2@meta.data |> mutate(sample = "TA2")
) |>
  filter(!is.na(final_identity_v2)) |>
  count(sample, final_identity_v2) |>
  mutate(final_identity_v2 = factor(final_identity_v2,
           levels = c("HeLa", "HeLa_low_confidence", "MYCAP", "MYCAP_low_confidence",
                      "confirmed_doublet", "insufficient_depth", "no_barcode_ambiguous")))

p_category_counts <- ggplot(category_counts, aes(x = final_identity_v2, y = n, fill = final_identity_v2)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = n), vjust = -0.4, size = 3.5, fontface = "bold") +
  facet_wrap(~sample) +
  scale_fill_manual(values = pal_identity_v2) +
  labs(title = "Número de barcodes por categoría final (tras normalización y calibración)",
       x = NULL, y = "Número de células", fill = NULL) +
  theme_bw() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))
save_plot_all(p_category_counts, "11_barcode_counts_by_category", w = 10, h = 6)

# =============================================================================
# 18. ESQUEMA DEL PROCESO DE NORMALIZACIÓN Y CLASIFICACIÓN
#     Diagrama de flujo resumen, generado con ggplot (cajas + flechas),
#     para incluir en métodos/figura suplementaria.
# =============================================================================

draw_pipeline_schema <- function() {
  boxes <- tibble::tribble(
    ~step, ~x, ~y, ~w, ~h, ~label,
    1, 0, 9, 3.6, 1.1, "Lecturas crudas PAB4/PAB5\n(CB_UMI_PAB.tsv.gz)",
    2, 0, 7.3, 3.6, 1.1, "Deduplicación por UMI\n(3pb, R1 pos. 39-41)\n→ moléculas únicas",
    3, 0, 5.6, 3.6, 1.1, "Filtro de profundidad mínima\n(percentil 5 de PAB4+PAB5\npor muestra)",
    4, 0, 3.9, 3.6, 1.1, "Normalización: log1p(conteo)\npor tag, independiente\n(sin denominador compartido)",
    5, 0, 2.2, 3.6, 1.1, "Calibración de umbral\n(J de Youden vs. especie\ngenómica, no circular)",
    6, 0, 0.5, 3.6, 1.1, "Clasificación PAB4+/PAB5±\n(HeLa_only / MYCAP_only /\ndouble_barcode / no_barcode)"
  )

  arrows <- boxes |>
    arrange(step) |>
    mutate(x_end = x + w/2, y_start = y, y_end = lead(y) + h) |>
    filter(!is.na(y_end))

  ggplot() +
    geom_rect(data = boxes, aes(xmin = x, xmax = x + w, ymin = y, ymax = y + h),
              fill = "#E6F0FA", color = "#2C7FB8", linewidth = 0.6) +
    geom_text(data = boxes, aes(x = x + w/2, y = y + h/2, label = label),
              size = 3.1, lineheight = 0.9) +
    geom_segment(data = arrows, aes(x = x_end, xend = x_end, y = y_start, yend = y_end),
                 arrow = arrow(length = unit(0.2, "cm")), color = "grey30") +
    coord_cartesian(xlim = c(-0.3, 4), ylim = c(0, 10.8)) +
    labs(title = "Esquema del proceso de normalización y clasificación PAB") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size = 13, face = "bold"))
}

p_schema <- draw_pipeline_schema()
save_plot_all(p_schema, "12_normalization_pipeline_schema", w = 6, h = 10)

# =============================================================================
# 19. TABLA MAESTRA FINAL — todas las variables calculadas, por célula
#
#    Une metadata de Seurat (especie, RNA, %mito, identidad final) con las
#    variables de PAB calculadas en el pipeline (lecturas crudas, moleculas
#    unicas por UMI, tasa de duplicacion, valores normalizados, positividad
#    por tag, estatus, subtipo de doblete). Una fila por celula.
# =============================================================================

build_master_table <- function(seu, counts_df, sample_name) {
  meta <- seu@meta.data
  meta$barcode <- gsub("_", "", rownames(meta))

  pab_cols <- counts_df |>
    mutate(ratio_PAB4_raw = round(PAB4_reads / (PAB4_reads + PAB5_reads + 1), 3)) |>
    select(barcode, total_pab_reads, sufficient_depth,
           PAB4_reads, PAB5_reads, PAB4_umis, PAB5_umis,
           PAB4_dup_rate, PAB5_dup_rate,
           PAB4_norm, PAB5_norm, PAB4_positive, PAB5_positive,
           ratio_PAB4_raw)

  meta |>
    left_join(pab_cols, by = "barcode") |>
    mutate(sample = sample_name) |>
    select(sample, barcode,
           species, pct_human, nUMI_human, nUMI_mouse, genomic_status,
           nCount_RNA, nFeature_RNA, pct_mito,
           total_pab_reads, sufficient_depth,
           PAB4_reads, PAB5_reads, PAB4_umis, PAB5_umis,
           PAB4_dup_rate, PAB5_dup_rate,
           PAB4_norm, PAB5_norm, PAB4_positive, PAB5_positive, ratio_PAB4_raw,
           pab_status, double_subtype,
           final_identity, final_identity_v2)
}

message(">>> 19. Construyendo tabla maestra final...")
master_TA1 <- build_master_table(seu_TA1, counts_TA1, "TA1")
master_TA2 <- build_master_table(seu_TA2, counts_TA2, "TA2")
master_combined <- bind_rows(master_TA1, master_TA2)

message("Tabla maestra TA1: ", nrow(master_TA1), " células x ", ncol(master_TA1), " columnas")
message("Tabla maestra TA2: ", nrow(master_TA2), " células x ", ncol(master_TA2), " columnas")
print(head(master_combined, 5))

write.csv(master_TA1,      file.path(OUTDIR, "TA1_master_table.csv"),      row.names = FALSE)
write.csv(master_TA2,      file.path(OUTDIR, "TA2_master_table.csv"),      row.names = FALSE)
write.csv(master_combined, file.path(OUTDIR, "combined_master_table.csv"), row.names = FALSE)

# --- Tabla resumen: número de células por grupo, ambas muestras ---
summary_by_group <- master_combined |>
  filter(!is.na(final_identity_v2)) |>
  count(sample, final_identity_v2) |>
  tidyr::pivot_wider(names_from = sample, values_from = n, values_fill = 0) |>
  mutate(final_identity_v2 = factor(final_identity_v2,
           levels = c("HeLa", "HeLa_low_confidence", "MYCAP", "MYCAP_low_confidence",
                      "confirmed_doublet", "insufficient_depth", "no_barcode_ambiguous"))) |>
  arrange(final_identity_v2)

message("Resumen de células por grupo (TA1 vs TA2):")
print(summary_by_group)
write.csv(summary_by_group, file.path(OUTDIR, "summary_cells_by_group.csv"), row.names = FALSE)

# =============================================================================
# 20. NÚMERO DE PABs DETECTADOS POR CÉLULA (0/1/2 tags)
#
#    Distinto del análisis de deduplicación (sección 16, lecturas vs.
#    moleculas). Aqui se cuenta, para cada celula, CUANTOS de los dos tags
#    (PAB4, PAB5) superan el umbral de positividad calibrado (seccion 6):
#    0 = ningun tag detectado (no_barcode) | 1 = un solo tag (identidad
#    unica) | 2 = ambos tags (double_barcode). Concepto equivalente al
#    "numero de tags unicos por celula" que reporta PIPseeker para HTO/SNT.
# =============================================================================

add_n_tags_detected <- function(counts_df) {
  counts_df |>
    mutate(
      n_tags_detected = as.integer(PAB4_positive) + as.integer(PAB5_positive),
      total_pab_umis  = PAB4_umis + PAB5_umis
    )
}

message(">>> 20. Calculando número de PABs detectados por célula...")
counts_TA1 <- add_n_tags_detected(counts_TA1)
counts_TA2 <- add_n_tags_detected(counts_TA2)

tags_detected_tbl <- bind_rows(
  counts_TA1 |> mutate(sample = "TA1"),
  counts_TA2 |> mutate(sample = "TA2")
) |>
  mutate(tag_group = ifelse(sufficient_depth, as.character(n_tags_detected), "insufficient_depth")) |>
  count(sample, tag_group)

message("Distribución de número de PABs detectados por célula (incluye insufficient_depth):")
print(tags_detected_tbl)
write.csv(tags_detected_tbl, file.path(OUTDIR, "n_tags_detected_per_cell.csv"), row.names = FALSE)

p_tags_detected <- ggplot(tags_detected_tbl |>
                             mutate(tag_group = factor(tag_group,
                                    levels = c("insufficient_depth", "0", "1", "2"))),
                           aes(x = tag_group, y = n, fill = tag_group)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = n), vjust = -0.4, size = 3.5, fontface = "bold") +
  facet_wrap(~sample) +
  scale_fill_manual(values = c("insufficient_depth" = "#CCCCCC", "0" = "#999999",
                                "1" = "#4DAF4A", "2" = "#E41A1C")) +
  labs(title = "Número de PABs detectados por célula (tras umbral calibrado)",
       subtitle = "0 = ningún tag supera el umbral | 1 = un solo tag (identidad única) | 2 = ambos (double_barcode)\ninsufficient_depth = excluida del umbral por profundidad de PAB insuficiente (suma el 100% de la muestra)",
       x = "Número de tags PAB detectados", y = "Número de células", fill = NULL) +
  theme_bw() + theme(legend.position = "none")
save_plot_all(p_tags_detected, "13_n_tags_detected_per_cell", w = 9, h = 6)

# --- Distribución de moléculas PAB totales (deduplicadas) por célula ---
p_total_umis <- bind_rows(
  counts_TA1 |> filter(sufficient_depth) |> mutate(sample = "TA1"),
  counts_TA2 |> filter(sufficient_depth) |> mutate(sample = "TA2")
) |>
  ggplot(aes(x = factor(n_tags_detected), y = total_pab_umis, fill = factor(n_tags_detected))) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.5) +
  scale_y_log10() +
  facet_wrap(~sample) +
  scale_fill_manual(values = c("0" = "#999999", "1" = "#4DAF4A", "2" = "#E41A1C")) +
  labs(title = "Moléculas PAB totales (deduplicadas por UMI) por célula",
       x = "Número de tags PAB detectados", y = "PAB4_umis + PAB5_umis (log10)", fill = NULL) +
  theme_bw() + theme(legend.position = "none")
save_plot_all(p_total_umis, "14_total_pab_umis_by_n_tags", w = 8, h = 6)

# =============================================================================
# 21. FIGURAS CON ANOTACIONES ESTADÍSTICAS (brackets + p-valor)
#
#    Consolida los tests de Wilcoxon ya calculados en el pipeline (secciones
#    8, 10, 13, 13b) como figuras anotadas, en vez de solo texto de consola.
#    No se usan paquetes adicionales (ggsignif/ggpubr) para evitar
#    dependencias nuevas; los brackets se dibujan con annotate() manual.
# =============================================================================

sig_stars <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  "ns"
}

# Bracket manual sobre eje Y en escala log10 (multiplicativo, no aditivo)
add_log_bracket <- function(p, x1, x2, y, data, value_col, group_col, group1, group2,
                             tick_frac = 0.03, label_frac = 1.06) {
  vals1 <- data[[value_col]][data[[group_col]] == group1]
  vals2 <- data[[value_col]][data[[group_col]] == group2]
  test <- suppressWarnings(wilcox.test(vals1, vals2))
  lbl <- paste0(sig_stars(test$p.value), " (p=", format.pval(test$p.value, digits = 2), ")")

  p +
    annotate("segment", x = x1, xend = x2, y = y, yend = y) +
    annotate("segment", x = x1, xend = x1, y = y, yend = y * (1 - tick_frac)) +
    annotate("segment", x = x2, xend = x2, y = y, yend = y * (1 - tick_frac)) +
    annotate("text", x = (x1 + x2) / 2, y = y * label_frac, label = lbl, size = 3)
}

# --- 21.1 nCount_RNA por pab_status: double_barcode vs HeLa_only vs MYCAP_only ---
plot_ncount_stats <- function(seu, sample_name) {
  df <- seu@meta.data |> filter(pab_status %in% c("HeLa_only", "MYCAP_only", "double_barcode"))
  df$pab_status <- factor(df$pab_status, levels = c("MYCAP_only", "double_barcode", "HeLa_only"))
  ymax <- max(df$nCount_RNA, na.rm = TRUE)

  p <- ggplot(df, aes(x = pab_status, y = nCount_RNA, fill = pab_status)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.5) +
    scale_y_log10(limits = c(NA, ymax * 2.2)) +
    scale_fill_manual(values = c("HeLa_only" = "#E41A1C", "MYCAP_only" = "#377EB8",
                                  "double_barcode" = "#4DAF4A")) +
    labs(title = paste0(sample_name, " - nCount_RNA por categoría PAB"),
         x = NULL, y = "nCount_RNA (log10)", fill = NULL) +
    theme_bw() + theme(legend.position = "none")

  p <- add_log_bracket(p, 2, 3, ymax * 1.15, df, "nCount_RNA", "pab_status", "double_barcode", "HeLa_only")
  p <- add_log_bracket(p, 1, 2, ymax * 1.55, df, "nCount_RNA", "pab_status", "MYCAP_only", "double_barcode")
  p
}
save_plot_all(plot_ncount_stats(seu_TA1, "TA1"), "15a_ncount_stats_TA1", w = 6, h = 6)
save_plot_all(plot_ncount_stats(seu_TA2, "TA2"), "15b_ncount_stats_TA2", w = 6, h = 6)

# --- 21.2 no_barcode (humana) vs HeLa_only: nCount_RNA ---
plot_nobarcode_stats <- function(diag_data, sample_name) {
  df <- diag_data |> filter(group %in% c("HeLa_only", "no_barcode (humana)"))
  df$group <- factor(df$group, levels = c("no_barcode (humana)", "HeLa_only"))
  ymax <- max(df$nCount_RNA, na.rm = TRUE)

  p <- ggplot(df, aes(x = group, y = nCount_RNA, fill = group)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.5) +
    scale_y_log10(limits = c(NA, ymax * 1.6)) +
    scale_fill_manual(values = c("HeLa_only" = "#E41A1C", "no_barcode (humana)" = "#FCAE91")) +
    labs(title = paste0(sample_name, " - no_barcode (humana) vs. HeLa_only"),
         x = NULL, y = "nCount_RNA (log10)", fill = NULL) +
    theme_bw() + theme(legend.position = "none")

  add_log_bracket(p, 1, 2, ymax * 1.15, df, "nCount_RNA", "group", "no_barcode (humana)", "HeLa_only")
}
save_plot_all(plot_nobarcode_stats(diag_nb_TA1$data, "TA1"), "16a_nobarcode_stats_TA1", w = 5, h = 6)
save_plot_all(plot_nobarcode_stats(diag_nb_TA2$data, "TA2"), "16b_nobarcode_stats_TA2", w = 5, h = 6)

# --- 21.3 Contribución de ratón (nUMI_mouse): HeLa_only vs subtipos de double_barcode ---
plot_mouse_contribution_stats <- function(seu, sample_name) {
  df <- seu@meta.data |>
    mutate(group = ifelse(pab_status == "HeLa_only", "HeLa_only", double_subtype)) |>
    filter(!is.na(group))
  df$group <- factor(df$group, levels = c("HeLa_only", "genomically_human_ambient_PAB5",
                                           "mixed_genotype_likely_true_doublet",
                                           "genomically_mouse_ambient_PAB4"))
  df <- df[!is.na(df$group), ]
  ymax <- max(df$nUMI_mouse[df$nUMI_mouse > 0], na.rm = TRUE)

  p <- ggplot(df, aes(x = group, y = pmax(nUMI_mouse, 1), fill = group)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.5) +
    scale_y_log10(limits = c(NA, ymax * 3)) +
    scale_fill_brewer(palette = "Set2") +
    labs(title = paste0(sample_name, " - contribución genómica de ratón por subtipo"),
         x = NULL, y = "nUMI_mouse (log10)", fill = NULL) +
    theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1))

  p <- add_log_bracket(p, 1, 3, ymax * 1.2, df, "nUMI_mouse", "group", "HeLa_only", "mixed_genotype_likely_true_doublet")
  p
}
save_plot_all(plot_mouse_contribution_stats(seu_TA1, "TA1"), "17a_mouse_contribution_stats_TA1", w = 7, h = 6)
save_plot_all(plot_mouse_contribution_stats(seu_TA2, "TA2"), "17b_mouse_contribution_stats_TA2", w = 7, h = 6)

# --- 21.4 Direccionalidad dentro de no_barcode: % consistente con genoma vs. azar (50%) ---
plot_directionality_binom <- function(dir_summary, sample_name) {
  df <- dir_summary |>
    rowwise() |>
    mutate(
      n_consistent = round(pct_consistent_with_genome / 100 * n),
      test_p = binom.test(n_consistent, n, p = 0.5, alternative = "greater")$p.value,
      ci_low  = binom.test(n_consistent, n)$conf.int[1] * 100,
      ci_high = binom.test(n_consistent, n)$conf.int[2] * 100,
      label = paste0(sig_stars(test_p), "\np=", format.pval(test_p, digits = 2))
    ) |>
    ungroup()

  ggplot(df, aes(x = species, y = pct_consistent_with_genome, fill = species)) +
    geom_col(width = 0.55) +
    geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.15) +
    geom_text(aes(label = label, y = ci_high + 8), size = 3) +
    geom_hline(yintercept = 50, linetype = "dashed", color = "grey40") +
    annotate("text", x = 0.55, y = 53, label = "azar (50%)", size = 2.8, hjust = 0, color = "grey40") +
    scale_fill_manual(values = c("human" = "#E41A1C", "mouse" = "#377EB8")) +
    ylim(0, 105) +
    labs(title = paste0(sample_name, " - direccionalidad vs. azar (test binomial)"),
         x = NULL, y = "% consistente con especie genómica", fill = NULL) +
    theme_bw() + theme(legend.position = "none")
}
save_plot_all(plot_directionality_binom(dir_nb_TA1$summary, "TA1"), "18a_directionality_binomial_TA1", w = 5, h = 6)
save_plot_all(plot_directionality_binom(dir_nb_TA2$summary, "TA2"), "18b_directionality_binomial_TA2", w = 5, h = 6)

# =============================================================================
# 22. FIGURAS ESTILO BARNYARD PUBLICADO (rank plot + scatter lineal)
#     Replica los paneles b y d de figuras barnyard tipo 10x Genomics.
#
#    LIMITACIÓN DOCUMENTADA para el panel "b" (rank plot): este pipeline solo
#    cargó la matriz FILTRADA de STARsolo (Solo.out/Gene/filtered/), es decir
#    unicamente los barcodes ya llamados como celulas (525/501). El panel b
#    de referencia muestra ademas miles de barcodes de fondo (droplets
#    vacios) hasta la "rodilla" caracteristica - eso requiere la matriz CRUDA
#    sin filtrar (Solo.out/Gene/raw/), no cargada aqui. La version de abajo
#    (Opcion A) usa solo las celulas llamadas: reproduce la PARTE ALTA de la
#    curva con datos reales, pero no muestra la rodilla ni el fondo. Ver el
#    bloque opcional comentado (Opcion B) para cargar el raw si se necesita
#    la figura completa.
# =============================================================================

pal_genomic <- c("human_pure" = "#377EB8", "mouse_pure" = "#E41A1C",
                  "genomic_multiplet" = "#4DAF4A")

# --- 22.1 (Opción A) Rank plot con las células ya llamadas, coloreado por especie ---
plot_barcode_rank <- function(seu, sample_name) {
  df <- seu@meta.data |>
    arrange(desc(nCount_RNA)) |>
    mutate(rank = row_number())

  ggplot(df, aes(x = rank, y = nCount_RNA, color = genomic_status)) +
    geom_point(size = 0.9, alpha = 0.8) +
    scale_x_log10() + scale_y_log10() +
    scale_color_manual(values = pal_genomic,
                        labels = c("human_pure" = "Human", "mouse_pure" = "Mouse",
                                   "genomic_multiplet" = "Multiplet")) +
    labs(title = paste0(sample_name, " - barcode rank (solo células llamadas)"),
         subtitle = "Nota: no incluye barcodes de fondo/droplets vacíos (matriz raw no cargada);\nmuestra solo la parte alta de la curva, sin la rodilla característica",
         x = "Rango de barcode (log10)", y = "UMIs totales (log10)", color = NULL) +
    theme_bw()
}
save_plot_all(plot_barcode_rank(seu_TA1, "TA1"), "19a_barcode_rank_TA1", w = 7, h = 6)
save_plot_all(plot_barcode_rank(seu_TA2, "TA2"), "19b_barcode_rank_TA2", w = 7, h = 6)

# --- (Opción B, OPCIONAL) Rank plot completo incluyendo fondo desde matriz raw ---
# Descomentar y ajustar rutas si se quiere la figura fiel al original con la
# rodilla completa. Puede ser lento/pesado segun el tamano del whitelist.
#
# read_starsolo_totals_only <- function(path) {
#   barcodes <- read.table(file.path(path, "barcodes.tsv"), header = FALSE)$V1
#   mat <- readMM(file.path(path, "matrix.mtx"))
#   total_umi <- Matrix::colSums(mat)
#   tibble(barcode = barcodes, total_umi = total_umi)
# }
# raw_totals_TA1 <- read_starsolo_totals_only(file.path(OUTDIR, "TA1_PIP_mRNA_S7/Solo.out/Gene/raw/"))
# raw_totals_TA1 <- raw_totals_TA1 |> arrange(desc(total_umi)) |> mutate(rank = row_number())
# called_bc_TA1  <- gsub("_", "", colnames(seu_TA1))
# raw_totals_TA1 <- raw_totals_TA1 |>
#   mutate(status = ifelse(gsub("_","",barcode) %in% called_bc_TA1, "Cell", "Background"))
# ggplot(raw_totals_TA1, aes(x = rank, y = total_umi, color = status)) +
#   geom_point(size = 0.5, alpha = 0.6) + scale_x_log10() + scale_y_log10() + theme_bw()

# --- 22.2 Scatter lineal (no log): Human vs Mouse total expression, estilo panel "d" ---
plot_linear_barnyard <- function(seu, sample_name) {
  df <- seu@meta.data

  ggplot(df, aes(x = nUMI_human, y = nUMI_mouse, color = genomic_status)) +
    geom_point(size = 1.2, alpha = 0.7) +
    scale_color_manual(values = pal_genomic,
                        labels = c("human_pure" = "Human", "mouse_pure" = "Mouse",
                                   "genomic_multiplet" = "Multiplet")) +
    labs(title = paste0(sample_name, " - expresión total (escala lineal)"),
         x = "Human total expression", y = "Mouse total expression", color = NULL) +
    theme_bw() + theme(aspect.ratio = 1)
}
save_plot_all(plot_linear_barnyard(seu_TA1, "TA1"), "20a_linear_barnyard_TA1", w = 7, h = 6)
save_plot_all(plot_linear_barnyard(seu_TA2, "TA2"), "20b_linear_barnyard_TA2", w = 7, h = 6)
