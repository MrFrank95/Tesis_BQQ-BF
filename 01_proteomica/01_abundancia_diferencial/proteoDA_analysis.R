# =============================================================================
# Análisis de abundancia diferencial - Proteómica (SK-OV-3 vs OVCAR-3)
# Tesis: "Reprogramación metabólica mitocondrial asociada a la quimiorresistencia
#         en cáncer de ovario" - Francisco Tapia Belmonte
#
# NOTA IMPORTANTE: Este script fue reconstruido a partir del historial de
# comandos de RStudio (.Rhistory), ya que el archivo de script original no
# se guardó de forma independiente. Reproduce el flujo metodológico descrito
# en la Sección "Análisis de abundancia diferencial" de la Tesis (paquete
# proteoDA + limma), y los parámetros fueron verificados contra los archivos
# de salida ya generados (DA_summary.csv, protemics_results.csv,
# normalization_report.pdf, QC_report.pdf) para asegurar consistencia.
# Se comparte con fines de transparencia y reproducibilidad.
# =============================================================================

library(proteoDA)
library(dplyr)
library(limma)

# Ejecutar este script desde el directorio 01_abundancia_diferencial/

# --- 1. Carga de datos ---
prot_data <- read.csv("prot_data.csv", header = TRUE, sep = ",")
meta <- read.csv("metadata.csv", header = TRUE, sep = ",")

annot_data <- prot_data[c("Protein.ID", "gene", "description")]
names(annot_data)[names(annot_data) == "Protein.ID"] <- "uniprot_id"

rownames(meta) <- meta$sample
meta$group <- factor(meta$group)

intensity_data <- prot_data[, 4:ncol(prot_data)]
colnames(intensity_data) <- make.names(colnames(intensity_data))

raw_prot <- DAList(data = intensity_data,
                    annotation = annot_data,
                    metadata = meta)

# --- 2. Filtrado de integridad ---
# Se eliminan proteínas con datos faltantes en más de 1/3 de las réplicas
# por grupo (proporción mínima de datos presentes = 0.66).
filtered_raw <- raw_prot |>
  zero_to_missing() |>
  filter_proteins_by_proportion(min_prop = 0.66,
                                 grouping_column = "group")

write_norm_report(filtered_raw,
                   overwrite = TRUE,
                   grouping_column = "group",
                   filename = "normalization_report.pdf")

# --- 3. Normalización ---
# Método cycloess, seleccionado tras evaluar PCV, PMAD y PEV (ver Metodología).
normalized <- normalize_data(filtered_raw,
                              norm_method = "cycloess")

write_qc_report(normalized,
                 color_column = "group",
                 label_column = NULL,
                 output_dir = ".",
                 filename = "QC_report.pdf",
                 overwrite = TRUE,
                 top_proteins = 500,
                 standardize = TRUE,
                 pca_axes = c(1, 2),
                 dist_metric = "euclidean",
                 clust_method = "complete",
                 show_all_proteins = FALSE)

# --- 4. Diseño experimental y modelamiento lineal (limma) ---
no_intercept <- add_design(normalized,
                            design_formula = ~ 0 + group)

no_intercept <- add_contrasts(
  no_intercept,
  contrasts_vector = c("SKOV_3vsOVCAR_3 = SKOV_3 - OVCAR_3")
)

# Umbrales: p-adj (BH) <= 0.05 y |log2FC| >= 1 (ver DA_summary.csv)
final <- no_intercept |>
  fit_limma_model() |>
  extract_DA_results(pval_thresh = 0.05,
                      lfc_thresh = 1,
                      adj_method = "BH",
                      extract_intercept = FALSE)

# --- 5. Exportación de resultados ---
write_limma_tables(final,
                    output_dir = ".",
                    overwrite = TRUE,
                    contrasts_subdir = "per_contrast_results",
                    summary_csv = "DA_summary.csv",
                    combined_file_csv = "protemics_results.csv",
                    spreadsheet_xlsx = "results.xlsx",
                    add_filter = TRUE)

write_limma_plots(final,
                   grouping_column = "group",
                   table_columns = c("uniprot_id", "gene"),
                   title_column = "gene",
                   output_dir = "static_plots",
                   tmp_subdir = "tmp",
                   height = 1000,
                   width = 1000,
                   overwrite = TRUE)
