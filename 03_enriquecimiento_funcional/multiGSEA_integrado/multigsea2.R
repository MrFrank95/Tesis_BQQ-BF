library(multiGSEA)
library(fgsea)
library(dplyr)
library(org.Hs.eg.db)

setwd("C:/Users/Franc/Desktop/LINUX/nueva_tesis/protein_analysis/prueba_prot")

prot_data <- read.csv("02_DA_results/per_contrast_results/SKOV_3vsOVCAR_3.csv")

prot_ranks <- prot_data %>%
  dplyr::select(gene, t) %>%
  filter(!is.na(t)) %>%
  distinct(gene, .keep_all = TRUE) %>%
  arrange(desc(t))

prot_stats <- prot_ranks$t
names(prot_stats) <- prot_ranks$gene

metabo_data <- read.csv("METABO_SK_OV_3_vs_OVCAR_3.csv")

metab_ranks <- metabo_data %>%
  dplyr::select(pubchem, t) %>%
  filter(!is.na(t)) %>%
  distinct(pubchem, .keep_all = TRUE) %>%
  arrange(desc(t))

metab_stats <- metab_ranks$t
names(metab_stats) <- metab_ranks$pubchem

pathways <- getMultiOmicsFeatures(
  dbs = c("kegg", "panther", "reactome", "wikipathways"),
  layer = c("proteome", "metabolome"),
  returnProteome = "SYMBOL",
  returnMetabolome = "CID",
  organism = "hsapiens",
  useLocal = TRUE
)

fg_prot <- fgsea(
  pathways = pathways$proteome,
  stats    = prot_stats,
  nperm    = 10000,
  minSize  = 10,
  maxSize  = 500
)

fg_prot <- fg_prot %>%
  dplyr::select(pathway, ES, NES, padj, leadingEdge) %>%
  dplyr::rename(
    ES_proteome  = ES,
    NES_proteome = NES,
    padj_proteome = padj,
    leadingEdge_proteome = leadingEdge
  )
fg_metab <- fgsea(
  pathways = pathways$metabolome,
  stats    = metab_stats,
  nperm    = 10000,
  minSize  = 5,
  maxSize  = 500
)

fg_metab <- fg_metab %>%
  dplyr::select(pathway, ES, NES, padj, leadingEdge) %>%
  dplyr::rename(
    ES_metabolome  = ES,
    NES_metabolome = NES,
    padj_metabolome = padj,
    leadingEdge_metabolome = leadingEdge
  )

omics_data <- initOmicsDataStructure(
  layer = c("proteome", "metabolome")
)

omics_data$proteome   <- prot_stats
omics_data$metabolome <- metab_stats

multi_res <- multiGSEA(
  pathways = pathways,
  omics_data
)

pvals <- extractPvalues(
  enrichmentScores = multi_res,
  pathwayNames = names(pathways[[1]])
)

pvals$combined_pval <- combinePvalues(pvals)
pvals$combined_padj <- p.adjust(pvals$combined_pval, method = "BH")

pvals$pathway <- names(pathways[[1]])

final_df <- pvals %>%
  left_join(fg_prot,  by = "pathway") %>%
  left_join(fg_metab, by = "pathway")

final_df$leadingEdge_proteome <- sapply(
  final_df$leadingEdge_proteome,
  function(x) {
    if (is.null(x) || length(x) == 0) return(NA)
    paste(x, collapse = ";")
  }
)

final_df$leadingEdge_metabolome <- sapply(
  final_df$leadingEdge_metabolome,
  function(x) {
    if (is.null(x) || length(x) == 0) return(NA)
    paste(x, collapse = ";")
  }
)



write.csv(final_df, "multiomics_fgsea_multiGSEA_results.csv", row.names = FALSE)

