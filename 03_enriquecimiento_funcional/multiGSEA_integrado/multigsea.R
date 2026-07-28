library("multiGSEA")
library("org.Hs.eg.db")
library("dplyr")
setwd("../../../Franc/OneDrive/Escritorio/LINUX/nueva_tesis/protein_analysis/prueba_prot/")

omics_data <- initOmicsDataStructure(layer = c(
  "proteome",
  "metabolome"
))

prot_data <- read.csv("02_DA_results/per_contrast_results/SKOV_3vsOVCAR_3.csv")
metabo_data <- read.csv("METABO_SK_OV_3_vs_OVCAR_3.csv")


gsea_prot_data <- prot_data %>%
  select(gene, t) %>%
  rename(SYMBOL = gene, Score=t)

rownames(gsea_prot_data) <- gsea_prot_data$SYMBOL

gsea_metab_data <- metabo_data %>%
  select(pubchem, t) %>%
  rename(CID = pubchem, Score=t)

rownames(gsea_metab_data) <- gsea_metab_data$CID

pathways <- getMultiOmicsFeatures(dbs = c("kegg","panther", "reactome","wikipathways"),
                                  layer = c("proteome","metabolome"),
                                  returnProteome = "SYMBOL",
                                  returnMetabolome = "CID",
                                  organism = "hsapiens",
                                  useLocal = TRUE)



omics_data$proteome <- gsea_prot_data$Score
names(omics_data$proteome) <- gsea_prot_data$SYMBOL

omics_data$metabolome <- gsea_metab_data$Score
names(omics_data$metabolome) <-gsea_metab_data$CID


enrichment_scores <- multiGSEA(pathways = pathways, omics_data)

df <- extractPvalues(enrichmentScores = enrichment_scores, pathwayNames = names(pathways[[1]]))
df$combined_pval <- combinePvalues(df)
df$combined_padj <- p.adjust(df$combined_pval, method = "BH")

df <- cbind(data.frame(pathway = names(pathways[[1]])), df)

get_leading_edge <- function(pathway_name, pathways, ranks) {
  
  genes <- pathways$proteome[[pathway_name]]
  if (is.null(genes)) return(NA)
  
  pw_scores <- ranks[names(ranks) %in% genes]
  pw_scores <- sort(pw_scores, decreasing = TRUE)
  
  if (length(pw_scores) < 3) return(NA)
  
  running_ES <- cumsum(
    ifelse(names(pw_scores) %in% genes,
           abs(pw_scores) / sum(abs(pw_scores)),
           -1 / (length(ranks) - length(genes)))
  )
  
  peak <- which.max(abs(running_ES))
  names(pw_scores)[1:peak]
}

df$leading_genes_proteome <- sapply(
  df$pathway,
  get_leading_edge,
  pathways = pathways,
  ranks = omics_data$proteome
)

df$leading_genes_proteome_str <- sapply(
  df$leading_genes_proteome,
  function(x) paste(x, collapse = ";")
)

df$leading_genes_proteome <- NULL

df$SLC25A_genes <- sapply(
  df$leading_genes_proteome_str,
  function(x) {
    genes <- unlist(strsplit(x, ";"))
    paste(genes[grepl("^SLC25A", genes)], collapse = ";")
  }
)

write.csv(df, "multiGSEA.csv", row.names = FALSE)
