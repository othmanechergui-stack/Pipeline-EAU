library(edgeR)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(dplyr)
library(tidyr)
library(readxl)
library(writexl)
library(reshape2)
library(tibble)
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(DOSE)
library(readxl)

# Charger les données
df_volcano <- readxl::read_xlsx("volcano_erasme_edgeR_with_corrected_ranks.xlsx")

# Supprimer les gènes de la liste, en se basant sur la colonne Gene.name
df_clean <- df_volcano %>%
  filter(!(Gene.name %in% genes_to_remove))

# Vérification rapide
length(setdiff(genes_to_remove, df_volcano$Gene.name))  # pour voir ceux qui n'ont pas été trouvés

# Exporter le nouveau fichier filtré
writexl::write_xlsx(df_clean, "volcano_erasme_edgeR_filtered_final.xlsx")


#####################################################

# Charger biomart 
biomart_data <- read.delim("biomart_data.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Vérifier les colonnes, et renommer si nécessaire
colnames(biomart_data)[colnames(biomart_data) == "Gene.stable.ID"] <- "GeneID"

# Ajouter une colonne GeneID à la table de counts
count_data_erasme$GeneID <- rownames(count_data_erasme)

# Fusionner les données d'expression avec les informations de gènes (GeneID + Gene.name)
count_data_annotated <- merge(
  x = count_data_erasme,
  y = biomart_data[, c("GeneID", "Gene.name")],
  by = "GeneID",
  all.x = TRUE
)

# Vérification
head(count_data_annotated)


# 1. Supprimer les lignes où tous les comptes sont à 0
count_only <- count_data_annotated[, !(names(count_data_annotated) %in% c("GeneID", "Gene.name"))]
count_data_annotated <- count_data_annotated[rowSums(count_only) > 0, ]

# 2. Supprimer les lignes contenant des NA (dans les comptes uniquement)
count_only <- count_data_annotated[, !(names(count_data_annotated) %in% c("GeneID", "Gene.name"))]
na_rows <- apply(count_only, 1, function(x) any(is.na(x)))
count_data_annotated <- count_data_annotated[!na_rows, ]

# 3. Supprimer les lignes où tous les comptes sont < 10
count_only <- count_data_annotated[, !(names(count_data_annotated) %in% c("GeneID", "Gene.name"))]
keep_rows <- apply(count_only, 1, function(row) any(row >= 10))
count_data_annotated <- count_data_annotated[keep_rows, ]

# 4. Supprimer les doublons sur GeneID
count_data_annotated <- count_data_annotated[!duplicated(count_data_annotated$GeneID), ]


# Liste des gènes contaminants
contaminant_symbols <- c(
  "Sag", "Pde6b", "Rho", "Cnga1", "Nr2e3", "Rxrg", "Otx2", "Lhx4", "Gngt2", "Gnb3", "Opn1sw",
  "Blimp1", "Crx", "Nrl", "Math3", "Rbp3", "Rax", "Epha8", "Neurod1", "Rom1",
  "ABCA4", "Rcvn", "Og9x", "Lhx3", "Car8", "Car10", "Nfasc",
  "Tfap2a", "Tfap2b", "Gad1", "Slc6a9", "Onecut2", "Prox1", "Dlx1", "Pax6", "Pcdh17", "Pou3f1",
  "Onecut1", "Lhx1",
  # Gènes ajoutés depuis KEGG Phototransduction (mmu04744)
  "Cacna1f", "Cacng5", "Gnat1", "Gnat2", "Gnb1", "Grk1", "Grk7", "Opn1mw", "Pde6a", "Pde6g",
  "Prkca", "Rcvrn", "Rgs9", "Slc24a1"
)


# Vérifier la présence de Gene.name
if (!"Gene.name" %in% colnames(count_data_annotated)) {
  stop("La colonne Gene.name est absente de count_data_annotated.")
}

# Supprimer les gènes dont le nom est dans la liste des contaminants
count_data_clean <- count_data_annotated[!(count_data_annotated$Gene.name %in% contaminant_symbols), ]

# Vérification rapide
dim(count_data_annotated)  # avant
dim(count_data_clean)      # après

# Vérification : s'assurer que Gene.name n'a pas de NA ni de doublons
count_data_clean <- count_data_clean[!is.na(count_data_clean$Gene.name), ]
count_data_clean <- count_data_clean[!duplicated(count_data_clean$Gene.name), ]

# Réassigner les noms de lignes avec Gene.name
rownames(count_data_clean) <- count_data_clean$Gene.name

# Supprimer les colonnes GeneID et Gene.name
count_data_clean <- count_data_clean[, !(names(count_data_clean) %in% c("GeneID", "Gene.name"))]

# Vérification finale
head(count_data_clean)



##################Sans WT5

# Charger biomart 
biomart_data <- read.delim("biomart_data.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
colnames(biomart_data)[colnames(biomart_data) == "Gene.stable.ID"] <- "GeneID"

# Supprimer WT5 de la matrice de comptage
count_data_erasme_noWT5 <- count_data_erasme[, !grepl("^WT5", colnames(count_data_erasme))]

# Ajouter GeneID
count_data_erasme_noWT5$GeneID <- rownames(count_data_erasme_noWT5)

# Fusionner avec biomart
count_data_annotated <- merge(
  x = count_data_erasme_noWT5,
  y = biomart_data[, c("GeneID", "Gene.name")],
  by = "GeneID",
  all.x = TRUE
)

# 1. Supprimer les lignes à 0
count_only <- count_data_annotated[, !(names(count_data_annotated) %in% c("GeneID", "Gene.name"))]
count_data_annotated <- count_data_annotated[rowSums(count_only) > 0, ]

# 2. Supprimer les lignes avec NA
na_rows <- apply(count_only, 1, function(x) any(is.na(x)))
count_data_annotated <- count_data_annotated[!na_rows, ]

# 3. Supprimer les lignes où tous les comptes < 10
keep_rows <- apply(count_data_annotated[, !(names(count_data_annotated) %in% c("GeneID", "Gene.name"))], 1, function(row) any(row >= 10))
count_data_annotated <- count_data_annotated[keep_rows, ]

# 4. Supprimer les doublons sur GeneID
count_data_annotated <- count_data_annotated[!duplicated(count_data_annotated$GeneID), ]

# Supprimer gènes contaminants
contaminant_symbols <- c(
  "Sag", "Pde6b", "Rho", "Cnga1", "Nr2e3", "Rxrg", "Otx2", "Lhx4", "Gngt2", "Gnb3", "Opn1sw",
  "Blimp1", "Crx", "Nrl", "Math3", "Rbp3", "Rax", "Epha8", "Neurod1", "Rom1",
  "ABCA4", "Rcvn", "Og9x", "Lhx3", "Car8", "Car10", "Nfasc",
  "Tfap2a", "Tfap2b", "Gad1", "Slc6a9", "Onecut2", "Prox1", "Dlx1", "Pax6", "Pcdh17", "Pou3f1",
  "Onecut1", "Lhx1",
  # Gènes ajoutés depuis KEGG Phototransduction (mmu04744)
  "Cacna1f", "Cacng5", "Gnat1", "Gnat2", "Gnb1", "Grk1", "Grk7", "Opn1mw", "Pde6a", "Pde6g",
  "Prkca", "Rcvrn", "Rgs9", "Slc24a1"
)


count_data_clean <- count_data_annotated[!(count_data_annotated$Gene.name %in% contaminant_symbols), ]
count_data_clean <- count_data_clean[!is.na(count_data_clean$Gene.name), ]
count_data_clean <- count_data_clean[!duplicated(count_data_clean$Gene.name), ]
rownames(count_data_clean) <- count_data_clean$Gene.name
count_data_clean <- count_data_clean[, !(names(count_data_clean) %in% c("GeneID", "Gene.name"))]

# Adapter le sample_info sans WT5
sample_info_noWT5 <- sample_info_erasme[!grepl("^WT5", rownames(sample_info_erasme)), ]

# edgeR
library(edgeR)
dge_erasme <- DGEList(counts = count_data_clean, samples = sample_info_noWT5)
dge_erasme <- calcNormFactors(dge_erasme)
design_erasme <- model.matrix(~ condition, data = sample_info_noWT5)
dge_erasme <- estimateDisp(dge_erasme, design_erasme)
fit_erasme <- glmQLFit(dge_erasme, design_erasme)
qlf_erasme <- glmQLFTest(fit_erasme, coef = 2)
res_erasme <- topTags(qlf_erasme, n = Inf)$table
res_erasme$gene <- rownames(res_erasme)

# PCA
logcpm <- cpm(dge_erasme, log = TRUE)
logcpm_t <- t(logcpm)
pca_res <- prcomp(logcpm_t, center = TRUE, scale. = TRUE)
pca_df <- as.data.frame(pca_res$x)
pca_df$sample <- rownames(pca_df)
pca_df$condition <- sample_info_noWT5$condition[match(pca_df$sample, rownames(sample_info_noWT5))]
pca_df$replicate <- sample_info_noWT5$replicate[match(pca_df$sample, rownames(sample_info_noWT5))]

# Plot PCA
library(ggplot2)
ggplot(pca_df, aes(x = PC1, y = PC2, color = condition, label = sample)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 3.5) +
  theme_minimal() +
  ggtitle("PCA des échantillons (logCPM, sans WT5)") +
  xlab(paste0("PC1 ", round(summary(pca_res)$importance[2, 1] * 100, 1), "%")) +
  ylab(paste0("PC2 ", round(summary(pca_res)$importance[2, 2] * 100, 1), "%")) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  )

# Seuils
pval_threshold <- 0.05
lfc_threshold  <- 1

# Annoter les gènes selon logFC (régulation simple)
res_erasme <- res_erasme %>%
  mutate(
    regulation = case_when(
      logFC > 0 ~ "Up",
      logFC < 0 ~ "Down",
      TRUE      ~ "NS"
    )
  )

# Top 30 par p-value
top30_genes <- res_erasme %>%
  arrange(PValue) %>%
  slice(1:30)


ggplot(res_erasme, aes(x = logFC, y = -log10(PValue), color = regulation)) +
  geom_point(alpha = 0.7, size = 2) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NS" = "gray")) +
  geom_text_repel(
    data = top30_genes,
    aes(label = gene),
    size = 3.5,
    max.overlaps = 50,
    box.padding = 0.5,
    point.padding = 0.3,
    segment.color = "gray50"
  ) +
  theme_minimal() +
  ggtitle("Volcano plot (Top 30 gènes par p-value, sans WT5)") +
  xlab("Log2 Fold Change") +
  ylab("-log10(p-value)") +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  )

res_volcano_export <- res_erasme %>%
  mutate(neg_log10_pval = -log10(PValue)) %>%
  select(gene, logFC, PValue, FDR, regulation, neg_log10_pval)

writexl::write_xlsx(res_volcano_export, "volcano_plot_data_edgeR_sansWT5.xlsx")



# Ajouter le rang
volcano_data <- res_volcano_export %>%
  arrange(PValue) %>%
  mutate(rank = row_number())

writexl::write_xlsx(volcano_data, "volcano_plot_data_edgeR_ranked_sansWT5.xlsx")

# Fusion avec Quinn
df_ranked <- readxl::read_excel("volcano_plot_data_edgeR_ranked_sansWT5.xlsx")
df_quinn <- readxl::read_excel("volcano_erasme_edgeR_filtered_final.xlsx")

df_merged <- df_ranked %>%
  left_join(
    df_quinn %>% select(Gene.name, Rank_Quinn),
    by = c("gene" = "Gene.name")
  )

write_xlsx(df_merged, "volcano_data_with_quinn_ranks_sansWT5.xlsx")


df <- readxl::read_excel("volcano_data_with_quinn_ranks_sansWT5.xlsx") %>%
  mutate(neg_log10_pval = -log10(PValue))

top_50 <- df %>%
  arrange(PValue) %>%
  slice_head(n = 50)

mat <- top_50 %>%
  select(gene, neg_log10_pval) %>%
  tibble::column_to_rownames("gene") %>%
  as.matrix()

pheatmap(
  mat,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  color = colorRampPalette(c("white", "orange", "red"))(100),
  main = "-log10(PValue) for Top 50 Genes (sans WT5)"
)

top50_logfc <- res_erasme %>%
  arrange(desc(abs(logFC))) %>%
  slice(1:50) %>%
  pull(gene)

logcpm <- cpm(dge_erasme, log = TRUE)
logcpm_top50_fc <- logcpm[top50_logfc, , drop = FALSE]
logcpm_top50_fc_scaled <- t(scale(t(logcpm_top50_fc)))

ordered_samples <- sample_info_noWT5 %>%
  arrange(condition) %>%
  pull(sample)

logcpm_top50_fc_scaled_ordered <- logcpm_top50_fc_scaled[, ordered_samples]

annotation_col <- data.frame(condition = sample_info_noWT5$condition)
rownames(annotation_col) <- rownames(sample_info_noWT5)

pheatmap(
  logcpm_top50_fc_scaled_ordered,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_col = annotation_col,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  fontsize_col = 10,
  main = "Heatmap des 50 gènes les plus régulés (logFC, sans WT5)"
)

top50_genes <- res_erasme %>%
  arrange(PValue) %>%
  slice(1:50) %>%
  pull(gene)

logcpm_top50 <- logcpm[top50_genes, , drop = FALSE]
logcpm_top50_scaled <- t(scale(t(logcpm_top50)))

pheatmap(
  logcpm_top50_scaled,
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  annotation_col = annotation_col,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  fontsize_col = 10,
  main = "Heatmap des 50 gènes les plus significatifs (p-value, sans WT5)"
)

top25_up <- res_erasme %>%
  filter(logFC > 0) %>%
  arrange(PValue) %>%
  slice(1:25)

top25_down <- res_erasme %>%
  filter(logFC < 0) %>%
  arrange(PValue) %>%
  slice(1:25)

top50_genes <- bind_rows(top25_up, top25_down) %>%
  pull(gene)

logcpm_top50 <- logcpm[top50_genes, , drop = FALSE]
logcpm_top50_scaled <- t(scale(t(logcpm_top50)))

pheatmap(
  logcpm_top50_scaled,
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  annotation_col = annotation_col,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  fontsize_col = 10,
  main = "Heatmap Top 25 Up / 25 Down (p-value, sans WT5)"
)



# 1. Recalculer logCPM complet (incluant WT5)
logcpm_full <- cpm(dge_full, log = TRUE)  # <-- dge_full = DGEList AVEC WT5 (à créer ou déjà existant)

# 2. Extraire les valeurs pour WT5
logcpm_wt5 <- logcpm_full[, "WT5", drop = FALSE]
logcpm_wt5_df <- data.frame(
  gene = rownames(logcpm_wt5),
  logCPM_WT5 = logcpm_wt5[, 1]
)

# 3. Ajouter à res_erasme (résultats sans WT5)
res_erasme_with_wt5 <- res_erasme %>%
  left_join(logcpm_wt5_df, by = "gene")

# 4. Vérification
head(res_erasme_with_wt5)




library(readxl)
library(dplyr)
library(writexl)

# 1. Charger les fichiers
df_with_WT5 <- read_xlsx("volcano_data_with_quinn_ranks.xlsx") %>%
  select(gene, rank_with_WT5 = rank, rank_quinn = Rank_Quinn)

df_without_WT5 <- read_xlsx("volcano_data_with_quinn_ranks_sansWT5.xlsx") %>%
  select(gene, rank_without_WT5 = rank)

# 2. Fusionner sur le nom du gène
df_final <- df_with_WT5 %>%
  full_join(df_without_WT5, by = "gene")

# 3. Vérification
head(df_final)

# 4. Export final
write_xlsx(df_final, "volcano_ranks_comparison_WT5_vs_sansWT5_vs_Quinn.xlsx")



#voies métaboliques



# Installe BiocManager si tu ne l’as pas encore
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# Installer les packages nécessaires via Bioconductor
BiocManager::install("clusterProfiler")
BiocManager::install("org.Mm.eg.db")      # Pour la souris
BiocManager::install("enrichplot")
BiocManager::install("DOSE")


# Charger les librairies
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(DOSE)
library(ggplot2)
library(dplyr)


# Mapper SYMBOL → ENTREZID
gene_list_annot <- bitr(
  res_erasme$gene,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Mm.eg.db
)

# Pourcentage de gènes mappés
mapped <- unique(gene_list_annot$SYMBOL)
mapped_pct <- length(mapped) / length(unique(res_erasme$gene)) * 100
cat(sprintf("✔ %.2f%% des gènes mappés avec succès\n", mapped_pct))


# Supprimer les duplicats : garder le premier ENTREZID pour chaque SYMBOL
gene_list_annot_unique <- gene_list_annot %>%
  distinct(SYMBOL, .keep_all = TRUE)

# Fusionner avec logFC
gene_list_merged <- gene_list_annot_unique %>%
  left_join(res_erasme, by = c("SYMBOL" = "gene"))

# Créer le vecteur logFC nommé par ENTREZID
gene_list_named <- gene_list_merged$logFC
names(gene_list_named) <- gene_list_merged$ENTREZID

# Nettoyer : enlever NA et trier
gene_list_named <- sort(gene_list_named[!is.na(gene_list_named)], decreasing = TRUE)


# Fusionner avec les logFC
gene_list_merged <- gene_list_annot %>%
  left_join(res_erasme, by = c("SYMBOL" = "gene"))

# Créer le vecteur nommé : logFC (noms = ENTREZID)
gene_list_named <- gene_list_merged$logFC
names(gene_list_named) <- gene_list_merged$ENTREZID

# Nettoyage : enlever NA, trier décroissant
gene_list_named <- sort(gene_list_named[!is.na(gene_list_named)], decreasing = TRUE)

# 🔬 2. Lancer l’analyse GSEA sur KEGG
gsea_kegg <- gseKEGG(
  geneList = gene_list_named,
  organism = "mmu",           # code KEGG pour la souris
  nPerm = 1000,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  verbose = TRUE
)

head(gsea_kegg@result)


# Dotplot des voies les plus enrichies
dotplot(
  gsea_kegg,
  showCategory = 20,
  title = "GSEA KEGG Pathways",
  font.size = 10,                  # augmente taille / espacement
  label_format = 50                # wrap le texte long sur plusieurs lignes
) +
  theme(
    axis.text.y = element_text(size = 10, face = "bold")  # meilleure lisibilité des noms
  )




# Export des résultats
library(writexl)
write_xlsx(gsea_kegg@result, "gsea_kegg_results.xlsx")




# 1. Extraire la table complète des résultats
res_kegg <- gsea_kegg@result

# 2. Garder uniquement les voies significatives (p.adj < 0.05)
res_kegg_sig <- res_kegg %>% filter(p.adjust < 0.05)

# 3. Pour chaque voie : extraire les gènes enrichissants
gene_pathway_table <- res_kegg_sig %>%
  select(ID, Description, NES, p.adjust, core_enrichment) %>%
  rowwise() %>%
  mutate(
    ENTREZID = strsplit(core_enrichment, "/")
  ) %>%
  unnest(cols = c(ENTREZID))  # explosion ligne par ligne

gene_pathway_table <- res_kegg_sig %>%
  dplyr::select(ID, Description, NES, p.adjust, core_enrichment) %>%
  rowwise() %>%
  mutate(
    ENTREZID = strsplit(core_enrichment, "/")
  ) %>%
  unnest(cols = c(ENTREZID))


# 4. Mapper les ENTREZID vers SYMBOL
gene_pathway_annot <- bitr(
  gene_pathway_table$ENTREZID,
  fromType = "ENTREZID",
  toType = "SYMBOL",
  OrgDb = org.Mm.eg.db
)

# 5. Fusionner pour ajouter les noms de gènes
final_df <- gene_pathway_table %>%
  left_join(gene_pathway_annot, by = "ENTREZID") %>%
  dplyr::select(Description, SYMBOL, ENTREZID, NES, p.adjust) %>%
  dplyr::arrange(Description, p.adjust)


# 6. Export Excel
write_xlsx(final_df, "gsea_kegg_leading_edge_genes.xlsx")



library(readxl)
library(dplyr)
library(writexl)

# 1. Charger les fichiers volcano
volcano_with <- read_xlsx("volcano_data_with_quinn_ranks.xlsx")
volcano_sans <- read_xlsx("volcano_data_with_quinn_ranks_sansWT5.xlsx")

# 2. Charger le fichier GSEA KEGG
gsea_leading <- read_xlsx("gsea_kegg_leading_edge_genes.xlsx")

# 3. Extraire les top 50 gènes de chaque volcano par p-value
top50_with <- volcano_with %>%
  arrange(PValue) %>%
  slice(1:50) %>%
  mutate(dataset = "with_WT5")

top50_sans <- volcano_sans %>%
  arrange(PValue) %>%
  slice(1:50) %>%
  mutate(dataset = "sans_WT5")

# 4. Fusionner les deux listes (certaines peuvent être communes)
top50_all <- bind_rows(top50_with, top50_sans) %>%
  distinct(gene, dataset)

# 5. Associer les gènes aux voies KEGG via le fichier GSEA
gene_pathway_links <- top50_all %>%
  left_join(gsea_leading, by = c("gene" = "SYMBOL")) %>%
  dplyr::select(gene, dataset, Description, NES, p.adjust)


# 6. Export final
write_xlsx(gene_pathway_links, "top50_genes_kegg_pathways_from_volcano.xlsx")






###############Choix des voies d'intérêt



# Charger les résultats GSEA
gsea_res <- read_xlsx("gsea_kegg_results.xlsx")

# KEGG pathways surlignés 
highlighted_pathways <- c(
  "mmu04060", # Cytokine-cytokine receptor interaction
  "mmu04062", # Chemokine signaling pathway
  "mmu04621", # NOD-like receptor signaling pathway
  "mmu04514", # Cell adhesion molecules
  "mmu04660", # T cell receptor signaling pathway
  "mmu04620", # Toll-like receptor signaling pathway
  "mmu04659", # Th17 differenciation
  "mmu04658", # Th1/Th2 cell differentiation
  "mmu04612"  # Antigen processing
)

# Extraire gènes de ces pathways
highlighted_genes <- gsea_res %>%
  filter(ID %in% highlighted_pathways) %>%
  dplyr::select(ID, Description, core_enrichment) %>%
  mutate(core_enrichment = strsplit(core_enrichment, "/")) %>%
  unnest(core_enrichment) %>%
  rename(ENTREZID = core_enrichment)


# Mapper ENTREZID → SYMBOL
gene_symbols <- bitr(highlighted_genes$ENTREZID,
                     fromType = "ENTREZID",
                     toType = "SYMBOL",
                     OrgDb = org.Mm.eg.db)

# Fusionner avec noms de voies
highlighted_genes_annot <- highlighted_genes %>%
  left_join(gene_symbols, by = "ENTREZID") %>%
  distinct(SYMBOL, Description)

# Récupérer les logCPM depuis dge_erasme (déjà créé dans ton pipeline)
logcpm <- cpm(dge_erasme, log = TRUE)

# Gènes présents dans logCPM
valid_genes <- highlighted_genes_annot %>%
  filter(SYMBOL %in% rownames(logcpm))
valid_genes <- valid_genes %>%
  distinct(SYMBOL, .keep_all = TRUE)

# data.frame pour ggplot2
logcpm_long <- logcpm[valid_genes$SYMBOL, , drop = FALSE] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene") %>%
  tidyr::pivot_longer(-gene, names_to = "sample", values_to = "logCPM") %>%
  left_join(sample_info_erasme %>% tibble::rownames_to_column(var = "sample_rownames"), by = c("sample" = "sample_rownames")) %>%
  left_join(valid_genes, by = c("gene" = "SYMBOL"))


#  Export CSV
write.csv(valid_genes, "valid_genes_kegg_surlignes.csv", row.names = FALSE)



# Fonction utilitaire pour découper un vecteur en groupes de N
split_in_groups <- function(x, group_size = 12) {
  split(x, ceiling(seq_along(x) / group_size))
}


pdf("boxplots_par_voie_kegg_pagines.pdf", width = 12, height = 8)


for (pathway in unique(logcpm_long$Description)) {
  
  df_pathway <- logcpm_long %>%
    filter(Description == pathway)
  
  # Extraire les gènes uniques et les regrouper par 12
  gene_groups <- split_in_groups(unique(df_pathway$gene), group_size = 12)
  
  for (i in seq_along(gene_groups)) {
    
    genes_subset <- gene_groups[[i]]
    
    df_group <- df_pathway %>%
      filter(gene %in% genes_subset)
    
    p <- ggplot(df_group, aes(x = condition, y = logCPM, fill = condition)) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.2, size = 1.5, alpha = 0.6) +
      facet_wrap(~ gene, scales = "free_y", ncol = 4) +
      theme_minimal(base_size = 12) +
      labs(
        title = paste0("Boxplots – ", pathway, " (", i, "/", length(gene_groups), ")"),
        y = "log2(CPM)",
        x = "Condition"
      ) +
      theme(
        legend.position = "none",
        strip.text = element_text(size = 8, face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
      )
    
    print(p)
  }
}

# Fermer le PDF
dev.off()





##########
genes_to_keep <- valid_genes$SYMBOL

# Vérification sécurité : garder seulement les gènes présents dans logcpm
genes_to_keep <- genes_to_keep[genes_to_keep %in% rownames(logcpm)]

logcpm_filtered <- logcpm[genes_to_keep, , drop = FALSE]

logcpm_t <- t(logcpm_filtered)

pca_res <- prcomp(logcpm_t, center = TRUE, scale. = TRUE)

pca_df <- as.data.frame(pca_res$x) %>%
  tibble::rownames_to_column("sample") %>%
  left_join(
    sample_info_erasme %>% tibble::rownames_to_column("sample_id"),
    by = c("sample" = "sample_id")
  )

ggplot(pca_df, aes(x = PC1, y = PC2, color = condition, label = sample)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 3.5) +
  theme_minimal() +
  ggtitle("PCA - Gènes KEGG") +
  xlab(paste0("PC1 (", round(summary(pca_res)$importance[2, 1] * 100, 1), "%)")) +
  ylab(paste0("PC2 (", round(summary(pca_res)$importance[2, 2] * 100, 1), "%)"))

#volcano plot
res_filtered <- res_erasme %>%
  filter(gene %in% genes_to_keep) %>%
  mutate(regulation = case_when(
    logFC > 0 ~ "Up",
    logFC < 0 ~ "Down",
    TRUE ~ "NS"
  ))

top30 <- res_filtered %>% arrange(PValue) %>% slice_head(n = 30)

ggplot(res_filtered, aes(x = logFC, y = -log10(PValue), color = regulation)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_text_repel(
    data = top30,
    aes(label = gene),
    size = 3.5,
    max.overlaps = 30
  ) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NS" = "gray")) +
  theme_minimal() +
  ggtitle("Volcano plot – Gènes des voies KEGG surlignées") +
  xlab("log2(FC)") +
  ylab("-log10(p-value)")



#heatmap

library(edgeR)
library(dplyr)
library(pheatmap)
library(tibble)

# Extraire les gènes valides
selected_genes <- valid_genes$SYMBOL
logcpm <- cpm(dge_erasme, log = TRUE)

# Vérifier les gènes présents dans la matrice
selected_genes <- selected_genes[selected_genes %in% rownames(logcpm)]
logcpm_sel <- logcpm[selected_genes, , drop = FALSE]


logcpm_scaled <- t(scale(t(logcpm_sel)))

if (!"sample" %in% colnames(sample_info_erasme)) {
  sample_info_erasme <- sample_info_erasme %>%
    tibble::rownames_to_column("sample")
}


ordered_samples <- sample_info_erasme %>%
  arrange(condition) %>%
  pull(sample)




ordered_samples <- intersect(ordered_samples, colnames(logcpm_scaled))
logcpm_ordered <- logcpm_scaled[, ordered_samples]


annotation_col <- sample_info_erasme %>%
  dplyr::filter(sample %in% ordered_samples) %>%
  dplyr::select(sample, condition)
rownames(annotation_col) <- annotation_col$sample
annotation_col <- annotation_col[, "condition", drop = FALSE]

#Split des gènes en groupes de 50
gene_names <- rownames(logcpm_ordered)
gene_groups <- split(gene_names, ceiling(seq_along(gene_names) / 50))

# heatmaps
for (i in seq_along(gene_groups)) {
  genes <- gene_groups[[i]]
  mat <- logcpm_ordered[genes, , drop = FALSE]
  
  pheatmap(
    mat,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize_row = 8,
    fontsize_col = 10,
    main = paste("Heatmap des gènes (bloc", i, ")")
  )
}

##gene contribution

library(clusterProfiler)
library(dplyr)
library(tidyr)

# filtrer les pathways surlignées
gsea_selected <- gsea_kegg@result %>%
  filter(ID %in% highlighted_pathways)

# leading edge genes par pathway
leading_genes_list <- strsplit(gsea_selected$core_enrichment, "/")

#GSEA gene list = vecteur trié de logFC (ENTREZID)
logfc_ranked <- gsea_kegg@geneList

# 4. Calcul de contribution relative (normalisée par abs(logFC))
gene_contribution <- purrr::map2_dfr(
  gsea_selected$ID,
  leading_genes_list,
  function(pathway_id, entrez_genes) {
    valid_genes <- intersect(entrez_genes, names(logfc_ranked))
    logfc_values <- logfc_ranked[valid_genes]
    norm_logfc <- abs(logfc_values) / sum(abs(logfc_values))  # poids normalisé
    
    tibble(
      pathway_id = pathway_id,
      entrez_id = valid_genes,
      logFC = logfc_values,
      contribution_percent = round(norm_logfc * 100, 2)
    )
  }
)

# 5. Annoter avec SYMBOL
gene_contribution_annot <- gene_contribution %>%
  left_join(
    bitr(unique(gene_contribution$entrez_id),
         fromType = "ENTREZID", toType = "SYMBOL", OrgDb = org.Mm.eg.db),
    by = c("entrez_id" = "ENTREZID")
  ) %>%
  left_join(
    gsea_selected %>% select(ID, Description),
    by = c("pathway_id" = "ID")
  ) %>%
  select(Description, SYMBOL, logFC, contribution_percent) %>%
  arrange(Description, desc(contribution_percent))



# Fonction contribution d’un gène à une voie
library(dplyr)
library(tidyr)

get_gene_contributions_simple <- function(gsea_result, pathway_id) {
  pathway_row <- gsea_result@result %>% filter(ID == pathway_id)
  
  # Extraire les gènes et trier dans l'ordre d'apparition
  core_genes <- strsplit(pathway_row$core_enrichment, "/")[[1]]
  nes <- pathway_row$NES
  pathway_name <- pathway_row$Description
  
  # Attribuer un poids décroissant selon l'ordre dans core_enrichment
  ranks <- seq_along(core_genes)
  weight <- rev(ranks) / sum(ranks)  # plus haut dans la liste = plus contributif
  
  tibble(
    pathway_id = pathway_id,
    pathway_name = pathway_name,
    gene = core_genes,
    contribution = round(weight * 100, 2)  # pourcentages
  )
}

highlighted_contributions <- purrr::map_dfr(
  highlighted_pathways,
  ~ get_gene_contributions_simple(gsea_kegg, .x)
)

library(clusterProfiler)
library(org.Mm.eg.db)

# Annoter avec les SYMBOLs à partir des ENTREZID
highlighted_contributions_annot <- highlighted_contributions %>%
  left_join(
    bitr(unique(highlighted_contributions$gene),
         fromType = "ENTREZID",
         toType = "SYMBOL",
         OrgDb = org.Mm.eg.db),
    by = c("gene" = "ENTREZID")
  ) %>%
  relocate(SYMBOL, .after = gene)


writexl::write_xlsx(highlighted_contributions_annot, "gene_contributions_by_pathway_annotated.xlsx")




###################Nouvelles modifs

# Packages
library(readxl)
library(dplyr)
library(tidyr)
library(clusterProfiler)
library(org.Mm.eg.db)
library(edgeR)
library(ggplot2)
library(ggrepel)
library(writexl)
library(dplyr)
library(tidyr)
library(conflicted)

conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::select)
conflicts_prefer(dplyr::rename)



# Données
gsea_res <- read_xlsx("gsea_kegg_results.xlsx")
logcpm <- cpm(dge_erasme, log = TRUE)         # log2 CPM
cpm_raw <- cpm(dge_erasme, log = FALSE)       # CPM brut

highlighted_pathways <- c(
  "mmu04060", "mmu04062", "mmu04621", "mmu04514", "mmu04660",
  "mmu04620", "mmu04659", "mmu04658", "mmu04612"
)

# Construction valid_genes AVEC duplication par pathway 
valid_genes <- highlighted_genes %>%
  filter(SYMBOL %in% rownames(logcpm)) %>%
  mutate(mean_cpm = rowMeans(cpm_raw[SYMBOL, , drop = FALSE])) %>%
  filter(mean_cpm >= 1) %>%
  left_join(gene_stats, by = "SYMBOL") %>%
  filter(!is.na(PValue) & PValue < 0.05) %>%
  arrange(PValue) %>%
  distinct(SYMBOL, Description, .keep_all = TRUE)  # conserve chaque couple gène–pathway

# Vérification — combien de pathways par gène 
pathway_count <- valid_genes %>%
  count(SYMBOL, name = "n_pathways") %>%
  arrange(desc(n_pathways))

print(pathway_count, n = 20)  


# logcpm_long
logcpm_long <- valid_genes %>%
  select(SYMBOL, Description, PValue) %>%
  left_join(
    logcpm %>%
      as.data.frame() %>%
      tibble::rownames_to_column("SYMBOL") %>%
      pivot_longer(-SYMBOL, names_to = "sample", values_to = "logCPM"),
    by = "SYMBOL"
  ) %>%
  left_join(sample_info_safe, by = "sample") %>%
  left_join(abs_counts, by = c("SYMBOL" = "gene", "condition")) %>%
  mutate(label = paste0(SYMBOL, " (p=", signif(PValue, 2), ")"))

# vérif duplication dans logcpm_long 
dup_check <- logcpm_long %>%
  distinct(SYMBOL, Description) %>%
  count(SYMBOL, name = "n_pathways_in_long")

print(dup_check, n = 20)

# Génération PDF avec tous les gènes significatifs
split_in_groups <- function(x, group_size = 24) {  # <-- changé à 24
  split(x, ceiling(seq_along(x) / group_size))
}

pdf("boxplots_signif_genes_kegg_tous.pdf", width = 12, height = 12)  # <-- hauteur augmentée

for (pathway in sort(unique(logcpm_long$Description))) {
  
  df_pathway <- logcpm_long %>% filter(Description == pathway)
  
  gene_order <- df_pathway %>%
    distinct(SYMBOL, label, PValue) %>%
    arrange(PValue) %>%
    pull(label)
  
  gene_groups <- split_in_groups(gene_order, group_size = 24)  # <-- 24 ici aussi
  
  for (i in seq_along(gene_groups)) {
    labels_subset <- gene_groups[[i]]
    
    df_group <- df_pathway %>% filter(label %in% labels_subset)
    
    counts_annot <- df_group %>%
      group_by(SYMBOL, label, condition) %>%
      summarise(
        mean_count = unique(mean_count)[1],
        y = min(logCPM, na.rm = TRUE) - 0.2,
        .groups = "drop"
      )
    
    p <- ggplot(df_group, aes(x = condition, y = logCPM, fill = condition)) +
      geom_boxplot(outlier.shape = NA, width = 0.7) +
      geom_jitter(width = 0.2, size = 1.5, alpha = 0.6) +
      geom_text(
        data = counts_annot,
        aes(x = condition, y = y, label = mean_count),
        inherit.aes = FALSE,
        size = 3.1,
        color = "black"
      ) +
      facet_wrap(~ label, scales = "free_y", ncol = 4) +  # 4 colonnes → 6 lignes automatiques
      theme_minimal(base_size = 12) +
      labs(
        title = paste0("Boxplots – ", pathway, " (", i, "/", length(gene_groups), ")"),
        y = "log2(CPM)",
        x = "Condition"
      ) +
      theme(
        legend.position = "none",
        strip.text = element_text(size = 8, face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
      )
    
    print(p)
  }
}

dev.off()

## ---- Packages ----
library(pheatmap)
library(dplyr)
library(tibble)
library(stringr)
library(colorspace)
library(RColorBrewer)
library(grDevices)
library(grid)

# Fonction utilitaire : noms courts de pathways 
shorten_pathway <- function(x, max_char = 40) {
  s <- sub(" - Mus musculus.*$", "", x)
  s <- str_replace_all(
    s,
    c(
      "Cytokine-cytokine receptor interaction" = "Cytokine–receptor",
      "Toll-like receptor signaling pathway"    = "TLR signaling",
      "T cell receptor signaling pathway"       = "TCR signaling",
      "B cell receptor signaling pathway"       = "BCR signaling",
      "Antigen processing and presentation"     = "Ag processing/presentation",
      "Chemokine signaling pathway"             = "Chemokine signaling",
      "NOD-like receptor signaling pathway"     = "NLR signaling"
    )
  )
  ifelse(nchar(s) > max_char, paste0(substr(s, 1, max_char - 1), "…"), s)
}


valid_genes <- valid_genes |>
  mutate(pathway_short = shorten_pathway(Description))

# Ordre des gènes (par pathway puis p-value) 
genes_ordered <- valid_genes |>
  arrange(pathway_short, PValue) |>
  distinct(SYMBOL, pathway_short, PValue) |>
  pull(SYMBOL)

# matrice logCPM 
mat <- logcpm[genes_ordered, , drop = FALSE]

# annotation colonnes
condition_levels <- c("ctrl", "EAU")
cond_colors <- c(ctrl = "#1F78B4", EAU = "#E31A1C")

ann_col <- tibble(sample = colnames(mat)) |>
  left_join(sample_info_safe, by = "sample") |>
  mutate(condition = factor(condition, levels = condition_levels)) |>
  distinct(sample, .keep_all = TRUE) |>
  select(sample, condition) |>
  column_to_rownames("sample")

#pathway le plus significatif par gène 
ann_row <- valid_genes |>
  arrange(SYMBOL, PValue) |>
  distinct(SYMBOL, .keep_all = TRUE) |>
  transmute(SYMBOL, pathway_short = factor(pathway_short)) |>
  column_to_rownames("SYMBOL")


lvl <- levels(ann_row$pathway_short)


# Vecteur de couleurs complet et nommé
pathway_cols <- setNames(rep(NA_character_, length(lvl)), lvl)
ix <- intersect(names(fixed_cols), lvl)
pathway_cols[ix] <- fixed_cols[ix]
missing <- which(is.na(pathway_cols))
if (length(missing)) {
  pathway_cols[missing] <- colorspace::qualitative_hcl(
    length(missing),
    palette = "Dynamic", c = 100, l = 55, h = c(0, 360)
  )
}

# 
heatmap_colors <- colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100)

# 
sample_order <- ann_col |>
  as.data.frame() |>
  tibble::rownames_to_column("sample") |>
  arrange(condition, sample) |>
  pull(sample)

mat     <- mat[, sample_order, drop = FALSE]
ann_col <- ann_col[sample_order, , drop = FALSE]


gaps_col <- which(diff(as.integer(ann_col$condition)) != 0)

#gènes en blocs de 50 
split_genes <- split(genes_ordered, ceiling(seq_along(genes_ordered) / 50))

# heatmaps
heatmaps <- vector("list", length(split_genes))

for (i in seq_along(split_genes)) {
  sub_genes <- split_genes[[i]]
  mat_sub <- mat[sub_genes, , drop = FALSE]
  ann_row_sub <- ann_row[rownames(mat_sub), , drop = FALSE]
  
  # Centrage par gène
  mat_scaled <- t(scale(t(mat_sub)))
  
  # Hauteur de cellule et police selon #lignes
  n_rows <- nrow(mat_sub)
  cell_h <- max(12, min(22, 650 / n_rows))
  f_row  <- if (n_rows <= 45) 10 else if (n_rows <= 70) 9 else 8
  
  heatmaps[[i]] <- pheatmap(
    mat_scaled,
    cluster_rows = FALSE,
    cluster_cols = FALSE,          # pas de mélange des colonnes
    gaps_col = gaps_col,           # trait entre groupes
    annotation_col = ann_col,
    annotation_row = ann_row_sub,
    annotation_colors = list(
      pathway_short = pathway_cols,
      condition     = cond_colors
    ),
    color = heatmap_colors,
    main = paste0(
      "Heatmap gènes significatifs des pathways d'intérêt (", i, "/", length(split_genes), ") — ",
      nrow(mat_sub), " gènes"
    ),
    fontsize = 9,
    fontsize_row = f_row,
    fontsize_col = 9,
    angle_col = 45,
    cellheight = cell_h,
    border_color = NA
  )
}



########Gene pvalue et CPM


# Lecture
contrib <- read_xlsx("gene_contributions_by_pathway_annotated.xlsx")

# LogCPM moyen par gène
logcpm_mat <- edgeR::cpm(dge_erasme, log = TRUE, prior.count = 1)

get_logcpm_mean <- function(symbols, mat) {
  out <- rep(NA_real_, length(symbols))
  keep <- symbols %in% rownames(mat)
  if (any(keep)) {
    out[keep] <- rowMeans(mat[symbols[keep], , drop = FALSE])
  }
  out
}

# Fusion avec PValue edgeR et ajout logCPM
final_tbl <- contrib %>%
  select(pathway_name, SYMBOL) %>%
  left_join(
    res_erasme %>%
      select(gene, logFC, PValue, FDR) %>%
      rename(SYMBOL = gene),
    by = "SYMBOL"
  ) %>%
  mutate(
    logCPM = get_logcpm_mean(SYMBOL, logcpm_mat)
  ) %>%
  relocate(PValue, .after = logFC) %>%
  arrange(pathway_name, PValue)


# Export
write_xlsx(final_tbl, "gene_contributions_with_pvalue_logCPM.xlsx")


library(dplyr)
library(stringr)
library(enrichplot)

# Voies à garder 
voies_patterns <- tibble::tibble(
  pattern = c(
    # déjà demandées
    "Cytokine-cytokine receptor interaction",
    "Toll-like receptor signaling pathway",
    "T cell receptor signaling pathway",
    "B cell receptor signaling pathway",
    "Antigen processing and presentation",
    "Chemokine signaling pathway",
    "NOD-like receptor signaling pathway",
    # ajout (innée / inflammasome / aiguë)
    "Complement and coagulation cascades",
    "NF-kappa B signaling pathway",
    "Th17 cell differentiation",
    "JAK-STAT signaling pathway",
    "Cytosolic DNA-sensing pathway",
    "Natural killer cell mediated cytotoxicity",
    "Cell adhesion molecules",            # CAMs
    "Th1 and Th2 cell differentiation"
  ),
  short_name = c(
    # labels courts correspondants
    "Cytokine–receptor",
    "TLR signaling",
    "TCR signaling",
    "BCR signaling",
    "Ag processing/presentation",
    "Chemokine signaling",
    "NLR signaling",
    # ajouts
    "Complement & coagulation",
    "NF-κB signaling",
    "Th17 differentiation",
    "JAK–STAT (IFNγ)",
    "DNA-sensing",
    "NK cytotoxicity",
    "CAMs",
    "Th1/Th2 differentiation"
  )
)


res_sel <- gsea_kegg@result |>
  rowwise() |>
  mutate(match_idx = which(str_detect(Description, voies_patterns$pattern))[1]) |>
  ungroup() |>
  filter(!is.na(match_idx)) |>
  mutate(Description = voies_patterns$short_name[match_idx]) |>
  arrange(desc(NES))



gsea_kegg_sel <- gsea_kegg
gsea_kegg_sel@result <- res_sel

dotplot(
  gsea_kegg_sel,
  showCategory = nrow(res_sel),          # afficher toutes les voies retenues
  title = "Dot plot GSEA KEGG Pathways",
  font.size = 10,
  label_format = 50
) +
  theme(axis.text.y = element_text(size = 10, face = "bold"))


