# ===============================================================================
# ANALYSE SPATIALE XENIUM - ÉTUDE ASTHME
# AUTHOR: Oumaima RHALED
# ===============================================================================
#This code was modified on Wednesday 06/08 , using SCtransform, with conventionnaly 30 PCs, and 0.3 resolution. 
# ===============================================================================
# 1. CHARGEMENT DES LIBRAIRIES ET CONFIGURATION
# ===============================================================================

# Charger toutes les librairies nécessaires
library(Seurat)
library(SeuratObject)
library(SeuratDisk)
library(tidyverse)
library(clustree)
library(jackstraw) 
library(ggplot2)
library(viridis)
library(scatterpie)
library(pheatmap)
library(scales)
library(dplyr)
library(harmony)
library(cluster)
library(celldex)
library(SingleR)
library(ggpubr)
library(RColorBrewer)
library(biomaRt)
library(DESeq2)
library(ggrepel)
library(patchwork)

# Configuration générale
set.seed(42)
options(scipen = 999)  # Éviter la notation scientifique

# ===============================================================================
# 2. CONFIGURATION DES CHEMINS ET PARAMÈTRES
# ===============================================================================

# Chemins d'entrée pour les 3 conditions
input_paths <- list(
  asthma = "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/catalyst_release_VS_NANTES_Mar11/0020727_ctrl1_c-dp3_a/",
  ctl1a = "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/catalyst_release_VS_NANTES_Nov22/0004446_ctrl1_a/",
  asthma_m1 = "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/catalyst_release_VS_NANTES_Nov22/0004446_asthma_m1_b/"
)

# Chemins des fichiers ROI
ROI_paths <- list(
  asthma = "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/SCTransform_avec_nouvelle_bronches/INPUT_FILES/Cdp3_cells.csv",
  ctl1a = "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/SCTransform_avec_nouvelle_bronches/INPUT_FILES/Ctl1a_cells.csv",
  asthma_m1 = "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/SCTransform_avec_nouvelle_bronches/INPUT_FILES/Asthmam1_cells.csv"
)

# Répertoire de sortie principal
output_base_dir <- "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/SCTransform_At_WORK_18_08"

# Créer la structure des répertoires de sortie
output_dirs <- list(
  plots = file.path(output_base_dir, "plots"),
  csv = file.path(output_base_dir, "csv_files"),
  rds = file.path(output_base_dir, "rds_objects")
)

# Créer les répertoires s'ils n'existent pas
sapply(output_dirs, function(dir) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
})

# Paramètres de filtrage pour chaque condition
filter_params <- list(
  asthma = list(nFeature = 3, nCount = 5), #3/5
  ctl1a = list(nFeature = 15, nCount = 20), #15/20
  asthma_m1 = list(nFeature = 10, nCount = 12) #10/12
)

# Préfixes pour les identifiants de cellules
cell_prefixes <- list(
  ctl1a = "CTL",
  asthma = "Asthma", 
  asthma_m1 = "As_M1"
)

# Marqueurs des cellules musculaires lisses
smc_genes <- c("Cnn1", "Acta2", "Myh11", "Tagln", "Mylk", "Cald1", "Actg2", "Smtn","Des")

# Marqueurs des types cellulaires pulmonaires
lung_cell_markers <- list(
  "Epithelial" = c("EPCAM", "CDH1", "KRT8", "KRT18", "KRT19"),
  "Club_cells" = c("SCGB1A1", "SCGB3A1"),
  "Ciliated" = c("FOXJ1", "CCDC153", "DNAI1", "RSPH1", "CFAP45"),
  "Basal" = c("KRT5", "KRT14", "TP63", "NGFR"),
  "Goblet" = c("MUC5AC", "MUC5B", "SPDEF"),
  "AT1" = c("AGER", "PDPN", "EMP2", "IGFBP2"),
  "AT2" = c("SFTPC", "SFTPB", "SFTPA1", "NAPSA", "LAMP3"),
  "Endothelial" = c("PECAM1", "CDH5", "VWF", "ENG", "CLDN5"),
  "Fibroblasts" = c("DCN", "COL1A1", "COL1A2", "COL3A1", "FN1"),
  "Smooth_muscle" = c("ACTA2", "TAGLN", "MYH11", "CNN1", "MYLK"),
  "Myofibroblasts" = c("ACTA2", "TAGLN", "FAP", "PDGFRA"),
  "Macrophages" = c("CD68", "CD163", "MARCO", "MRC1", "MSR1"),
  "Dendritic_cells" = c("CD1C", "FCER1A", "CLEC10A", "CD83"),
  "T_cells" = c("CD3D", "CD3E", "CD4", "CD8A", "CD8B"),
  "B_cells" = c("CD19", "MS4A1", "CD79A", "CD79B"),
  "NK_cells" = c("NCAM1", "KLRD1", "NKG7", "GNLY"),
  "Mast_cells" = c("KIT", "TPSAB1", "CPA3", "MS4A2")
)

message("Configuration terminée. Répertoires créés :", paste(output_dirs, collapse = ", "))

# ===============================================================================
# 3. FONCTIONS UTILITAIRES
# ===============================================================================

# Fonction pour sauvegarder les plots
save_plot <- function(plot, filename, output_dir = output_dirs$plots, width = 10, height = 8) {
  pdf(file.path(output_dir, filename), width = width, height = height)
  print(plot)
  dev.off()
}

# Fonction pour résumer un objet Seurat Xenium
summary_seurat_xenium <- function(seurat_obj, name = "Sample") {
  cat(paste0("=== Résumé pour l'objet ", name, " ===\n"))
  
  n_cells <- ncol(seurat_obj)
  cat("Nombre total de cellules :", n_cells, "\n")
  
  meta <- seurat_obj@meta.data
  
  cat("nFeature_Xenium :\n")
  print(summary(meta$nFeature_Xenium))
  
  cat("nCount_Xenium :\n")
  print(summary(meta$nCount_Xenium))
  
  cat("\n")
}

# Fonction pour évaluer la correction de batch
batch_evaluation <- function(seurat_obj, optimal_pcs) {
  # UMAP plots avant et après correction de batch
  p1 <- DimPlot(seurat_obj, reduction = "umap.uncorrected", group.by = "group") +
    ggtitle("Avant correction de batch") +
    theme_minimal()
  
  p2 <- DimPlot(seurat_obj, reduction = "umap.harmony", group.by = "group") +
    ggtitle("Après correction Harmony") +
    theme_minimal()
  
  p3 <- DimPlot(seurat_obj, reduction = "umap.harmony", split.by = "group") +
    ggtitle("Harmony - Division par groupe") +
    theme_minimal()
  
  # Score de silhouette quantitatif du mélange de batch après correction
  harmony_embeddings <- Embeddings(seurat_obj, "harmony")[, 1:optimal_pcs]
  n_cells <- min(1000, nrow(harmony_embeddings))
  set.seed(42)
  idx <- sample(seq_len(nrow(harmony_embeddings)), n_cells)
  
  sampled_groups <- as.factor(seurat_obj$group)[idx]
  if (nlevels(sampled_groups) < 2) {
    message("Pas assez de groupes dans l'échantillon pour le calcul de silhouette.")
    avg_sil <- NA
  } else {
    dist_mat <- dist(harmony_embeddings[idx, ])
    sil_scores <- tryCatch({
      silhouette(as.numeric(sampled_groups), dist_mat)
    }, error = function(e) NULL)
    
    if (!is.null(sil_scores) && is.matrix(sil_scores) && "sil_width" %in% colnames(sil_scores)) {
      avg_sil <- mean(sil_scores[, "sil_width"])
    } else {
      avg_sil <- NA
      message("Le score de silhouette n'a pas pu être calculé.")
    }
  }
  
  return(list(before = p1, after = p2, split = p3, silhouette_score = avg_sil))
}

# ===============================================================================
# 4. CHARGEMENT ET PRÉPARATION DES DONNÉES
# ===============================================================================

message("=== CHARGEMENT DES DONNÉES XENIUM ===")

# Charger les données depuis les fichiers RData existants (si disponibles)
#tryCatch({
#  load("/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/PIPELINE_CTL1A(ancien)/rds_objects/final_ROI_combined.RData")
#  rm(list = setdiff(ls(), c("seurat_xenium_asthma", "seurat_xenium_asthma_m1", "seurat_xenium_ctl1a")))
#}, error = function(e) {
#  message("Fichier RData non trouvé, chargement depuis les répertoires Xenium...")
#})

# Charger les données Xenium pour les 3 conditions
if (!exists("seurat_xenium_asthma")) {
  seurat_xenium_asthma <- LoadXenium(input_paths$asthma)
  seurat_xenium_ctl1a <- LoadXenium(input_paths$ctl1a)
  seurat_xenium_asthma_m1 <- LoadXenium(input_paths$asthma_m1)
}

# Résumé des objets chargés
summary_seurat_xenium(seurat_xenium_asthma, "Asthma")
summary_seurat_xenium(seurat_xenium_ctl1a, "CTL")
summary_seurat_xenium(seurat_xenium_asthma_m1, "Asthma_M1")

# ===============================================================================
# 5. FILTRAGE DES DONNÉES
# ===============================================================================

message("=== APPLICATION DES FILTRES DE QUALITÉ ===")

# Appliquer le filtrage sur les données brutes
seurat_objects_filtered <- list()

seurat_objects_filtered$asthma <- subset(
  seurat_xenium_asthma, 
  subset = nFeature_Xenium >= filter_params$asthma$nFeature & 
    nCount_Xenium >= filter_params$asthma$nCount
)

seurat_objects_filtered$ctl1a <- subset(
  seurat_xenium_ctl1a, 
  subset = nFeature_Xenium >= filter_params$ctl1a$nFeature & 
    nCount_Xenium >= filter_params$ctl1a$nCount
)

seurat_objects_filtered$asthma_m1 <- subset(
  seurat_xenium_asthma_m1, 
  subset = nFeature_Xenium >= filter_params$asthma_m1$nFeature & 
    nCount_Xenium >= filter_params$asthma_m1$nCount
)

# Afficher l'effet du filtrage
for (condition in names(seurat_objects_filtered)) {
  original <- get(paste0("seurat_xenium_", condition))
  filtered <- seurat_objects_filtered[[condition]]
  cat(paste0(toupper(condition), ": ", ncol(filtered), " cellules conservées sur ", ncol(original), "\n"))
}

# ===============================================================================
# 6. CHARGEMENT ET APPLICATION DES ROI
# ===============================================================================

message("=== CHARGEMENT DES RÉGIONS D'INTÉRÊT (ROI) ===")

# Charger les fichiers ROI
ROI_data <- list()
ROI_data$asthma <- read.csv(ROI_paths$asthma, row.names = NULL)
ROI_data$ctl1a <- read.csv(ROI_paths$ctl1a, row.names = NULL)
ROI_data$asthma_m1 <- read.csv(ROI_paths$asthma_m1, row.names = NULL)

# Appliquer les ROI aux objets filtrés
seurat_objects_ROI <- list()
seurat_objects_ROI$asthma <- subset(seurat_objects_filtered$asthma, cells = ROI_data$asthma$Cell.ID)
seurat_objects_ROI$ctl1a <- subset(seurat_objects_filtered$ctl1a, cells = ROI_data$ctl1a$Cell.ID)
seurat_objects_ROI$asthma_m1 <- subset(seurat_objects_filtered$asthma_m1, cells = ROI_data$asthma_m1$Cell.ID)

# Vérification de la qualité des ROI
for (condition in names(ROI_data)) {
  ROI_cells <- nrow(ROI_data[[condition]])
  actual_cells <- ncol(seurat_objects_ROI[[condition]])
  missing_cells <- ROI_cells - actual_cells
  
  cat(paste0(toupper(condition), " ROI: ", ROI_cells, " cellules définies, ", 
             actual_cells, " cellules récupérées, ", missing_cells, " manquantes\n"))
  
  duplicated_ids <- sum(duplicated(ROI_data[[condition]]$Cell.ID))
  cat(paste0("IDs dupliqués dans ", condition, ": ", duplicated_ids, "\n"))
}

# ===============================================================================
# 7. EXTRACTION DES COORDONNÉES SPATIALES
# ===============================================================================

message("=== EXTRACTION DES COORDONNÉES SPATIALES ===")

# Extraire les coordonnées spatiales pour chaque condition
spatial_coords <- list()

spatial_coords <- lapply(names(seurat_objects_ROI), function(name) {
  coords <- GetTissueCoordinates(seurat_objects_ROI[[name]])
  true_ids <- colnames(seurat_objects_ROI[[name]])  
  rownames(coords) <- true_ids                      
  coords$sample <- name
  coords$cell_id <- true_ids
  coords
})
names(spatial_coords) <- names(seurat_objects_ROI)


# Sauvegarder les coordonnées spatiales
for (condition in names(spatial_coords)) {
  write.csv(spatial_coords[[condition]],
            file = file.path(output_dirs$csv, paste0("spatial_coords_", condition, "_filtered.csv")),
            row.names = TRUE)
}


# Visualiser la distribution spatiale des échantillons filtrés
spatial_plots <- list()
colors <- c("red", "blue", "green")
names(colors) <- c("asthma", "ctl1a", "asthma_m1")

for (condition in names(spatial_coords)) {
  spatial_plots[[condition]] <- ggplot(spatial_coords[[condition]], aes(x = x, y = y)) +
    geom_point(size = 0.5, alpha = 0.6, color = colors[condition]) +
    ggtitle(paste(toupper(condition), "spatial distribution of filtered ROI")) +
    theme_minimal() +
    coord_fixed()
}

save_plot(
  spatial_plots$asthma + spatial_plots$ctl1a + spatial_plots$asthma_m1,
  "spatial_distribution_filtered.pdf", 
  width = 15, height = 7
)


# ===============================================================================
# 8. COMBINAISON DES JEUX DE DONNÉES
# ===============================================================================

message("=== COMBINAISON DES JEUX DE DONNÉES ===")

# Sauvegarder les coordonnées spatiales originales
original_coords <- spatial_coords

# Créer des copies pour préserver les originaux
seurat_objects_copy <- seurat_objects_ROI

# Renommer les cellules avec des préfixes uniques
seurat_objects_renamed <- lapply(names(seurat_objects_ROI), function(condition) {
  RenameCells(seurat_objects_ROI[[condition]], add.cell.id = cell_prefixes[[condition]])
})
names(seurat_objects_renamed) <- names(seurat_objects_ROI)

id_mappings <- lapply(names(seurat_objects_ROI), function(condition) {
  data.frame(
    original_id = colnames(seurat_objects_ROI[[condition]]),
    new_id = colnames(seurat_objects_renamed[[condition]]),
    stringsAsFactors = FALSE
  )
})
names(id_mappings) <- names(seurat_objects_ROI)

for (condition in names(id_mappings)) {
  write.csv(id_mappings[[condition]],
            file = file.path(output_dirs$csv, paste0(condition, "_id_mapping_filtered.csv")),
            row.names = FALSE)
}


# Créer de nouvelles dataframes des coordonnées spatiales avec les IDs renommés
spatial_coords_renamed <- lapply(names(spatial_coords), function(condition) {
  coords <- spatial_coords[[condition]]
  mapping <- id_mappings[[condition]]
  
  coords$original_id <- rownames(coords)
  coords$group <- switch(condition,
                         asthma = "Asthma",
                         ctl1a = "CTL",
                         asthma_m1 = "Asthma_M1",
                         toupper(gsub("_", "", condition)))
  
  valid_idx <- match(rownames(coords), mapping$original_id)
  valid_rows <- !is.na(valid_idx)
  coords <- coords[valid_rows, ]
  new_names <- mapping$new_id[valid_idx[valid_rows]]
  
  if (anyDuplicated(new_names)) {
    new_names <- make.unique(new_names)
  }
  
  rownames(coords) <- new_names
  coords
})
names(spatial_coords_renamed) <- names(spatial_coords)

# Fusionner les datasets Seurat
ROI_combined <- merge(
  seurat_objects_renamed$ctl1a,
  y = list(seurat_objects_renamed$asthma, seurat_objects_renamed$asthma_m1),
  project = "Asthma_Study",
  add.cell.ids = NULL  # prévenir les préfixes automatiques
)


# Attribuer le groupe en fonction du préfixe des IDs
ROI_combined$group <- case_when(
  grepl(paste0("^", cell_prefixes$ctl1a), colnames(ROI_combined)) ~ "CTL",
  grepl(paste0("^", cell_prefixes$asthma), colnames(ROI_combined)) ~ "Asthma",
  grepl(paste0("^", cell_prefixes$asthma_m1), colnames(ROI_combined)) ~ "Asthma_M1",
  TRUE ~ NA_character_
)

ROI_combined$group <- factor(ROI_combined$group, levels = c("CTL", "Asthma", "Asthma_M1"))


# Vérifier la correspondance entre les IDs
spatial_coords_combined <- do.call(rbind, spatial_coords_renamed)

# Corriger les noms de ligne pour qu’ils correspondent à ceux du Seurat fusionné
rownames(spatial_coords_combined) <- sub("^.*\\.(.*?)$", "\\1", rownames(spatial_coords_combined))

common_ids <- intersect(colnames(ROI_combined), rownames(spatial_coords_combined))
message("✅ IDs partagés corrigés : ", length(common_ids))


# ===============================================================================
# 9. PRÉTRAITEMENT DE BASE
# ===============================================================================

message("=== PRÉTRAITEMENT DES DONNÉES COMBINÉES ===")

# Normalisation et identification des gènes variables
ROI_combined <- SCTransform(
  ROI_combined,
  assay = "Xenium",      # Use your actual assay name if different
  verbose = TRUE
)

# Sauvegarde du plot
# save_plot(
#   VariableFeaturePlot(ROI_combined) +
#     ggtitle("Gènes les plus variables après SCTransform") +
#     theme_minimal(),
#   "variable_genes_plot.pdf"
# )


# Statistiques par groupe
cell_counts <- table(ROI_combined$group)
cell_proportions <- prop.table(cell_counts) * 100

cat("Nombre de cellules par groupe:\n")
print(cell_counts)
cat("\nProportions de cellules (%):\n")
print(cell_proportions)

# ===============================================================================
# 10. VISUALISATIONS DE CONTRÔLE QUALITÉ
# ===============================================================================

message("=== GÉNÉRATION DES GRAPHIQUES DE CONTRÔLE QUALITÉ ===")

# Violin plots par groupe
save_plot(
  VlnPlot(ROI_combined, features = c("nFeature_Xenium", "nCount_Xenium"), 
          group.by = "group", pt.size = 0.1, ncol = 2) +
    theme_classic() +
    ggtitle("nCount_Xenium"),
  "qc_violin_nFeature_nCount_by_group.pdf",
  width = 12, height = 6
)

# Scatterplots QC
save_plot(
  FeatureScatter(ROI_combined, feature1 = "nCount_Xenium", feature2 = "nFeature_Xenium") +
    ggtitle("QC: nCount vs nFeature"),
  "qc_scatter_nFeature_vs_nCount.pdf",
  width = 8, height = 6
)

# Histogrammes par groupe
pdf(file.path(output_dirs$plots, "qc_hist_nFeature_by_group.pdf"), width = 10, height = 6)
for (grp in levels(ROI_combined$group)) {
  hist(ROI_combined@meta.data$nFeature_Xenium[ROI_combined$group == grp], 
       breaks = 50,
       main = paste("nFeature distribution -", grp), 
       xlab = "nFeature_Xenium")
}
dev.off()

pdf(file.path(output_dirs$plots, "qc_hist_nCount_by_group.pdf"), width = 10, height = 6)
for (grp in levels(ROI_combined$group)) {
  hist(ROI_combined@meta.data$nCount_Xenium[ROI_combined$group == grp], 
       breaks = 50,
       main = paste("nCount distribution  -", grp), 
       xlab = "nCount_Xenium")
}
dev.off()

# ===============================================================================
# 11. RÉDUCTION DE DIMENSIONNALITÉ
# ===============================================================================

message("=== RÉDUCTION DE DIMENSIONNALITÉ ===")

# Analyse en composantes principales
ROI_combined <- RunPCA(ROI_combined, assay = "SCT", npcs = 30, verbose = TRUE)

# Elbow plot
save_plot(
  ElbowPlot(ROI_combined, ndims = 30) + ggtitle("Elbow Plot: Variance Explained by PCs"),
  "elbow_plot_filtered_combined.pdf",
  width = 8, height = 6
)

optimal_pcs <- 30

# ===============================================================================
# 12. CORRECTION DE BATCH AVEC HARMONY
# ===============================================================================

message("=== CORRECTION DE BATCH HARMONY ===")

# UMAP avant correction pour comparaison
ROI_combined <- RunUMAP(ROI_combined, dims = 1:optimal_pcs, reduction = "pca",
                        reduction.name = "umap.uncorrected", verbose = FALSE)

# Harmony batch correction
ROI_combined <- RunHarmony(ROI_combined, "group", assay.use = "SCT", dims.use = 1:optimal_pcs)
# UMAP after Harmony correction
ROI_combined <- RunUMAP(ROI_combined, reduction = "harmony", dims = 1:optimal_pcs,
                        reduction.name = "umap.harmony", verbose = FALSE)

# Évaluation de la correction de batch
batch_eval <- batch_evaluation(ROI_combined, optimal_pcs)

save_plot(
  batch_eval$before + batch_eval$after,
  "batch_correction_comparison.pdf",
  width = 16, height = 8
)

save_plot(
  batch_eval$split,
  "harmony_split_by_group.pdf",
  width = 20, height = 7
)

if (!is.na(batch_eval$silhouette_score)) {
  message(paste0("Score de silhouette moyen après correction de batch: ", 
                 round(batch_eval$silhouette_score, 3)))
} else {
  message("Le score de silhouette n'a pas pu être calculé")
}

# ===============================================================================
# 13. CLUSTERING
# ===============================================================================

message("=== CLUSTERING AVEC DIMENSIONS HARMONY ===")

# FindNeighbors with custom graph.name
ROI_combined <- FindNeighbors(
  ROI_combined,
  reduction = "harmony",
  dims = 1:optimal_pcs,
  graph.name = "Xenium_snn"
)

# FindClusters specifying the same graph.name for cluster column prefix
resolution_range <- seq(0.2, 1.2, by = 0.1)
ROI_combined <- FindClusters(
  ROI_combined,
  graph.name = "Xenium_snn",
  resolution = resolution_range
)


# Visualiser la stabilité des clusters avec clustree
save_plot(
  clustree(ROI_combined, prefix = "Xenium_snn_res."),
  "clustree_plot_harmony_by0.1.pdf",
  width = 10, height = 12
)

# Évaluer les résolutions avec silhouette
for (res in c(0.2, 0.3, 0.4, 0.5, 0.6)) {
  clust <- ROI_combined[[paste0("Xenium_snn_res.", res)]][,1]
  sil <- silhouette(as.numeric(as.character(clust)), 
                    dist(Embeddings(ROI_combined, "harmony")[, 1:optimal_pcs]))
  cat("Résolution", res, ": silhouette moyenne =", mean(sil[, "sil_width"]), "\n")
}

# Utiliser la résolution 0.3 pour la suite
Idents(ROI_combined) <- "Xenium_snn_res.0.3"
ROI_combined$seurat_clusters_res0.3 <- Idents(ROI_combined)

# ===============================================================================
# 14. VISUALISATION DES CLUSTERS
# ===============================================================================

message("=== VISUALISATION DES CLUSTERS ===")

# UMAP avec groupes et clusters
save_plot(
  {
    p1 <- DimPlot(ROI_combined, group.by = "group", label = FALSE, reduction = "umap.harmony") +
      ggtitle("Sample (after correction Harmony)") +
      theme(legend.position = "top")
    
    p2 <- DimPlot(ROI_combined, group.by = "seurat_clusters_res0.3", label = TRUE, reduction = "umap.harmony") +
      ggtitle("Clusters (Résolution 0.3) after batch correction") +
      theme(legend.position = "none")
    
    p1 + p2
  },
  "umap_group_clusters_res0.3.pdf",
  width = 16, height = 7
)

# UMAP split par groupe avec clusters
save_plot(
  DimPlot(ROI_combined, reduction = "umap.harmony", split.by = "group", 
          group.by = "Xenium_snn_res.0.3", label = TRUE, pt.size = 0.5) +
    ggtitle("Clusters after Batch correction") +
    theme(legend.position = "right"),
  "umap_harmony_split_by_group_clusters_res0.3.pdf",
  width = 20, height = 7
)

# Calculer et visualiser les scores de silhouette pour évaluer la qualité du clustering
harmony_dims <- Embeddings(ROI_combined, "harmony")[, 1:optimal_pcs]
clusters_res0.3 <- as.numeric(as.character(ROI_combined$seurat_clusters_res0.3))
sil_harmony <- silhouette(clusters_res0.3, dist(harmony_dims))

save_plot(
  {plot(sil_harmony, main = "Silhouette plot - Harmony clustering")},
  "0.3silhouette_plot_harmony.pdf",
  width = 10, height = 8
)

# Sauvegarder les scores de silhouette par cluster
sil_by_cluster <- data.frame(
  cluster = unique(clusters_res0.3),
  silhouette_score = tapply(sil_harmony[, "sil_width"], sil_harmony[, "cluster"], mean)
)
write.csv(sil_by_cluster, file.path(output_dirs$csv, "0.3silhouette_scores_by_cluster.csv"))

# UMAP coloré par métriques QC
save_plot(
  FeaturePlot(ROI_combined, features = "nFeature_Xenium", reduction = "umap.harmony") +
    ggtitle("UMAP coloré par nFeature"),
  "umap_nFeature.pdf",
  width = 10, height = 8
)

save_plot(
  FeaturePlot(ROI_combined, features = "nCount_Xenium", reduction = "umap.harmony") +
    ggtitle("UMAP coloré par nCount"),
  "umap_nCount.pdf",
  width = 10, height = 8
)

# ===============================================================================
# 15. ANALYSE D'EXPRESSION DIFFÉRENTIELLE
# ===============================================================================

message("=== ANALYSE D'EXPRESSION DIFFÉRENTIELLE ===")

Idents(ROI_combined) <- "group"

# --- FIX: Consolidate umi.assay in SCT models for PrepSCTFindMarkers ---
# This loop ensures all SCT models within the combined object point to 'Xenium' as their UMI assay.
for (model_name in names(ROI_combined@assays$SCT@SCTModel.list)) {
  slot(object = ROI_combined@assays$SCT@SCTModel.list[[model_name]], name = "umi.assay") <- "Xenium"
}
# ----------------------------------------------------------------------

# Prepare SCT assay for FindMarkers when dealing with multiple models/unequal library sizes
ROI_combined <- PrepSCTFindMarkers(ROI_combined)

group_markers <- FindMarkers(
  ROI_combined,
  ident.1 = "Asthma",
  ident.2 = "CTL",
  logfc.threshold = 0.25,
  min.pct = 0.1,
  assay = "SCT" # Use SCT assay for DEG
)

# Sauvegarder les résultats
write.csv(group_markers, file = file.path(output_dirs$csv, "asthma_vs_ctl_markers.csv"), row.names = TRUE)

# Sélectionner les top gènes différentiellement exprimés
top_up <- head(group_markers[order(-group_markers$avg_log2FC), ], 15)
top_down <- head(group_markers[order(group_markers$avg_log2FC), ], 15)
top_genes <- rbind(top_up, top_down)

# Heatmap des principaux gènes différentiellement exprimés
save_plot(
  DoHeatmap(ROI_combined, features = rownames(top_genes), group.by = "group") +
    scale_fill_viridis_c() +
    ggtitle("Top gènes différentiellement exprimés entre Asthme et Contrôle"),
  "top_degs_heatmap.pdf",
  width = 10, height = 8
)

# Analyse des marqueurs de clusters
Idents(ROI_combined) <- "Xenium_snn_res.0.3"
cluster_markers <- FindAllMarkers(ROI_combined, only.pos = TRUE, min.pct = 0.25,
                                  logfc.threshold = 0.25, return.thresh = 0.01)
write.csv(cluster_markers, file = file.path(output_dirs$csv, "0.3cluster_markers_all.csv"))

# Top marqueurs par cluster
top_cluster_markers <- cluster_markers %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC)

save_plot(
  DotPlot(ROI_combined, features = unique(top_cluster_markers$gene)) +
    theme(axis.text.x = element_text(angle = 90, vjust = 1, size = 8, hjust = 1)) +
    coord_flip() +
    ggtitle("Top markers per cluster"),
  "0.3top_cluster_markers_dotplot.pdf",
  width = 12, height = 8
)

# Volcano plot avec annotations
group_markers_df <- group_markers %>%
  tibble::rownames_to_column("gene")

genes_to_label <- group_markers_df %>%
  filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.5) %>%
  arrange(desc(abs(avg_log2FC))) %>%
  head(15) %>%
  pull(gene)

volcano_plot <- ggplot(group_markers_df, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(alpha = 0.4, aes(color = p_val_adj < 0.05)) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +
  geom_text_repel(data = filter(group_markers_df, gene %in% genes_to_label),
                  aes(label = gene), size = 4, box.padding = 0.3, point.padding = 0.2,
                  max.overlaps = Inf) +
  theme_minimal() +
  ggtitle("Volcano plot with annotated differentially expressed genes") +
  labs(
    x = "Log2 Fold Change Moyen",
    y = "-log10(p-value ajustée)",
    color = "FDR < 0.05"
  )

save_plot(volcano_plot, "volcanoplot_annotated_asthma_vs_ctl.pdf", width = 10, height = 8)



# ===============================================================================
# 16. ANALYSE SPÉCIFIQUE DES CELLULES MUSCULAIRES LISSES
# ===============================================================================

message("=== ANALYSE DES CELLULES MUSCULAIRES LISSES ===")

# Violin plot of SMC markers by group (English title)
save_plot(
  VlnPlot(ROI_combined, features = smc_genes, group.by = "group",
          pt.size = 0, ncol = 3) +
    ggtitle("Expression of smooth muscle cell markers by group"),
  "smc_markers_vlnplot.pdf",
  width = 12, height = 8
)

# Feature plots of SMC markers (no title here — you can add one if desired)
save_plot(
  FeaturePlot(ROI_combined, features = smc_genes,
              reduction = "umap.harmony", ncol = 3,
              order = TRUE, min.cutoff = "q10", max.cutoff = "q90"),
  "smc_markers_featureplot.pdf",
  width = 15, height = 10
)

# Improved violin plot with boxplots (English title)
save_plot(
  VlnPlot(ROI_combined, features = smc_genes, group.by = "group", pt.size = 0.1, ncol = 3) +
    geom_boxplot(width = 0.1, outlier.shape = NA) +
    ggtitle("Expression of smooth muscle cell markers by group") +
    theme_classic(),
  "smc_markers_vlnplot_improved.pdf",
  width = 12, height = 8
)


# ===============================================================================
# 17. ANNOTATION AUTOMATIQUE DES CELLULES
# ===============================================================================

message("=== ANNOTATION AUTOMATIQUE AVEC SINGLER ===")

# Charger l'atlas de référence
reference_dataset <- readRDS("/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/TOUS_AUTRES/trial1_spatial_analysis/lung_atlas_tabula.rds")

# Extraire les données d'expression
expression_matrix <- GetAssayData(ROI_combined, slot = "data", assay = "SCT")
ref_expr <- GetAssayData(reference_dataset, slot = "data", assay = "RNA")
ref_labels <- reference_dataset@meta.data$cell_type

# Conversion symboles -> Ensembl avec biomaRt
mart <- useEnsembl(biomart = "ensembl", dataset = "mmusculus_gene_ensembl", mirror = "useast")
gene_map <- getBM(
  attributes = c("mgi_symbol", "ensembl_gene_id"),
  filters = "mgi_symbol",
  values = rownames(expression_matrix),
  mart = mart
)
gene_map <- gene_map[!duplicated(gene_map$mgi_symbol), ]
rownames(gene_map) <- gene_map$mgi_symbol
gene_map <- gene_map[gene_map$ensembl_gene_id %in% rownames(ref_expr), ]

expression_matrix_ensembl <- expression_matrix[rownames(expression_matrix) %in% gene_map$mgi_symbol, ]
rownames(expression_matrix_ensembl) <- gene_map[rownames(expression_matrix_ensembl), "ensembl_gene_id"]

# Restreindre aux gènes communs
common_genes <- intersect(rownames(expression_matrix_ensembl), rownames(ref_expr))
cat("Nombre de gènes communs :", length(common_genes), "\n")
expression_matrix_filt <- expression_matrix_ensembl[common_genes, , drop = FALSE]
ref_expr_filt <- ref_expr[common_genes, , drop = FALSE]

# Aligner les labels
names(ref_labels) <- rownames(reference_dataset@meta.data)
ref_labels_filt <- ref_labels[intersect(colnames(ref_expr_filt), rownames(reference_dataset@meta.data))]

stopifnot(length(ref_labels_filt) == ncol(ref_expr_filt))
stopifnot(all(!is.na(ref_labels_filt)))

# Annotation SingleR
singler_results <- SingleR(
  test = expression_matrix_filt,
  ref = ref_expr_filt,
  labels = ref_labels_filt,
  de.method = "wilcox"
)

# Ajouter les annotations à l'objet Seurat
ROI_combined$singler_labels <- singler_results$labels
ROI_combined$singler_pruned_labels <- singler_results$pruned.labels
ROI_combined$singler_score <- apply(singler_results$scores, 1, max)

# Visualiser les résultats d'annotation
save_plot(
  {
    p1 <- DimPlot(ROI_combined, reduction = "umap.harmony", group.by = "singler_labels",
                  label = TRUE, repel = TRUE, label.size = 3, pt.size = 0.5) +
      ggtitle("Automatic annotation SingleR ") +
      theme_minimal() +
      theme(legend.position = "right", legend.text = element_text(size = 8))
    
    p2 <- DimPlot(ROI_combined, reduction = "umap.harmony", group.by = "seurat_clusters_res0.3",
                  label = TRUE, repel = TRUE, label.size = 3, pt.size = 0.5) +
      ggtitle("Clusters Seurat (Resolution 0.3)") +
      theme_minimal()
    
    p1 + p2
  },
  "singler_annotation_umap.pdf",
  width = 14, height = 10
)

# Sauvegarder les résultats d'annotation
write.csv(singler_results, file = file.path(output_dirs$csv, "singler_annotation_results.csv"),
          row.names = TRUE)
save_plot(
  DimPlot(ROI_combined, reduction = "umap.harmony", group.by = "singler_labels",
          label = TRUE, repel = TRUE, label.size = 3, pt.size = 0.5) +
    ggtitle("Optimized SingleR Cell Type Annotation") +
    theme_minimal(),
  "singler_labels_umap.pdf"
)


library(gridExtra)

# Plot principal UMAP sans labels
umap_plot <- DimPlot(
  ROI_combined,
  reduction = "umap.harmony",
  group.by = "singler_labels",
  label = FALSE,
  pt.size = 1
) + theme_minimal() + ggtitle("UMAP - SingleR Annotations") +
  theme(legend.position = "none")

# Tableau avec noms + couleurs des clusters
cluster_levels <- levels(factor(ROI_combined$singler_labels))
cluster_colors <- Seurat::DiscretePalette(length(cluster_levels), palette = "alphabet")

df_labels <- data.frame(
  cluster = cluster_levels,
  color = cluster_colors
)

label_list <- ggplot(df_labels, aes(x = 1, y = cluster, label = cluster, color = cluster)) +
  geom_text(size = 5) +
  scale_color_manual(values = setNames(cluster_colors, cluster_levels)) +
  theme_void() +
  theme(legend.position = "none") +
  coord_fixed()

# Afficher les deux avec labels en dessous
combined_plot <- grid.arrange(umap_plot, label_list, heights = c(9, 1))

# Sauvegardes ensuite le plot combiné
# Ici save_plot pourrait ne pas gérer grid.arrange donc utiliser pdf+dev.off directement:

pdf(file.path(output_dirs$plots, "umap_with_labels_below.pdf"), width = 14, height = 12)
print(combined_plot)
dev.off()


# Get current detailed labels
table(ROI_combined$singler_labels)

# Define a named vector or list to map detailed labels to broad groups
simplified_groups_mapping <- c(
  "alveolar macrophage" = "Macrophage",
  "lung macrophage" = "Macrophage",
  "CD4-positive, alpha-beta T cell" = "T cell",
  "CD8-positive, alpha-beta T cell" = "T cell",
  "mature NK T cell" = "T cell",
  "natural killer cell" = "NK cell",
  "neutrophil" = "Myeloid",
  "basophil" = "Myeloid",
  "classical monocyte" = "Myeloid",
  "non-classical monocyte" = "Myeloid",
  "intermediate monocyte" = "Myeloid",
  "dendritic cell" = "Myeloid",
  "myeloid dendritic cell" = "Myeloid",
  "plasma cell" = "B cell",
  "B cell" = "B cell",
  "regulatory T cell" = "T cell",
  "CD8-positive, alpha-beta T cell" = "T cell", # repeated just in case
  "pericyte" = "Stromal",
  "fibroblast of lung" = "Stromal",
  "pulmonary interstitial fibroblast" = "Stromal",
  "smooth muscle cell of the pulmonary artery" = "Smooth Muscle",
  "bronchial smooth muscle cell" = "Smooth Muscle",
  "club cell" = "Epithelial",
  "ciliated columnar cell of tracheobronchial tree" = "Epithelial",
  "pulmonary alveolar type 2 cell" = "Epithelial",
  "vein endothelial cell" = "Endothelial",
  "endothelial cell of lymphatic vessel" = "Endothelial",
  "lung neuroendocrine cell" = "Neuroendocrine"
)

# Map simplified groups; default to "Other" if label not found
ROI_combined$simplified_celltype <- ifelse(
  ROI_combined$singler_labels %in% names(simplified_groups_mapping),
  simplified_groups_mapping[ROI_combined$singler_labels],
  "Other"
)

# Convert to factor with desired order if necessary
ROI_combined$simplified_celltype <- factor(ROI_combined$simplified_celltype,
                                           levels = unique(simplified_groups_mapping))

# Quick table to confirm groups
table(ROI_combined$simplified_celltype)

# Plot using simplified groups with labels if desired
save_plot(
  DimPlot(
    ROI_combined,
    reduction = "umap.harmony",
    group.by = "simplified_celltype",
    label = TRUE,
    repel = TRUE,
    label.size = 3,
    pt.size = 1
  ) +
    ggtitle("UMAP with Simplified Cell Groups") +
    theme_minimal() +
    theme(legend.position = "bottom",
          legend.text = element_text(size = 10)) +
    guides(colour = guide_legend(nrow = 3, byrow = TRUE, override.aes = list(size = 5))),
  "umap_simplified_cell_groups.pdf",
  width = 14, height = 10
)

# ===============================================================================
# 18. ANNOTATION MANUELLE DES CLUSTERS
# ===============================================================================
message("=== ANNOTATION MANUELLE DES CLUSTERS ===")


# Annotation manuelle basée sur l'analyse des marqueurs
ROI_combined$manual_annotation <- dplyr::recode(as.character(ROI_combined$Xenium_snn_res.0.3),
                                                "0" = "Club cells",
                                                "1" = " Myofibroblasts",
                                                "2" = "Epithelial Cells",
                                                "3" = "Smooth Muscle Cells",
                                                "4" = "Endothelial Cells",
                                                "5" = "Lymphatic Endothelial Cells",
                                                "6" = "Neuroendocrine Cells",
                                                "7" ="Immune Cells"
)

# UMAP avec annotations manuelles
save_plot(
  DimPlot(ROI_combined, 
          reduction = "umap.harmony", 
          group.by = "manual_annotation",
          label = TRUE, 
          repel = TRUE, 
          pt.size = 0.5,
          label.size = 5) + 
    ggtitle("UMAP with manual cluster annotations") +
    theme_minimal() +
    theme(legend.position = "right",
          legend.text = element_text(size = 10),
          plot.title = element_text(face = "bold", size = 16)),
  "umap_manual_annotation_larger_labels.pdf",
  width = 14, height = 10
)

# Créer des labels combinés numéro-nom pour la légende
ROI_combined$cluster_num <- as.numeric(as.character(ROI_combined$Xenium_snn_res.0.3))
ROI_combined$cluster_label <- paste0(ROI_combined$cluster_num, " - ", ROI_combined$manual_annotation)

# Ordonner les labels
labels_df <- unique(data.frame(
  cluster_num = ROI_combined$cluster_num,
  cluster_label = ROI_combined$cluster_label,
  stringsAsFactors = FALSE
))
labels_df <- labels_df[order(labels_df$cluster_num), ]
labels_ordered <- labels_df$cluster_label
ROI_combined$cluster_label <- factor(ROI_combined$cluster_label, levels = labels_ordered)

save_plot(
  DimPlot(ROI_combined,
          reduction = "umap.harmony",
          group.by = "cluster_label",
          label = TRUE,
          repel = TRUE,
          pt.size = 0.5,
          label.size = 5) +
    ggtitle("UMAP with manual cluster annotations") +
    theme_minimal() +
    theme(legend.position = "right",
          legend.text = element_text(size = 10),
          plot.title = element_text(face = "bold", size = 16)),
  "umap_clusters_numbers_names_ordered.pdf",
  width = 14, height = 10
)

# ===============================================================================
# 19. ANALYSE DE DISTRIBUTION DES CLUSTERS
# ===============================================================================

message("=== ANALYSE DE DISTRIBUTION DES CLUSTERS ===")

# Calculer les proportions par cluster et groupe
cd_table <- table(ROI_combined$Xenium_snn_res.0.3, ROI_combined$group)
cluster_condition_prop <- prop.table(cd_table, margin = 2) * 100
cluster_prop_df <- as.data.frame(cluster_condition_prop)
colnames(cluster_prop_df) <- c("Cluster", "Group", "Proportion")

# Créer un mapping cluster -> annotation
cluster_labels <- ROI_combined@meta.data %>%
  dplyr::select(Cluster = Xenium_snn_res.0.3, manual_annotation) %>%
  distinct() %>%
  arrange(as.numeric(as.character(Cluster)))

# Fusionner les labels
cluster_prop_df <- left_join(cluster_prop_df, cluster_labels, by = "Cluster")
cluster_prop_df$ClusterLabel <- paste0(cluster_prop_df$Cluster, " - ", cluster_prop_df$manual_annotation)

# Graphique en barres de distribution
save_plot(
  ggplot(cluster_prop_df, aes(x = ClusterLabel, y = Proportion, fill = Group)) +
    geom_bar(stat = "identity", position = "dodge") +
    scale_fill_viridis_d() +
    labs(title = "Cluster distribution by group",
         x = "Cluster ", y = "Proportion (%)") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right"),
  "cluster_distribution_by_group.pdf",
  width = 12, height = 8
)

# Pie charts par condition
pie_data <- as.data.frame(table(ROI_combined$Xenium_snn_res.0.3, ROI_combined$group))
colnames(pie_data) <- c("Cluster", "Group", "Count")
pie_data <- pie_data %>%
  group_by(Group) %>%
  mutate(Proportion = Count / sum(Count) * 100)

pie_list <- lapply(unique(pie_data$Group), function(g) {
  ggplot(pie_data %>% filter(Group == g), aes(x = "", y = Proportion, fill = Cluster)) +
    geom_col(width = 1, color = "white") +
    coord_polar(theta = "y") +
    scale_fill_viridis_d() +
    labs(title = paste("Cluster distribution -", g), y = "Proportion (%)", x = NULL) +
    theme_void() +
    theme(legend.position = "right")
})

save_plot(
  wrap_plots(pie_list, nrow = 1),
  "pie_charts_clusters_by_condition.pdf",
  width = 16, height = 6
)

# ===============================================================================
# 20. TESTS STATISTIQUES SUR LES CLUSTERS
# ===============================================================================

message("=== TESTS STATISTIQUES ===")

# Analyse statistique de la distribution des clusters
meta_df <- ROI_combined@meta.data %>%
  dplyr::select(cluster = manual_annotation, group)

table_counts <- table(meta_df$group, meta_df$cluster)
print("Table de contingence :")
print(table_counts)

# Test du Chi-2
chisq_res <- chisq.test(table_counts)
print("Résultats du test du Chi-2 :")
print(chisq_res)

# Test de Fisher si nécessaire
if(any(chisq_res$expected < 5)){
  fisher_res <- fisher.test(table_counts)
  print("Résultats du test de Fisher :")
  print(fisher_res)
}

# Tests par cluster individuel
for(cluster_annot in unique(meta_df$cluster)) {
  tbl <- table(meta_df$group, meta_df$cluster == cluster_annot)
  if (any(tbl < 5)) {
    fisher_res <- fisher.test(tbl)
    cat(paste("Test de Fisher pour le cluster", cluster_annot, "\n"))
    print(fisher_res)
  } else {
    chisq_res <- chisq.test(tbl)
    cat(paste("Test du Chi-2 pour le cluster", cluster_annot, "\n"))
    print(chisq_res)
  }
}

# Graphique en barres des proportions
prop_table <- prop.table(table(meta_df$group, meta_df$cluster), margin = 1) * 100

save_plot(
  {barplot(t(prop_table), beside = TRUE, legend = colnames(prop_table),
           col = viridis::viridis(ncol(prop_table)), ylab = "Proportion (%)")},
  "barplot_proportions_clusters.pdf",
  width = 10, height = 8
)

# ===============================================================================
# 21. SOUS-CLUSTERISATION DES CELLULES MUSCULAIRES LISSES
# ===============================================================================

message("=== SOUS-CLUSTERISATION DES CELLULES MUSCULAIRES LISSES ===")

# Sélectionner le cluster 1 (Smooth Muscle Cells)
Idents(ROI_combined) <- "Xenium_snn_res.0.3"
# Sélection des cellules de muscle lisse
smooth_muscle_cells <- subset(ROI_combined, idents = "3")

# Re-run SCTransform from scratch on the subsetted object.
# This creates a new, single SCT model tailored for these cells, which is the best practice for sub-clustering.
# We also specify "Xenium" as the assay to ensure it uses the correct data.
smooth_muscle_cells <- SCTransform(smooth_muscle_cells, assay = "Xenium", verbose = FALSE)

# Now, run the rest of the standard pipeline on this new object.
# We can skip PrepSCTFindMarkers as we have a new, single SCT model.
smooth_muscle_cells <- RunPCA(smooth_muscle_cells, npcs = 30, verbose = FALSE)

# Generate the ElbowPlot object
elbow_plot <- ElbowPlot(smooth_muscle_cells, ndims = 30)

# Use your save_plot function to save it as a PDF
save_plot(elbow_plot, "elbow_plot_smooth_muscle_cells.pdf")


smooth_muscle_cells <- FindNeighbors(smooth_muscle_cells, dims = 1:30)
smooth_muscle_cells <- FindClusters(smooth_muscle_cells, resolution = 0.3)
smooth_muscle_cells <- RunUMAP(smooth_muscle_cells, dims = 1:30, verbose = FALSE)

# Set Idents for marker detection correctly
Idents(smooth_muscle_cells) <- smooth_muscle_cells@meta.data$seurat_clusters

# Run FindAllMarkers specifying the new SCT assay
markers_diff_smc <- FindAllMarkers(smooth_muscle_cells, only.pos = TRUE, min.pct = 0.25,
                                   logfc.threshold = 0.25, assay = "SCT")

write.csv(markers_diff_smc, file = file.path(output_dirs$csv, "0.3smooth_muscle_cells_subcluster_diff_markers.csv"), row.names = FALSE)

# Top marqueurs par sous-cluster
top_markers_smc <- markers_diff_smc %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC)

save_plot(
  DotPlot(smooth_muscle_cells, features = unique(top_markers_smc$gene)) +
    ggtitle("Top marqueurs différentiels par sous-cluster\n(des Smooth Muscle Cells)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    coord_flip(),
  "0.3dotplot_diff_smc_markers_subclusters.pdf",
  width = 10, height = 8
)

# Annotation manuelle des sous-clusters
smooth_muscle_cells$subcluster_annotation <- dplyr::recode(as.character(Idents(smooth_muscle_cells)),
                                                           "0" = "Contractile SMCs",
                                                           "1" = "Secretory SMCs",
                                                           "2" = "Immune_activated SMCs")

save_plot(
  DimPlot(smooth_muscle_cells, reduction = "umap", group.by = "subcluster_annotation", 
          label = TRUE, pt.size = 1.2) +
    ggtitle("UMAP - Annotation of subcluster of Smooth Muscle Cells") +
    scale_color_viridis(discrete = TRUE, option = "plasma") +
    theme_minimal() +
    theme(legend.position = "right", plot.title = element_text(face = "bold", size = 16)),
  "0.3umap_smooth_muscle_subclusters_annotated.pdf",
  width = 10, height = 8
)

# Export des données par sous-cluster/condition
smooth_muscle_cells$smc_subcluster_num_condition <- paste(smooth_muscle_cells$seurat_clusters, 
                                                          smooth_muscle_cells$group, sep = "_")
Idents(smooth_muscle_cells) <- "smc_subcluster_num_condition"
avg_expression_smc_subclusters_num <- AverageExpression(smooth_muscle_cells, assays = "Xenium", slot = "data")
write.csv(avg_expression_smc_subclusters_num$Xenium, 
          file = file.path(output_dirs$csv, "0.3avg_gene_expression_by_SMC_numeric_subcluster_condition.csv"), 
          row.names = TRUE)
write.csv(as.data.frame(table(smooth_muscle_cells$smc_subcluster_num_condition)),
          file = file.path(output_dirs$csv, "0.3ncount_by_smc_subcluster_condition.csv"), 
          row.names = FALSE)

# Feature et Violin plots pour le cluster 3
cluster1_obj <- subset(ROI_combined, idents = "3")

save_plot(
  FeaturePlot(cluster1_obj, features = smc_genes,
              reduction = "umap.harmony", ncol = 3,
              order = TRUE, min.cutoff = "q10", max.cutoff = "q90") +
    ggtitle("Feature Plot - Cluster 0"),
  "featureplot_cluster3.pdf",
  width = 12, height = 8
)

save_plot(
  VlnPlot(cluster1_obj, features = smc_genes, group.by = "group", pt.size = 0.1, ncol = 3) +
    ggtitle("Violin Plot - Cluster 3 SMC"),
  "vlnplot_cluster3.pdf",
  width = 12, height = 8
)

# ===============================================================================
# 22. ANALYSE STATISTIQUE DES SOUS-POPULATIONS SMC
# ===============================================================================

message("=== ANALYSE STATISTIQUE DES SOUS-POPULATIONS SMC ===")

# Nettoyer les annotations des sous-clusters
smooth_muscle_cells$subcluster_id <- sapply(strsplit(as.character(smooth_muscle_cells$subcluster_annotation), "_"), `[`, 1)
smooth_muscle_cells$subcluster_annotation_clean <- dplyr::recode(
  smooth_muscle_cells$subcluster_id,
  "0" = "Contractile SMCs",
  "1" = "Secretory SMCs",
  "2" = "Immune_activated SMCs"
)

# Table de contingence des sous-populations SMC
table_counts_smc <- table(smooth_muscle_cells$group, smooth_muscle_cells$subcluster_annotation_clean)
print("Distribution of SMC subpopulations :")
print(table_counts_smc)

# Tests statistiques
chisq_res_smc <- chisq.test(table_counts_smc)
print("Test du Chi-2 pour les sous-populations SMC :")
print(chisq_res_smc)


# ===============================================================================
# 23. Proportions
# ===============================================================================

# Test de Fisher si les effectifs sont trop petits
if(any(chisq_res_smc$expected < 5)){
  fisher_res_smc <- fisher.test(table_counts_smc)
  print("Test de Fisher pour les sous-populations SMC :")
  print(fisher_res_smc)
}

# Proportions par groupe
prop_table_smc <- prop.table(table_counts_smc, margin = 1) * 100
print("Proportions des sous-populations SMC par groupe (%) :")
print(prop_table_smc)
print(round(prop_table_smc, 2))

# Graphique des proportions SMC
save_plot(
  {
    barplot(prop_table_smc, beside = TRUE, 
            col = c("steelblue", "darkred", "forestgreen"),
            legend = rownames(prop_table_smc),
            main = "Proportions of SMC subpopulations by group",
            ylab = "Proportion (%)",
            xlab = "subpopulations of SMC")
  },
  "smc_subpopulations_proportions.pdf",
  width = 15 , height = 8
)



# ===============================================================================
# 24. ANALYSE des Myofibroblasts 
# ===============================================================================


# 1. Sélectionner le cluster 1 (Myofibroblasts) dans l'objet global
Idents(ROI_combined) <- "Xenium_snn_res.0.2"
myofibroblasts_cells <- subset(ROI_combined, idents = "1")

# 2. Re-normalisation spécifique au sous-ensemble
myofibroblasts_cells <- SCTransform(myofibroblasts_cells, assay = "Xenium", verbose = FALSE)

# 3. Réduction de dimensions et clustering interne
myofibroblasts_cells <- RunPCA(myofibroblasts_cells, npcs = 30, verbose = FALSE)
myofibroblasts_cells <- FindNeighbors(myofibroblasts_cells, dims = 1:30)


# Generate the ElbowPlot object
elbow_plot <- ElbowPlot(myofibroblasts_cells, ndims = 30)

# Use your save_plot function to save it as a PDF
save_plot(elbow_plot, "elbow_plot_myofibroblasts.pdf")

myofibroblasts_cells <- FindNeighbors(myofibroblasts_cells, dims = 1:30)
myofibroblasts_cells <- FindClusters(myofibroblasts_cells, resolution = 0.2)
myofibroblasts_cells <- RunUMAP(myofibroblasts_cells, dims = 1:30, verbose = FALSE)

# 4. Détection de marqueurs différentiels entre sous-clusters
Idents(myofibroblasts_cells) <- myofibroblasts_cells$seurat_clusters
markers_diff_myo <- FindAllMarkers(myofibroblasts_cells, only.pos = TRUE,
                                   min.pct = 0.25, logfc.threshold = 0.25, assay = "SCT")

write.csv(markers_diff_myo,
          file = file.path(output_dirs$csv, "0.2myofibroblasts_subcluster_diff_markers.csv"),
          row.names = FALSE)

# 5. Top marqueurs par sous-cluster
top_markers_myo <- markers_diff_myo %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC)

save_plot(
  DotPlot(myofibroblasts_cells, features = unique(top_markers_myo$gene)) +
    ggtitle("Top marqueurs différentiels par sous-cluster\n(Myofibroblasts)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    coord_flip(),
  "0.2dotplot_diff_myofibroblasts_markers_subclusters.pdf",
  width = 10, height = 8
)

# 6. Annotation manuelle des sous-clusters (à adapter selon tes résultats)
myofibroblasts_cells$subcluster_annotation <- dplyr::recode(as.character(Idents(myofibroblasts_cells)),
                                                            "0" = "Secretory myofibroblasts",
                                                            "1" = "Inflammatory myofibroblasts",
                                                            "2" = "Contractile Myofibroblasts",
                                                            "3" = "Epithelial-Like Myofibroblasts",
)

save_plot(
  DimPlot(myofibroblasts_cells, reduction = "umap",
          group.by = "subcluster_annotation", label = TRUE, pt.size = 1.2) +
    ggtitle("UMAP - Annotation of Myofibroblasts subclusters") +
    scale_color_viridis(discrete = TRUE, option = "plasma") +
    theme_minimal() +
    theme(legend.position = "right", plot.title = element_text(face = "bold", size = 16)),
  "0.2umap_myofibroblasts_subclusters_annotated.pdf",
  width = 10, height = 8
)

# 7. Export données par sous-cluster/condition
myofibroblasts_cells$myo_subcluster_num_condition <- paste(myofibroblasts_cells$seurat_clusters,
                                                           myofibroblasts_cells$group, sep = "_")
Idents(myofibroblasts_cells) <- "myo_subcluster_num_condition"
avg_expression_myo_subclusters_num <- AverageExpression(myofibroblasts_cells, assays = "Xenium", slot = "data")
write.csv(avg_expression_myo_subclusters_num$Xenium,
          file = file.path(output_dirs$csv, "0.2avg_gene_expression_by_Myofibroblasts_numeric_subcluster_condition.csv"),
          row.names = TRUE)
write.csv(as.data.frame(table(myofibroblasts_cells$myo_subcluster_num_condition)),
          file = file.path(output_dirs$csv, "0.2ncount_by_myofibroblasts_subcluster_condition.csv"),
          row.names = FALSE)



# 9. Analyse statistique de la distribution des sous-populations
myofibroblasts_cells$subcluster_id <- sapply(strsplit(as.character(myofibroblasts_cells$subcluster_annotation), "_"), `[`, 1)
myofibroblasts_cells$subcluster_annotation_clean <- dplyr::recode(
  myofibroblasts_cells$subcluster_id,
  "0" = "Secretory myofibroblasts",
  "1" = "Inflammatory myofibroblasts",
  "2" = "Contractile Myofibroblasts",
  "3" = "Epithelial-Like Myofibroblasts",
)

table_counts_myo <- table(myofibroblasts_cells$group, myofibroblasts_cells$subcluster_annotation_clean)
print("Distribution of Myofibroblast subpopulations :")
print(table_counts_myo)

chisq_res_myo <- chisq.test(table_counts_myo)
print("Test du Chi-2 pour les sous-populations Myofibroblasts :")
print(chisq_res_myo)


# =======================================================================
# 25. Analyse statistique des sous-populations Myofibroblastes
# =======================================================================

# Test de Fisher si effectif attendu < 5
if(any(chisq_res_myo$expected < 5)){
  fisher_res_myo <- fisher.test(table_counts_myo)
  print("Test de Fisher pour les sous-populations Myofibroblasts :")
  print(fisher_res_myo)
}

# Proportions par groupe
prop_table_myo <- prop.table(table_counts_myo, margin = 1) * 100
print("Proportions des sous-populations Myofibroblasts par groupe (%) :")
print(prop_table_myo)
print(round(prop_table_myo, 2))

# Graphique des proportions Myofibroblasts
save_plot(
  {
    barplot(prop_table_myo, beside = TRUE, 
            col = c("steelblue", "darkred", "forestgreen"),
            legend = rownames(prop_table_myo),
            main = "Proportions of Myofibroblast subpopulations by group",
            ylab = "Proportion (%)",
            xlab = "Subpopulations of Myofibroblasts")
  },
  "myofibroblasts_subpopulations_proportions.pdf",
  width = 15, height = 8
)

# Remove the "Epithelial-Like Myofibroblasts" cluster from annotation
keep_clusters <- c("Contractile Myofibroblasts","Secretory myofibroblasts", "Inflammatory myofibroblasts" )

# Subset the table to keep only specified clusters
table_counts_myo_filtered <- table(myofibroblasts_cells$group, myofibroblasts_cells$subcluster_annotation_clean)
table_counts_myo_filtered <- table_counts_myo_filtered[, keep_clusters]

# Print filtered distribution
print("Distribution of Myofibroblast subpopulations (excluding Epithelial-Like):")
print(table_counts_myo_filtered)

# Chi-squared or Fisher test on filtered data as needed
chisq_res_myo <- chisq.test(table_counts_myo_filtered)
print("Chi-squared test result (filtered):")
print(chisq_res_myo)
if(any(chisq_res_myo$expected < 5)) {
  fisher_res_myo <- fisher.test(table_counts_myo_filtered)
  print("Fisher's exact test result (filtered):")
  print(fisher_res_myo)
}

# Calculate proportions (%)
prop_table_myo_filtered <- prop.table(table_counts_myo_filtered, margin = 1) * 100
print("Proportions of Myofibroblast subpopulations (filtered) by group (%):")
print(round(prop_table_myo_filtered, 2))

# Plotting with extended Y-axis
max_y <- max(prop_table_myo_filtered) + 10  # Add some padding above max for better visualization

save_plot({
  par(mar = c(5, 7, 4, 2) + 0.1)
  
  barplot(prop_table_myo_filtered,
          beside = TRUE,
          col = c("steelblue", "darkred", "forestgreen"),
          legend.text = rownames(prop_table_myo_filtered),
          args.legend = list(x = "topright", bty = "n", cex = 2, text.font = 2),
          main = "Proportions of Myofibroblast Subtypes by Condition",
          ylab = "Proportion (%)",
          xlab = "Subpopulations of Myofibroblasts",
          ylim = c(0, 100),
          cex.names = 1.8,
          cex.axis = 1.6,
          cex.lab = 1.5,
          cex.main = 2.2,
          font.lab = 2,
          font.axis = 2,
          font.main = 2,
          las = 1)
  
}, "myofibroblasts_subpopulations_proportions_no_epithelial.pdf", width = 15, height = 8)



# ===============================================================================
# 26. ANALYSE COMPARATIVE DÉTAILLÉE ASTHME VS CONTRÔLE
# ===============================================================================

message("=== ANALYSE COMPARATIVE DÉTAILLÉE ASTHME VS CONTRÔLE ===")

# Analyse différentielle par cluster
Idents(ROI_combined) <- "Xenium_snn_res.0.3"
cluster_comparisons <- list()

for(cluster_id in unique(ROI_combined$Xenium_snn_res.0.3)) {
  cluster_cells <- subset(ROI_combined, idents = cluster_id)
  
  if(length(unique(cluster_cells$group)) >= 2) {
    Idents(cluster_cells) <- "group"
    
    # Comparaison Asthma vs CTL dans ce cluster
    if("Asthma" %in% unique(cluster_cells$group) && "CTL" %in% unique(cluster_cells$group)) {
      markers <- FindMarkers(cluster_cells, 
                             ident.1 = "Asthma", 
                             ident.2 = "CTL",
                             logfc.threshold = 0.1,
                             min.pct = 0.1)
      
      markers$cluster <- cluster_id
      markers$gene <- rownames(markers)
      cluster_comparisons[[paste0("cluster_", cluster_id)]] <- markers
    }
  }
}

# Sauvegarder les comparaisons par cluster
if(length(cluster_comparisons) > 0) {
  all_cluster_comparisons <- do.call(rbind, cluster_comparisons)
  write.csv(all_cluster_comparisons, 
            file = file.path(output_dirs$csv, "asthma_vs_ctl_by_cluster.csv"))
  
  # Top gènes dérégulés par cluster
  top_genes_by_cluster <- all_cluster_comparisons %>%
    group_by(cluster) %>%
    filter(p_val_adj < 0.05) %>%
    arrange(desc(abs(avg_log2FC))) %>%
    slice_head(n = 5)
  
  write.csv(top_genes_by_cluster, 
            file = file.path(output_dirs$csv, "top_degs_by_cluster.csv"))
}

# ===============================================================================
# 27. EXPORT DES DONNÉES FINALES
# ===============================================================================

message("=== EXPORT DES DONNÉES FINALES ===")

# Sauvegarder l'objet Seurat final
saveRDS(ROI_combined, file = file.path(output_dirs$rds, "ROI_combined_final_analysis.rds"))

# Sauvegarder l'objet SMC sous-clusterisé
saveRDS(smooth_muscle_cells, file = file.path(output_dirs$rds, "smooth_muscle_cells_subclustered.rds"))

# Export des métadonnées complètes
write.csv(ROI_combined@meta.data, 
          file = file.path(output_dirs$csv, "final_metadata_all_cells.csv"))

# Export des coordonnées spatiales avec annotations
spatial_coords_annotated <- spatial_coords_final
spatial_coords_annotated$singler_labels <- ROI_combined$singler_labels[rownames(spatial_coords_annotated)]
write.csv(spatial_coords_annotated, 
          file = file.path(output_dirs$csv, "spatial_coordinates_with_annotations.csv"))

# Export de l'expression moyenne par cluster et condition
Idents(ROI_combined) <- "Xenium_snn_res.0.3"
ROI_combined$cluster_group <- paste(ROI_combined$Xenium_snn_res.0.3, 
                                    ROI_combined$group, sep = "_")
Idents(ROI_combined) <- "cluster_group"

avg_expression_cluster_group <- AverageExpression(ROI_combined, assays = "Xenium")
write.csv(avg_expression_cluster_group$Xenium, 
          file = file.path(output_dirs$csv, "average_expression_by_cluster_group.csv"))

# Comptes de cellules par cluster et groupe
cluster_group_counts <- as.data.frame(table(ROI_combined$cluster_group))
colnames(cluster_group_counts) <- c("cluster_group", "cell_count")
write.csv(cluster_group_counts, 
          file = file.path(output_dirs$csv, "cell_counts_by_cluster_group.csv"), 
          row.names = FALSE)

# ===============================================================================
# 29. EXPORT DES DONNEES XENUM
# ===============================================================================

# DataFrame contenant pour chaque cellule : son ID, le cluster, l’annotation manuelle et la condition
library(dplyr)
library(tibble)
library(stringr)

# Extraire les annotations principales - uniquement cell_id (sans préfixe) et manual_annotation
annotations_main_minimal <- ROI_combined@meta.data %>%
  tibble::rownames_to_column(var = "cell_id_full") %>%      
  dplyr::select(cell_id_full, manual_annotation) %>%       
  
  # retirer les préfixes (ex: "CTL_", "Asthma_", "As_M1_") dans cell_id
  mutate(cell_id = stringr::str_remove(cell_id_full, "^(CTL_|Asthma_|As_M1_)")) %>%
  dplyr::select(cell_id, manual_annotation)                

# Export en CSV
write.csv(annotations_main_minimal,
          file = file.path(output_dirs$csv, "Xenium_all_cells_manual_annotation.csv"),
          row.names = FALSE)

message("Export minimal (cell_id + manual_annotation) réalisé avec succès.")

# --- Export minimal pour les sous-clusters Smooth Muscle Cells (SMC) ---

annotations_smc_minimal <- smooth_muscle_cells@meta.data %>%
  tibble::rownames_to_column(var = "cell_id_full") %>%
  dplyr::select(cell_id_full, subcluster_annotation_clean) %>%  
  mutate(cell_id = stringr::str_remove(cell_id_full, "^(CTL_|Asthma_|As_M1_)")) %>%
  dplyr::select(cell_id, subcluster_annotation_clean) %>%
  dplyr::rename(manual_annotation = subcluster_annotation_clean)  

write.csv(annotations_smc_minimal,
          file = file.path(output_dirs$csv, "Xenium_smc_manual_annotation.csv"),
          row.names = FALSE)

message("Export minimal SMC (cell_id + subcluster_annotation_clean) réalisé.")


# ===============================================================================
# 30. HEATMAP
# ===============================================================================
smc_cells <- smooth_muscle_cells

# Check genes in SCT assay (or your preferred assay)
xenium_genes <- rownames(GetAssayData(smc_cells, assay = "SCT", slot = "data"))
genes_present_correct_case <- smc_marker_genes_proper_case[smc_marker_genes_proper_case %in% xenium_genes]

print(genes_present_correct_case)

# 3. Créer un facteur basé uniquement sur la condition, pas sur les sous-clusters
#    Ici on veut comparer les conditions ("group") sur ces cellules SMC
smc_cells$condition_factor <- factor(smc_cells$group, levels = c("CTL", "Asthma", "Asthma_M1"))

avg_exp_smc <- AverageExpression(
  smc_cells,
  features = genes_present_correct_case,
  assays = "SCT",
  slot = "data",
  group.by = "condition_factor"
)

# Extract matrix from list output
mat <- avg_exp_smc$SCT

# Convert sparse matrix to dense matrix if necessary
mat_dense <- as.matrix(mat)

# Scale rows (genes) - transpose-scaling-transpose
mat_scaled <- t(scale(t(mat_dense)))

# Generate heatmap
pheatmap(
  mat_scaled,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 10,
  fontsize_col = 10,
  main = "Average SMC gene expression per condition",
  angle_col = 45
)


library(pheatmap)

# Supposons que mat_scaled est ta matrice normalisée prête à visualiser

# Utilisation de ta fonction save_plot, avec un plot "imprimable" :
save_plot(
  print(
    pheatmap(
      mat_scaled,
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      fontsize_row = 10,
      fontsize_col = 10,
      main = "Average SMC gene expression per condition",
      angle_col = 45
    )
  ),
  filename = "heatmap_smc_cluster1_by_condition.pdf",
  output_dir = output_dirs$plots,
  width = 10,
  height = 8
)
# ===============================================================================
# 31. RÉSUMÉ FINAL ET RAPPORT
# ===============================================================================

message("=== GÉNÉRATION DU RÉSUMÉ FINAL ===")

# Créer un résumé de l'analyse
summary_report <- paste0(
  "=== RÉSUMÉ DE L'ANALYSE XENIUM - ÉTUDE ASTHME ===\n\n",
  "Nombre total de cellules analysées: ", ncol(ROI_combined), "\n",
  "Nombre de gènes détectés: ", nrow(ROI_combined), "\n",
  "Conditions analysées: ", paste(unique(ROI_combined$group), collapse = ", "), "\n",
  "Nombre de clusters identifiés: ", length(unique(ROI_combined$Xenium_snn_res.0.3)), "\n",
  "Résolution de clustering utilisée: 0.3\n",
  "Correction de batch: Harmony\n",
  "Nombre optimal de PCs: ", optimal_pcs, "\n\n",
  
  "=== DISTRIBUTION DES CELLULES PAR CONDITION ===\n",
  paste(capture.output(print(table(ROI_combined$group))), collapse = "\n"), "\n\n",
  
  "=== DISTRIBUTION DES CLUSTERS ===\n",
  paste(capture.output(print(table(ROI_combined$Xenium_snn_res.0.3))), collapse = "\n"), "\n\n",
  
  "=== ANNOTATIONS DES CLUSTERS ===\n",
  paste(capture.output(print(unique(data.frame(
    Cluster = ROI_combined$Xenium_snn_res.0.3,
    Annotation = ROI_combined$manual_annotation
  )))), collapse = "\n"), "\n\n",
  
  "=== FICHIERS GÉNÉRÉS ===\n",
  "- Graphiques QC et visualisations: ", output_dirs$plots, "\n",
  "- Fichiers CSV (métadonnées, marqueurs, etc.): ", output_dirs$csv, "\n",
  "- Objets Seurat (RDS): ", output_dirs$rds, "\n\n",
  
  "=== ANALYSES PRINCIPALES RÉALISÉES ===\n",
  "1. Contrôle qualité et filtrage des données\n",
  "2. Normalisation et identification des gènes variables\n",
  "3. Réduction de dimensionnalité (PCA, UMAP)\n",
  "4. Correction de batch avec Harmony\n",
  "5. Clustering et annotation des types cellulaires\n",
  "6. Analyse d'expression différentielle\n",
  "7. Sous-clusterisation des cellules musculaires lisses\n",
  "8. Analyse spatiale et de proximité\n",
  "9. Analyse des voies de signalisation\n",
  "10. Comparaisons statistiques entre conditions\n\n",
  
  "Analyse terminée le: ", Sys.time(), "\n"
)

# Sauvegarder le rapport
writeLines(summary_report, file.path(output_base_dir, "ANALYSIS_SUMMARY_REPORT.txt"))

# Afficher le résumé
cat(summary_report)


# ===============================================================================
# ANALYSES AVANCÉES : DESeq2,
# ===============================================================================

# ===============================================================================
# 32. PRÉPARATION DES DONNÉES POUR DESeq2
# ===============================================================================


library(Matrix)
library(DESeq2)

# Extraire la matrice de comptes bruts
counts_matrix <- GetAssayData(ROI_combined, slot = "counts", assay = "Xenium")

# Extraire le facteur de groupe (conditions)
groups <- ROI_combined$group

# Nombre de pools (pseudo-réplicats) par condition
n_pools <- 3

pseudo_bulk_counts_list <- list()
pseudo_bulk_coldata <- data.frame(condition = character(), row.names = character())

for(cond in levels(groups)) {
  # Récupérer les cellules appartenant à la condition
  cells_cond <- colnames(counts_matrix)[groups == cond]
  n_cells <- length(cells_cond)
  
  # Diviser aléatoirement en n_pools pools
  pools <- cut(seq_len(n_cells), breaks = n_pools, labels = FALSE)
  
  for(i in 1:n_pools) {
    pool_cells <- cells_cond[pools == i]
    pooled_counts <- rowSums(counts_matrix[, pool_cells, drop = FALSE])
    
    # Ajouter dans la liste avec un nom unique
    pool_name <- paste0(cond, "_pool", i)
    pseudo_bulk_counts_list[[pool_name]] <- pooled_counts
    
    # Préparer le colData avec le nom et condition
    pseudo_bulk_coldata[pool_name, "condition"] <- cond
  }
}

# Combiner les pools en matrice pseudo-bulk
pseudo_bulk_counts <- do.call(cbind, pseudo_bulk_counts_list)

# Assurer que 'condition' est facteur avec bons niveaux
pseudo_bulk_coldata$condition <- factor(pseudo_bulk_coldata$condition, levels = levels(groups))

# Créer l'objet DESeqDataSet
dds <- DESeqDataSetFromMatrix(
  countData = pseudo_bulk_counts,
  colData = pseudo_bulk_coldata,
  design = ~ condition
)

# Filtrer les gènes faiblement exprimés (min 10 comptages en tout)
dds <- dds[rowSums(counts(dds)) >= 10, ]

# Lancer DESeq2
dds <- DESeq(dds)

message("DESeq2 pseudo-bulk analysé avec succès")


# Extract results for condition comparison, e.g. "Asthma" vs "CTL"
res <- results(dds, contrast = c("condition", "Asthma", "CTL"))

# Convert to data frame and add gene symbols (rownames)
res_df <- as.data.frame(res)
res_df$gene_symbol <- rownames(res_df)

# Filter for significant genes (e.g., adjusted p-value < 0.05)
res_sig <- subset(res_df, padj < 0.05)

# Save results CSV files
write.csv(res_df, file = "deseq2_pseudobulk_results.csv")
write.csv(res_sig, file = "deseq2_pseudobulk_significant_genes.csv")

# Plot MA plot and save
save_plot(
  plotMA(res, main = "MA Plot - DESeq2 Asthma vs CTL", ylim = c(-3, 3)),
  filename = "deseq2_ma_plot_asthma_vs_ctl.pdf"
)


volcano_plot <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(alpha = 0.5, aes(color = padj < 0.05 & abs(log2FoldChange) > 0.5)) +
  scale_color_manual(values = c("FALSE" = "grey", "TRUE" = "red")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  theme_minimal() +
  labs(title = "Volcano Plot - DESeq2 Asthma vs CTL", x = "log2 Fold Change", y = "-log10 (padj)", color = "Significatif") +
  geom_text_repel(
    data = subset(res_df, padj < 0.05 & abs(log2FoldChange) > 1),
    aes(label = gene_symbol),
    size = 3, max.overlaps = Inf
  )

# Sauvegarde avec save_plot
save_plot(volcano_plot, "deseq2_volcano_plot_asthma_vs_ctl.pdf")

# ===============================================================================
# 33. ANALYSE DESeq2 PAR CLUSTER
# ===============================================================================

message("=== ANALYSE DESeq2 PAR CLUSTER ===")

# Fonction pour DESeq2 par cluster
run_deseq2_by_cluster <- function(seurat_obj, cluster_id) {
  
  # Sous-ensemble pour le cluster
  cluster_obj <- subset(seurat_obj, idents = cluster_id)
  
  # Vérifier s'il y a assez de cellules dans chaque condition
  condition_counts <- table(cluster_obj$group)
  if(any(condition_counts < 5)) {
    message(paste("Cluster", cluster_id, "- Pas assez de cellules dans une condition"))
    return(NULL)
  }
  
  # Préparer les données
  tryCatch({
    deseq_data <- prepare_deseq2_data(cluster_obj)
    
    if(ncol(deseq_data$counts) < 10) {
      message(paste("Cluster", cluster_id, "- Pas assez de cellules au total"))
      return(NULL)
    }
    
    # Créer l'objet DESeq2
    dds <- DESeqDataSetFromMatrix(
      countData = deseq_data$counts,
      colData = deseq_data$coldata,
      design = ~ condition
    )
    
    # Filtrer et analyser
    dds <- dds[rowSums(counts(dds)) >= 5, ]
    dds <- DESeq(dds, quiet = TRUE)
    
    # Résultats
    res <- results(dds, contrast = c("condition", "Asthma", "CTL"))
    res_df <- as.data.frame(res)
    res_df$gene_symbol <- rownames(res_df)
    res_df$cluster <- cluster_id
    
    return(res_df)
    
  }, error = function(e) {
    message(paste("Erreur pour le cluster", cluster_id, ":", e$message))
    return(NULL)
  })
}

# Analyser chaque cluster
Idents(ROI_combined) <- "Xenium_snn_res.0.3"
cluster_deseq2_results <- list()

for(cluster_id in unique(ROI_combined$Xenium_snn_res.0.3)) {
  message(paste("Analyse DESeq2 - Cluster", cluster_id))
  result <- run_deseq2_by_cluster(ROI_combined, cluster_id)
  if(!is.null(result)) {
    cluster_deseq2_results[[paste0("cluster_", cluster_id)]] <- result
  }
}

# Combiner tous les résultats par cluster
if(length(cluster_deseq2_results) > 0) {
  all_cluster_deseq2 <- do.call(rbind, cluster_deseq2_results)
  write.csv(all_cluster_deseq2, 
            file = file.path(output_dirs$csv, "deseq2_by_cluster_all_results.csv"))
  
  # Résultats significatifs par cluster
  sig_cluster_deseq2 <- all_cluster_deseq2[!is.na(all_cluster_deseq2$padj) & 
                                             all_cluster_deseq2$padj < 0.05 & 
                                             abs(all_cluster_deseq2$log2FoldChange) > 0.5, ]
  write.csv(sig_cluster_deseq2, 
            file = file.path(output_dirs$csv, "deseq2_by_cluster_significant.csv"))
}


# ===============================================================================
# NETTOYAGE FINAL
# ===============================================================================

message("=== NETTOYAGE ET FINALISATION ===")

# Sauvegarder l'environnement de travail
save.image(file = file.path(output_base_dir, "final_workspace.RData"))

# Afficher l'utilisation mémoire
cat("Utilisation mémoire finale:\n")
print(object.size(ROI_combined), units = "MB")
print(object.size(smooth_muscle_cells), units = "MB")

message("=== ANALYSE COMPLÈTE TERMINÉE ===")
message("Tous les résultats sont sauvegardés dans: ", output_base_dir)
message("Consultez le fichier ANALYSIS_SUMMARY_REPORT.txt pour un résumé détaillé.")

# ===============================================================================
# FIN DU SCRIPT
# ===============================================================================