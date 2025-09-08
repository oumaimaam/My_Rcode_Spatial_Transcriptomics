library(Seurat)
library(SeuratObject)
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
# Set seed for reproducibility
set.seed(42)

# Les répertoires d'entrée pour les 3 conditions
input_dir_asthma <- "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/catalyst_release_VS_NANTES_Mar11/0020727_ctrl1_c-dp3_a/"
input_dir_ctl1a <- "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/catalyst_release_VS_NANTES_Nov22/0004446_ctrl1_a/"
input_dir_asthma_m1 <- "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/catalyst_release_VS_NANTES_Nov22/0004446_asthma_m1_b/"

# Répertoire de sortie principal
output_base_dir <- "/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/TT_13_08"

# Définir les sous-répertoires
output_plots_dir <- file.path(output_base_dir, "plots")
output_csv_dir <- file.path(output_base_dir, "csv_files")
output_rds_dir <- file.path(output_base_dir, "rds_objects") 

# Créer les répertoires s'ils n'existent pas
dir.create(output_plots_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(output_csv_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(output_rds_dir, showWarnings = FALSE, recursive = TRUE)

message(paste0("Les répertoires de sortie ont été créés : ", 
               output_plots_dir, ", ", output_csv_dir, ", ", output_rds_dir))

# Fonction pour sauvegarder les plots
save_plot <- function(plot, filename, output_dir, width = 10, height = 8) {
  pdf(file.path(output_dir, filename), width = width, height = height)
  print(plot)
  dev.off()
}

###########################################
# PARTIE 1: CHARGEMENT DES DONNÉES
###########################################
message("Loading Xenium datasets...")

# Charger les données Xenium pour les 3 conditions
seurat_xenium_asthma <- LoadXenium(input_dir_asthma)
seurat_xenium_ctl1a <- LoadXenium(input_dir_ctl1a)
seurat_xenium_asthma_m1 <- LoadXenium(input_dir_asthma_m1)

#Résumé simple d'un objet Seurat Xenium
summary_seurat_xenium <- function(seurat_obj, name = "Sample") {
  cat(paste0("=== Résumé pour l'objet ", name, " ===\n"))
  
  # Nombre total de cellules
  n_cells <- ncol(seurat_obj)
  cat("Nombre total de cellules :", n_cells, "\n")
  
  # Extraction des métadonnées de QC (nFeature_Xenium, nCount_Xenium)
  meta <- seurat_obj@meta.data
  
  # Statistiques de nFeature_Xenium
  cat("nFeature_Xenium :\n")
  print(summary(meta$nFeature_Xenium))
  
  # Statistiques de nCount_Xenium
  cat("nCount_Xenium :\n")
  print(summary(meta$nCount_Xenium))
  
  # Optionnel : affichage nombre de gènes détectés > 0, ou autres métriques
  
  cat("\n")
}

# Appliquer la fonction aux 3 objets
summary_seurat_xenium(seurat_xenium_asthma, "Asthma")
summary_seurat_xenium(seurat_xenium_ctl1a, "CTL")
summary_seurat_xenium(seurat_xenium_asthma_m1, "Asthma_M1")



###########################################
# PARTIE 2: CUTOFF SUR LES DONNÉES BRUTES
###########################################
message("Application des cutoffs sur les données brutes...")

# Définir les seuils de filtrage pour chaque condition
filters <- list(
  asthma = list(nFeature = 5, nCount = 7),
  ctl1a = list(nFeature = 15, nCount = 20),
  asthma_m1 = list(nFeature = 10, nCount = 12)
)

# Appliquer le filtrage sur les données brutes
seurat_xenium_asthma_filtered <- subset(seurat_xenium_asthma, 
                                        subset = nFeature_Xenium >= filters$asthma$nFeature & 
                                          nCount_Xenium >= filters$asthma$nCount)

seurat_xenium_ctl1a_filtered <- subset(seurat_xenium_ctl1a, 
                                       subset = nFeature_Xenium >= filters$ctl1a$nFeature & 
                                         nCount_Xenium >= filters$ctl1a$nCount)

seurat_xenium_asthma_m1_filtered <- subset(seurat_xenium_asthma_m1, 
                                           subset = nFeature_Xenium >= filters$asthma_m1$nFeature & 
                                             nCount_Xenium >= filters$asthma_m1$nCount)

# Vérifier l'effet du filtrage
cat("Asthma: ", ncol(seurat_xenium_asthma_filtered), " cellules conservées sur ", ncol(seurat_xenium_asthma), "\n")
cat("CTL: ", ncol(seurat_xenium_ctl1a_filtered), " cellules conservées sur ", ncol(seurat_xenium_ctl1a), "\n")
cat("Asthma_M1: ", ncol(seurat_xenium_asthma_m1_filtered), " cellules conservées sur ", ncol(seurat_xenium_asthma_m1), "\n")



#######

# Charger les fichiers ROI pour chaque condition
ROI_asthma <- read.csv(paste0("/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/SCTransform_avec_nouvelle_bronches/INPUT_FILES/Cdp3_cells.csv"), row.names = NULL)
ROI_ctl1a <- read.csv(paste0("/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/SCTransform_avec_nouvelle_bronches/INPUT_FILES/Ctl1a_cells.csv"), row.names = NULL)
ROI_asthma_m1 <- read.csv(paste0("/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/SCTransform_avec_nouvelle_bronches/INPUT_FILES/Asthmam1_cells.csv"), row.names = NULL)


# Subset filtered Seurat objects by ROI cell IDs
subset_ROI_asthma_filtered <- subset(seurat_xenium_asthma_filtered, cells = ROI_asthma$Cell.ID)
subset_ROI_ctl1a_filtered <- subset(seurat_xenium_ctl1a_filtered, cells = ROI_ctl1a$Cell.ID)
subset_ROI_asthma_m1_filtered <- subset(seurat_xenium_asthma_m1_filtered, cells = ROI_asthma_m1$Cell.ID)

# QC check on filtered ROIs
cat("Asthma ROI cells:", nrow(ROI_asthma), "cells\n")
cat("Control ROI cells:", nrow(ROI_ctl1a), "cells\n")
cat("Asthma_M1 ROI cells:", nrow(ROI_asthma_m1), "cells\n")

missing_id_asthma <- ROI_asthma$Cell.ID[!(ROI_asthma$Cell.ID %in% colnames(subset_ROI_asthma_filtered))]
missing_id_ctl1a <- ROI_ctl1a$Cell.ID[!(ROI_ctl1a$Cell.ID %in% colnames(subset_ROI_ctl1a_filtered))]
missing_id_asthma_m1 <- ROI_asthma_m1$Cell.ID[!(ROI_asthma_m1$Cell.ID %in% colnames(subset_ROI_asthma_m1_filtered))]

cat("Missing asthma cells:", length(missing_id_asthma), "\n")
cat("Missing control cells:", length(missing_id_ctl1a), "\n")
cat("Missing asthma_m1 cells:", length(missing_id_asthma_m1), "\n")

cat("Duplicated asthma cell IDs:", sum(duplicated(ROI_asthma$Cell.ID)), "\n")
cat("Duplicated control cell IDs:", sum(duplicated(ROI_ctl1a$Cell.ID)), "\n")
cat("Duplicated asthma_m1 cell IDs:", sum(duplicated(ROI_asthma_m1$Cell.ID)), "\n")


###########################################
# PARTIE 2: EXTRACTION DES COORDONNÉES SPATIALES (adapté aux données filtrées)
###########################################
# Extraire les informations spatiales pour chaque condition à partir des objets filtrés et subsetés
spatial_coords_asthma <- GetTissueCoordinates(subset_ROI_asthma_filtered)
spatial_coords_asthma$sample <- "Asthma"
spatial_coords_asthma$cell_id <- rownames(spatial_coords_asthma)

spatial_coords_ctl1a <- GetTissueCoordinates(subset_ROI_ctl1a_filtered)
spatial_coords_ctl1a$sample <- "CTL"
spatial_coords_ctl1a$cell_id <- rownames(spatial_coords_ctl1a)

spatial_coords_asthma_m1 <- GetTissueCoordinates(subset_ROI_asthma_m1_filtered)
spatial_coords_asthma_m1$sample <- "Asthma_M1"
spatial_coords_asthma_m1$cell_id <- rownames(spatial_coords_asthma_m1)

# Sauvegarder les coordonnées spatiales brutes dans le répertoire csv_files
write.csv(spatial_coords_asthma, file = file.path(output_csv_dir, "spatial_coords_asthma_filtered.csv"))
write.csv(spatial_coords_ctl1a, file = file.path(output_csv_dir, "spatial_coords_ctl1a_filtered.csv"))
write.csv(spatial_coords_asthma_m1, file = file.path(output_csv_dir, "spatial_coords_asthma_m1_filtered.csv"))

# Visualiser la distribution spatiale des échantillons filtrés avant intégration
pdf(file.path(output_plots_dir, "spatial_distribution_filtered.pdf"), width = 15, height = 7)

p1 <- ggplot(spatial_coords_asthma, aes(x = x, y = y)) +
  geom_point(size = 0.5, alpha = 0.6, color = "red") +
  ggtitle("Asthma sample spatial distribution (filtered)") +
  theme_minimal() +
  coord_fixed()

p2 <- ggplot(spatial_coords_ctl1a, aes(x = x, y = y)) +
  geom_point(size = 0.5, alpha = 0.6, color = "blue") +
  ggtitle("Control sample spatial distribution (filtered)") +
  theme_minimal() +
  coord_fixed()

p3 <- ggplot(spatial_coords_asthma_m1, aes(x = x, y = y)) +
  geom_point(size = 0.5, alpha = 0.6, color = "green") +
  ggtitle("Asthma_M1 sample spatial distribution (filtered)") +
  theme_minimal() +
  coord_fixed()

(p1 + p2 + p3)

dev.off()


###########################################
# PARTIE 3: COMBINAISON DES JEUX DE DONNÉES (adapté aux données filtrées)
###########################################

# Sauvegarde des coordonnées spatiales originales (utilisez celles filtrées)
original_coords_ctl1a <- spatial_coords_ctl1a  # Assuming spatial_coords_ctl1a was from filtered subset
original_coords_asthma <- spatial_coords_asthma
original_coords_asthma_m1 <- spatial_coords_asthma_m1

# Créer des copies pour préserver les originaux (filtered subsets)
message("Combining datasets...")
subset_ROI_ctl1a_copy <- subset_ROI_ctl1a_filtered
subset_ROI_asthma_copy <- subset_ROI_asthma_filtered
subset_ROI_asthma_m1_copy <- subset_ROI_asthma_m1_filtered

# Définir les préfixes pour chaque condition
ctl_prefix <- "CTL"
asthma_prefix <- "Asthma"
asthma_m1_prefix <- "As_M1"

# Renommer les cellules de chaque objet filtré pour conserver des IDs uniques
subset_ROI_ctl1a <- RenameCells(subset_ROI_ctl1a_filtered, add.cell.id = ctl_prefix)
subset_ROI_asthma <- RenameCells(subset_ROI_asthma_filtered, add.cell.id = asthma_prefix)
subset_ROI_asthma_m1 <- RenameCells(subset_ROI_asthma_m1_filtered, add.cell.id = asthma_m1_prefix)

# Créer des tables de mapping (original -> nouveau ID) à partir des copies (sans préfixes)
original_ctl_ids <- colnames(subset_ROI_ctl1a_copy)
new_ctl_ids <- colnames(subset_ROI_ctl1a)
ctl_id_map <- data.frame(
  original_id = original_ctl_ids,
  new_id = new_ctl_ids,
  stringsAsFactors = FALSE
)
rownames(ctl_id_map) <- ctl_id_map$original_id

original_asthma_ids <- colnames(subset_ROI_asthma_copy)
new_asthma_ids <- colnames(subset_ROI_asthma)
asthma_id_map <- data.frame(
  original_id = original_asthma_ids,
  new_id = new_asthma_ids,
  stringsAsFactors = FALSE
)
rownames(asthma_id_map) <- asthma_id_map$original_id

original_asthma_m1_ids <- colnames(subset_ROI_asthma_m1_copy)
new_asthma_m1_ids <- colnames(subset_ROI_asthma_m1)
asthma_m1_id_map <- data.frame(
  original_id = original_asthma_m1_ids,
  new_id = new_asthma_m1_ids,
  stringsAsFactors = FALSE
)
rownames(asthma_m1_id_map) <- asthma_m1_id_map$original_id

# Sauvegarder les mappings dans le répertoire csv_files
write.csv(ctl_id_map, file = file.path(output_csv_dir, "ctl_id_mapping_filtered.csv"))
write.csv(asthma_id_map, file = file.path(output_csv_dir, "asthma_id_mapping_filtered.csv"))
write.csv(asthma_m1_id_map, file = file.path(output_csv_dir, "asthma_m1_id_mapping_filtered.csv"))

# Créer de nouvelles dataframes des coordonnées spatiales avec les IDs renommés
spatial_coords_ctl1a_renamed <- original_coords_ctl1a
spatial_coords_ctl1a_renamed$original_id <- rownames(spatial_coords_ctl1a_renamed)
spatial_coords_ctl1a_renamed$group <- "CTL"
rownames(spatial_coords_ctl1a_renamed) <- paste0(ctl_prefix, rownames(spatial_coords_ctl1a_renamed))

spatial_coords_asthma_renamed <- original_coords_asthma
spatial_coords_asthma_renamed$original_id <- rownames(spatial_coords_asthma_renamed)
spatial_coords_asthma_renamed$group <- "Asthma"
rownames(spatial_coords_asthma_renamed) <- paste0(asthma_prefix, rownames(spatial_coords_asthma_renamed))

spatial_coords_asthma_m1_renamed <- original_coords_asthma_m1
spatial_coords_asthma_m1_renamed$original_id <- rownames(spatial_coords_asthma_m1_renamed)
spatial_coords_asthma_m1_renamed$group <- "Asthma_M1"
rownames(spatial_coords_asthma_m1_renamed) <- paste0(asthma_m1_prefix, rownames(spatial_coords_asthma_m1_renamed))

# Combiner les coordonnées spatiales renommées
spatial_coords_combined <- rbind(spatial_coords_ctl1a_renamed, 
                                 spatial_coords_asthma_renamed, 
                                 spatial_coords_asthma_m1_renamed)

# Fusionner les datasets Seurat filtrés et renommés
ROI_combined <- merge(subset_ROI_ctl1a, 
                      y = c(subset_ROI_asthma, subset_ROI_asthma_m1), 
                      project = "Asthma_Study")

# Attribuer le groupe en fonction du préfixe des IDs
ROI_combined$group <- ifelse(grepl(paste0("^", ctl_prefix), colnames(ROI_combined)), "CTL",
                             ifelse(grepl(paste0("^", asthma_prefix), colnames(ROI_combined)), "Asthma",
                                    ifelse(grepl(paste0("^", asthma_m1_prefix), colnames(ROI_combined)), "Asthma_M1", NA)))

# Assurer l'ordre des facteurs du groupe souhaité
ROI_combined$group <- factor(ROI_combined$group, levels = c("CTL", "Asthma", "Asthma_M1"))

# Vérifier la correspondance entre les IDs dans ROI_combined et spatial_coords_combined
common_ids <- intersect(colnames(ROI_combined), rownames(spatial_coords_combined))
message("Number of shared cell IDs between Seurat object and spatial coordinates: ", length(common_ids))

# Prétraitement de base
message("Performing preprocessing...")
ROI_combined <- NormalizeData(ROI_combined, normalization.method = "LogNormalize", scale.factor = 40)
ROI_combined <- FindVariableFeatures(ROI_combined, selection.method = "vst", nfeatures = 2000)
ROI_combined <- ScaleData(ROI_combined)
# Note: JoinLayers may require the latest Seurat version and specific layer objects; 
# make sure your Seurat object supports this or remove if unneeded.
ROI_combined <- JoinLayers(ROI_combined)  

# Calculer le nombre de cellules par groupe et afficher les proportions
cell_counts <- table(ROI_combined$group)
cell_proportions <- prop.table(cell_counts) * 100

cat("Number of cells by group:\n")
print(cell_counts)
cat("\nProportions of cells (%):\n")
print(cell_proportions)


# 1. Violin plots per group
pdf(file.path(output_plots_dir, "qc_violin_nFeature_nCount_by_group.pdf"), width = 12, height = 6)
VlnPlot(ROI_combined, features = c("nFeature_Xenium", "nCount_Xenium"), group.by = "group", pt.size = 0.1, ncol = 2) +
  theme_classic() +
  ggtitle("QC: Nombre de gènes et UMI par cellule et par groupe")
dev.off()

# 2. Violin plots per cluster (if clustering info exists)
if ("seurat_clusters_res0.2" %in% colnames(ROI_combined@meta.data)) {
  pdf(file.path(output_plots_dir, "qc_violin_nFeature_nCount_by_cluster.pdf"), width = 14, height = 6)
  VlnPlot(ROI_combined, features = c("nFeature_Xenium", "nCount_Xenium"), group.by = "seurat_clusters_res0.2", pt.size = 0.1, ncol = 2) +
    theme_classic() +
    ggtitle("QC: Nombre de gènes et UMI par cellule et par cluster")
  dev.off()
}

# 3. Violin plot for mitochondrial percent, if calculated
if ("percent.mt" %in% colnames(ROI_combined@meta.data)) {
  pdf(file.path(output_plots_dir, "qc_violin_percent_mt.pdf"), width = 10, height = 6)
  VlnPlot(ROI_combined, features = "percent.mt", group.by = "group", pt.size = 0.1) +
    theme_classic() +
    ggtitle("Pourcentage mitochondrial par groupe")
  dev.off()
}

# 4. Scatterplots QC (cross-check)
pdf(file.path(output_plots_dir, "qc_scatter_nFeature_vs_nCount.pdf"), width = 8, height = 6)
FeatureScatter(ROI_combined, feature1 = "nCount_Xenium", feature2 = "nFeature_Xenium") +
  ggtitle("QC: nCount vs nFeature")
dev.off()

if ("percent.mt" %in% colnames(ROI_combined@meta.data)) {
  pdf(file.path(output_plots_dir, "qc_scatter_nFeature_vs_percent_mt.pdf"), width = 8, height = 6)
  FeatureScatter(ROI_combined, feature1 = "nFeature_Xenium", feature2 = "percent.mt") +
    ggtitle("nFeature vs percent.mt")
  dev.off()
}

# 5. Histograms per group (using metadata vectors)
pdf(file.path(output_plots_dir, "qc_hist_nFeature_by_group.pdf"), width = 10, height = 6)
for (grp in levels(ROI_combined$group)) {
  hist(ROI_combined@meta.data$nFeature_Xenium[ROI_combined$group == grp], breaks = 50,
       main = paste("Distribution nFeature -", grp), xlab = "nFeature_Xenium")
}
dev.off()

pdf(file.path(output_plots_dir, "qc_hist_nCount_by_group.pdf"), width = 10, height = 6)
for (grp in levels(ROI_combined$group)) {
  hist(ROI_combined@meta.data$nCount_Xenium[ROI_combined$group == grp], breaks = 50,
       main = paste("Distribution nCount -", grp), xlab = "nCount_Xenium")
}
dev.off()


###########################################
# PARTIE 4: RÉDUCTION DE DIMENSIONNALITÉ (adapté aux données filtrées combinées)
###########################################
message("Running dimensionality reduction...")

# Run PCA on the combined Seurat object, computing 30 PCs
ROI_combined <- RunPCA(ROI_combined, npcs = 30, verbose = TRUE)

# Plot Elbow plot to help visualize variance explained by PCs
pdf(file.path(output_plots_dir, "elbow_plot_filtered_combined.pdf"), width = 8, height = 6)
ElbowPlot(ROI_combined, ndims = 30) + ggtitle("Elbow Plot: Variance Explained by PCs")
dev.off()

# JackStraw analysis to test significance of PCs (can be time-consuming)
ROI_combined <- JackStraw(ROI_combined, num.replicate = 100, dims = 30, verbose = TRUE)
ROI_combined <- ScoreJackStraw(ROI_combined, dims = 1:30)

# Plot JackStraw results
pdf(file.path(output_plots_dir, "jackstraw_plot_filtered_combined.pdf"), width = 8, height = 6)
JackStrawPlot(ROI_combined, dims = 1:30) + ggtitle("JackStraw Plot: PC Significance")
dev.off()

# Extract the p-values from JackStraw results for PCs
pvals <- ROI_combined@reductions$pca@jackstraw$overall.p.values[, "Score"]

# Find the first PC that is not significant at p < 0.05
first_non_sig <- which(pvals >= 0.05)[1]

# Determine optimal number of PCs to use
optimal_pcs <- if (!is.na(first_non_sig)) first_non_sig - 1 else length(pvals)
message("Optimal number of PCs determined: ", optimal_pcs)


###########################################
# PARTIE 5: CORRECTION DE BATCH HARMONY AVANCÉE (adapted for filtered combined data)
###########################################
message("Advanced Harmony batch correction...")

# Run UMAP on raw PCA embeddings before correction for visual comparison
ROI_combined <- RunUMAP(ROI_combined, dims = 1:optimal_pcs, reduction = "pca",
                        reduction.name = "umap.uncorrected", verbose = FALSE)

ROI_combined <- RunHarmony(ROI_combined, "group",
                           plot_convergence = TRUE,
                           max.iter.harmony = 50,
                           early_stop = TRUE,
                           dims.use = 1:optimal_pcs,
                           assay.use = "Xenium")

# Run UMAP on Harmony-corrected embeddings for visualization
ROI_combined <- RunUMAP(ROI_combined, reduction = "harmony", dims = 1:optimal_pcs,
                        reduction.name = "umap.harmony", verbose = FALSE)

# Function to evaluate batch correction quality
batch_evaluation <- function(seurat_obj) {
  library(cluster)  # Required for silhouette calculation
  
  # UMAP plots before and after batch correction
  p1 <- DimPlot(seurat_obj, reduction = "umap.uncorrected", group.by = "group") +
    ggtitle("Before batch correction") +
    theme_minimal()
  
  p2 <- DimPlot(seurat_obj, reduction = "umap.harmony", group.by = "group") +
    ggtitle("After Harmony correction") +
    theme_minimal()
  
  p3 <- DimPlot(seurat_obj, reduction = "umap.harmony", split.by = "group") +
    ggtitle("Harmony - Split by group") +
    theme_minimal()
  
  # Quantitative silhouette score of batch mixing after correction
  harmony_embeddings <- Embeddings(seurat_obj, "harmony")[, 1:optimal_pcs]
  n_cells <- min(1000, nrow(harmony_embeddings))
  set.seed(42)
  idx <- sample(seq_len(nrow(harmony_embeddings)), n_cells)
  
  sampled_groups <- as.factor(seurat_obj$group)[idx]
  if (nlevels(sampled_groups) < 2) {
    message("Not enough groups in the sample for silhouette calculation.")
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
      message("Silhouette score could not be calculated (check group labels and embeddings).")
    }
  }
  
  return(list(before = p1, after = p2, split = p3, silhouette_score = avg_sil))
}

# Run batch evaluation and save plots
batch_eval <- batch_evaluation(ROI_combined)

save_plot(batch_eval$before + batch_eval$after,
          "batch_correction_comparison.pdf",
          output_plots_dir, width = 16, height = 8)

save_plot(batch_eval$split,
          "harmony_split_by_group.pdf",
          output_plots_dir, width = 20, height = 7)

# Display silhouette score
if (!is.na(batch_eval$silhouette_score)) {
  message(paste0("Average silhouette score after batch correction: ", 
                 round(batch_eval$silhouette_score, 3)))
} else {
  message("Silhouette score could not be calculated")
}

###########################################
# PARTIE 6: CLUSTERING AVEC DIMENSIONS HARMONY
###########################################
message("Clustering with batch-corrected dimensions...")
ROI_combined <- FindNeighbors(ROI_combined, reduction = "harmony", dims = 1:optimal_pcs)

# Tester plusieurs résolutions
resolution_range <- seq(0.2, 1.2, by = 0.1)
ROI_combined <- FindClusters(ROI_combined, resolution = resolution_range)

library(cluster)
# Visualiser la stabilité des clusters avec clustree
pdf(file.path(output_plots_dir, "clustree_plot_harmony_by0.1.pdf"), width = 10, height = 12)
clustree(ROI_combined, prefix = "Xenium_snn_res.")
dev.off()

for (res in c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)) {
  clust <- ROI_combined[[paste0("Xenium_snn_res.", res)]][,1]
  sil <- silhouette(as.numeric(as.character(clust)), dist(Embeddings(ROI_combined, "harmony")[, 1:optimal_pcs]))
  cat("Résolution", res, ": silhouette moyenne =", mean(sil[, "sil_width"]), "\n")
}

###########################################
# PARTIE 7: VISUALISATION DES CLUSTERS
###########################################
# Utiliser la résolution 0.2 pour la visualisation
Idents(ROI_combined) <- "Xenium_snn_res.0.2"
ROI_combined$seurat_clusters_res0.2 <- Idents(ROI_combined)

pdf(file.path(output_plots_dir, "umap_group_clusters_res0.2.pdf"), width = 16, height = 7)
p1 <- DimPlot(ROI_combined, group.by = "group", label = FALSE, reduction = "umap.harmony") +
  ggtitle("Samples (après correction Harmony)") +
  theme(legend.position = "top")

p2 <- DimPlot(ROI_combined, group.by = "seurat_clusters_res0.2", label = TRUE, reduction = "umap.harmony") +
  ggtitle("Clusters (Resolution 0.2, après correction Harmony)") +
  theme(legend.position = "none")

p1 + p2
dev.off()

# Split par groupe avec clusters
pdf(file.path(output_plots_dir, "umap_harmony_split_by_group_clusters_res0.2.pdf"), width = 20, height = 7)
print(DimPlot(ROI_combined, reduction = "umap.harmony", split.by = "group", group.by = "Xenium_snn_res.0.2", label = TRUE, pt.size = 0.5) +
        ggtitle("Clusters sur UMAP après correction Harmony (par groupe)") +
        theme(legend.position = "right"))
dev.off()

# Calculer le silhouette score pour évaluer la qualité du clustering après correction
library(cluster)
message("Calculating silhouette scores for clustering quality assessment...")
harmony_dims <- Embeddings(ROI_combined, "harmony")[, 1:17]
clusters_res0.2 <- as.numeric(as.character(ROI_combined$seurat_clusters_res0.2))
sil_harmony <- silhouette(clusters_res0.2, dist(harmony_dims))

pdf(file.path(output_plots_dir, "0.2silhouette_plot_harmony.pdf"), width = 10, height = 8)
plot(sil_harmony, main = "Silhouette plot - Harmony clustering")
dev.off()

# Calculer le score moyen par cluster
sil_summary <- summary(sil_harmony)
sil_by_cluster <- data.frame(
  cluster = unique(clusters_res0.2),
  silhouette_score = tapply(sil_harmony[, "sil_width"], sil_harmony[, "cluster"], mean)
)
write.csv(sil_by_cluster, file.path(output_csv_dir, "0.2silhouette_scores_by_cluster.csv"))


# 6. UMAP coloré par QC (à faire après UMAP)

pdf(file.path(output_plots_dir, "umap_nFeature.pdf"), width = 10, height = 8)
FeaturePlot(ROI_combined, features = "nFeature_Xenium", reduction = "umap.harmony") +
  ggtitle("UMAP colored by nFeature")
dev.off()

pdf(file.path(output_plots_dir, "umap_nCount.pdf"), width = 10, height = 8)
FeaturePlot(ROI_combined, features = "nCount_Xenium", reduction = "umap.harmony") +
  ggtitle("UMAP colored by nCount")
dev.off()

###########################################
# PARTIE 8: ANALYSE D'EXPRESSION DIFFÉRENTIELLE (adapted for batch correction best practices)
###########################################

library(dplyr)

# Create combined spatial coordinates dataframe (works as is)
spatial_coords_df <- dplyr::bind_rows(
  spatial_coords_ctl1a_renamed %>% dplyr::select(x, y, original_id, group),
  spatial_coords_asthma_renamed %>% dplyr::select(x, y, original_id, group),
  spatial_coords_asthma_m1_renamed %>% dplyr::select(x, y, original_id, group)
)

# Analyse d'expression différentielle entre groupes (Asthma vs CTL)
message("Performing differential expression analysis with batch-corrected data...")
Idents(ROI_combined) <- "group"
group_markers <- FindMarkers(
  ROI_combined,
  ident.1 = "Asthma",
  ident.2 = "CTL",
  logfc.threshold = 0.25,
  min.pct = 0.1
)

# Sauvegarder les résultats dans un CSV
write.csv(group_markers, file = file.path(output_csv_dir, "asthma_vs_ctl_markers.csv"), row.names = TRUE)

# Sélectionner les 15 premiers gènes sur- et sous-exprimés
top_up <- head(group_markers[order(-group_markers$avg_log2FC), ], 15)
top_down <- head(group_markers[order(group_markers$avg_log2FC), ], 15)
top_genes <- rbind(top_up, top_down)

# Générer et sauvegarder la heatmap des principaux gènes différentiellement exprimés
pdf(file.path(output_plots_dir, "top_degs_heatmap.pdf"), width = 10, height = 8)
print(DoHeatmap(ROI_combined, features = rownames(top_genes), group.by = "group") +
        scale_fill_viridis_c() +
        ggtitle("Top differentially expressed genes between Asthma and Control"))
dev.off()

# Analyse des marqueurs de clusters en utilisant la résolution 0.2
Idents(ROI_combined) <- "Xenium_snn_res.0.2"
cluster_markers <- FindAllMarkers(ROI_combined, only.pos = TRUE, min.pct = 0.25,
                                  logfc.threshold = 0.25, return.thresh = 0.01)
write.csv(cluster_markers, file = file.path(output_csv_dir, "0.2cluster_markers_all.csv"))

top_cluster_markers <- cluster_markers %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC)

pdf(file.path(output_plots_dir, "0.2top_cluster_markers_dotplot.pdf"), width = 12, height = 8)
DotPlot(ROI_combined, features = unique(top_cluster_markers$gene)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, size = 8, hjust = 1)) +
  coord_flip() +
  ggtitle("Top markers by cluster")
dev.off()

# Pour ROI_combined
Idents(ROI_combined) <- "Xenium_snn_res.0.2"
pdf(file.path(output_plots_dir, "0.2top_cluster_markers_dotplot_bycondition.pdf"), width = 12, height = 8)
DotPlot(ROI_combined, features = unique(top_cluster_markers$gene)) +
  coord_flip() +
  ggtitle("Top markers by cluster") +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, size = 8, hjust = 1))
dev.off()

library(ggplot2)
library(ggrepel)
library(dplyr)

group_markers_df <- group_markers %>%
  tibble::rownames_to_column("gene") # This turns the gene row names into a column named 'gene'

# Select genes to annotate (e.g., p-val adjusted < 0.05 and |logFC| > 0.5)
genes_to_label <- group_markers_df %>%
  filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.5) %>%
  arrange(desc(abs(avg_log2FC))) %>%
  head(15) %>%    # Top 15 genes by logFC magnitude
  pull(gene)

# Create volcano plot with annotations
volcano_plot <- ggplot(group_markers_df, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(alpha = 0.4, aes(color = p_val_adj < 0.05)) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +
  geom_text_repel(data = filter(group_markers_df, gene %in% genes_to_label),
                  aes(label = gene), size = 4, box.padding = 0.3, point.padding = 0.2,
                  max.overlaps = Inf) +
  theme_minimal() +
  ggtitle("Volcanoplot with differentially expressed gene names") + # Updated title for clarity
  labs(
    x = "Average log2 Fold Change",
    y = "-log10(Adjusted p-value)",
    color = "FDR < 0.05"
  )

# Save to PDF
pdf(file.path(output_plots_dir, "volcanoplot_annotated_asthma_vs_ctl.pdf"), width = 10, height = 8)
print(volcano_plot)
dev.off()

message("Volcano plot 'volcanoplot_annotated_asthma_vs_ctl.pdf' saved to: ", output_plots_dir)


###########################################
# PARTIE 9: ANALYSE SPÉCIFIQUES AUX CELLULES MUSCULAIRES LISSES
###########################################
smc_genes <- c("Cnn1", "Acta2", "Myh11", "Tagln", "Mylk")

pdf(file.path(output_plots_dir, "smc_markers_vlnplot.pdf"), width = 12, height = 8)
VlnPlot(ROI_combined, features = smc_genes, group.by = "group",
        pt.size = 0, ncol = 3) +
  ggtitle("Smooth muscle cell markers expression by group")
dev.off()

pdf(file.path(output_plots_dir, "smc_markers_featureplot.pdf"), width = 15, height = 10)
FeaturePlot(ROI_combined, features = smc_genes,
            reduction = "umap.harmony", ncol = 3,
            order = TRUE, min.cutoff = "q10", max.cutoff = "q90")
dev.off()

pdf(file.path(output_plots_dir, "smc_markers_vlnplot_improved.pdf"), width = 12, height = 8)
VlnPlot(ROI_combined, features = smc_genes, group.by = "group", pt.size = 0.1, ncol = 3) +
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  ggtitle("Expression des marqueurs des cellules musculaires lisses par groupe") +
  theme_classic()
dev.off()


###########################################
# PARTIE 10: VISUALISATION SPATIALE DES CLUSTERS (MÉTHODE ALTERNATIVE)
###########################################

Idents(ROI_combined) <- "Xenium_snn_res.0.2"

# Extraire les métadonnées requises avec un identifiant de cellule fusionné
metadata_df <- ROI_combined@meta.data %>%
  dplyr::select(seurat_clusters = Xenium_snn_res.0.2, group) %>%
  tibble::rownames_to_column(var = "merged_cell_id")

# Créer une table de correspondance pour les cellules (basée sur les noms de colonnes de ROI_combined)
cell_ids_df <- data.frame(
  merged_cell_id = colnames(ROI_combined),
  group = ROI_combined$group,
  stringsAsFactors = FALSE
)
rownames(cell_ids_df) <- cell_ids_df$merged_cell_id

# Combiner les coordonnées spatiales issues des trois conditions et créer un merged_cell_id 
spatial_coords_df <- dplyr::bind_rows(
  spatial_coords_ctl1a %>% dplyr::select(x, y, cell) %>% dplyr::mutate(group = "CTL"),
  spatial_coords_asthma %>% dplyr::select(x, y, cell) %>% dplyr::mutate(group = "Asthma"),
  spatial_coords_asthma_m1 %>% dplyr::select(x, y, cell) %>% dplyr::mutate(group = "As_M1")
) %>%
  dplyr::rename(original_id = cell) %>%
  dplyr::mutate(merged_cell_id = paste0(group, "_", original_id))

# Associer les informations de group provenant de ROI_combined à l'aide du merged_cell_id
spatial_coords_with_group <- dplyr::left_join(
  spatial_coords_df,
  cell_ids_df,
  by = c("merged_cell_id")
) %>%
  dplyr::filter(!is.na(group.y)) %>%
  dplyr::select(-group.x) %>%
  dplyr::rename(group = group.y)

# Joindre les clusters de ROI_combined aux coordonnées spatiales
spatial_clustered <- dplyr::left_join(
  spatial_coords_with_group,
  metadata_df %>% dplyr::select(merged_cell_id, seurat_clusters),
  by = "merged_cell_id"
) %>%
  dplyr::filter(!is.na(seurat_clusters))

common_ids <- intersect(metadata_df$merged_cell_id, spatial_clustered$merged_cell_id)
message("Nombre d'IDs en commun (nouvelle méthode): ", length(common_ids))

# Calculer le tableau de contingence (clusters vs groupes) et convertir en pourcentages par groupe
cd_table <- table(ROI_combined$Xenium_snn_res.0.2, ROI_combined$group)
cluster_condition_prop <- prop.table(cd_table, margin = 2) * 100
cluster_prop_df <- as.data.frame(cluster_condition_prop)
colnames(cluster_prop_df) <- c("Cluster", "Group", "Proportion")

# Visualiser la distribution des clusters par groupe
pdf(file.path(output_plots_dir, "cluster_distribution_by_group.pdf"), width = 10, height = 8)
print(
  ggplot(cluster_prop_df, aes(x = Cluster, y = Proportion, fill = Group)) +
    geom_bar(stat = "identity", position = "dodge") +
    scale_fill_viridis_d() +
    labs(title = "Cluster Distribution by Group", x = "Cluster", y = "Proportion (%)") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
)
dev.off()

# Extraire et sauvegarder le nombre de cellules par cluster
cluster_counts <- table(ROI_combined$Xenium_snn_res.0.2)
print(cluster_counts)
write.csv(as.data.frame(cluster_counts), file = file.path(output_csv_dir, "cluster_counts.csv"), row.names = FALSE)

# Extraction des top features par cluster (en supposant que 'cluster_markers' a été calculé auparavant)
# Si nécessaire, décommentez la ligne suivante pour recalculer les marqueurs :
# cluster_markers <- FindAllMarkers(ROI_combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top_features <- cluster_markers %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 10, wt = avg_log2FC) %>%
  dplyr::arrange(cluster, desc(avg_log2FC))
print(top_features)
write.csv(top_features, file = file.path(output_csv_dir, "top_features_by_cluster.csv"), row.names = FALSE)

# Calculer le nombre de cellules par cluster et par condition
ncount_table <- table(ROI_combined$Xenium_snn_res.0.2, ROI_combined$group)
print(ncount_table)

# Sauvegarder le tableau sous forme de fichier CSV
write.csv(as.data.frame(ncount_table),
          file = file.path(output_csv_dir, "ncount_by_cluster_condition.csv"),
          row.names = FALSE)




###########################################
# PARTIE 9: ANNOTATION DES CELLULES AVEC UN ATLAS DE RÉFÉRENCE DE POUMON
###########################################
message("Starting cell annotation using lung atlas reference...")

library(SeuratDisk)
library(celldex)
library(SingleR)
library(ggpubr)
library(RColorBrewer)

# Option 1: Utiliser un atlas de référence préexistant de celldex
reference_dataset <- readRDS("/LAB-DATA/GLiCID/users/e23b371c@univ-nantes.fr/SPATIAL/R_project/TOUS_AUTRES/trial1_spatial_analysis/lung_atlas_tabula.rds")

# Extraire les données d'expression
expression_matrix <- GetAssayData(ROI_combined, slot = "data", assay = "Xenium")
ref_expr <- GetAssayData(reference_dataset, slot = "data", assay = "RNA")
ref_labels <- reference_dataset@meta.data$cell_type

# Conversion symboles -> Ensembl avec biomaRt
library(biomaRt)

# Assurez-vous que l'OrgDb correspond à votre organisme (mmusculus pour souris, hsapiens pour humain)
# Si vos données Xenium sont humaines, changez 'mmusculus_gene_ensembl' à 'hsapiens_gene_ensembl'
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

# Aligner les labels sur les colonnes de ref_expr_filt
# Cette partie du code semble avoir une petite erreur logique dans l'original.
# ref_labels est basé sur reference_dataset@meta.data$cell_type,
# et doit être aligné avec les cellules de ref_expr_filt (colonnes).
# Assurez-vous que les colonnes de ref_expr_filt ont des noms de cellules qui correspondent à rownames(reference_dataset@meta.data)
# Vérifier que rownames(reference_dataset@meta.data) contiennent bien les IDs des cellules
names(ref_labels) <- rownames(reference_dataset@meta.data)

# Vérifier les cellules manquantes
missing_cells <- setdiff(colnames(ref_expr_filt), rownames(reference_dataset@meta.data))
if (length(missing_cells) > 0) {
  message("Les cellules suivantes sont manquantes dans les métadonnées :", paste(missing_cells, collapse = ", "))
}

# Extraire les labels uniquement pour les cellules présentes
ref_labels_filt <- ref_labels[intersect(colnames(ref_expr_filt), rownames(reference_dataset@meta.data))]

stopifnot(length(ref_labels_filt) == ncol(ref_expr_filt))
stopifnot(all(!is.na(ref_labels_filt)))

# Utiliser SingleR pour l'annotation automatique
message("Running SingleR annotation...")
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

# Visualiser les résultats d'annotation sur l'UMAP
pdf(file.path(output_plots_dir, "singler_annotation_umap.pdf"), width = 14, height = 10)
p1 <- DimPlot(ROI_combined, reduction = "umap.harmony", group.by = "singler_labels",
              label = TRUE, repel = TRUE, label.size = 3, pt.size = 0.5) +
  ggtitle("SingleR Cell Type Annotation") +
  theme_minimal() +
  theme(legend.position = "right",
        legend.text = element_text(size = 8))

p2 <- DimPlot(ROI_combined, reduction = "umap.harmony", group.by = "seurat_clusters_res0.2",
              label = TRUE, repel = TRUE, label.size = 3, pt.size = 0.5) +
  ggtitle("Seurat Clusters (Resolution 0.5)") +
  theme_minimal()

p1 + p2
dev.off()

# Visualisation avec ggplot2
# Extraire les coordonnées UMAP et les labels
umap_df <- as.data.frame(Embeddings(ROI_combined, "umap.harmony"))
umap_df$cell_id <- rownames(umap_df)
umap_df$singler_labels <- ROI_combined$singler_labels

# Renommer les colonnes si besoin
if (!all(c("UMAP_1", "UMAP_2") %in% colnames(umap_df))) {
  colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
}

# Plot ggplot2
library(ggplot2)
pdf(file.path(output_plots_dir, "umap_ggplot_singler_labels.pdf"), width = 10, height = 8)
ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = singler_labels)) +
  geom_point(size = 0.5, alpha = 0.6) +
  theme_minimal() +
  ggtitle("UMAP - SingleR Cell Type Annotation") +
  theme(legend.position = "right", legend.text = element_text(size = 8))
dev.off()

#saveRData(ROI_combined, file = file.path(output_rdata_dir, "ROI_combined_with_singler.rda"))
# Sauvegarder les résultats d'annotation dans un fichier CSV
write.csv(singler_results, file = file.path(output_csv_dir, "singler_annotation_results.csv"),
          row.names = TRUE) 



###########################################
# PARTIE 10: ANNOTATION MANUELLE DES CLUSTERS
###########################################

# message("Performing manual cluster annotation based on marker genes...")
# 
# # Définir les marqueurs connus pour les types cellulaires du poumon
# lung_cell_markers <- list(
#   "Epithelial" = c("EPCAM", "CDH1", "KRT8", "KRT18", "KRT19"),
#   "Club_cells" = c("SCGB1A1", "SCGB3A1"),
#   "Ciliated" = c("FOXJ1", "CCDC153", "DNAI1", "RSPH1", "CFAP45"),
#   "Basal" = c("KRT5", "KRT14", "TP63", "NGFR"),
#   "Goblet" = c("MUC5AC", "MUC5B", "SPDEF"),
#   "AT1" = c("AGER", "PDPN", "EMP2", "IGFBP2"),
#   "AT2" = c("SFTPC", "SFTPB", "SFTPA1", "NAPSA", "LAMP3"),
#   "Endothelial" = c("PECAM1", "CDH5", "VWF", "ENG", "CLDN5"),
#   "Fibroblasts" = c("DCN", "COL1A1", "COL1A2", "COL3A1", "FN1"),
#   "Smooth_muscle" = c("ACTA2", "TAGLN", "MYH11", "CNN1", "MYLK"),
#   "Myofibroblasts" = c("ACTA2", "TAGLN", "FAP", "PDGFRA"),
#   "Macrophages" = c("CD68", "CD163", "MARCO", "MRC1", "MSR1"),
#   "Dendritic_cells" = c("CD1C", "FCER1A", "CLEC10A", "CD83"),
#   "T_cells" = c("CD3D", "CD3E", "CD4", "CD8A", "CD8B"),
#   "B_cells" = c("CD19", "MS4A1", "CD79A", "CD79B"),
#   "NK_cells" = c("NCAM1", "KLRD1", "NKG7", "GNLY"),
#   "Mast_cells" = c("KIT", "TPSAB1", "CPA3", "MS4A2")
# )
# 
# # Convertir en minuscules pour être compatible avec les données de souris (à adapter selon vos données)
# # Assurez-vous que les gènes dans votre objet Seurat (rownames(ROI_combined)) sont en minuscules si vous utilisez cette conversion.
# lung_cell_markers_lower <- lapply(lung_cell_markers, function(x) tolower(x))
# 
# # Vérifier quels marqueurs sont présents dans notre jeu de données
# present_markers <- list()
# for (cell_type in names(lung_cell_markers_lower)) {
#   markers <- lung_cell_markers_lower[[cell_type]]
#   present <- markers[markers %in% rownames(ROI_combined)]
#   if (length(present) > 0) {
#     present_markers[[cell_type]] <- present
#   }
# }
# 
# # Créer des heatmaps montrant l'expression des marqueurs à travers les clusters
# message("Generating heatmaps for cell type marker genes...")
# Idents(ROI_combined) <- 'Xenium_snn_res.0.2'
# 
# all_markers <- unlist(present_markers)
# all_markers <- unique(all_markers)
# 
# # Éviter les erreurs si aucun marqueur n'est trouvé
# if (length(all_markers) > 0) {
#   # Calculer l'expression moyenne par cluster
#   avg_expression <- AverageExpression(ROI_combined, features = all_markers, assays = "Xenium")
#   avg_exp_matrix <- as.matrix(avg_expression$Xenium)
#   
#   # Normaliser pour la visualisation
#   avg_exp_matrix_norm <- t(scale(t(avg_exp_matrix)))
#   
#   # Créer une annotation pour les types cellulaires
#   marker_to_celltype <- data.frame(marker = all_markers,
#                                    cell_type = rep(NA, length(all_markers)))
#   for (cell_type in names(present_markers)) {
#     markers <- present_markers[[cell_type]]
#     marker_to_celltype[marker_to_celltype$marker %in% markers, "cell_type"] <- cell_type
#   }
#   
#   annotation_col <- data.frame(cell_type = marker_to_celltype$cell_type)
#   rownames(annotation_col) <- marker_to_celltype$marker
#   
#   # Créer la heatmap
#   pdf(file.path(output_plots_dir, "cluster_markers_heatmap.pdf"), width = 12, height = 14)
#   pheatmap(avg_exp_matrix_norm,
#            cluster_rows = TRUE,
#            cluster_cols = TRUE,
#            fontsize_row = 8,
#            fontsize_col = 10,
#            main = "Cell type markers across clusters",
#            annotation_row = annotation_col,
#            show_rownames = TRUE,
#            annotation_names_row = FALSE)
#   dev.off()
#   
#   # Dotplot pour visualiser l'expression des marqueurs par cluster
#   for (cell_type in names(present_markers)) {
#     markers <- present_markers[[cell_type]]
#     if (length(markers) > 0) {
#       pdf(file.path(output_plots_dir, paste0("dotplot_", cell_type, "_markers.pdf")), width = 10, height = 6)
#       print(DotPlot(ROI_combined, features = markers) +
#               ggtitle(paste("Expression of", cell_type, "markers")) +
#               theme(axis.text.x = element_text(angle = 45, hjust = 1)))
#       dev.off()
#     }
#   }
# }


ROI_combined$manual_annotation <- dplyr::recode(as.character(ROI_combined$Xenium_snn_res.0.2),
                                                "0" = "Club cells",
                                                "1" = " Activated epithelial cells ",
                                                "2" = "Fibroblasts",
                                                "3" = "Endothelial Cells",
                                                "4" = "Smooth Muscle Cells",
                                                "5" = "Lymphatic Endothelial Cells",
                                                "6" = "Neuroendocrine Cells",
                                                "7" = "Macrophages")

# Générer un UMAP avec annotations manuelles et labels larges
pdf(file.path(output_plots_dir, "umap_manual_annotation_larger_labels.pdf"), width = 14, height = 10)
p <- DimPlot(ROI_combined, 
             reduction = "umap.harmony", 
             group.by = "manual_annotation",
             label = TRUE, 
             repel = TRUE, 
             pt.size = 0.5,
             label.size = 5) + 
  ggtitle("UMAP avec annotations manuelles des clusters") +
  theme_minimal() +
  theme(legend.position = "right",
        legend.text = element_text(size = 10),
        plot.title = element_text(face = "bold", size = 16))
print(p)
dev.off()

library(Seurat)
library(ggplot2)
library(dplyr)

# Extraire le numéro des clusters en numérique
ROI_combined$cluster_num <- as.numeric(as.character(ROI_combined$Xenium_snn_res.0.2))

# Créer une colonne combinée "numéro - nom" pour la légende
ROI_combined$cluster_label <- paste0(
  ROI_combined$cluster_num, " - ", ROI_combined$manual_annotation
)

# Obtenir les labels uniques, triés selon le numéro de cluster
labels_df <- unique(data.frame(
  cluster_num = ROI_combined$cluster_num,
  cluster_label = ROI_combined$cluster_label,
  stringsAsFactors = FALSE
))
labels_df <- labels_df[order(labels_df$cluster_num), ]
labels_ordered <- labels_df$cluster_label

# Mettre cluster_label en facteur avec ordre défini
ROI_combined$cluster_label <- factor(ROI_combined$cluster_label, levels = labels_ordered)

# Générer le plot UMAP avec légende combinée
pdf(file.path(output_plots_dir, "umap_clusters_numbers_names_ordered.pdf"), width = 14, height = 10)
p2 <- DimPlot(
  ROI_combined,
  reduction = "umap.harmony",
  group.by = "cluster_label",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.5,
  label.size = 5
) +
  ggtitle("UMAP : numéro et nom des clusters (légende ordonnée)") +
  theme_minimal() +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 16)
  )
print(p2)
dev.off()

message("UMAP avec numéros et noms de clusters généré dans : ", 
        file.path(output_plots_dir, "umap_clusters_numbers_names_ordered.pdf"))

#######################################################
#Cluster distribution by goup
#####################################################

# Créer un mapping numéro de cluster -> annotation manuelle
cluster_labels <- ROI_combined@meta.data %>%
  dplyr::select(Cluster = Xenium_snn_res.0.2, manual_annotation) %>%
  distinct() %>%
  arrange(as.numeric(as.character(Cluster)))

# Fusionner les labels dans cluster_prop_df pour affichage dans la légende
cluster_prop_df <- left_join(cluster_prop_df, cluster_labels, by = "Cluster")
cluster_prop_df$ClusterLabel <- paste0(cluster_prop_df$Cluster, " - ", cluster_prop_df$manual_annotation)



pdf(file.path(output_plots_dir, "cluster_distribution_by_group.pdf"), width = 12, height = 8)
print(
  ggplot(cluster_prop_df, aes(x = ClusterLabel, y = Proportion, fill = Group)) +
    geom_bar(stat = "identity", position = "dodge") +
    scale_fill_viridis_d() +
    labs(title = "Cluster Distribution by Group",
         x = "Cluster (Numéro - Annotation)", y = "Proportion (%)") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right")
)
dev.off()

library(ggplot2)
library(dplyr)
library(patchwork) # Pour combiner les plots

# Calculer les proportions par cluster et par condition
pie_data <- as.data.frame(table(ROI_combined$Xenium_snn_res.0.2, ROI_combined$group))
colnames(pie_data) <- c("Cluster", "Group", "Count")
pie_data <- pie_data %>%
  group_by(Group) %>%
  mutate(Proportion = Count / sum(Count) * 100)

# Générer un pie chart pour chaque condition
pie_list <- lapply(unique(pie_data$Group), function(g) {
  ggplot(pie_data %>% filter(Group == g), aes(x = "", y = Proportion, fill = Cluster)) +
    geom_col(width = 1, color = "white") +
    coord_polar(theta = "y") +
    scale_fill_viridis_d() +
    labs(title = paste("Répartition des clusters -", g), y = "Proportion (%)", x = NULL) +
    theme_void() +
    theme(legend.position = "right")
})

# Sauvegarder tous les pie charts dans un seul PDF
pdf(file.path(output_plots_dir, "pie_charts_clusters_by_condition.pdf"), width = 16, height = 6)
wrap_plots(pie_list, nrow = 1)
dev.off()

#########################################################

# Extraire metadata avec cluster principal et groupe
meta_df <- ROI_combined@meta.data %>%
  dplyr::select(cluster = manual_annotation, group)

# Table de contingence counts
table_counts <- table(meta_df$group, meta_df$cluster)
print(table_counts)

#############################################
# FISHER SUR CLUSTERS
#############################################

meta_df <- ROI_combined@meta.data %>%
  dplyr::select(cluster = manual_annotation, group)
table_counts <- table(meta_df$group, meta_df$cluster)
print(table_counts)

chisq_res <- chisq.test(table_counts)
print(chisq_res)

# Si effectif trop faible, Fisher :
if(any(chisq_res$expected < 5)){
  fisher_res <- fisher.test(table_counts)
  print(fisher_res)
}

chisq_res <- chisq.test(table_counts)
print(chisq_res)

for(cluster_annot in unique(meta_df$cluster)) {
  tbl <- table(meta_df$group, meta_df$cluster == cluster_annot)
  if (any(tbl < 5)) {
    fisher_res <- fisher.test(tbl)
    print(paste("Fisher test for cluster", cluster_annot))
    print(fisher_res)
  } else {
    chisq_res <- chisq.test(tbl)
    print(paste("Chi2 test for cluster", cluster_annot))
    print(chisq_res)
  }
}

prop_table <- prop.table(table(meta_df$group, meta_df$cluster), margin = 1) * 100
barplot(t(prop_table), beside = TRUE, legend = colnames(prop_table),
        col = viridis::viridis(ncol(prop_table)), ylab = "Proportion (%)")


# Définir le chemin et le nom du fichier de sortie
pdf(file.path(output_plots_dir, "barplot_proportions_clusters.pdf"), width = 10, height = 8)
barplot(
  t(prop_table),
  beside = TRUE,
  legend = colnames(prop_table),
  col = viridis::viridis(ncol(prop_table)),
  ylab = "Proportion (%)"
)
dev.off()

#############################################
# SOUS-CLUSTERISATION DES POPULATIONS SPÉCIFIQUES
#############################################

# ============================
# 1. SOUS-CLUSTERISATION DES SMOOTH MUSCLE CELLS (Cluster 4)
# ============================
message("Sous-clusterisation du cluster 4 : Smooth Muscle Cells")

# Sélectionner le cluster 4
Idents(ROI_combined) <- "Xenium_snn_res.0.2"
smooth_muscle_cells <- subset(ROI_combined, idents = "4")

# Prétraitement
smooth_muscle_cells <- NormalizeData(smooth_muscle_cells,normalization.method = "LogNormalize")
smooth_muscle_cells <- FindVariableFeatures(smooth_muscle_cells, selection.method = "vst", nfeatures = 1000)
smooth_muscle_cells <- ScaleData(smooth_muscle_cells)
smooth_muscle_cells <- RunPCA(smooth_muscle_cells, npcs = optimal_pcs, verbose = FALSE)

# Sous-clustering
smooth_muscle_cells <- FindNeighbors(smooth_muscle_cells, dims = 1:17)
smooth_muscle_cells <- FindClusters(smooth_muscle_cells, resolution = 0.2)
smooth_muscle_cells <- RunUMAP(smooth_muscle_cells, dims = 1:17, verbose = FALSE)

# Visualisation UMAP
pdf(file.path(output_plots_dir, "0.2dimplot_smooth_muscle_cells.pdf"), width = 10, height = 8)
print(DimPlot(smooth_muscle_cells, reduction = "umap", label = TRUE) +
        ggtitle("Sous-clusterisation du cluster 4 - Smooth Muscle Cells"))
dev.off()

# UMAP split by group
pdf(file.path(output_plots_dir, "0.2umap_smooth_muscle_cells_by_condition.pdf"), width = 12, height = 8)
print(DimPlot(smooth_muscle_cells, reduction = "umap", split.by = "group", label = TRUE, pt.size = 1) +
        ggtitle("Sous-clusterisation des cellules musculaires lisses par condition") +
        theme_minimal() +
        theme(legend.position = "right", plot.title = element_text(face = "bold", size = 16)))
dev.off()

# Analyse différentielle des sous-clusters
Idents(smooth_muscle_cells) <- smooth_muscle_cells@meta.data$seurat_clusters
markers_diff_smc <- FindAllMarkers(smooth_muscle_cells, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers_diff_smc, file = file.path(output_csv_dir, "0.2smooth_muscle_cells_subcluster_diff_markers.csv"), row.names = FALSE)

# DotPlot des top marqueurs
top_markers_smc <- markers_diff_smc %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC)
pdf(file.path(output_plots_dir, "0.2dotplot_diff_smc_markers_subclusters.pdf"), width = 10, height = 8)
print(DotPlot(smooth_muscle_cells, features = unique(top_markers_smc$gene)) +
        ggtitle("Top marqueurs différentiels par sous-cluster\n(des Smooth Muscle Cells)") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        coord_flip())
dev.off()

# Annotation manuelle (à adapter selon tes résultats)
smooth_muscle_cells$subcluster_annotation <- dplyr::recode(as.character(Idents(smooth_muscle_cells)),
                                                           "0" = "Contractile SMCs",
                                                           "1" = "Secretory SMCs"
                                                           # Ajoute d'autres sous-types si besoin
)

# UMAP annoté
pdf(file.path(output_plots_dir, "0.2umap_smooth_muscle_subclusters_annotated.pdf"), width = 10, height = 8)
print(DimPlot(smooth_muscle_cells, reduction = "umap", group.by = "subcluster_annotation", label = TRUE, pt.size = 1.2) +
        ggtitle("UMAP - Annotation des sous-clusters de Smooth Muscle Cells") +
        scale_color_viridis(discrete = TRUE, option = "plasma") +
        theme_minimal() +
        theme(legend.position = "right", plot.title = element_text(face = "bold", size = 16)))
dev.off()

# Export expression moyenne et ncount par sous-cluster/condition
smooth_muscle_cells$smc_subcluster_num_condition <- paste(smooth_muscle_cells$seurat_clusters, smooth_muscle_cells$group, sep = "_")
Idents(smooth_muscle_cells) <- "smc_subcluster_num_condition"
avg_expression_smc_subclusters_num <- AverageExpression(smooth_muscle_cells, assays = "Xenium", slot = "data")
write.csv(avg_expression_smc_subclusters_num$Xenium, file = file.path(output_csv_dir, "0.2avg_gene_expression_by_SMC_numeric_subcluster_condition.csv"), row.names = TRUE)
write.csv(as.data.frame(table(smooth_muscle_cells$smc_subcluster_num_condition)),
          file = file.path(output_csv_dir, "0.2ncount_by_smc_subcluster_condition.csv"), row.names = FALSE)

# Violin plot et feature plot pour le cluster 5 qu'on suppose être des cellules musculaires lisses
# Créer un sous-ensemble correspondant au cluster 5
cluster4_obj <- subset(ROI_combined, idents = "4")

# FeaturePlot pour le cluster 5 (par exemple avec la liste smc_genes)
pdf(file.path(output_plots_dir, "featureplot_cluster2.pdf"), width = 12, height = 8)
FeaturePlot(cluster4_obj, features = smc_genes,
            reduction = "umap.harmony", ncol = 3,
            order = TRUE, min.cutoff = "q10", max.cutoff = "q90") +
  ggtitle("Feature Plot - Cluster 2")
dev.off()

# ViolinPlot pour le cluster 2 (par exemple avec la liste smc_genes)
pdf(file.path(output_plots_dir, "vlnplot_cluster2.pdf"), width = 12, height = 8)
VlnPlot(cluster4_obj, features = smc_genes, group.by = "group", pt.size = 0.1, ncol = 3) +
  ggtitle("Violin Plot - Cluster 2")
dev.off()


# Inspect current subcluster_annotation values
unique(smooth_muscle_cells$subcluster_annotation)

# If they contain "_", extract only the subcluster ID ("0" or "1") before "_"
smooth_muscle_cells$subcluster_id <- sapply(strsplit(as.character(smooth_muscle_cells$subcluster_annotation), "_"), `[`, 1)

# Then recode to meaningful labels
smooth_muscle_cells$subcluster_annotation_clean <- dplyr::recode(
  smooth_muscle_cells$subcluster_id,
  "0" = "Contractile SMCs",
  "1" = "Secretory SMCs"
)

# Now run the table
table_counts <- table(smooth_muscle_cells$group, smooth_muscle_cells$subcluster_annotation_clean)
print(table_counts)


##############################  FISHER FOR PROPOTION ################

chisq_res <- chisq.test(table_counts)
print(chisq_res)

# If any expected counts are < 5, use Fisher's exact test
if(any(chisq_res$expected < 5)){
  fisher_res <- fisher.test(table_counts)
  print(fisher_res)
}

fisher.test(table_counts[c("CTL", "Asthma"), ])
fisher.test(table_counts[c("CTL", "Asthma_M1"), ])
fisher.test(table_counts[c("Asthma", "Asthma_M1"), ])


prop_table <- prop.table(table_counts, margin = 1) * 100
print(round(prop_table, 2))

library(ggplot2)
library(dplyr)
library(tidyr)

# Assuming 'table_counts' exists and looks like:
#            Contractile SMCs Secretory SMCs
# CTL                  433            112
# Asthma               184            287
# Asthma_M1            368            130

# Convert the contingency table to data frame for ggplot
df_long <- as.data.frame(table_counts) %>%
  dplyr::rename(Group = Var1, Subpopulation = Var2, Count = Freq) %>%
  group_by(Group) %>%
  mutate(Proportion = Count / sum(Count) * 100) %>%
  ungroup()

# Define output PDF filename and path (adjust your directory as needed)
output_pdf <- file.path(output_plots_dir, "smc_subpopulation_proportions_by_condition.pdf")

# Save the plot as PDF
pdf(output_pdf, width = 10, height = 7)

ggplot(df_long, aes(x = Group, y = Proportion, fill = Subpopulation)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_viridis_d(option = "plasma") +
  theme_minimal() +
  labs(title = "Proportion of SMC Subpopulations Across Conditions",
       x = "Condition",
       y = "Proportion (%)",
       fill = "SMC Subpopulation") +
  theme(text = element_text(size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

dev.off()

pdf(file.path(output_plots_dir, 'smc_subpopulations_proportions_side_by_side.pdf'),
    width = 15, height = 8)

# Augmenter la marge gauche pour afficher complètement le label vertical
par(mar = c(5, 7, 4, 2) + 0.1)  
# mar = c(bottom, left, top, right)

barplot(prop_table,
        beside = TRUE,
        col = c("steelblue", "darkred", "forestgreen"),
        legend.text = rownames(prop_table),
        args.legend = list(x = "topright", bty = "n", cex = 2, text.font = 2), # légende grande + gras
        main = "Proportions of SMC subpopulations by group",
        ylab = "Proportion (%)",
        xlab = "Subpopulations of SMC",
        ylim = c(0, 100),
        cex.names = 1.8,   # noms de l'axe X plus grands
        cex.axis = 1.6,    # chiffres des axes plus grands
        cex.lab = 2,       # titres des axes plus grands
        cex.main = 2.2,    # titre principal plus grand
        font.lab = 2,      # titres axes en gras
        font.axis = 2,     # chiffres axes en gras
        font.main = 2,     # titre principal en gras
        las = 1)           # labels Y horizontaux

dev.off()


###################### DESEQ2

library(DESeq2)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(pheatmap)

# Assurez-vous d'avoir les comptes bruts d'expression (counts) dans votre assay (ex: "Xenium")

# Création de pseudobulk: agrégation des comptes par groupe (ex: groupe "Asthma" vs "CTL")

count_data <- GetAssayData(ROI_combined, assay = "Xenium", slot = "counts")

# Sampling par condition, ici pour simplifier par "group"
samples <- ROI_combined$group
samples <- factor(samples, levels = c("CTL", "Asthma"))  # adapter

# Somme des comptes par gène par groupe (ici simplifié, mieux faire pour plusieurs samples)

# Ici une simple agrégation par condition en sommant (exemple très simplifié)
pseudobulk_counts <- sapply(levels(samples), function(g) {
  rowSums(count_data[, which(samples == g), drop=FALSE])
})

# Préparer colData pour DESeq2
col_data <- data.frame(condition = factor(c("CTL", "Asthma")))

# Créer objet DESeq2
dds <- DESeqDataSetFromMatrix(countData = pseudobulk_counts,
                              colData = col_data,
                              design = ~ condition)

# Normaliser et faire test DE
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "Asthma", "CTL"))

# Mise en forme résultats
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

# Sauvegarder CSV DESeq2 complet
write.csv(res_df, file = file.path(output_csv_dir, "deseq2_asthma_vs_ctl.csv"), row.names = FALSE)

# Volcanoplot DESeq2
volcano_plot <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(alpha = 0.4, aes(color = padj < 0.05)) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = subset(res_df, padj < 0.05 & abs(log2FoldChange) > 2),
                  aes(label = gene), size = 3, max.overlaps = 10) +
  theme_minimal() +
  ggtitle("Volcanoplot DESeq2 Asthma vs CTL")

pdf(file.path(output_plots_dir, "deseq2_volcano_plot.pdf"), width = 8, height = 6)
print(volcano_plot)
dev.off()

###############################

# Assay actif (ex: "Xenium")
DefaultAssay(ROI_combined) <- "Xenium"
Idents(ROI_combined) <- "group"

# Analyse avec findMarkers (Wilcoxon par défaut)
markers_seurat <- FindMarkers(ROI_combined,
                              ident.1 = "Asthma",
                              ident.2 = "CTL",
                              logfc.threshold = 0,
                              min.pct = 0,
                              only.pos = FALSE)

markers_seurat$gene <- rownames(markers_seurat)

write.csv(markers_seurat, file = file.path(output_csv_dir, "findmarkers_asthma_vs_ctl.csv"), row.names = FALSE)

# Volcanoplot FindMarkers
volcano_plot_seurat <- ggplot(markers_seurat, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(alpha = 0.4, aes(color = p_val_adj < 0.05)) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "blue")) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = subset(markers_seurat, p_val_adj < 0.05 & abs(avg_log2FC) > 1),
                  aes(label = gene), size = 3, max.overlaps = 10) +
  theme_minimal() +
  ggtitle("Volcanoplot FindMarkers Asthma vs CTL")

pdf(file.path(output_plots_dir, "findmarkers_volcano_plot.pdf"), width = 8, height = 6)
print(volcano_plot_seurat)
dev.off()

# Heatmap des top gènes différentiel (ex: top 20)
top_genes <- markers_seurat %>%
  arrange(p_val_adj) %>%
  head(20) %>%
  pull(gene)

pdf(file.path(output_plots_dir, "findmarkers_top_genes_heatmap.pdf"), width = 10, height = 7)
print(DoHeatmap(ROI_combined, features = top_genes, group.by = "group") +
        ggtitle("Top DE genes heatmap - FindMarkers"))
dev.off()



# ============================
# 1. SOUS-CLUSTERISATION DES FIBROBLASTS (Cluster 2)
# ============================
message("Sous-clusterisation du cluster 2 : Fibroblasts")

# Sélectionner le cluster 2
Idents(ROI_combined) <- "Xenium_snn_res.0.2"
fibroblasts <- subset(ROI_combined, idents = "2")

# Prétraitement
fibroblasts <- NormalizeData(fibroblasts, normalization.method = "LogNormalize")
fibroblasts <- FindVariableFeatures(fibroblasts, selection.method = "vst", nfeatures = 1000)
fibroblasts <- ScaleData(fibroblasts)
fibroblasts <- RunPCA(fibroblasts, npcs = optimal_pcs, verbose = FALSE)

# Sous-clustering
fibroblasts <- FindNeighbors(fibroblasts, dims = 1:17)
fibroblasts <- FindClusters(fibroblasts, resolution = 0.2)
fibroblasts <- RunUMAP(fibroblasts, dims = 1:17, verbose = FALSE)

# Visualisation UMAP principale
pdf(file.path(output_plots_dir, "0.2dimplot_fibroblasts.pdf"), width = 10, height = 8)
print(DimPlot(fibroblasts, reduction = "umap", label = TRUE) +
        ggtitle("Sous-clusterisation du cluster 2 - Fibroblasts"))
dev.off()

# UMAP split par condition
pdf(file.path(output_plots_dir, "0.2umap_fibroblasts_by_condition.pdf"), width = 12, height = 8)
print(DimPlot(fibroblasts, reduction = "umap", split.by = "group", label = TRUE, pt.size = 1) +
        ggtitle("Sous-clusterisation des Fibroblasts par condition") +
        theme_minimal() +
        theme(legend.position = "right", plot.title = element_text(face = "bold", size = 16)))
dev.off()

# Analyse différentielle des sous-clusters
Idents(fibroblasts) <- fibroblasts@meta.data$seurat_clusters
markers_diff_fibro <- FindAllMarkers(fibroblasts, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers_diff_fibro, file = file.path(output_csv_dir, "0.2fibroblasts_subcluster_diff_markers.csv"), row.names = FALSE)

# DotPlot des top marqueurs
top_markers_fibro <- markers_diff_fibro %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC)
pdf(file.path(output_plots_dir, "0.2dotplot_diff_fibro_markers_subclusters.pdf"), width = 10, height = 8)
print(DotPlot(fibroblasts, features = unique(top_markers_fibro$gene)) +
        ggtitle("Top marqueurs différentiels par sous-cluster\n(des Fibroblasts)") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        coord_flip())
dev.off()

# Annotation manuelle (à adapter selon résultats des marqueurs)
# Exemple : remplacer par vos annotations réelles
fibroblasts$subcluster_annotation <- dplyr::recode(as.character(Idents(fibroblasts)),
                                                   "0" = "Inflammatory myofibroblasts",
                                                   "1" = "Secretory myofibroblasts",
                                                   "2" = "Inflammatory Fibroblasts",
                                                   "3" = "Contractile Fibroblasts"

)

# UMAP annoté
pdf(file.path(output_plots_dir, "0.2umap_fibroblasts_subclusters_annotated.pdf"), width = 10, height = 8)
print(DimPlot(fibroblasts, reduction = "umap", group.by = "subcluster_annotation", label = TRUE, pt.size = 1.2) +
        ggtitle("UMAP - Annotation des sous-clusters de Fibroblasts") +
        scale_color_viridis(discrete = TRUE, option = "plasma") +
        theme_minimal() +
        theme(legend.position = "right", plot.title = element_text(face = "bold", size = 16)))
dev.off()

# Export expression moyenne et nombre de cellules par sous-cluster/condition
fibroblasts$subcluster_num_condition <- paste(fibroblasts$seurat_clusters, fibroblasts$group, sep = "_")
Idents(fibroblasts) <- "subcluster_num_condition"
avg_expression_fibro_subclusters <- AverageExpression(fibroblasts, assays = "Xenium", slot = "data")
write.csv(avg_expression_fibro_subclusters$Xenium, file = file.path(output_csv_dir, "0.2avg_gene_expression_by_fibro_numeric_subcluster_condition.csv"), row.names = TRUE)
write.csv(as.data.frame(table(fibroblasts$subcluster_num_condition)),
          file = file.path(output_csv_dir, "0.2ncount_by_fibro_subcluster_condition.csv"), row.names = FALSE)

# Préparation table des comptes par groupe et sous-cluster annoté (nettoyage labels si besoin)
# Nettoyage labels si incluant "_"
fibroblasts$subcluster_id <- sapply(strsplit(as.character(fibroblasts$subcluster_annotation), "_"), `[`, 1)
fibroblasts$subcluster_annotation_clean <- dplyr::recode(
  fibroblasts$subcluster_id,
  "0" = "Inflammatory myofibroblasts",
  "1" = "Secretory myofibroblasts",
  "2" = "Inflammatory Fibroblasts",
  "3" = "Contractile Fibroblasts"
)

# Table de contingence
table_counts_fibro <- table(fibroblasts$group, fibroblasts$subcluster_annotation_clean)
print(table_counts_fibro)


############################## TESTS STATISTIQUES ###########################

chisq_res_fibro <- chisq.test(table_counts_fibro)
print(chisq_res_fibro)

if (any(chisq_res_fibro$expected < 5)) {
  fisher_res_fibro <- fisher.test(table_counts_fibro)
  print(fisher_res_fibro)
}

fisher.test(table_counts_fibro[c("CTL", "Asthma"), ])
fisher.test(table_counts_fibro[c("CTL", "Asthma_M1"), ])
fisher.test(table_counts_fibro[c("Asthma", "Asthma_M1"), ])

# Calcul proportions (%)
prop_table_fibro <- prop.table(table_counts_fibro, margin = 1) * 100
print(round(prop_table_fibro, 2))

# Conversion en dataframe long pour ggplot
df_long_fibro <- as.data.frame(table_counts_fibro) %>%
  dplyr::rename(Group = Var1, Subpopulation = Var2, Count = Freq) %>%
  group_by(Group) %>%
  mutate(Proportion = Count / sum(Count) * 100) %>%
  ungroup()

# Nom du fichier de sortie PDF
output_pdf_fibro <- file.path(output_plots_dir, "fibroblast_subpopulation_proportions_by_condition.pdf")

# Graphique proportions barplots empilés avec axe Y étendu
pdf(output_pdf_fibro, width = 10, height = 7)

ggplot(df_long_fibro, aes(x = Group, y = Proportion, fill = Subpopulation)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_viridis_d(option = "plasma") +
  theme_minimal() +
  labs(title = "Proportion of Fibroblast Subpopulations Across Conditions",
       x = "Condition",
       y = "Proportion (%)",
       fill = "Fibroblast Subpopulation") +
  theme(text = element_text(size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  coord_cartesian(ylim = c(0, 110))   # <-- Allongement axe Y à 110%

dev.off()

