# scRNA_annotation
scRNA analysis
# ==============================================================================
# 0. Environment Setup & Dependencies
# ==============================================================================
options(timeout = 600)

# Auto-install dependencies if missing
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("BPCells", quietly = TRUE)) remotes::install_github("bnprks/BPCells/r", upgrade="never", quiet=TRUE)
if (!requireNamespace("scMayoMap", quietly = TRUE)) remotes::install_github("chloelulu/scMayoMap", upgrade="never", quiet=TRUE)
if (!requireNamespace("tidyr", quietly = TRUE)) install.packages("tidyr")

library(Seurat)
library(BPCells)
library(dplyr)
library(Matrix)
library(data.table)
library(ggplot2)
library(scMayoMap)
library(tidyr)

# Define Paths
base_dir <- "/kaggle/input/tamoxifen-diff" 
bp_storage_dir <- "/kaggle/working/bpcells_storage"
master_metadata_file <- "/kaggle/working/master_metadata_cache.csv"

# Clean previous temporary files to ensure a fresh start
if (dir.exists(bp_storage_dir)) unlink(bp_storage_dir, recursive = TRUE)
if (file.exists(master_metadata_file)) file.remove(master_metadata_file)
dir.create(bp_storage_dir)

group_info <- list(male_no = "No_Tamoxifen", male_tamoxifen = "Tamoxifen")

message("🚀 Environment ready. Starting the improved pipeline...")

# ==============================================================================
# 1. Data Processing (Smart Stream Processing)
# ==============================================================================
# Check input directory
if (!dir.exists(base_dir)) stop("❌ Input data not found! Please check Kaggle input paths.")

for (group_folder in names(group_info)) {
    group_name <- group_info[[group_folder]]
    group_path <- file.path(base_dir, group_folder)
    
    # Tolerance check: look in subdirectories if not found
    if (!dir.exists(group_path)) {
        all_dirs <- list.dirs(base_dir, recursive = TRUE)
        match <- grep(group_folder, all_dirs, value=TRUE)
        if(length(match) > 0) group_path <- match[1] else next
    }
    
    sample_folders <- list.dirs(group_path, full.names = FALSE, recursive = FALSE)
    sample_folders <- sample_folders[sample_folders != ""]
    
    for (sample_id in sample_folders) {
        full_sample_id <- paste(group_folder, sample_id, sep = "_")
        sample_dir <- file.path(group_path, sample_id)
        sample_bp_path <- file.path(bp_storage_dir, full_sample_id)
        
        message(paste(" -> Processing sample:", full_sample_id))
        
        # Smart file search (recursive)
        all_files <- list.files(sample_dir, recursive = TRUE, full.names = TRUE)
        mtx_path <- grep("matrix\\.mtx|\\.mtx$", all_files, value = TRUE, ignore.case = TRUE)[1]
        genes_path <- grep("genes|features", all_files, value = TRUE, ignore.case = TRUE)
        # Prefer CSV if multiple gene files found
        if(length(genes_path)>1) genes_path <- grep("csv", genes_path, value=TRUE)[1] else genes_path <- genes_path[1]
        meta_path <- grep("metadata", all_files, value = TRUE, ignore.case = TRUE)[1]
        
        if (is.na(mtx_path) || is.na(genes_path) || is.na(meta_path)) { 
            message("    ⚠️ Missing files, skipping."); next 
        }
        
        tryCatch({
            # A. Process Metadata
            meta <- data.table::fread(meta_path, header = TRUE, data.table = FALSE)
            new_cell_names <- paste0(full_sample_id, "_", meta[,1])
            meta$CellID <- new_cell_names
            meta <- meta[,-1, drop=FALSE]
            meta$condition <- group_name
            meta$sample_id <- full_sample_id
            meta[] <- lapply(meta, as.character)
            
            is_first <- !file.exists(master_metadata_file)
            data.table::fwrite(meta, file = master_metadata_file, append = !is_first, col.names = is_first)
            
            # B. Process Matrix (Convert to BPCells on disk)
            if (!dir.exists(sample_bp_path)) {
                con <- if(grepl("\\.gz$", mtx_path)) gzfile(mtx_path) else file(mtx_path)
                head_lines <- readLines(con, n = 3); close(con)
                dims <- as.numeric(strsplit(trimws(head_lines[length(head_lines)]), "\\s+")[[1]])
                
                genes <- data.table::fread(genes_path, header = FALSE, data.table = FALSE)
                if(nrow(genes) == dims[1]+1 || nrow(genes) == dims[2]+1) genes <- genes[-1,,drop=FALSE]
                gene_names <- make.unique(as.character(if(ncol(genes)>1) genes[,2] else genes[,1]))
                
                dt <- data.table::fread(mtx_path, skip = 3, header = FALSE)
                raw_counts <- Matrix::sparseMatrix(i=dt[[1]], j=dt[[2]], x=dt[[3]], dims=c(dims[1], dims[2]))
                rm(dt); gc()
                
                if (length(gene_names) == dims[1]) {
                    rownames(raw_counts) <- gene_names
                    colnames(raw_counts) <- new_cell_names
                } else {
                    raw_counts <- t(raw_counts)
                    rownames(raw_counts) <- gene_names
                    colnames(raw_counts) <- new_cell_names
                }
                
                raw_counts <- as(raw_counts, "dgCMatrix")
                write_matrix_dir(mat = raw_counts, dir = sample_bp_path)
                rm(raw_counts, genes); gc()
            }
        }, error = function(e) message(paste("❌ Error:", e$message)))
    }
}

# ==============================================================================
# 2. Analysis Pipeline (Improved Parameters)
# ==============================================================================
message("\n✅ Data processing complete. Starting analysis...")
valid_bp_dirs <- list.dirs(bp_storage_dir, full.names = TRUE, recursive = FALSE)
if (length(valid_bp_dirs) == 0) stop("❌ Data conversion failed! Check input paths.")

matrix_list <- lapply(valid_bp_dirs, open_matrix_dir)
combined_counts <- do.call(cbind, matrix_list)

all_metadata <- data.table::fread(master_metadata_file, data.table = FALSE)
rownames(all_metadata) <- all_metadata$CellID
all_metadata$CellID <- NULL
common_cells <- intersect(colnames(combined_counts), rownames(all_metadata))
all_metadata <- all_metadata[common_cells, , drop=FALSE]

message(" -> Creating Seurat Object...")
sc_obj <- CreateSeuratObject(counts = combined_counts, meta.data = all_metadata)

message(" -> Filtering and Normalizing...")
sc_obj[["percent.mt"]] <- PercentageFeatureSet(sc_obj, pattern = "^mt-")
sc_obj <- subset(sc_obj, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 10)

sc_obj <- NormalizeData(sc_obj)

# ✨ Improvement 1: Increase Features to 3000 for better separation
message(" -> Finding Variable Features (n=3000)...")
sc_obj <- FindVariableFeatures(sc_obj, nfeatures = 3000)

sc_obj <- ScaleData(sc_obj)
sc_obj <- RunPCA(sc_obj, verbose = FALSE)
sc_obj <- FindNeighbors(sc_obj, dims = 1:20)
sc_obj <- FindClusters(sc_obj, resolution = 0.5)

# ✨ Improvement 2: Adjust UMAP parameters (n.neighbors=50, min.dist=0.3)
message(" -> Running UMAP (Optimized for separation)...")
sc_obj <- RunUMAP(sc_obj, dims = 1:20, n.neighbors = 50, min.dist = 0.3)

# ==============================================================================
# 3. Annotation (scMayoMap) & Name Mapping
# ==============================================================================
message(" -> Calculating Markers and Annotating...")
all.markers <- FindAllMarkers(sc_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
obj_scmm <- scMayoMap(data = all.markers, tissue = "adipose tissue")

message(" -> Applying Name Mapping...")
name_mapping <- c(
    "Adipose-derived stem cell" = "ASPC", "Stromal cell" = "ASPC",
    "Mesothelial cell" = "Mesothelial", "Endothelial cell" = "Endothelial",
    "Macrophage" = "Macrophage", "Monocyte" = "Macrophage",
    "Luminal epithelial cell" = "Male_Epithelial", "Epithelial cell" = "Male_Epithelial",
    "B cell" = "B", "T cell" = "T/NK", "NK cell" = "T/NK", "Dendritic cell" = "DC"
)
anno_df <- obj_scmm$res
anno_df$clean_name <- gsub(";.*", "", anno_df$celltype)
anno_df$final_identity <- sapply(anno_df$clean_name, function(x) {
    if (x %in% names(name_mapping)) return(name_mapping[[x]]) else return(x)
})
cluster_to_type <- setNames(anno_df$final_identity, as.character(anno_df$cluster))
sc_obj <- RenameIdents(sc_obj, cluster_to_type)

target_levels <- c("ASPC", "Mesothelial", "Endothelial", "Macrophage", "Male_Epithelial", "B", "T/NK", "DC")
existing_levels <- target_levels[target_levels %in% unique(Idents(sc_obj))]
if(length(existing_levels) > 0) Idents(sc_obj) <- factor(Idents(sc_obj), levels = existing_levels)

# ==============================================================================
# 4. Final Plotting (Vivid Colors & Error-Free)
# ==============================================================================
message("🚀 Generating final plots...")

# A. Data Preparation
features_list <- list(
    "ASPC" = c("Pdgfra", "Dlk1", "Ly6a", "Cd34", "Col1a1"),
    "Mesothelial" = c("Msln", "Wt1", "Upk3b", "Cdh11"),
    "Endothelial" = c("Pecam1", "Cdh5", "Flt1", "Eng"),
    "Macrophage" = c("Adgre1", "Cd68", "C1qa", "Lyz2"),
    "Male_Epithelial" = c("Epcam", "Krt19", "Krt8"),
    "B" = c("Cd79a", "Ms4a1", "Cd19"),
    "T/NK" = c("Cd3e", "Nkg7", "Gnly"),
    "DC" = c("H2-Aa", "Cd74", "Cst3")
)
flat_features <- unique(unlist(features_list))
valid_features <- flat_features[flat_features %in% rownames(sc_obj)]

# Vivid Colors
my_cols <- c("ASPC"="#F8766D", "Mesothelial"="#D39200", "Endothelial"="#93AA00", 
             "Macrophage"="#00BA38", "Male_Epithelial"="#00C19F", "B"="#00B9E3", 
             "T/NK"="#619CFF", "DC"="#DB72FB")

# B. Plot UMAP (Improvement 3: Larger Point Size)
message(" -> Plotting UMAP...")
# Force rename cells to ensure unique IDs for plotting
sc_obj <- RenameCells(sc_obj, new.names = paste0("Cell_", 1:ncol(sc_obj)))

# pt.size increased to 0.8 for vividness
p1 <- DimPlot(sc_obj, reduction = "umap", label = TRUE, label.size = 5, pt.size = 0.8, cols = my_cols) + 
      ggtitle("Annotated UMAP (Vivid & Separated)") + theme(plot.title = element_text(hjust=0.5))

p2 <- DimPlot(sc_obj, reduction = "umap", split.by = "sample_id", ncol = 3, pt.size = 0.5, cols = my_cols) + 
      ggtitle("Split by Sample") + NoLegend() + theme(plot.title = element_text(hjust=0.5))

# C. Manual DotPlot Calculation (To avoid Seurat internal errors)
message(" -> Calculating DotPlot data manually...")
mat <- as.matrix(GetAssayData(sc_obj, layer = "data")[valid_features, ])
clusters <- Idents(sc_obj)
df <- as.data.frame(t(mat))
df$Cluster <- clusters

plot_data <- df %>%
  tidyr::pivot_longer(cols = -Cluster, names_to = "Gene", values_to = "Expression") %>%
  group_by(Cluster, Gene) %>%
  summarise(
    AvgExp = mean(expm1(Expression)), 
    PctExp = sum(Expression > 0) / n() * 100, 
    .groups = 'drop'
  ) %>%
  group_by(Gene) %>%
  mutate(AvgExpScaled = scale(AvgExp)) %>%
  ungroup()

plot_data$Cluster <- factor(plot_data$Cluster, levels = rev(existing_levels))
plot_data$Gene <- factor(plot_data$Gene, levels = valid_features)

# D. Draw DotPlot
message(" -> Generating DotPlot...")
p3 <- ggplot(plot_data, aes(x = Gene, y = Cluster)) +
  geom_point(aes(size = PctExp, color = AvgExpScaled)) +
  # Using Blue-White-Red gradient for high contrast
  scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  scale_size(range = c(0, 7)) + 
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black")
  ) +
  labs(x = "Features", y = "Identity", size = "% Expressed", color = "Scaled Avg Exp")

# E. Save Results
message(" -> Saving PDF...")
pdf("/kaggle/working/Final_Vivid_English_Results.pdf", width = 16, height = 20)
print(p1)
print(p2)
print(p3)
dev.off()

message("🎉🎉🎉 All tasks completed! Please download 'Final_Vivid_English_Results.pdf'.")
