# =============================================================================
# Project: Human Kidney Atlas v2
# Consortia: HuBMAP and Kidney Precision Medicine Project (KPMP)
#
# Workflow: scMEGA–CellOracle Regulatory Network and Perturbation Analysis
#
# Original author and developer: Debora L Gisch, PhD
#
# Affiliation: Indiana University School of Medicine
#              Department of Medicine
#              Division of Clinical Pharmacology
#
# ORCID: https://orcid.org/0000-0001-9087-4585
#
# Contact:
#   dgisch@iu.edu
#   debora.gisch@gmail.com
#
# Research group: Michael T. Eadon Laboratory
#
# Associated preprint:
#   Cellular and Spatial Drivers of Unresolved Injury and Functional Decline in the Human Kidney
#   bioRxiv DOI: https://doi.org/10.1101/2025.09.26.678707 
# =============================================================================

# Script: 01_scMEGA_to_CellOracle.R
#
# Purpose:
#   Extract scMEGA-derived regulatory interactions and convert the
#   Seurat object into CellOracle-compatible inputs.
#
# Input:
#   - scMEGA Seurat object (.RDA)
#
# Output:
#   - AnnData object (.h5ad)
#   - Base gene regulatory network (.csv)

# scMEGA to CellOracle | aPT-S1-2
library(scMEGA)
library(Seurat)
library(Signac)
library(BPCells)
library(data.table)

# Parameters
base_dir <- Sys.getenv("CELLO_DATA_DIR", "/data1/Gisch_Docs/atlas_v2")
input_folder <- file.path(base_dir, "data")
input_snRNA <- paste0(base_dir, "/data/full_kidney_count_set_0424/")
b.inputpath <- paste0(base_dir, "/atlas_frag/")

j <- "scMEGA_aPT-S1-2_Trajectory_GRN_0424-newData.RDA"
grn <- "aPT-S1-2"
name <- paste0("scMEGA_", grn, "_Trajectory_GRN")
i <- "Trajectory"

output_folder <- file.path(base_dir, "atlasv2h5ad")
grn_folder <- file.path(base_dir, "GRN")
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(grn_folder, recursive = TRUE, showWarnings = FALSE)

python <- Sys.getenv("RETICULATE_PYTHON", path.expand("~/.virtualenvs/r-reticulate_3p10_v0/bin/python"))
Sys.setenv(RETICULATE_PYTHON = python)
reticulate::use_python(python, required = TRUE)

if (any(file.exists(c(
  file.path(output_folder, paste0(name, ".h5ad")),
  file.path(grn_folder, paste0(grn, "_scMEGA_base_GRN_dataframe.csv"))
)))) stop("Input files already exist. Back up or use a separate CELLO_DATA_DIR.")

# 1. AnnData
load(file.path(input_folder, j))
obj@assays[["RNA"]]@layers[["data"]]@matrix@matrix@matrix@matrix@matrix@matrix@dir <- input_snRNA
obj@assays[["RNA"]]@layers[["counts"]]@matrix@matrix@dir <- input_snRNA

obj[["RNA3"]] <- as(object = obj[["RNA"]], Class = "Assay")
obj[["RNA5"]] <- obj[["RNA"]]
obj[["RNA"]] <- obj[["RNA3"]]
DefaultAssay(obj) <- "RNA"

obj@meta.data[["v1_barcode"]] <- NULL
obj@meta.data[["v2.subclass.int"]] <- NULL

adata <- sceasy::convertFormat(
  obj, from = "seurat", to = "anndata",
  main_layer = "counts", drop_single_values = FALSE,
  outFile = file.path(output_folder, paste0(name, ".h5ad"))
)

DefaultAssay(obj) <- "ATAC"
frags <- Fragments(obj)
for (k in seq_along(frags)) {
  split_result <- stringr::str_split(frags[[k]]@path, pattern = "/", simplify = TRUE)
  frags[[k]] <- UpdatePath(frags[[k]], new.path = paste0(b.inputpath, split_result[8]))
}
Fragments(obj) <- NULL
Fragments(obj) <- frags

# 2. Extract scMEGA GRN
res <- SelectTFs(object = obj, return.heatmap = TRUE, trajectory.name = i)
df.cor <- res$tfs
df.cor$TF <- rownames(df.cor)

res <- SelectGenes(object = obj, labelTop1 = 0, labelTop2 = 0, trajectory.name = i)
df.p2g <- res$p2g

tf.gene.cor <- GetTFGeneCorrelation(
  object = obj, tf.use = df.cor$tfs,
  gene.use = unique(df.p2g$gene), tf.assay = "chromvar",
  gene.assay = "RNA", trajectory.name = i
)

motif.matching <- obj@assays$ATAC@motifs@data
colnames(motif.matching) <- obj@assays$ATAC@motifs@motif.names
motif.matching <- motif.matching[unique(df.p2g$peak), unique(tf.gene.cor$tf)]

p2tf <- data.frame()
aux <- data.frame(motif.matching)
aux$peak <- rownames(aux)
for (k in 1:(ncol(aux)-1)) {
  tf <- colnames(aux[k])
  aux0 <- aux[, c(k, ncol(aux))]
  aux0 <- aux0[aux0 == TRUE, ]
  aux1 <- data.frame(aux0$peak)
  aux1$tf <- tf
  p2tf <- rbind(p2tf, aux1)
}
colnames(p2tf) <- c("PEAK", "TF")

df <- list(TFXgene = tf.gene.cor, peakXgene = df.p2g,
           TFxtime = df.cor, TFXPeak = p2tf)
colnames(df$TFXgene) <- paste0(colnames(df$TFXgene), "_TFxG")
colnames(df$peakXgene) <- paste0(colnames(df$peakXgene), "_PxG")
auxA <- merge(df$TFXgene, df$peakXgene,
              by.x = "gene_TFxG", by.y = "gene_PxG", all = TRUE)

colnames(df$TFxtime) <- paste0(colnames(df$TFxtime), "_TFxT")
auxA <- merge(auxA, df$TFxtime, by.x = "tf_TFxG", by.y = "TF_TFxT", all = TRUE)

colnames(df$TFXPeak) <- paste0(colnames(df$TFXPeak), "_TFxP")
auxA <- merge(auxA, df$TFXPeak,
              by.x = c("tf_TFxG", "peak_PxG"),
              by.y = c("TF_TFxP", "PEAK_TFxP"), all = TRUE)

colnames(auxA) <- c(
  "TF", "PEAK", "GENE", "correlation_TFxG", "t_stat_TFxG",
  "p_value_TFxG", "fdr_TFxG", "gene_idx_PxG", "peak_idx_PxG",
  "distance_PxG", "Correlation_PxG", "TStat_PxG", "Pval_PxG", "FDR_PxG",
  "correlation_TFxT", "p_value_TFxT", "adj_p_TFxT", "tfs_TFxT", "TIME"
)

auxA <- as.data.table(auxA)
filter <- as.data.table(p2tf)
filter$TF <- ifelse(filter$TF == "NKX6.2", "NKX6-2", filter$TF)
filtered_DT <- auxA[filter, on = .(PEAK, TF), nomatch = 0]

# 3. CellOracle Base GRN
data.grn <- filtered_DT[, c("PEAK", "GENE", "TF")]
colnames(data.grn) <- c("peak_id", "gene_short_name", "TF")
data.grn$value <- 1L

wide_df <- reshape2::dcast(data.grn, peak_id + gene_short_name ~ TF, value.var = "value")
ordered_intervals <- gtools::mixedsort(wide_df$peak_id)
wide_df$Order <- match(wide_df$peak_id, ordered_intervals)
wide_df <- wide_df[order(wide_df$Order), ]
wide_df$Order <- NULL

na_indices <- which(is.na(wide_df$gene_short_name))
wide_df$gene_short_name[na_indices] <- paste0("NOGene_Annot_", seq_along(na_indices))
wide_df[is.na(wide_df)] <- 0

rio::export(wide_df, file.path(grn_folder, paste0(grn, "_scMEGA_base_GRN_dataframe.csv")))
