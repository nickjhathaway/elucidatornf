#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
})

# CLI options
option_list <- list(
  make_option(
    c("--single_cell_r_object"),
    type    = "character",
    default = NULL,
    help    = "Path to the single cell data R Seurat object with normalized data already ran RDS file [required]",
    metavar = "FILE"
  ),
  make_option(
    c("--all_quants"),
    type    = "character",
    default = NULL,
    help    = "Path to the all_quants TSV/TSV.gz file [required]",
    metavar = "FILE"
  ),
  make_option(
    c("--seed"),
    type    = "integer",
    default = 42L,
    help    = "Random seed for pseudo-donor assignment [default: %default]",
    metavar = "INT"
  ),
  make_option(
    c("--output_course"),
    type    = "character",
    default = NULL,
    help    = "Output file path for InstaPrism_props_df for the course label (TSV) [required]",
    metavar = "FILE"
  ),
  make_option(
    c("--output_fine"),
    type    = "character",
    default = NULL,
    help    = "Output file path for InstaPrism_props_df for the fine label (TSV) [required]",
    metavar = "FILE"
  ),
  make_option(
    c("--coarse_cell_label"),
    type    = "character",
    default = NULL,
    help    = "coarse cell label from the single cell data [required]"
  ),
  make_option(
    c("--fine_cell_label"),
    type    = "character",
    default = NULL,
    help    = "fine cell label from the single cell data [required]"
  ),
  make_option(
    c("--top_diff_gene_amount"),
    type    = "integer",
    default = 200L,
    help    = "the number of top genes per stage to use when doing top diff [default: %default]",
    metavar = "INT"
  ),
  make_option(
    c("--use_top_diff"),
    action = "store_true",
    default = FALSE,
    help    = "whether to use the top diff genes instead of all the genes [default: %default]",
  ),
  make_option(
    c("--min_expressed_genes"),
    type    = "integer",
    default = 100L,
    help    = "Skip (report NA for) samples with fewer non-zero reference genes than this; InstaPrism cannot fit them [default: %default]",
    metavar = "INT"
  )
)

opt_parser <- OptionParser(
  usage       = "%prog [options]",
  option_list = option_list,
  description = "InstaPrism cell-type deconvolution for Pf bulk RNA-seq data."
)
opt <- parse_args(opt_parser)

# Validate required args
missing_args <- c()
if (is.null(opt$single_cell_r_object))  missing_args <- c(missing_args, "--single_cell_r_object")
if (is.null(opt$all_quants)) missing_args <- c(missing_args, "--all_quants")
if (is.null(opt$output_course))     missing_args <- c(missing_args, "--output_course")
if (is.null(opt$output_fine))     missing_args <- c(missing_args, "--output_fine")
if (is.null(opt$coarse_cell_label))     missing_args <- c(missing_args, "--coarse_cell_label")
if (is.null(opt$fine_cell_label))     missing_args <- c(missing_args, "--fine_cell_label")

if (length(missing_args) > 0) {
  print_help(opt_parser)
  stop(paste("Missing required argument(s):", paste(missing_args, collapse = ", ")), call. = FALSE)
}

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(InstaPrism)
  library(Biobase)
  library(SingleCellExperiment)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(validate)
})

# Helper function
process_qunat_sf_for_3d7 <- function(quant_fnp, accetable_genes) {
  quant_dat <- readr::read_tsv(quant_fnp, show_col_types = FALSE)

  quant_dat_3d7 <- quant_dat %>%
    filter(grepl("^PF3D7", Name)) %>%
    mutate(in_sc = Name %in% accetable_genes) %>%
    mutate(new_name = ifelse(in_sc, Name, gsub("\\..*", "", Name))) %>%
    mutate(new_name_in_sc = new_name %in% accetable_genes)

  quant_dat_3d7_in_sc <- quant_dat_3d7 %>%
    filter(new_name_in_sc)

  return(quant_dat_3d7_in_sc)
}

# Validate all_quants schema
message("Reading and validating all_quants file...")

# Peek at the raw file first to check required columns exist before processing
raw_quants <- readr::read_tsv(opt$all_quants, show_col_types = FALSE)

quants_rules <- validator(
  has_Name    = is.character(Name),
  has_TPM     = is.double(TPM),
  has_sample  = is.character(sample),
  Name_not_na = !is.na(Name),
  TPM_not_na  = !is.na(TPM),
  TPM_non_neg = TPM >= 0
)

quants_check <- confront(raw_quants, quants_rules)
quants_summary <- summary(quants_check)

if (any(!quants_summary$passes & quants_summary$items > 0)) {
  message("Validation results for all_quants:")
  print(quants_summary)
  failing <- quants_summary[!quants_summary$passes & quants_summary$items > 0, ]
  stop(paste(
    "all_quants file failed validation for rule(s):",
    paste(failing$name, collapse = ", ")
  ), call. = FALSE)
}
message("all_quants validation passed.")

# Load SC reference
message("Loading nf54 SCT object...")
single_cell_r_object <- readRDS(opt$single_cell_r_object)

sc_counts <- GetAssayData(single_cell_r_object, assay = "RNA", layer = "counts")

if(opt$use_top_diff){
  message("get top diff genes")
  # Set identity to fine stage labels
  Idents(single_cell_r_object) <- opt$fine_cell_label

  # FindAllMarkers finds top markers for EVERY stage vs all others
  # this is the key function for finding stage-specific genes
  all_stage_markers <- FindAllMarkers(
    single_cell_r_object,
    test.use        = "wilcox",
    min.pct         = 0.25,
    logfc.threshold = 0.5,
    assay           = "SCT",   # counts need to be SCT set
    recorrect_umi   = FALSE,
    only.pos        = TRUE     # only upregulated markers, these are most useful for deconvolution
  )

  # Clean up and rank
  all_stage_markers_tidy <- all_stage_markers %>%
    as_tibble() %>%
    filter(p_val_adj < 0.05) %>%
    arrange(cluster, desc(avg_log2FC))

  # How many markers per stage?
  all_stage_markers_tidy_count = all_stage_markers_tidy %>% dplyr::count(cluster)

  # Top markers per stage
  all_stage_markers_tidy_top_per_stage = all_stage_markers_tidy %>%
    group_by(cluster) %>%
    slice_max(avg_log2FC, n = opt$top_diff_gene_amount)

  sc_counts = sc_counts[sort(unique(all_stage_markers_tidy_top_per_stage$gene)),]
}


rownames(sc_counts) <- gsub("PF3D7-", "PF3D7_", rownames(sc_counts))
single_cell_gene_names <- rownames(sc_counts)

cell_type_labels <- single_cell_r_object@meta.data |> pull(opt$coarse_cell_label)
cell_state_labels <- single_cell_r_object@meta.data |> pull(opt$fine_cell_label)

# Process bulk quants
message("Processing bulk quants...")
all_quants <- process_qunat_sf_for_3d7(opt$all_quants, single_cell_gene_names)

all_quants_sp <- all_quants %>%
  ungroup() %>%
  select(new_name, sample, TPM) %>%
  spread(sample, TPM, fill = 0)

common_genes <- all_quants_sp$new_name

# Build SingleCellExperiment with pseudo-donors
set.seed(opt$seed)

# refPrepare expects a gene x cells matrix with cell type labels
message("Preparing for InstaPrism deconvolution...")

ip_ref <- refPrepare(
  sc_Expr           = as.matrix(sc_counts[common_genes, ]),  # genes x cells
  cell.type.labels  = cell_type_labels,    # coarse
  cell.state.labels = cell_state_labels    # fine
)

# prepare bulk - needs to be genes x samples
bulk_for_ip <- as.matrix(all_quants_sp[, 2:ncol(all_quants_sp)])
rownames(bulk_for_ip) = all_quants_sp$new_name

# InstaPrism fails on a sample with very few non-zero genes (e.g. almost no Pf
# reads), and the error kills the whole batch, so skip such samples and report
# NA for them.
coarse_types <- sort(unique(as.character(cell_type_labels)))
fine_types <- sort(unique(as.character(cell_state_labels)))
min_genes <- max(opt$min_expressed_genes, length(fine_types) + 1L)
expressed_genes <- colSums(bulk_for_ip > 0)
low_samples <- names(expressed_genes)[expressed_genes < min_genes]
for (s in low_samples) {
  message(sprintf(
    "Skipping %s: %d non-zero reference genes (< %d), proportions reported as NA",
    s, expressed_genes[[s]], min_genes
  ))
}
fit_samples <- setdiff(colnames(bulk_for_ip), low_samples)

na_props <- function(samples, types) {
  matrix(NA_real_, nrow = length(samples), ncol = length(types),
         dimnames = list(samples, types))
}
na_result <- function(samples) {
  list(type = na_props(samples, coarse_types), state = na_props(samples, fine_types))
}

# Post.ini estimates are fit per sample, so a batch can be split without
# changing any sample's result.
run_instaprism <- function(samples) {
  res <- InstaPrism(
    bulk_Expr = bulk_for_ip[, samples, drop = FALSE],
    refPhi_cs = ip_ref
  )
  list(
    type  = t(res@Post.ini.ct@theta)[samples, , drop = FALSE],
    state = t(res@Post.ini.cs@theta)[samples, , drop = FALSE]
  )
}

bind_results <- function(results) {
  list(
    type  = do.call(rbind, lapply(results, function(r) r$type[, coarse_types, drop = FALSE])),
    state = do.call(rbind, lapply(results, function(r) r$state[, fine_types, drop = FALSE]))
  )
}

ip_props <- na_result(character(0))
if (length(fit_samples) > 0) {
  message("Running InstaPrism deconvolution...")
  ip_props <- tryCatch(
    run_instaprism(fit_samples),
    error = function(e) {
      # one failing sample stops the batch; refit one at a time to keep the rest
      message("InstaPrism failed on the batch (", conditionMessage(e), "), refitting each sample alone...")
      bind_results(lapply(fit_samples, function(s) {
        tryCatch(run_instaprism(s), error = function(e2) {
          message(sprintf("InstaPrism failed for %s (%s), proportions reported as NA", s, conditionMessage(e2)))
          na_result(s)
        })
      }))
    }
  )
}
ip_props <- bind_results(list(ip_props, na_result(low_samples)))

# extract cell type fractions
# Cell type level (coarse)
ip_props_type <- ip_props$type[colnames(bulk_for_ip), , drop = FALSE]
ip_props_type_df <- as.data.frame(ip_props_type) %>%
  tibble::rownames_to_column("sample") %>%
  tidyr::pivot_longer(-sample, names_to = "stage", values_to = "proportion")

# Coarse stage of each fine stage, so the fine proportions can be read within their
# coarse stage. Fine stages should nest in one coarse stage; if one doesn't, use the
# coarse stage most of its cells carry and say so.
fine_to_coarse <- tibble::tibble(
  stage = cell_state_labels, coarse_stage = cell_type_labels
) %>%
  dplyr::count(stage, coarse_stage) %>%
  group_by(stage) %>%
  mutate(n_coarse = n()) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup()
not_nested <- fine_to_coarse %>% filter(n_coarse > 1) %>% pull(stage)
if (length(not_nested) > 0) {
  warning(
    "fine stages spanning more than one coarse stage, labelled with their ",
    "most common coarse stage: ", paste(not_nested, collapse = ", ")
  )
}

# Cell state level (fine)
ip_props_state <- ip_props$state[colnames(bulk_for_ip), , drop = FALSE]
ip_props_state_df <- as.data.frame(ip_props_state) %>%
  tibble::rownames_to_column("sample") %>%
  tidyr::pivot_longer(-sample, names_to = "stage", values_to = "proportion") %>%
  left_join(fine_to_coarse %>% select(stage, coarse_stage), by = "stage") %>%
  relocate(coarse_stage, .after = sample)

message(paste("Writing output to:", opt$output_fine, "and", opt$output_course))
readr::write_tsv(ip_props_state_df, opt$output_fine)
readr::write_tsv(ip_props_type_df, opt$output_course)
message("Done.")

