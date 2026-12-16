library(scran)
#' Extract pathway colData column names
#' Turn "-" into "_" for PROGENy pathway names
get_pathway_colnames <- function(sce) {
  #progeny_rename <- grep("^PROGENy_", names(colData(sce)), value = TRUE)
  #names(colData(sce))[match(progeny_rename, names(colData(sce)))] <-
  #  gsub("-", "_", progeny_rename)
  progeny_cols <- grep("^PROGENy_", names(colData(sce)), value = TRUE)
  hallmark_cols <- grep("HALLMARK_", names(colData(sce)), value = TRUE)
  kegg_cols <- grep("KEGG_", names(colData(sce)), value = TRUE)
  simulated_cols <- grep("^SimPathway", names(colData(sce)), value = TRUE) # demo only
  c(progeny_cols, hallmark_cols, kegg_cols, simulated_cols)
}

#' Filter SCE by peg cell count and classify pegs
#'
#' @param id Sample name (e.g., "A427PE_RMC")
#' @param intermediate_results_folder Path to folder with SCE files
#' @param min_cells Minimum number of cells per peg (default: 20)
#' @return A list with filtered SCE, control_pegs, and pegs_tested
filter_and_classify_pegs <- function(id, intermediate_results_folder, min_cells = 20) {
  sce <- readRDS(file.path(intermediate_results_folder, paste0("sce_", id, ".rds")))
  sce <- sce[, !(grepl(";", sce$peg))]
  sce$lib_class[grepl("Non", sce$peg)] <- "Non-Targeting"
  
  peg_counts <- as.data.frame(colData(sce)) %>%
    dplyr::group_by(peg, lib_class) %>%
    dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n_cells >= min_cells)
  
  control_pegs <- peg_counts %>%
    dplyr::filter(lib_class == "synonymous") %>%
    dplyr::pull(peg)
  
  pegs_tested <- peg_counts %>%
    dplyr::filter(lib_class != "synonymous") %>%
    dplyr::pull(peg)
  
  sce <- sce[, sce$peg %in% c(pegs_tested, control_pegs)]
  
  list(
    sce = sce,
    control_pegs = control_pegs,
    pegs_tested = pegs_tested
  )
}

#' Run pathway-level lmer for a given sample id
#'
#' @param id Sample name (e.g., "A427PE_RMC")
#' @param intermediate_results_folder Folder where to save DE table and to locate the SCE
#' @param min_cells Minimum number of cells per peg (default: 20)
#' @return NULL; saves DE results
run_pathway_DE_for_id <- function(id, intermediate_results_folder, min_cells = 20) {
  sce_info <- filter_and_classify_pegs(id, intermediate_results_folder, min_cells)
  sce <- sce_info$sce
  pathway_cols <- get_pathway_colnames(sce)
  
  markers_pathways <- run_pathway_lmer(
    sce = sce,
    groups_tested = sce_info$pegs_tested,
    control_groups = sce_info$control_pegs,
    pathway_cols = pathway_cols,
    group_col = "peg",
    random_col = "puro",
    type_label = paste0("pathway_", id, "_condition")
  )
  
  saveRDS(
    markers_pathways,
    file.path(
      intermediate_results_folder,
      paste0("DE_result_", id, "_condition_pathways_uncorrected_temp.rds")
    )
  )
  NULL
}


per_cell_stats <- function(
  mat,
  id,
  species = c("human", "mouse"),
  id_type = c("symbol", "ensembl"),
  gene_symbols = NULL,
  mito_genes = NULL
) {
  species <- match.arg(species)
  id_type <- match.arg(id_type)

  mito_idx <- integer(0)
  rn <- rownames(mat)

  if (!is.null(mito_genes)) {
    hits <- which(rn %in% mito_genes)
    if (!length(hits) && !is.null(gene_symbols)) {
      hits <- which(gene_symbols %in% mito_genes)
    }
    mito_idx <- hits
  } else {
    use_symbols <- !is.null(gene_symbols) || id_type == "symbol"
    pat <- if (species == "human") "^MT-" else "^mt-"

    if (use_symbols) {
      src <- if (!is.null(gene_symbols)) gene_symbols else rn
      mito_idx <- which(!is.na(src) & grepl(pat, src, ignore.case = TRUE))
    }
  }

  n_UMIs <- Matrix::colSums(mat)
  n_genes <- Matrix::colSums(mat > 0)
  mito_percent <- if (length(mito_idx) > 0) {
    100 * Matrix::colSums(mat[mito_idx, , drop = FALSE]) / n_UMIs
  } else {
    rep(NA_real_, ncol(mat))
  }

  data.frame(
    cell = colnames(mat),
    sample = id,
    n_UMIs = n_UMIs,
    n_genes = n_genes,
    mito_percent = mito_percent,
    stringsAsFactors = FALSE
  )
}