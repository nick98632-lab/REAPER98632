#!/usr/bin/env Rscript

PIPELINE_BUILD <- "SEQUENCE_JOURNAL_READY_2026-12-04_EXTRA"

# =============================================================================
# SEQUENCE MANUSCRIPT ANALYSIS
# WTTS-Seq PAS analysis with eigenvector splitting, DESeq2, apeglm,
# empirical-null calibration, higher criticism, HBFSS, and 3'aTWAS overlap
# =============================================================================
#
# ANALYSIS UNIT
# Each OrigID is analyzed as an individual polyadenylation-site (PAS) feature.
# Gene symbols are retained as annotation and are not used to collapse PASs
# before differential-expression testing.
#
# COMPARISONS
#   RT0 vs ZT6
#   RT2 vs ZT8
#   RT4 vs ZT10
#   RT8 vs ZT14
#
# ANALYSIS VIEWS PER COMPARISON
#   Original (No EVS)
#   VSTEVS Lead
#   VSTEVS Rem
#
# EIGENVECTOR SPLITTING
# VSTEVS uses the DESeq2 variance-stabilizing transformation (blind) of the full
# comparison before PCA. Within each condition, prcomp is applied directly
# to the feature-by-sample matrix, absolute PC1 feature loadings
# are ranked. Primary analysis: k is chosen per comparison by the Pareto knee of
# the dispersion fit (SEQUENCE_EVS_K_METHOD=pareto) and the Leading Edge is every
# PAS whose combined rank score sqrt(z_trt^2 + z_untrt^2) reaches the radius of
# rank k (circle, SEQUENCE_EVS_SHAPE=circle); fixed k = 5,000 and the square
# (top k in either condition) are the published reference. All other PASs form
# the Remainder. Downstream DESeq2 always receives raw counts for the
# selected PAS subset and estimates its own size factors and dispersions.
#
# DIFFERENTIAL EXPRESSION AND EFFECT TESTS
# DESeq2 uses design ~ condition with trt relative to untrt. The ordinary Wald
# p-value is adjusted by Benjamini-Hochberg at FDR 10%. The manuscript Standard
# effect is the ordinary DESeq2 BH-significant result restricted to PASs with
# |apeglm-shrunken LFC| >= 1, so Standard markers cannot occur inside the stated
# effect boundary. Strong (decoupled) calls use DESeq2 greaterAbs with
# lfcThreshold = 1, BH padj < 0.10, and the same |apeglm LFC| >= 1 reporting
# boundary. Weak-CNH support uses DESeq2 lessAbs with lfcThreshold = 1 and BH
# padj < 0.20; the final Weak category additionally requires |apeglm LFC| < 1
# and HBFSS significance. apeglm-shrunken LFC is the reported effect estimate,
# HBFSS effect term, and x-coordinate in all significance figures.
#
# EMPIRICAL NULL, HIGHER CRITICISM, AND HBFSS
# Finite DESeq2 Wald statistics are calibrated with fdrtool using a normal
# empirical-null model. HBFSS uses the resulting empirical p-values. Higher
# criticism is applied to the sorted empirical p-values to obtain HCp. With the
# manuscript LFC boundary c = 1:
#
#   Htau = -log10(HCp) * c
#   HBFSS = |apeglm LFC| * [-log10(empirical p)]
#
# A PAS is HBFSS-significant when HBFSS > Htau. HCp is used to derive Htau and
# is not imposed as an additional significance gate.
#
# VOLCANO FIGURES
# Volcano x-axis: apeglm-shrunken log2 fold change.
# Volcano y-axis: -log10(empirical p) from the fdrtool empirical-null model.
# Standard, Strong, Weak, and HBFSS are plotted as separate method layers using
# one fixed color/marker key across every significance figure. Weak markers are
# shown only for final Weak discoveries (lessAbs + HBFSS), never for lessAbs-only
# PASs. Method overlap is reported numerically and by superimposed method markers;
# it is not treated as a fifth significance method. Each volcano labels at most
# the top 20 final significant PASs.
#
# ADDITIONAL ANALYSES (after the 3'aTWAS overlap; see that section for details)
# Validation (simulation, GSE151173 real-data null splits, leave one animal
# out), alternative polyadenylation, 3'aTWAS enrichment and the 40-sample
# time-course model. Figures V1, A1, T1, C1 in Combined_Figures/Additional.
#
# 3'aTWAS COMPARISON
# After all WTTS analyses and manuscript figures are complete, human 3'aTWAS
# gene symbols are mapped to rat orthologs. TWAS ortholog overlap is evaluated
# against every final WTTS significance method (Standard, Strong, Weak, HBFSS)
# in every analysis view. The TWAS exports identify the human TWAS symbol, rat
# ortholog, significant PASs, method support, and whether the rat gene contains
# multiple WTTS PAS features consistent with alternative polyadenylation.
# =============================================================================

required_packages <- c(
  "DESeq2",
  "apeglm",
  "fdrtool",
  "ggplot2",
  "ggrepel",
  "dplyr",
  "tidyr",
  "gridExtra",
  "grid",
  "scales",
  "grDevices",
  "S4Vectors"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Required R package(s) are not installed: ",
    paste(missing_packages, collapse = ", "),
    ". Install them before running this manuscript pipeline."
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(fdrtool)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(tidyr)
  library(gridExtra)
  library(grid)
  library(scales)
  library(grDevices)
})

options(stringsAsFactors = FALSE)

# =============================================================================
# SECTION 1 OF 5
# USER SETTINGS, METADATA, PATHS, AND GENERAL HELPERS
# =============================================================================

# -----------------------------------------------------------------------------
# User settings
# -----------------------------------------------------------------------------

count_file_candidates <- c(
  "WTTS-Seq_2022.2_DE_raw_read_numbers.csv",
  file.path("data", "WTTS-Seq_2022.2_DE_raw_read_numbers.csv"),
  "/root/REAPER98632/data/WTTS-Seq_2022.2_DE_raw_read_numbers.csv",
  "WTTS-Seq_2022.2_DE_raw_read_numbers(20260822-183312).csv",
  "/mnt/data/WTTS-Seq_2022.2_DE_raw_read_numbers(20260822-183312).csv"
)

twas_file_candidates <- c(
  "3aTWAS_genes_of_11_brain_disorders.csv",
  file.path("data", "3aTWAS_genes_of_11_brain_disorders.csv"),
  "/root/REAPER98632/data/3aTWAS_genes_of_11_brain_disorders.csv",
  "/mnt/data/3aTWAS_genes_of_11_brain_disorders.csv"
)

TWAS_TARGET_SPECIES <- "rat"
TWAS_ORTHOLOG_MIN_SUPPORT <- 1L

# DESeq2 Standard and Strong tests use Benjamini-Hochberg FDR 10%.
# Weak-CNH uses a more permissive BH screen and becomes a final Weak discovery
# only after independent HBFSS support. HBFSS uses no DESeq2 adjusted-p-value gate.
BH_FDR_STANDARD <- 0.10
BH_FDR_STRONG <- 0.10
BH_FDR_WEAK <- 0.20

lfc_boundary <- 1.0

# Higher Criticism searches only the lower tail of the ordered empirical-null
# p-value distribution. alpha0 = 0.10 means that the maximum HC score is sought
# only among the lowest 10% of empirical p-values. A non-positive maximum HC
# score yields no HC threshold and therefore no HBFSS discoveries in that view.
HC_ALPHA0 <- 0.10

if (!is.numeric(HC_ALPHA0) || length(HC_ALPHA0) != 1L ||
    !is.finite(HC_ALPHA0) || HC_ALPHA0 <= 0 || HC_ALPHA0 > 1) {
  stop("HC_ALPHA0 must be a single finite number in (0, 1].")
}

# EVS method specification: select exactly the 5,000 highest absolute PC1
# loadings independently from each condition eigenvector.
top_n_target <- 5000L

# EVS cutoff (SEQUENCE_EVS_K_METHOD):
#   pareto (default, primary): k chosen per comparison from the data. PASs are
#     ordered by |PC1 loading| of the VST matrix within each condition. For each
#     candidate k the score is the gain in fit (gamma deviance of the gene-wise
#     dispersions) of separate power trends for the Leading Edge and Remainder
#     over one power trend (grid of 250, 25, then 1). At the peak, every usable
#     PAS is good (fits the Leading Edge trend better) or cost (fits the
#     Remainder trend better); walking down the ranking, cumulative good and cost
#     form a Pareto front and k* is its knee (pareto_knee). No p-value, fold
#     change or call count is used.
#   fixed5000 (published reference): the fixed top 5,000 per condition.
EVS_K_METHOD <- Sys.getenv("SEQUENCE_EVS_K_METHOD", unset = "pareto")
if (!EVS_K_METHOD %in% c("pareto", "fixed5000")) stop("SEQUENCE_EVS_K_METHOD must be 'pareto' or 'fixed5000'.")
# apeglm: the Original uses apeglm's adaptive prior; the Leading Edge and
# Remainder of the same comparison use that same prior (one prior estimated from
# all PASs), so a PAS's shrinkage does not depend on the subset it is in.
ape_prior_rows <- list()
evs_k_cache <- list()

# EVS boundary shape (SEQUENCE_EVS_SHAPE). Both use the same per-condition PC1
# rankings; ranks are put on a common scale z = qnorm(1 - (rank - 0.5) / (2N)).
#   circle (default, primary): Leading Edge = combined z, sqrt(z_trt^2 +
#     z_untrt^2), at or beyond the radius R_k = qnorm(1 - (k - 0.5) / (2N)). The
#     circle passes through the square's k cuts, so every square Leading Edge PAS
#     is also in the circle's Leading Edge; the circle adds PASs that are
#     moderately high in both conditions. Joint = both z >= R_k / sqrt(2);
#     disjoint = the rest of the Leading Edge.
#   square: Leading Edge = top k in either condition (the published rule).
EVS_SHAPE <- Sys.getenv("SEQUENCE_EVS_SHAPE", unset = "circle")
if (!EVS_SHAPE %in% c("square", "circle")) stop("SEQUENCE_EVS_SHAPE must be 'square' or 'circle'.")

evs_rank_z <- function(r, n) stats::qnorm(1 - (r - 0.5) / (2 * n))
evs_le_mask <- function(r_trt, r_untrt, k, n) {      # TRUE = Leading Edge, for the chosen shape
  if (identical(EVS_SHAPE, "square")) return(r_trt <= k | r_untrt <= k)
  sqrt(evs_rank_z(r_trt, n)^2 + evs_rank_z(r_untrt, n)^2) >= evs_rank_z(k, n)
}
evs_entry_rank <- function(r_trt, r_untrt, n) {     # smallest k at which a PAS enters the Leading Edge
  if (identical(EVS_SHAPE, "square")) return(pmin(r_trt, r_untrt))
  sc <- sqrt(evs_rank_z(r_trt, n)^2 + evs_rank_z(r_untrt, n)^2)
  as.integer(pmin(pmin(r_trt, r_untrt), pmax(1, ceiling(0.5 + 2 * n * (1 - stats::pnorm(sc)) - 1e-9))))
}

figure_dpi <- 320

base_theme_size <- 10

n_top_labels_volcano <- 20L

# Manuscript export behavior. When TRUE, the script writes only the focused
# paper-ready figure panels into the manuscript output tree.
# Tables are deliberately concise: significant sites plus compact method/count
# summaries, with the unsplit Original dataset represented once.
EXPORT_ONLY_PAPER_FIGURES <- FALSE
EXPORT_SUPPORT_FIGURES <- TRUE
EXPORT_INDIVIDUAL_VIEW_FIGURES <- FALSE

# -----------------------------------------------------------------------------
# Statistical decision rules
# -----------------------------------------------------------------------------
#   Std       = ordinary DESeq2 Wald BH padj < 0.10 AND |apeglm LFC| >= 1
#   Strong    = DESeq2 greaterAbs(lfcThreshold = 1) BH padj < 0.10
#               AND |apeglm LFC| >= 1
#   Weak-CNH  = DESeq2 lessAbs(lfcThreshold = 1) BH padj < 0.20
#   HBFSS     = |apeglm LFC| * [-log10(empirical p)] > Htau
#   Weak      = Weak-CNH AND |apeglm LFC| < 1 AND HBFSS
#   Overlap   = HBFSS AND (Std OR Strong OR Weak-CNH)
#
# HCp is the higher-criticism empirical-p threshold used to calculate Htau.
# It is not applied again as a second HBFSS significance gate.
#
# -----------------------------------------------------------------------------
# Palette
# -----------------------------------------------------------------------------

plot_palette <- list(
  background = "#BDBDBD",
  threshold = "#A65628",
  hc = "#A65628",
  hbfss_line = "#6A3D9A",
  weak = "#4EA3F1",
  strong = "#E31A1C",
  standard = "#33A02C",
  hbfss = "#6A3D9A",
  overlap = "#54278F",
  control = "#4D4D4D",
  treatment = "#1F78B4",
  histogram = "#969696"
)

# -----------------------------------------------------------------------------
# Short names used in file exports
# -----------------------------------------------------------------------------

dataset_short <- c(
  raw_dataset = "Raw",
  leading_edge_dataset = "Lead",
  remainder_dataset = "Rem"
)

# EVS ranks PASs on the DESeq2 variance-stabilizing transformation (blind) of the
# full comparison matrix (VSTEVS). DESeq2 always receives the raw-count subsets.
track_short <- c(vst_evs = "VSTEVS")
track_abbr <- c(vst_evs = "V")
EVS_TRACKS_ALL <- names(track_short)
EVS_TRACKS <- "vst_evs"
ORIGINAL_TRACK <- "vst_evs"   # the Original (No EVS) analysis is run once, inside this track

analysis_view_levels <- c("Original (No EVS)",
                          as.vector(t(outer(unname(track_short[EVS_TRACKS]), c("Lead", "Rem"), paste))))
view_short <- stats::setNames(c("Orig", as.vector(t(outer(unname(track_abbr[EVS_TRACKS]), c("Lead", "Rem"), paste, sep = "-")))),
                              analysis_view_levels)
panel_ncol <- function(n) min(n, 6L)
panel_nrow <- function(n) ceiling(n / panel_ncol(n))

dataset_key_order <- c(
  "raw_dataset",
  "leading_edge_dataset",
  "remainder_dataset"
)

dataset_key_labels <- c(
  raw_dataset = "Original dataset",
  leading_edge_dataset = "Leading-edge dataset",
  remainder_dataset = "Remainder dataset"
)

# -----------------------------------------------------------------------------
# Embedded sample metadata
# -----------------------------------------------------------------------------

meta_all <- data.frame(
  id = c(
    "R0_1", "R0_2", "R0_3", "R0_4", "R0_5",
    "ZT6_1", "ZT6_2", "ZT6_3", "ZT6_4", "ZT6_5",
    "R2_1", "R2_2", "R2_3", "R2_4", "R2_5",
    "ZT8_1", "ZT8_2", "ZT8_3", "ZT8_4", "ZT8_5",
    "R4_1", "R4_2", "R4_3", "R4_4", "R4_5",
    "ZT10_1", "ZT10_2", "ZT10_3", "ZT10_4", "ZT10_5",
    "R8_1", "R8_2", "R8_3", "R8_4", "R8_5",
    "ZT14_1", "ZT14_2", "ZT14_3", "ZT14_4", "ZT14_5"
  ),
  condition = c(
    "treatment", "treatment", "treatment", "treatment", "treatment",
    "control", "control", "control", "control", "control",
    "treatment", "treatment", "treatment", "treatment", "treatment",
    "control", "control", "control", "control", "control",
    "treatment", "treatment", "treatment", "treatment", "treatment",
    "control", "control", "control", "control", "control",
    "treatment", "treatment", "treatment", "treatment", "treatment",
    "control", "control", "control", "control", "control"
  ),
  stringsAsFactors = FALSE
)

rownames(meta_all) <- meta_all$id

meta_all$condition <- factor(
  meta_all$condition,
  levels = c("control", "treatment")
)

levels(meta_all$condition) <- c("untrt", "trt")

# -----------------------------------------------------------------------------
# Four pairwise comparisons
# -----------------------------------------------------------------------------

comparison_table <- data.frame(
  comparison_name = c("RT0_ZT6", "RT2_ZT8", "RT4_ZT10", "RT8_ZT14"),
  group1_prefix   = c("R0", "R2", "R4", "R8"),
  group2_prefix   = c("ZT6", "ZT8", "ZT10", "ZT14"),
  stringsAsFactors = FALSE
)

# -----------------------------------------------------------------------------
# Repository and file helpers
# -----------------------------------------------------------------------------

resolve_existing_file <- function(candidates, label) {
  hits <- candidates[file.exists(candidates)]

  if (length(hits) == 0L) {
    stop(
      "Could not find ", label, ". Tried: ",
      paste(candidates, collapse = " | ")
    )
  }

  normalizePath(hits[1], winslash = "/", mustWork = TRUE)
}

get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)

  if (length(file_arg) > 0L) {
    candidate <- sub("^--file=", "", file_arg[1])
    if (file.exists(candidate)) {
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
    }
  }

  NA_character_
}

find_repo_root <- function() {
  candidates <- c(
    getwd(),
    dirname(getwd()),
    "/root/REAPER98632"
  )

  script_path <- get_script_path()

  if (!is.na(script_path)) {
    candidates <- c(dirname(script_path), candidates)
  }

  candidates <- unique(candidates[file.exists(candidates) | dir.exists(candidates)])

  for (cand in candidates) {
    if (dir.exists(file.path(cand, ".git"))) {
      return(normalizePath(cand, winslash = "/", mustWork = TRUE))
    }
  }

  for (cand in candidates) {
    if (file.exists(file.path(cand, "WTTS-Seq_2022.2_DE_raw_read_numbers.csv")) ||
        file.exists(file.path(cand, "data", "WTTS-Seq_2022.2_DE_raw_read_numbers.csv"))) {
      return(normalizePath(cand, winslash = "/", mustWork = TRUE))
    }
  }

  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

repo_root <- find_repo_root()

output_dir <- file.path(
  repo_root,
  "exports",
  paste0(if (identical(EVS_K_METHOD, "pareto")) "sequence_journal_ready" else "sequence_journal_ready_fixed5000",
         if (identical(EVS_SHAPE, "square")) "_square" else "")
)

if (dir.exists(output_dir)) {
  unlink(output_dir, recursive = TRUE, force = TRUE)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

paper_fig_dir <- file.path(output_dir, "Combined_Figures")
summary_table_dir <- file.path(output_dir, "Summary_Tables")
dir.create(paper_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(summary_table_dir, recursive = TRUE, showWarnings = FALSE)

paper_registry <- list()

registry_key <- function(comparison_name, track_key) {
  paste(comparison_name, track_key, sep = "__")
}

should_write_figure <- function(path) {
  if (!isTRUE(EXPORT_ONLY_PAPER_FIGURES)) {
    return(TRUE)
  }

  target_dir <- normalizePath(
    paper_fig_dir,
    winslash = "/",
    mustWork = FALSE
  )

  path_dir <- normalizePath(
    dirname(path),
    winslash = "/",
    mustWork = FALSE
  )

  startsWith(path_dir, target_dir)
}



# -----------------------------------------------------------------------------
# Generic numeric and string helpers
# -----------------------------------------------------------------------------

assert_required_columns <- function(df, required_cols, object_name = "data frame") {
  missing_cols <- setdiff(required_cols, names(df))

  if (length(missing_cols) > 0L) {
    stop(
      "Missing required columns in ",
      object_name,
      ": ",
      paste(missing_cols, collapse = ", ")
    )
  }
}

safe_neglog10 <- function(x, pseudocount = 1e-12) {
  -log10(pmax(x, pseudocount))
}

clip_probabilities <- function(x, eps = 1e-300) {
  x <- unname(as.numeric(x))

  if (!length(x)) {
    return(numeric(0))
  }

  bad <- !is.finite(x) | is.na(x)
  x[bad] <- NA_real_

  good <- !is.na(x)
  x[good] <- pmin(pmax(x[good], eps), 1 - 1e-12)

  x
}

finite_plot_df <- function(df, x_col, y_col) {
  keep <- is.finite(df[[x_col]]) &
    !is.na(df[[x_col]]) &
    is.finite(df[[y_col]]) &
    !is.na(df[[y_col]])

  df[keep, , drop = FALSE]
}

compact_title <- function(x, width = 54) {
  paste(strwrap(as.character(x), width = width), collapse = "\n")
}

compact_caption <- function(x, width = 118) {
  paste(strwrap(as.character(x), width = width), collapse = "\n")
}

save_csv <- function(df, path) {
  write.csv(df, file = path, row.names = FALSE)
}

save_grob <- function(g, path, width = 14.0, height = 8.5, dpi = figure_dpi, bg = "white") {
  if (!should_write_figure(path)) {
    return(invisible(NULL))
  }

  ggplot2::ggsave(
    filename = path,
    plot = g,
    width = width,
    height = height,
    dpi = dpi,
    units = "in",
    bg = bg,
    limitsize = FALSE
  )
}

pretty_dataset_type <- function(dataset_key) {
  switch(
    dataset_key,
    raw_dataset = "Original dataset",
    leading_edge_dataset = "Leading-edge dataset",
    remainder_dataset = "Remainder dataset",
    dataset_key
  )
}

pretty_dataset_label <- function(dataset_name) {
  parts <- strsplit(dataset_name, "_", fixed = TRUE)[[1]]

  if (length(parts) < 4L) {
    return(dataset_name)
  }

  comparison_name <- paste(parts[1], parts[2], sep = "_")

  if (length(parts) >= 5L && parts[3] %in% unname(track_short)) {
    track_label <- parts[3]
    dataset_key <- paste(parts[4:length(parts)], collapse = "_")
    return(paste(comparison_name, track_label, pretty_dataset_type(dataset_key), sep = " | "))
  }

  dataset_key <- paste(parts[3:length(parts)], collapse = "_")

  paste(comparison_name, pretty_dataset_type(dataset_key), sep = " | ")
}


make_design_formula <- function(coldata) {
  ~ condition
}

get_condition_coef <- function(dds) {
  rn <- DESeq2::resultsNames(dds)
  idx <- grep("^condition_", rn)

  if (length(idx) == 0L) {
    stop("Could not identify condition coefficient in resultsNames(dds).")
  }

  rn[idx[1]]
}



resolve_top_n_cutoff <- function(sorted_values_desc, top_n = top_n_target) {
  n_total <- length(sorted_values_desc)
  top_n <- as.integer(top_n)

  if (n_total == 0L) {
    stop("resolve_top_n_cutoff() received an empty vector.")
  }

  if (!is.finite(top_n) || is.na(top_n) || top_n < 1L) {
    stop("top_n must be a positive integer.")
  }

  # The EVS method is explicitly fixed at the requested top-N. Do not shrink N
  # to preserve a remainder or replace the rank rule with a loading-value cutoff.
  if (n_total < top_n) {
    stop(
      "EVS requires exactly ", top_n,
      " PAS features per condition, but only ", n_total,
      " features are available for ranking."
    )
  }

  list(
    top_n_actual = top_n,
    cutoff_value = sorted_values_desc[top_n],
    n_total = n_total
  )
}

run_empirical_null_fdrtool <- function(stat_vec, dataset_name) {
  stat_vec <- as.numeric(stat_vec)
  stat_vec <- stat_vec[is.finite(stat_vec) & !is.na(stat_vec)]
  stat_vec <- unname(stat_vec)

  if (length(stat_vec) < 5L) {
    stop(sprintf("[%s] Fewer than 5 finite Wald statistics were available for fdrtool.", dataset_name))
  }

  fit <- fdrtool::fdrtool(
    stat_vec,
    statistic = "normal",
    plot = FALSE,
    verbose = FALSE,
    cutoff.method = "fndr"
  )
  fit$pval <- clip_probabilities(fit$pval)
  fit
}

safe_hc_thresh <- function(empirical_p, dataset_name) {
  sorted_empirical_p <- sort(
    clip_probabilities(empirical_p),
    na.last = NA,
    decreasing = FALSE
  )

  n_total <- length(sorted_empirical_p)

  if (n_total < 5L) {
    message(sprintf("[%s] Fewer than 5 empirical p-values were available for Higher Criticism.", dataset_name))
    return(NA_real_)
  }

  hc_scores <- suppressWarnings(
    tryCatch(
      fdrtool::hc.score(as.vector(sorted_empirical_p)),
      error = function(e) {
        message(
          sprintf(
            "[%s] hc.score failed: %s",
            dataset_name,
            conditionMessage(e)
          )
        )
        rep(NA_real_, n_total)
      }
    )
  )

  if (length(hc_scores) != n_total) {
    message(sprintf("[%s] Higher-Criticism score length mismatch.", dataset_name))
    return(NA_real_)
  }

  # Match fdrtool::hc.thresh(alpha0 = HC_ALPHA0): maximize HC only over the
  # lowest alpha0 fraction of ordered empirical p-values. The explicit score
  # calculation additionally permits the required positive-HC safeguard.
  n_search <- max(1L, min(n_total, ceiling(HC_ALPHA0 * n_total)))   # as fdrtool::hc.thresh (ceiling)
  search_idx <- seq_len(n_search)

  valid_idx <- search_idx[
    is.finite(hc_scores[search_idx]) &
      !is.na(hc_scores[search_idx]) &
      is.finite(sorted_empirical_p[search_idx]) &
      !is.na(sorted_empirical_p[search_idx]) &
      sorted_empirical_p[search_idx] > 0 &
      sorted_empirical_p[search_idx] < 1
  ]

  if (length(valid_idx) == 0L) {
    message(sprintf("[%s] No valid Higher-Criticism search points were available.", dataset_name))
    return(NA_real_)
  }

  best_idx <- valid_idx[which.max(hc_scores[valid_idx])]
  best_hc <- as.numeric(hc_scores[best_idx])
  hc_p <- as.numeric(sorted_empirical_p[best_idx])

  # Runtime consistency audit: when fdrtool::hc.thresh succeeds, our selected
  # lower-tail threshold must match hc.thresh(alpha0 = HC_ALPHA0). We calculate
  # scores explicitly only so that a non-positive maximum can be rejected.
  package_hc_p <- suppressWarnings(
    tryCatch(
      as.numeric(
        fdrtool::hc.thresh(
          as.vector(sorted_empirical_p),
          alpha0 = HC_ALPHA0,
          plot = FALSE
        )[1]
      ),
      error = function(e) NA_real_
    )
  )

  if (is.finite(package_hc_p) && !is.na(package_hc_p) &&
      !isTRUE(all.equal(hc_p, package_hc_p, tolerance = 1e-12))) {
    stop(
      sprintf(
        "[%s] Internal HC audit failed: explicit lower-tail HCp %.17g != fdrtool::hc.thresh(alpha0=%.3f) %.17g.",
        dataset_name,
        hc_p,
        HC_ALPHA0,
        package_hc_p
      )
    )
  }

  # A non-positive maximum indicates no excess of small empirical p-values in
  # the prespecified HC search region. In that case no HC/HBFSS threshold is
  # asserted for the dataset/view.
  if (!is.finite(best_hc) || is.na(best_hc) || best_hc <= 0) {
    message(
      sprintf(
        "[%s] No positive Higher-Criticism signal within the lowest %.1f%% of empirical p-values; HBFSS disabled for this view.",
        dataset_name,
        100 * HC_ALPHA0
      )
    )
    return(NA_real_)
  }

  if (!is.finite(hc_p) || is.na(hc_p) || hc_p <= 0 || hc_p >= 1) {
    return(NA_real_)
  }

  message(
    sprintf(
      "[%s] HC calibration: alpha0=%.3f, HCmax=%.6f, HCp=%.8g, search=%d/%d empirical p-values.",
      dataset_name,
      HC_ALPHA0,
      best_hc,
      hc_p,
      n_search,
      n_total
    )
  )

  hc_p
}

# -----------------------------------------------------------------------------
# Plotting conventions
# -----------------------------------------------------------------------------

condition_shapes <- c(
  untrt = 21,
  trt = 24
)

condition_fills <- c(
  untrt = plot_palette$control,
  trt = plot_palette$treatment
)

condition_labels <- c(
  untrt = "Control",
  trt = "Treatment"
)

significance_method_levels <- c(
  "Standard",
  "Strong",
  "Weak",
  "HBFSS"
)

significance_method_labels <- c(
  "Standard" = "Std",
  "Strong" = "Str",
  "Weak" = "Weak",
  "HBFSS" = "HBFSS"
)

significance_method_sizes <- c(
  "Standard" = 2.85,
  "Strong" = 3.15,
  "Weak" = 3.05,
  "HBFSS" = 2.55
)

significance_method_colors <- c(
  "Standard" = plot_palette$standard,
  "Strong" = plot_palette$strong,
  "Weak" = plot_palette$weak,
  "HBFSS" = plot_palette$hbfss
)

# Filled DESeq2 symbols plus a star for HBFSS keep the shared key visually
# obvious in every panel, including reduced mobile views and exported legends.
significance_method_shapes <- c(
  "Standard" = 18,
  "Strong" = 15,
  "Weak" = 17,
  "HBFSS" = 8
)

build_significance_plot_long <- function(df) {
  rows <- list()

  add_method <- function(flag_col, method_name) {
    keep <- !is.na(df[[flag_col]]) & df[[flag_col]]
    if (!any(keep)) return(NULL)
    out <- df[keep, , drop = FALSE]
    out$Method <- method_name
    out
  }

  rows[["Standard"]] <- add_method("standard_flag", "Standard")
  rows[["Strong"]] <- add_method("strong_cnh_flag", "Strong")
  rows[["Weak"]] <- add_method("weak_significant_flag", "Weak")
  rows[["HBFSS"]] <- add_method("hbfss_flag", "HBFSS")
  rows <- Filter(Negate(is.null), rows)

  if (!length(rows)) {
    out <- df[0, , drop = FALSE]
    out$Method <- factor(character(0), levels = significance_method_levels)
    return(out)
  }

  out <- dplyr::bind_rows(rows)
  out$Method <- factor(out$Method, levels = significance_method_levels)

  draw_rank <- c(HBFSS = 1L, Standard = 2L, Strong = 3L, Weak = 4L)
  out$.draw_rank <- unname(draw_rank[as.character(out$Method)])
  out <- out[order(out$.draw_rank), , drop = FALSE]
  out$.draw_rank <- NULL
  out
}

plot_expand_xy <- function() {
  list(
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.10))),
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12)))
  )
}

manuscript_theme <- function() {
  theme_bw(base_size = base_theme_size) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = base_theme_size + 1,
        hjust = 0.5,
        lineheight = 1.00,
        margin = margin(b = 4)
      ),
      plot.subtitle = element_text(
        size = base_theme_size - 1,
        hjust = 0.5,
        lineheight = 1.00,
        margin = margin(b = 5)
      ),
      plot.caption = element_text(
        size = base_theme_size - 3,
        hjust = 0.5,
        colour = "grey30",
        lineheight = 0.98,
        margin = margin(t = 6)
      ),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(colour = "black"),
      legend.title = element_text(face = "bold"),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.margin = margin(1, 1, 1, 1),
      legend.spacing.x = unit(4, "pt"),
      legend.spacing.y = unit(1, "pt"),
      legend.text = element_text(size = base_theme_size - 1),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey88"),
      plot.margin = margin(10, 12, 10, 10)
    )
}

shared_panel_legend <- function(plot_obj) {
  g <- ggplotGrob(plot_obj + theme(legend.position = "bottom",
                                    legend.title = element_text(margin = margin(r = 12))))   # room so the bold title is not clipped
  guide_idx <- which(vapply(g$grobs, function(x) x$name, character(1)) == "guide-box")

  if (length(guide_idx) == 0L) {
    return(NULL)
  }

  g$grobs[[guide_idx[1]]]
}

# A panel's real data can legitimately have zero rows for a method (e.g. no
# Weak-CNH discoveries in a given view). When that happens to be true of the
# specific panel a legend gets borrowed from, ggplot silently omits that
# method's marker glyph from the legend key even with drop = FALSE. To
# guarantee every manuscript legend always shows all four method markers,
# build the shared legend from a small synthetic dataset that always
# contains exactly one row per method, rather than reusing a real panel.
build_full_method_legend <- function() {
  dummy <- data.frame(
    x = rep(0, length(significance_method_levels)),
    y = rep(0, length(significance_method_levels)),
    Method = factor(significance_method_levels, levels = significance_method_levels)
  )

  p <- ggplot(dummy, aes(x = x, y = y, color = Method, shape = Method, size = Method)) +
    geom_point(alpha = 0.98, stroke = 0.90) +
    scale_color_manual(
      values = significance_method_colors,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method",
      guide = guide_legend(
        nrow = 1,
        byrow = TRUE,
        override.aes = list(
          shape = unname(significance_method_shapes[significance_method_levels]),
          color = unname(significance_method_colors[significance_method_levels]),
          size = rep(3.4, length(significance_method_levels)),
          alpha = rep(1, length(significance_method_levels)),
          stroke = rep(0.85, length(significance_method_levels))
        )
      )
    ) +
    scale_shape_manual(
      values = significance_method_shapes,
      breaks = significance_method_levels,
      drop = FALSE,
      guide = "none"
    ) +
    scale_size_manual(
      values = significance_method_sizes,
      breaks = significance_method_levels,
      guide = "none"
    ) +
    manuscript_theme() +
    theme(legend.position = "bottom")

  shared_panel_legend(p)
}



strip_legend <- function(p) {
  p + theme(legend.position = "none")
}

assemble_one_legend_panel <- function(plot_list, panel_title, ncol = length(plot_list), width_legend = TRUE,
                                      legend_source = c("methods", "first_plot")) {
  legend_source <- match.arg(legend_source)
  plot_list <- Filter(Negate(is.null), plot_list)

  if (length(plot_list) == 0L) {
    return(NULL)
  }

  legend <- if (identical(legend_source, "first_plot")) {
    shared_panel_legend(plot_list[[1]])   # e.g. treatment/control key for PCA panels
  } else {
    build_full_method_legend()
  }
  no_legend <- lapply(plot_list, strip_legend)

  row <- do.call(
    gridExtra::arrangeGrob,
    c(no_legend, list(ncol = ncol))
  )

  if (is.null(legend)) {
    return(
      gridExtra::arrangeGrob(
        row,
        ncol = 1,
        top = grid::textGrob(
          panel_title,
          gp = grid::gpar(fontface = "bold", cex = 1.15)
        )
      )
    )
  }

  gridExtra::arrangeGrob(
    row,
    legend,
    ncol = 1,
    heights = c(12, 1.4),
    top = grid::textGrob(
      panel_title,
      gp = grid::gpar(fontface = "bold", cex = 1.15)
    )
  )
}

# Browsable index of every figure in the archive: Figure_Gallery.html sits at the
# top of the output folder and of SEQUENCE_ALL_FIGURES.zip and opens the PNGs by
# relative path, so it works straight from the unzipped folder in any browser.
write_figure_gallery <- function(relative_files) {
  files_js <- paste0("[", paste0('"', gsub('"', "", relative_files), '"', collapse = ","), "]")
  html <- c(
'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
'<title>EVS figures</title><style>',
':root{color-scheme:light dark;--bg:light-dark(#eef3f7,#0a2540);--ink:light-dark(#0a2540,#e8f1f8);--mute:light-dark(#4b627a,#9fb6cc);--line:light-dark(#cfdbe6,#1d3c5c);--sky:light-dark(#1d6fb8,#8fd3ff);--pink:#ff5c8a}',
'*{box-sizing:border-box;min-width:0}body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 system-ui,-apple-system,"Segoe UI",sans-serif}',
'.band{padding:clamp(20px,3vw,40px) max(4vw,16px)}h1{font-weight:300;font-size:clamp(28px,4vw,44px);line-height:1.05;margin:0 0 8px}header p{margin:0;color:var(--mute);max-width:70ch}',
'.row{display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin-top:10px}.row label{font-size:13px;color:var(--mute)}',
'.chip{font:inherit;font-size:14px;border:1px solid var(--line);background:transparent;color:var(--ink);border-radius:999px;padding:8px 14px;min-height:40px;cursor:pointer}.chip[aria-pressed=true]{background:var(--sky);border-color:var(--sky);color:light-dark(#fff,#0a2540)}',
'.chip:focus-visible,.plate:focus-visible{outline:3px solid var(--pink);outline-offset:2px}',
'section{margin-bottom:32px}h2{font-weight:600;font-size:20px;margin:0 0 12px}h2 span{font-weight:400;font-size:14px;color:var(--mute);margin-left:8px}',
'.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(100%,var(--min,300px)),1fr));gap:14px}.wide{--min:560px}',
'.plate{display:flex;flex-direction:column;background:#fff;border-radius:6px;overflow:hidden;cursor:zoom-in;border:0;padding:0;font:inherit;text-align:left;box-shadow:0 6px 18px rgba(10,37,64,.12)}',
'.plate img{width:100%;height:auto;display:block}.plate span{padding:8px 10px;font-size:13px;color:#34495e;border-top:1px solid #e6edf3;overflow-wrap:anywhere}',
'.lb{position:fixed;inset:0;background:rgba(6,22,40,.94);display:none;flex-direction:column;z-index:10}.lb.open{display:flex}',
'.bar{display:flex;gap:8px;align-items:center;padding:10px 14px;color:#e8f1f8;font-size:14px}.bar b{flex:1;overflow-wrap:anywhere}',
'.bar button{font:inherit;min-height:44px;min-width:44px;border-radius:6px;border:1px solid #2c4d70;background:#0f3154;color:#e8f1f8;cursor:pointer;padding:0 12px}',
'.stage{flex:1;overflow:auto;display:flex;align-items:flex-start;justify-content:center;padding:0 12px 16px}.stage img{max-width:100%;height:auto;background:#fff}.stage.zoom img{max-width:none}',
'</style></head><body>',
sprintf('<header class="band"><h1>EVS figures</h1><p>k method: %s. Tracks: %s. %d figures; click one to open it full size, arrow keys step through.</p>',
        EVS_K_METHOD, paste(unname(track_short[EVS_TRACKS]), collapse = ", "), length(relative_files)),
'<div class="row" id="secRow"><label>Panel</label></div><div class="row" id="cmpRow"><label>Time point</label></div><div class="row" id="trRow"><label>Track</label></div></header>',
'<main class="band" id="main"></main>',
'<div class="lb" id="lb" role="dialog" aria-modal="true"><div class="bar"><button id="prev" aria-label="Previous">&#8249;</button><b id="nm"></b><button id="zoom">Actual size</button><button id="next" aria-label="Next">&#8250;</button><button id="close" aria-label="Close">&#10005;</button></div><div class="stage" id="stage"><img id="big" alt=""></div></div>',
'<script>{',
paste0('const FILES=', files_js, ';'),
'const ORDER=["Discovery counts","Volcano","PCA","PC1 evidence","EVS sites","3\'aTWAS","c1/c2 2D","Validation","APA","3\'aTWAS enrichment","Time course","Other"];',
'const WIDE=new Set(["Discovery counts","Volcano","HBFSS calibration","3\'aTWAS","Validation","APA","3\'aTWAS enrichment","Time course"]);',
'const sec=n=>/Figure_V1_/.test(n)?"Validation":/Figure_A1_/.test(n)?"APA":/Figure_T1_/.test(n)?"3\'aTWAS enrichment":/Figure_C1_/.test(n)?"Time course":/EVS_Sites/.test(n)?"EVS sites":/c1_c2/.test(n)?"c1/c2 2D":/Volcano/.test(n)?"Volcano":/PCA_EVS/.test(n)?"PCA":/PC1_Evidence/.test(n)?"PC1 evidence":/TWAS/.test(n)?"3\'aTWAS":/HBFSS/.test(n)?"HBFSS calibration":/Discovery/.test(n)?"Discovery counts":"Other";',
'const figs=FILES.map(f=>{const n=f.split("/").pop().replace(/\\.png$/i,"");const c=(n.match(/RT\\d_ZT\\d+/)||[""])[0];const t=(n.match(/(NormEVS|RawEVS|VSTEVS|CPMEVS|PearsonEVS)/)||[""])[0];return{f,n,sec:sec(n),cmp:c,tr:t}});',
'const CMPS=[...new Set(figs.map(x=>x.cmp).filter(Boolean))].sort((a,b)=>(+a.match(/RT(\\d)/)[1])-(+b.match(/RT(\\d)/)[1]));',
'const TRS=["NormEVS","RawEVS","VSTEVS","CPMEVS","PearsonEVS"].filter(t=>figs.some(x=>x.tr===t));',
'const esc=s=>String(s).replace(/[&<>"\']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;","\\"":"&quot;","\'":"&#39;"}[c]));',
'const st={sec:"All",cmp:"All",tr:"All"};let shown=[],cur=0;',
'const chips=(id,k,vals)=>document.getElementById(id).insertAdjacentHTML("beforeend",["All",...vals].map(v=>`<button class="chip" data-k="${k}" data-v="${esc(v)}" aria-pressed="${v==="All"}">${esc(v)}</button>`).join(""));',
'const render=()=>{shown=figs.filter(x=>(st.sec==="All"||x.sec===st.sec)&&(st.cmp==="All"||!x.cmp||x.cmp===st.cmp)&&(st.tr==="All"||!x.tr||x.tr===st.tr)).sort((a,b)=>ORDER.indexOf(a.sec)-ORDER.indexOf(b.sec));',
'document.getElementById("main").innerHTML=shown.length?ORDER.map(s=>{const L=shown.filter(x=>x.sec===s);return L.length?`<section><h2>${esc(s)}<span>${L.length}</span></h2><div class="grid${WIDE.has(s)?" wide":""}">${L.map(x=>`<button class="plate" data-i="${shown.indexOf(x)}"><img loading="lazy" src="${esc(x.f)}" alt="${esc(x.n)}"><span>${esc(x.n.replace(/^Figure_/,"").replace(/_/g," "))}</span></button>`).join("")}</div></section>`:""}).join(""):"<p>No figures match these filters.</p>";};',
'const lb=document.getElementById("lb"),big=document.getElementById("big"),stage=document.getElementById("stage");',
'const open=i=>{cur=(i+shown.length)%shown.length;const x=shown[cur];big.src=x.f;big.alt=x.n;document.getElementById("nm").textContent=`${cur+1} / ${shown.length} \u00b7 ${x.n.replace(/^Figure_/,"").replace(/_/g," ")}`;lb.classList.add("open");stage.scrollTop=0;};',
'const shut=()=>{lb.classList.remove("open");stage.classList.remove("zoom");};',
'document.addEventListener("click",e=>{const c=e.target.closest(".chip");if(c){st[c.dataset.k]=c.dataset.v;document.querySelectorAll(`.chip[data-k="${c.dataset.k}"]`).forEach(b=>b.setAttribute("aria-pressed",b===c));render();return;}const p=e.target.closest(".plate");if(p)open(+p.dataset.i);});',
'document.getElementById("prev").onclick=()=>open(cur-1);document.getElementById("next").onclick=()=>open(cur+1);document.getElementById("close").onclick=shut;document.getElementById("zoom").onclick=()=>stage.classList.toggle("zoom");',
'document.addEventListener("keydown",e=>{if(!lb.classList.contains("open"))return;if(e.key==="Escape")shut();if(e.key==="ArrowLeft")open(cur-1);if(e.key==="ArrowRight")open(cur+1);});',
'chips("secRow","sec",ORDER.filter(s=>figs.some(x=>x.sec===s)));chips("cmpRow","cmp",CMPS);chips("trRow","tr",TRS);render();',
'}</script></body></html>')
  path <- file.path(output_dir, "Figure_Gallery.html")
  writeLines(html, path, useBytes = TRUE)
  basename(path)
}

create_all_figures_zip <- function() {
  # The manuscript figure archive contains curated PNG panels only. Individual
  # per-view figures and duplicate PDF renditions remain available in the output
  # tree when generated, but are excluded from the archive to avoid redundancy.
  panel_patterns <- c(
    "/Panels/.*\\.png$",
    "/Combined_Figures/.*\\.png$",
    "/TWAS/figures/Figure_TWAS_Gene_Support\\.png$"
  )

  all_png <- list.files(
    output_dir,
    recursive = TRUE,
    full.names = TRUE,
    pattern = "\\.png$",
    ignore.case = TRUE
  )
  all_png <- all_png[file.info(all_png)$isdir %in% FALSE]

  normalized <- gsub("\\\\", "/", all_png)
  keep <- rep(FALSE, length(all_png))
  for (pat in panel_patterns) keep <- keep | grepl(pat, normalized)
  figure_files <- all_png[keep]

  # The global TWAS method-count figure is intentionally excluded because the
  # per-comparison five-view TWAS panels already contain the same count summary.
  figure_files <- figure_files[
    !grepl("Figure_TWAS_Method_Counts\\.png$", figure_files)
  ]

  if (!length(figure_files)) {
    stop("No curated manuscript PNG panels were found for SEQUENCE_ALL_FIGURES.zip.")
  }

  zip_path <- file.path(output_dir, "SEQUENCE_ALL_FIGURES.zip")
  if (file.exists(zip_path)) unlink(zip_path, force = TRUE)

  root_norm <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  file_norm <- normalizePath(figure_files, winslash = "/", mustWork = TRUE)
  relative_files <- substring(file_norm, nchar(root_norm) + 2L)
  relative_files <- sort(unique(relative_files))
  relative_files <- c(write_figure_gallery(relative_files), relative_files)   # gallery first in the ZIP

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(output_dir)
  utils::zip(zipfile = basename(zip_path), files = relative_files, flags = "-q")

  if (!file.exists(zip_path)) stop("Figure ZIP creation failed: ", zip_path)
  normalizePath(zip_path, winslash = "/", mustWork = TRUE)
}

create_all_tables_zip <- function() {
  # The manuscript table archive contains the concise tables used to interpret
  # significance, EVS/PCA evidence, and 3'aTWAS overlap. Per-view working tables
  # remain in their comparison folders but are not duplicated in the archive.
  wanted <- character(0)

  add_if_exists <- function(path) {
    if (file.exists(path)) wanted <<- c(wanted, path)
  }

  add_if_exists(file.path(summary_table_dir, "Table_DE_Method_Counts.csv"))
  add_if_exists(file.path(summary_table_dir, "Table_EVS_PCA_Evidence.csv"))
  add_if_exists(file.path(summary_table_dir, "Table_EVS_c1_c2_Summary.csv"))
  add_if_exists(file.path(summary_table_dir, "Table_EVS_Trend_K.csv"))
  add_if_exists(file.path(summary_table_dir, "Table_apeglm_Prior.csv"))
  for (f in list.files(summary_table_dir, pattern = "^Table_EVS_Trend_K_Scan_.*\\.csv$", full.names = TRUE)) add_if_exists(f)
  for (f in list.files(summary_table_dir, pattern = "^Table_EVS_Pareto_Front_.*\\.csv$", full.names = TRUE)) add_if_exists(f)
  add_if_exists(file.path(output_dir, "Figure_Failures.csv"))
  add_if_exists(file.path(output_dir, "Additional_Analyses_Status.txt"))
  for (f in list.files(summary_table_dir, pattern = "^Table_(Validation|V2|V3|APA|TWAS_Enrichment|TimeCourse)_.*\\.csv$", full.names = TRUE)) add_if_exists(f)
  for (f in list.files(file.path(output_dir, "Full_Results"), pattern = "\\.csv\\.gz$", full.names = TRUE)) add_if_exists(f)

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    add_if_exists(file.path(
      output_dir,
      comparison_name,
      paste0("Table_", comparison_name, "_Significant_Sites_All_Views.csv")
    ))
    add_if_exists(file.path(
      output_dir,
      comparison_name,
      "Table_Method_Counts_All_Views.csv"
    ))
  }

  add_if_exists(file.path(output_dir, "TWAS", "tables", "Table_TWAS_Overlap_PAS.csv"))
  add_if_exists(file.path(output_dir, "TWAS", "tables", "Table_TWAS_Overlap_Genes.csv"))
  add_if_exists(file.path(output_dir, "TWAS", "tables", "Table_TWAS_Method_Counts.csv"))

  wanted <- sort(unique(wanted))
  if (!length(wanted)) stop("No manuscript tables were found for SEQUENCE_ALL_TABLES.zip.")

  zip_path <- file.path(output_dir, "SEQUENCE_ALL_TABLES.zip")
  if (file.exists(zip_path)) unlink(zip_path, force = TRUE)

  root_norm <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  file_norm <- normalizePath(wanted, winslash = "/", mustWork = TRUE)
  relative_files <- substring(file_norm, nchar(root_norm) + 2L)

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(output_dir)
  utils::zip(zipfile = basename(zip_path), files = relative_files, flags = "-q")

  if (!file.exists(zip_path)) stop("Table ZIP creation failed: ", zip_path)
  normalizePath(zip_path, winslash = "/", mustWork = TRUE)
}

# =============================================================================
# SECTION 2 OF 5
# IMPORT COUNT MATRIX AND ANNOTATION
# =============================================================================

count_file <- resolve_existing_file(count_file_candidates, "WTTS count file")

message("Using count file: ", count_file)
message("Repository root: ", repo_root)
message("Output directory: ", output_dir)

WTTS_Seq <- read.csv(
  count_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

WTTS_Seq <- as.data.frame(
  WTTS_Seq,
  stringsAsFactors = FALSE
)

WTTS_Seq$OrigID <- as.character(WTTS_Seq$OrigID)
WTTS_Seq$Symbol <- as.character(WTTS_Seq$Symbol)

assert_required_columns(
  WTTS_Seq,
  c("OrigID", "Symbol"),
  object_name = "WTTS count file"
)

assert_required_columns(
  WTTS_Seq,
  meta_all$id,
  object_name = "WTTS count file sample columns"
)

coerce_count_column <- function(x) {
  suppressWarnings(
    as.numeric(
      gsub(
        ",",
        "",
        trimws(as.character(x)),
        fixed = TRUE
      )
    )
  )
}

for (sid in meta_all$id) {
  WTTS_Seq[[sid]] <- coerce_count_column(WTTS_Seq[[sid]])
}

WTTS_Seq <- WTTS_Seq[
  !is.na(WTTS_Seq$OrigID) & nzchar(trimws(WTTS_Seq$OrigID)),
  ,
  drop = FALSE
]

sample_na <- rowSums(is.na(WTTS_Seq[, meta_all$id, drop = FALSE])) > 0

if (any(sample_na)) {
  message("Removing ", sum(sample_na), " rows with missing or nonnumeric sample counts.")
}

WTTS_Seq <- WTTS_Seq[!sample_na, , drop = FALSE]

WTTS_Seq$feature_id <- make.unique(as.character(WTTS_Seq$OrigID), sep = "_dup")
rownames(WTTS_Seq) <- WTTS_Seq$feature_id

OrigID_Symbol <- data.frame(
  feature_id = WTTS_Seq$feature_id,
  orig_id = WTTS_Seq$OrigID,
  gene_symbol = WTTS_Seq$Symbol,
  stringsAsFactors = FALSE
)

OrigID_Symbol$feature_id <- as.character(OrigID_Symbol$feature_id)
OrigID_Symbol$orig_id <- as.character(OrigID_Symbol$orig_id)
OrigID_Symbol$gene_symbol <- as.character(OrigID_Symbol$gene_symbol)

OrigID_Symbol <- OrigID_Symbol %>%
  dplyr::mutate(
    gene_symbol = dplyr::if_else(
      is.na(gene_symbol),
      "",
      trimws(gene_symbol)
    )
  ) %>%
  dplyr::arrange(
    feature_id,
    dplyr::desc(gene_symbol != ""),
    gene_symbol
  ) %>%
  dplyr::distinct(
    feature_id,
    .keep_all = TRUE
  ) %>%
  dplyr::mutate(
    gene_symbol = dplyr::na_if(gene_symbol, "")
  )




# -----------------------------------------------------------------------------
# Gene/PAS annotation used by the final 3'aTWAS analysis
# -----------------------------------------------------------------------------

valid_gene_symbol <- function(x) {
  x <- trimws(as.character(x))
  !is.na(x) & nzchar(x) & x != "-" & grepl("[A-Za-z0-9]", x)
}

gene_key <- function(x) {
  x <- trimws(as.character(x))
  x[!valid_gene_symbol(x)] <- NA_character_
  toupper(x)
}

collapse_unique <- function(x, sep = "; ") {
  x <- unique(trimws(as.character(x)))
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(NA_character_)
  paste(sort(x), collapse = sep)
}

safe_min_numeric <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else min(x)
}

safe_max_numeric <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else max(x)
}

WTTS_gene_pas_summary <- OrigID_Symbol %>%
  dplyr::mutate(gene_key = gene_key(gene_symbol)) %>%
  dplyr::filter(!is.na(gene_key)) %>%
  dplyr::group_by(gene_key) %>%
  dplyr::summarise(
    WTTS_Gene = dplyr::first(gene_symbol[valid_gene_symbol(gene_symbol)]),
    WTTS_PAS_n = dplyr::n_distinct(orig_id),
    .groups = "drop"
  ) %>%
  dplyr::mutate(APA_multi_PAS = WTTS_PAS_n >= 2L)

# =============================================================================
# SECTION 3 OF 5
# EVS CONSTRUCTION AND EVS SUPPORT FIGURES
# =============================================================================

prepare_comparison_data <- function(comparison_name, group1_prefix, group2_prefix, WTTS_Seq, meta_all) {
  keep_ids <- grepl(paste0("^", group1_prefix, "_"), meta_all$id) |
    grepl(paste0("^", group2_prefix, "_"), meta_all$id)

  meta_sub <- meta_all[keep_ids, , drop = FALSE]

  coldata <- meta_sub[, c("condition"), drop = FALSE]

  sample_ids <- rownames(meta_sub)

  missing_samples <- setdiff(sample_ids, colnames(WTTS_Seq))

  if (length(missing_samples) > 0L) {
    stop(
      "Missing samples in WTTS file for ",
      comparison_name,
      ": ",
      paste(missing_samples, collapse = ", ")
    )
  }

  count_sub <- WTTS_Seq[, sample_ids, drop = FALSE]
  rownames(count_sub) <- rownames(WTTS_Seq)
  count_sub <- count_sub[rowSums(as.matrix(count_sub)) > 0, , drop = FALSE]

  stopifnot(all(colnames(count_sub) == rownames(coldata)))

  list(
    comparison_name = comparison_name,
    count_matrix = coerce_raw_count_matrix_for_deseq2(
      count_sub,
      context = paste0(comparison_name, " raw comparison matrix")
    ),
    coldata = coldata
  )
}


coerce_raw_count_matrix_for_deseq2 <- function(count_mat, context = "count matrix") {
  original_rownames <- rownames(count_mat)
  original_colnames <- colnames(count_mat)

  count_mat <- as.matrix(count_mat)

  if (!is.numeric(count_mat)) {
    suppressWarnings(storage.mode(count_mat) <- "numeric")
  }

  if (!is.numeric(count_mat)) {
    stop(context, " must be numeric raw counts before DESeq2.")
  }

  if (any(!is.finite(count_mat) | is.na(count_mat))) {
    stop(context, " contains NA or non-finite values after numeric coercion.")
  }

  if (any(count_mat < 0)) {
    stop(context, " contains negative values; DESeq2 requires non-negative counts.")
  }

  rounded <- round(count_mat)

  if (any(abs(count_mat - rounded) > 1e-6)) {
    warning(context, " contained non-integer values; values were rounded for DESeq2.")
  }

  if (any(rounded > .Machine$integer.max)) {
    stop(context, " contains counts larger than R integer storage can represent.")
  }

  storage.mode(rounded) <- "integer"
  rownames(rounded) <- original_rownames
  colnames(rounded) <- original_colnames

  rounded
}

make_rank_matrix_for_track <- function(count_matrix, coldata, track_key) {
  track_key <- match.arg(track_key, EVS_TRACKS_ALL)
  dds_v <- DESeq2::DESeqDataSetFromMatrix(
    countData = coerce_raw_count_matrix_for_deseq2(count_matrix, context = "VSTEVS pre-split full comparison matrix"),
    colData = coldata, design = make_design_formula(coldata))
  v <- tryCatch(DESeq2::vst(dds_v, blind = TRUE),
                error = function(e) DESeq2::varianceStabilizingTransformation(dds_v, blind = TRUE))
  list(rank_matrix = as.data.frame(SummarizedExperiment::assay(v)),
       preprocessing_label = "DESeq2 variance-stabilizing transformation (blind) prior to EVS")
}

compute_pc1_loading_table <- function(value_df, sample_names, top_n = top_n_target, preprocessing_label = "Normalized prior to EVS") {
  x <- as.matrix(value_df[, sample_names, drop = FALSE])
  storage.mode(x) <- "numeric"

  if (ncol(x) < 2L) {
    stop("EVS PCA requires at least two samples in each condition.")
  }

  # Supplied EVS method: run PCA directly on the pre-split matrix for the
  # condition, extract the PC1 feature eigenvector/loading, take absolute values,
  # rank descending, and select the fixed top-5,000. No log transformation is
  # applied before PCA.
  pca_fit <- stats::prcomp(
    t(x),
    center = TRUE,
    scale. = FALSE,
    rank. = 2
  )

  loading_abs <- abs(pca_fit$rotation[, 1])

  loading_tbl <- data.frame(
    feature_id = names(loading_abs),
    pc1_loading_abs = unname(loading_abs),
    stringsAsFactors = FALSE
  )

  loading_tbl <- loading_tbl[
    order(loading_tbl$pc1_loading_abs, decreasing = TRUE),
    ,
    drop = FALSE
  ]

  loading_tbl$rank <- seq_len(nrow(loading_tbl))

  cutoff_info <- resolve_top_n_cutoff(
    loading_tbl$pc1_loading_abs,
    top_n = top_n
  )

  loading_tbl$split_class <- ifelse(
    loading_tbl$rank <= cutoff_info$top_n_actual,
    "high_loading",
    "background_loading"
  )

  list(
    pca_fit = pca_fit,
    loading_table = loading_tbl,
    cutoff = cutoff_info$cutoff_value,
    top_n_used = cutoff_info$top_n_actual,
    preprocessing_label = preprocessing_label
  )
}

# Power-trend fit and gamma deviance used only to choose the trend-based k.
# Same fitting rule as fit_power_trend(); the deviance is evaluated on all
# usable PASs of the set.
power_trend_dev_fun <- function(p, x, y) {
  f <- exp(p[1]) + exp(p[2]) * x^(-exp(p[3]))
  sum(y / f - log(y / f) - 1)
}

# Fitted power-trend parameters (log scale), or NULL if the fit fails.
power_trend_params <- function(bm, ge) {
  if (length(ge) < 100L) return(NULL)
  p    <- c(log(0.1), log(1), log(1))
  keep <- rep(TRUE, length(ge))
  for (it in 1:20) {
    opt <- tryCatch(stats::optim(p, power_trend_dev_fun, x = bm[keep], y = ge[keep],
                                 method = "Nelder-Mead", control = list(maxit = 5000)), error = function(e) NULL)
    if (is.null(opt) || !all(is.finite(opt$par))) return(NULL)
    p_new <- opt$par
    f     <- exp(p_new[1]) + exp(p_new[2]) * bm^(-exp(p_new[3]))
    keep  <- is.finite(f) & ge / f > 1e-4 & ge / f < 15
    if (sum(keep) < 100L) return(NULL)
    done  <- sum((p_new - p)^2) < 1e-6
    p <- p_new
    if (done) break
  }
  p
}

power_trend_deviance <- function(bm, ge) {
  p <- power_trend_params(bm, ge)
  if (is.null(p)) return(NA_real_)
  d <- power_trend_dev_fun(p, bm, ge)
  if (is.finite(d)) d else NA_real_
}

# Pareto knee, the regime-method rule: keep the Pareto front of (cost, good)
# (lowest cost first; for equal cost the most good, then the largest k; only
# points that raise good), rescale both axes to 0-1, take the point farthest
# from the straight line joining the first and last front points; ties go to
# the most good, then the least cost, then the largest k.
pareto_knee <- function(k, good, cost) {
  d <- data.frame(k = k, good = good, cost = cost)
  d <- d[order(d$cost, -d$good, -d$k), , drop = FALSE]
  d <- d[!duplicated(d$cost), , drop = FALSE]
  prev_best <- c(-Inf, cummax(d$good)[-nrow(d)])
  fr <- d[d$good > prev_best, , drop = FALSE]
  fr <- fr[order(fr$cost, fr$good, fr$k), , drop = FALSE]
  if (nrow(fr) < 3L || diff(range(fr$good)) == 0 || diff(range(fr$cost)) == 0) return(NA_integer_)
  gn <- (fr$good - min(fr$good)) / diff(range(fr$good))
  cn <- (fr$cost - min(fr$cost)) / diff(range(fr$cost))
  x1 <- cn[1]; y1 <- gn[1]; x2 <- cn[length(cn)]; y2 <- gn[length(gn)]
  dist <- abs((y2 - y1) * cn - (x2 - x1) * gn + x2 * y1 - y2 * x1) / sqrt((y2 - y1)^2 + (x2 - x1)^2)
  cand <- fr[abs(dist - max(dist)) < 1e-12, , drop = FALSE]
  cand <- cand[order(-cand$good, cand$cost, -cand$k), , drop = FALSE]
  as.integer(cand$k[1])
}


evs_cutoff_k <- function(count_matrix, coldata, track_key = "vst_evs", record = TRUE) {
  # record = FALSE (validation re-analyses): no cache, no tables written.
  if (!identical(EVS_K_METHOD, "pareto")) return(top_n_target)
  key <- paste(track_key, paste(colnames(count_matrix), collapse = "|"))
  if (record && !is.null(evs_k_cache[[key]])) return(evs_k_cache[[key]])
  cmp_label <- paste(unique(sub("_[0-9]+$", "", colnames(count_matrix))), collapse = "_vs_")
  track_lab <- unname(track_short[track_key])
  label <- paste0(cmp_label, "_", track_lab)        # each track chooses its own k from its own ranking
  message("[", label, "] Choosing EVS k by the dispersion trend...")

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = coerce_raw_count_matrix_for_deseq2(count_matrix, context = paste0(label, " trend-k input")),
    colData = coldata,
    design = make_design_formula(coldata)
  )
  dds <- dds[rowSums(DESeq2::counts(dds)) > 0, ]
  dds <- DESeq2::estimateSizeFactors(dds)
  dds <- DESeq2::estimateDispersionsGeneEst(dds)
  bm <- S4Vectors::mcols(dds)$baseMean
  ge <- S4Vectors::mcols(dds)$dispGeneEst
  rm <- as.matrix(make_rank_matrix_for_track(count_matrix, coldata, track_key)$rank_matrix)   # the VST ranking matrix
  norm <- rm[rownames(dds), colnames(dds), drop = FALSE]

  # The track's ranking: |PC1 loading| within each condition, as in compute_pc1_loading_table().
  cond_rank <- function(ids) {
    pc <- stats::prcomp(t(norm[, ids, drop = FALSE]), center = TRUE, scale. = FALSE, rank. = 2)
    r <- integer(nrow(norm)); r[order(abs(pc$rotation[, 1]), decreasing = TRUE)] <- seq_len(nrow(norm)); r
  }
  r_trt   <- cond_rank(colnames(norm)[coldata$condition == "trt"])
  r_untrt <- cond_rank(colnames(norm)[coldata$condition == "untrt"])

  use <- is.finite(ge) & ge >= 1e-6 & is.finite(bm) & bm > 0
  d_all <- power_trend_deviance(bm[use], ge[use])
  min_set <- 500L                                   # each side needs enough PASs for a stable trend
  score <- function(k) {
    le <- evs_le_mask(r_trt, r_untrt, k, nrow(norm))[use]
    if (sum(le) < min_set || sum(!le) < min_set) return(NA_real_)
    s <- d_all - power_trend_deviance(bm[use][le], ge[use][le]) - power_trend_deviance(bm[use][!le], ge[use][!le])
    if (is.finite(s)) s else NA_real_
  }
  if (!is.finite(d_all)) stop("[", label, "] power-trend fit for all PASs failed; cannot choose k by the trend.")
  k_max <- min(15000L, floor(nrow(norm) / 2))
  scan <- data.frame(k = integer(0), score = numeric(0))
  run_grid <- function(ks) {
    ks <- setdiff(unique(as.integer(ks)), scan$k)
    if (length(ks)) scan <<- rbind(scan, data.frame(k = ks, score = vapply(ks, score, numeric(1))))
    ok <- is.finite(scan$score)
    if (!any(ok)) stop("[", label, "] no candidate k gave a valid trend fit.")
    scan$k[ok][which.max(scan$score[ok])]
  }
  best <- run_grid(seq(250L, k_max, by = 250L))
  best <- run_grid(seq(max(1L, best - 250L), min(k_max, best + 250L), by = 25L))
  best <- run_grid(seq(max(1L, best - 25L), min(k_max, best + 25L), by = 1L))
  scan <- scan[order(scan$k), ]
  message("[", label, "] Fit-gain peak k = ", best, " (score ", signif(max(scan$score, na.rm = TRUE), 6), ")")
  k_peak <- best

  {
    # Trends at the peak; each usable PAS is good (delta > 0) or cost (delta < 0).
    le_pk <- evs_le_mask(r_trt, r_untrt, k_peak, nrow(norm))[use]
    pL <- power_trend_params(bm[use][le_pk], ge[use][le_pk]); pR <- power_trend_params(bm[use][!le_pk], ge[use][!le_pk])
    if (is.null(pL) || is.null(pR)) stop("[", label, "] trend fit at the peak failed; cannot build the Pareto front.")
    trend_at <- function(p, x) exp(p[1]) + exp(p[2]) * x^(-exp(p[3]))
    gdev <- function(y, f) y / f - log(y / f) - 1
    delta <- gdev(ge[use], trend_at(pR, bm[use])) - gdev(ge[use], trend_at(pL, bm[use]))
    entry <- evs_entry_rank(r_trt, r_untrt, nrow(norm))[use]   # k at which the PAS enters the Leading Edge
    ks <- seq_len(k_max)
    good <- cumsum(tabulate(entry[is.finite(delta) & delta > 0 & entry <= k_max], nbins = k_max))
    cost <- cumsum(tabulate(entry[is.finite(delta) & delta < 0 & entry <= k_max], nbins = k_max))
    knee <- pareto_knee(ks, good, cost)
    if (is.na(knee)) stop("[", label, "] Pareto front is degenerate; cannot choose k.")
    best <- knee
    message("[", label, "] Pareto-knee EVS k* = ", best, " (trend peak ", k_peak, "; good ", good[best], ", cost ", cost[best], ")")
    if (record) utils::write.csv(data.frame(Comparison = label, k = ks, good = good, cost = cost),
                     file.path(summary_table_dir, paste0("Table_EVS_Pareto_Front_", label, ".csv")), row.names = FALSE)
  }
  if (!record) return(best)

  utils::write.csv(cbind(Comparison = label, scan),
                   file.path(summary_table_dir, paste0("Table_EVS_Trend_K_Scan_", label, ".csv")), row.names = FALSE)
  k_tab <- file.path(summary_table_dir, "Table_EVS_Trend_K.csv")
  utils::write.csv(rbind(if (file.exists(k_tab)) utils::read.csv(k_tab) else NULL,
                         data.frame(Comparison = cmp_label, Track = track_lab, Method = EVS_K_METHOD, k_star = best, k_peak = k_peak,
                                    Score_at_k_star = if (best %in% scan$k) scan$score[match(best, scan$k)] else score(best), Score_max = max(scan$score, na.rm = TRUE),
                                    Shape = EVS_SHAPE, Leading_Edge = sum(evs_le_mask(r_trt, r_untrt, best, nrow(norm))), PAS = nrow(norm))),
                   k_tab, row.names = FALSE)
  evs_k_cache[[key]] <<- best
  best
}

build_eigenvector_split <- function(count_matrix, coldata, track_key, record = TRUE) {
  track_key <- match.arg(track_key, EVS_TRACKS_ALL)
  evs_k <- evs_cutoff_k(count_matrix, coldata, track_key, record = record)   # pareto: k from this comparison's own ranking

  # The EVS matrix (VST of the full RT/ZT comparison) is used only to choose
  # feature IDs, via condition-specific PCA/PC1 eigenvectors. Downstream DESeq2
  # always receives the corresponding raw-count subset.
  raw_count_matrix <- coerce_raw_count_matrix_for_deseq2(
    count_matrix,
    context = paste0(track_key, " full comparison matrix before EVS")
  )

  rank_obj <- make_rank_matrix_for_track(
    count_matrix = raw_count_matrix,
    coldata = coldata,
    track_key = track_key
  )

  rank_matrix <- rank_obj$rank_matrix
  preprocessing_label <- rank_obj$preprocessing_label

  sample_ids <- colnames(raw_count_matrix)
  trt_ids <- sample_ids[coldata$condition == "trt"]
  untrt_ids <- sample_ids[coldata$condition == "untrt"]

  fit_trt <- compute_pc1_loading_table(
    rank_matrix,
    trt_ids,
    top_n = evs_k,
    preprocessing_label = preprocessing_label
  )

  fit_untrt <- compute_pc1_loading_table(
    rank_matrix,
    untrt_ids,
    top_n = evs_k,
    preprocessing_label = preprocessing_label
  )

  trt_high <- as.character(
    fit_trt$loading_table$feature_id[
      fit_trt$loading_table$rank <= evs_k
    ]
  )

  untrt_high <- as.character(
    fit_untrt$loading_table$feature_id[
      fit_untrt$loading_table$rank <= evs_k
    ]
  )

  if (length(trt_high) != evs_k || length(untrt_high) != evs_k) {
    stop("EVS failed to select exactly the top ", evs_k, " PAS features per condition.")
  }

  if (identical(EVS_SHAPE, "square")) {
    # Supplied Figure 1 / Figure 1B classification.
    joint_ids <- intersect(trt_high, untrt_high)
    disjoint_trt_ids <- setdiff(trt_high, untrt_high)
    disjoint_untrt_ids <- setdiff(untrt_high, trt_high)
    leading_edge_ids <- union(trt_high, untrt_high)
  } else {
    # Circle: combined rank score against the radius through the k cuts.
    all_ids <- rownames(raw_count_matrix); n_all <- length(all_ids)
    r_t <- fit_trt$loading_table$rank[match(all_ids, fit_trt$loading_table$feature_id)]
    r_u <- fit_untrt$loading_table$rank[match(all_ids, fit_untrt$loading_table$feature_id)]
    z_t <- evs_rank_z(r_t, n_all); z_u <- evs_rank_z(r_u, n_all); R_k <- evs_rank_z(evs_k, n_all)
    in_le <- sqrt(z_t^2 + z_u^2) >= R_k
    is_joint <- in_le & z_t >= R_k / sqrt(2) & z_u >= R_k / sqrt(2)
    joint_ids <- all_ids[is_joint]
    disjoint_trt_ids <- all_ids[in_le & !is_joint & z_t >= z_u]
    disjoint_untrt_ids <- all_ids[in_le & !is_joint & z_t < z_u]
    leading_edge_ids <- all_ids[in_le]
  }
  remainder_ids <- setdiff(rownames(raw_count_matrix), leading_edge_ids)

  if (length(leading_edge_ids) == 0L) {
    stop("Leading-edge dataset is empty. Check sample mapping or EVS inputs.")
  }

  if (length(remainder_ids) == 0L) {
    stop("Remainder dataset is empty after the top-", evs_k, " EVS split.")
  }

  list(
    track_key = track_key,
    shape = EVS_SHAPE,
    preprocessing_label = preprocessing_label,
    rank_matrix = rank_matrix,
    fit_trt = fit_trt,
    fit_untrt = fit_untrt,
    trt_top_ids = trt_high,
    untrt_top_ids = untrt_high,
    joint_ids = joint_ids,
    disjoint_trt_ids = disjoint_trt_ids,
    disjoint_untrt_ids = disjoint_untrt_ids,
    leading_edge_ids = leading_edge_ids,
    remainder_ids = remainder_ids,
    downstream_deseq2_input = "raw-count feature subsets for DESeq2",
    raw_dataset = raw_count_matrix,
    leading_edge_dataset = raw_count_matrix[leading_edge_ids, , drop = FALSE],
    remainder_dataset = raw_count_matrix[remainder_ids, , drop = FALSE]
  )
}

# Power dispersion trend: dispersion = a0 + a1 * mean^(-b).
# Fitted like DESeq2's parametric trend (gamma deviance, iterative removal of
# PASs whose gene-wise/fitted ratio is outside 1e-4..15), but b is estimated
# instead of being fixed at 1.
fit_power_trend <- function(dds, dataset_name = "") {
  mc  <- S4Vectors::mcols(dds)
  bm  <- mc$baseMean
  ge  <- mc$dispGeneEst
  use <- is.finite(ge) & ge >= 1e-6 & is.finite(bm) & bm > 0
  bm <- bm[use]; ge <- ge[use]
  if (length(ge) < 100L) stop("too few PASs with gene-wise dispersions for the power trend (", length(ge), ")")

  dev <- function(p, x, y) {                     # gamma deviance, log-parameters
    f <- exp(p[1]) + exp(p[2]) * x^(-exp(p[3]))
    sum(y / f - log(y / f) - 1)
  }
  p    <- c(log(0.1), log(1), log(1))            # start at DESeq2's shape (b = 1)
  keep <- rep(TRUE, length(ge))
  for (it in 1:20) {
    opt   <- stats::optim(p, dev, x = bm[keep], y = ge[keep],
                          method = "Nelder-Mead", control = list(maxit = 5000))
    if (!all(is.finite(opt$par)) || !is.finite(opt$value)) stop("power-trend optimisation returned non-finite values")
    p_new <- opt$par
    f     <- exp(p_new[1]) + exp(p_new[2]) * bm^(-exp(p_new[3]))
    keep  <- is.finite(f) & ge / f > 1e-4 & ge / f < 15
    if (sum(keep) < 100L) stop("too few PASs left after the outlier step")
    done  <- sum((p_new - p)^2) < 1e-6
    p <- p_new
    if (done) break
  }
  a0 <- exp(p[1]); a1 <- exp(p[2]); b <- exp(p[3])
  fitted <- a0 + a1 * bm^(-b)
  if (!all(is.finite(c(a0, a1, b))) || any(!is.finite(fitted)) || any(fitted <= 0) || sum(keep) < 100L) {
    stop("power-trend fit not finite or too few PASs kept")
  }
  message(sprintf("[%s] Power trend: a0 = %.4f, a1 = %.4f, b = %.3f", dataset_name, a0, a1, b))
  trend <- function(q) a0 + a1 * q^(-b)
  attr(trend, "coefficients") <- c(a0 = a0, a1 = a1, b = b)
  attr(trend, "fitType") <- "power"
  trend
}

run_core_analysis <- function(count_mat, coldata, dataset_name, annot_df, write_full = TRUE, ape_prior_scale = NULL) {
  design_formula <- make_design_formula(coldata)

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = coerce_raw_count_matrix_for_deseq2(
      count_mat,
      context = paste0(dataset_name, " DESeq2 input after EVS split")
    ),
    colData = coldata,
    design = design_formula
  )

  dds <- dds[rowSums(DESeq2::counts(dds)) > 0, ]

  dds <- DESeq2::estimateSizeFactors(dds)
  dds <- DESeq2::estimateDispersionsGeneEst(dds)
  trend <- tryCatch(fit_power_trend(dds, dataset_name), error = function(e) {
    message("[", dataset_name, "] Power trend failed (", conditionMessage(e), "); using DESeq2's parametric trend instead.")
    NULL
  })
  if (is.null(trend)) {
    dds <- DESeq2::estimateDispersionsFit(dds, fitType = "parametric")
  } else {
    DESeq2::dispersionFunction(dds) <- trend  # DESeq2 also sets the prior variance here
  }
  dds <- DESeq2::estimateDispersionsMAP(dds)
  dds <- DESeq2::nbinomWaldTest(dds, betaPrior = FALSE)

  res <- DESeq2::results(
    dds,
    contrast = c("condition", "trt", "untrt"),
    alpha = BH_FDR_STANDARD,
    pAdjustMethod = "BH"
  )

  res_strong <- DESeq2::results(
    dds,
    contrast = c("condition", "trt", "untrt"),
    lfcThreshold = lfc_boundary,
    altHypothesis = "greaterAbs",
    alpha = BH_FDR_STRONG,
    pAdjustMethod = "BH"
  )

  res_weak <- DESeq2::results(
    dds,
    contrast = c("condition", "trt", "untrt"),
    lfcThreshold = lfc_boundary,
    altHypothesis = "lessAbs",
    alpha = BH_FDR_WEAK,
    pAdjustMethod = "BH"
  )

  res_all_df <- as.data.frame(res)
  res_all_df$feature_id <- as.character(rownames(res_all_df))

  valid_stat <- is.finite(res_all_df$stat) & !is.na(res_all_df$stat)

  stat_vec <- as.numeric(res_all_df$stat[valid_stat])
  stat_vec <- stat_vec[is.finite(stat_vec) & !is.na(stat_vec)]

  if (length(stat_vec) < 5L) {
    stop(
      sprintf(
        "[%s] Fewer than 5 finite Wald statistics were available for fdrtool.",
        dataset_name
      )
    )
  }

  fdr_fit <- run_empirical_null_fdrtool(
    stat_vec,
    dataset_name = dataset_name
  )

  res_df <- res_all_df

  n_valid <- sum(valid_stat)

  if (length(fdr_fit$pval) != n_valid) {
    stop(sprintf("[%s] fdrtool empirical-p output length mismatch.", dataset_name))
  }

  # Preserve DESeq2's ordinary Wald pvalue and BH-adjusted padj exactly as
  # returned by DESeq2. Empirical p-values are stored in a separate column and
  # are used only for HBFSS/higher-criticism calculations and plotting.
  res_df$empirical_p <- NA_real_
  res_df$empirical_p[valid_stat] <- as.numeric(fdr_fit$pval)

  coef_name <- get_condition_coef(dds)

  if (is.null(ape_prior_scale)) {
    # apeglm's own adaptive prior, estimated from this view's MLE LFCs and SEs.
    shr_list <- DESeq2::lfcShrink(dds, coef = coef_name, type = "apeglm", returnList = TRUE)
    shr <- shr_list[[1]]
    ape_scale_used <- tryCatch(as.numeric(shr_list[[2]]$prior.control$prior.scale), error = function(e) NA_real_)
    ape_source <- "own adaptive prior"
  } else {
    # Shared prior: the adaptive prior estimated on the Original (all PASs) of this comparison.
    shr <- DESeq2::lfcShrink(dds, coef = coef_name, type = "apeglm", apeAdapt = FALSE,
                             prior.control = list(no.shrink = 1, prior.mean = 0, prior.scale = ape_prior_scale, prior.df = 1,
                                                  prior.no.shrink.mean = 0, prior.no.shrink.scale = 15))
    ape_scale_used <- ape_prior_scale
    ape_source <- "shared prior from the Original"
  }
  message(sprintf("[%s] apeglm prior scale (natural-log LFC) = %.4f (%s)", dataset_name, ape_scale_used, ape_source))
  if (write_full) {
    ape_prior_rows[[dataset_name]] <<- data.frame(Dataset = dataset_name, Prior_scale_ln = ape_scale_used,
                                                  Prior_scale_log2 = ape_scale_used / log(2), Source = ape_source)
    save_csv(do.call(rbind, ape_prior_rows), file.path(summary_table_dir, "Table_apeglm_Prior.csv"))
  }

  shr_df <- as.data.frame(shr)
  shr_df$feature_id <- as.character(rownames(shr_df))

  res_df <- dplyr::left_join(
    res_df,
    shr_df[, c("feature_id", "log2FoldChange")],
    by = "feature_id",
    suffix = c("", "_shrunk")
  )

  colnames(res_df)[colnames(res_df) == "log2FoldChange_shrunk"] <- "lfc_shrunk"

  hc_p_threshold_dataset <- safe_hc_thresh(
    res_df$empirical_p,
    dataset_name = dataset_name
  )

  res_df$HBFSS <- abs(res_df$lfc_shrunk) *
    (-log10(pmax(res_df$empirical_p, 1e-300)))

  if (is.na(hc_p_threshold_dataset) ||
      !is.finite(hc_p_threshold_dataset) ||
      hc_p_threshold_dataset <= 0 ||
      hc_p_threshold_dataset > 1) {
    hbfss_threshold_dataset <- NA_real_
    res_df$HBFSS_core_pass <- FALSE
  } else {
    hbfss_threshold_dataset <- abs(log10(hc_p_threshold_dataset)) * lfc_boundary
    res_df$HBFSS_core_pass <- !is.na(res_df$HBFSS) &
      is.finite(res_df$HBFSS) &
      res_df$HBFSS > hbfss_threshold_dataset
  }

  res_df$regulation_direction <- ifelse(
    is.na(res_df$lfc_shrunk),
    NA_character_,
    ifelse(
      res_df$lfc_shrunk > 0,
      "upregulated",
      ifelse(res_df$lfc_shrunk < 0, "downregulated", "no_change")
    )
  )

  res_strong_df <- as.data.frame(res_strong)
  res_strong_df$feature_id <- as.character(rownames(res_strong_df))

  res_weak_df <- as.data.frame(res_weak)
  res_weak_df$feature_id <- as.character(rownames(res_weak_df))

  res_df <- dplyr::left_join(
    res_df,
    res_strong_df[, c("feature_id", "pvalue", "padj")],
    by = "feature_id",
    suffix = c("", "_strong")
  )

  res_df <- dplyr::left_join(
    res_df,
    res_weak_df[, c("feature_id", "pvalue", "padj")],
    by = "feature_id",
    suffix = c("", "_weak")
  )

  colnames(res_df)[colnames(res_df) == "pvalue_strong"] <- "pvalue_strong_effect"
  colnames(res_df)[colnames(res_df) == "padj_strong"] <- "padj_strong_effect"
  colnames(res_df)[colnames(res_df) == "pvalue_weak"] <- "pvalue_weak_effect"
  colnames(res_df)[colnames(res_df) == "padj_weak"] <- "padj_weak_effect"

  res_df$resGA_pvalue <- res_df$pvalue_strong_effect
  res_df$resGA_padj <- res_df$padj_strong_effect
  res_df$resLA_pvalue <- res_df$pvalue_weak_effect
  res_df$resLA_padj <- res_df$padj_weak_effect

  # Final decision flags. DESeq2 ordinary/greaterAbs/lessAbs p-values are
  # kept separate from empirical-null p-values. The manuscript Standard effect
  # combines the ordinary DESeq2 Wald/BH result with the prespecified effect
  # reporting boundary applied to the apeglm-shrunken LFC.
  finite_lfc <- !is.na(res_df$lfc_shrunk) & is.finite(res_df$lfc_shrunk)
  abs_shrunk_lfc <- abs(res_df$lfc_shrunk)

  res_df$standard_flag <- finite_lfc &
    abs_shrunk_lfc >= lfc_boundary &
    !is.na(res_df$padj) &
    res_df$padj < BH_FDR_STANDARD

  res_df$strong_cnh_flag <- finite_lfc &
    abs_shrunk_lfc >= lfc_boundary &
    !is.na(res_df$resGA_padj) &
    res_df$resGA_padj < BH_FDR_STRONG

  res_df$weak_cnh_flag <- finite_lfc &
    abs_shrunk_lfc < lfc_boundary &
    !is.na(res_df$resLA_padj) &
    res_df$resLA_padj < BH_FDR_WEAK

  res_df$hbfss_flag <- finite_lfc &
    !is.na(res_df$HBFSS_core_pass) &
    res_df$HBFSS_core_pass

  # lessAbs alone is not reported as differential expression. Final Weak is the
  # intersection of sub-boundary lessAbs evidence and HBFSS signal evidence.
  res_df$weak_significant_flag <- res_df$weak_cnh_flag & res_df$hbfss_flag

  res_df$standard_hbfss_overlap <- res_df$standard_flag & res_df$hbfss_flag
  res_df$strong_hbfss_overlap <- res_df$strong_cnh_flag & res_df$hbfss_flag
  res_df$weak_hbfss_overlap <- res_df$weak_cnh_flag & res_df$hbfss_flag
  res_df$any_overlap <- res_df$hbfss_flag &
    (res_df$standard_flag | res_df$strong_cnh_flag | res_df$weak_cnh_flag)

  res_df$final_significant_flag <- res_df$standard_flag |
    res_df$strong_cnh_flag |
    res_df$weak_significant_flag |
    res_df$hbfss_flag

  # Standard/Strong are outside the |LFC|=1 reporting boundary, whereas final
  # Weak is inside it. These sets must therefore be disjoint by construction.
  if (any(res_df$standard_flag & res_df$weak_significant_flag, na.rm = TRUE)) {
    stop("Standard and Weak classifications overlapped in ", dataset_name)
  }
  if (any(res_df$strong_cnh_flag & res_df$weak_significant_flag, na.rm = TRUE)) {
    stop("Strong and Weak classifications overlapped in ", dataset_name)
  }
  if (any(res_df$weak_significant_flag & !res_df$hbfss_flag, na.rm = TRUE)) {
    stop("A final Weak PAS lacked HBFSS support in ", dataset_name)
  }

  # Exact decision-rule checks. These are runtime assertions only; they do not
  # create validation tables or alter the reported results.
  expected_standard <- finite_lfc &
    abs_shrunk_lfc >= lfc_boundary &
    !is.na(res_df$padj) &
    res_df$padj < BH_FDR_STANDARD

  expected_strong <- finite_lfc &
    abs_shrunk_lfc >= lfc_boundary &
    !is.na(res_df$resGA_padj) &
    res_df$resGA_padj < BH_FDR_STRONG

  expected_weak_cnh <- finite_lfc &
    abs_shrunk_lfc < lfc_boundary &
    !is.na(res_df$resLA_padj) &
    res_df$resLA_padj < BH_FDR_WEAK

  expected_weak <- expected_weak_cnh & res_df$hbfss_flag
  expected_overlap <- res_df$hbfss_flag &
    (expected_standard | expected_strong | expected_weak_cnh)

  stopifnot(identical(res_df$standard_flag, expected_standard))
  stopifnot(identical(res_df$strong_cnh_flag, expected_strong))
  stopifnot(identical(res_df$weak_cnh_flag, expected_weak_cnh))
  stopifnot(identical(res_df$weak_significant_flag, expected_weak))
  stopifnot(identical(res_df$any_overlap, expected_overlap))

  expected_hbfss <- abs(res_df$lfc_shrunk) *
    (-log10(pmax(res_df$empirical_p, 1e-300)))
  both_na <- is.na(expected_hbfss) & is.na(res_df$HBFSS)
  both_finite <- is.finite(expected_hbfss) & is.finite(res_df$HBFSS)
  close_enough <- rep(FALSE, length(expected_hbfss))
  close_enough[both_finite] <- abs(expected_hbfss[both_finite] - res_df$HBFSS[both_finite]) <=
    1e-12 * pmax(1, abs(expected_hbfss[both_finite]))
  if (!all(both_na | close_enough)) stop("HBFSS arithmetic validation failed for ", dataset_name)

  if (is.finite(hc_p_threshold_dataset) && !is.na(hc_p_threshold_dataset)) {
    expected_htau <- -log10(hc_p_threshold_dataset) * lfc_boundary
    if (!isTRUE(all.equal(hbfss_threshold_dataset, expected_htau, tolerance = 1e-12))) {
      stop("HBFSS threshold arithmetic validation failed for ", dataset_name)
    }
  }

  if (is.finite(hbfss_threshold_dataset) && !is.na(hbfss_threshold_dataset)) {
    expected_hbfss_flag <- finite_lfc & !is.na(res_df$HBFSS) &
      is.finite(res_df$HBFSS) & res_df$HBFSS > hbfss_threshold_dataset
    stopifnot(identical(res_df$hbfss_flag, expected_hbfss_flag))
  }

  base_mean_vec <- res_df$baseMean[!is.na(res_df$baseMean)]

  norm_counts <- as.data.frame(
    DESeq2::counts(dds, normalized = TRUE)
  )

  norm_counts$feature_id <- as.character(rownames(norm_counts))

  mm <- as.data.frame(S4Vectors::mcols(dds))
  mm$feature_id <- as.character(rownames(mm))

  disp_cols_available <- intersect(
    c(
      "feature_id",
      "dispGeneEst",
      "dispFit",
      "dispersion",
      "dispIter",
      "dispOutlier"
    ),
    colnames(mm)
  )

  disp_df <- mm[, disp_cols_available, drop = FALSE]

  annot_df$feature_id <- as.character(annot_df$feature_id)
  if (!"gene_symbol" %in% names(annot_df)) {
    annot_df$gene_symbol <- NA_character_
  }
  annot_df$gene_symbol <- as.character(annot_df$gene_symbol)

  annot_df <- annot_df %>%
    dplyr::mutate(
      gene_symbol = dplyr::if_else(
        is.na(gene_symbol),
        "",
        trimws(gene_symbol)
      )
    ) %>%
    dplyr::arrange(
      feature_id,
      dplyr::desc(gene_symbol != ""),
      gene_symbol
    ) %>%
    dplyr::distinct(
      feature_id,
      .keep_all = TRUE
    ) %>%
    dplyr::mutate(
      gene_symbol = dplyr::na_if(gene_symbol, "")
    )

  norm_counts <- norm_counts[!duplicated(norm_counts$feature_id), , drop = FALSE]
  disp_df <- disp_df[!duplicated(disp_df$feature_id), , drop = FALSE]

  final_df <- res_df %>%
    dplyr::left_join(annot_df, by = "feature_id") %>%
    dplyr::left_join(norm_counts, by = "feature_id") %>%
    dplyr::left_join(disp_df, by = "feature_id")

  final_df$neglog10_padj <- safe_neglog10(final_df$padj)
  final_df$neglog10_empirical_p <- safe_neglog10(final_df$empirical_p, pseudocount = 1e-300)  # same floor as HBFSS

  final_df$dataset_name <- dataset_name
  final_df$hc_p_threshold_dataset <- hc_p_threshold_dataset
  final_df$hbfss_threshold_dataset <- hbfss_threshold_dataset

  preferred_cols <- c(
    "dataset_name",
    "feature_id",
    "orig_id",
    "gene_symbol",
    "baseMean",
    "log2FoldChange",
    "lfc_shrunk",
    "regulation_direction",
    "stat",
    "pvalue",
    "padj",
    "empirical_p",
    "HBFSS",
    "hc_p_threshold_dataset",
    "hbfss_threshold_dataset",
    "resLA_pvalue",
    "resLA_padj",
    "resGA_pvalue",
    "resGA_padj",
    "weak_cnh_flag",
    "strong_cnh_flag",
    "standard_flag",
    "hbfss_flag",
    "weak_significant_flag",
    "final_significant_flag",
    "weak_hbfss_overlap",
    "strong_hbfss_overlap",
    "standard_hbfss_overlap",
    "any_overlap"
  )

  final_df <- final_df[
    ,
    c(
      intersect(preferred_cols, names(final_df)),
      setdiff(names(final_df), preferred_cols)
    ),
    drop = FALSE
  ]

  # Full per-PAS results for this view (every PAS tested, not only significant ones), so any
  # threshold can be compared exactly afterwards. Output only; no call depends on it.
  full_cols <- intersect(c("dataset_name", "feature_id", "gene_symbol", "baseMean", "log2FoldChange", "lfc_shrunk",
                           "pvalue", "padj", "resGA_padj", "resLA_padj", "empirical_p", "HBFSS",
                           "standard_flag", "strong_cnh_flag", "weak_significant_flag", "hbfss_flag"), names(final_df))
  if (write_full) {
    full_dir <- file.path(output_dir, "Full_Results"); dir.create(full_dir, recursive = TRUE, showWarnings = FALSE)
    full_con <- gzfile(file.path(full_dir, paste0("Table_All_PAS_", dataset_name, ".csv.gz")), "w")
    utils::write.csv(final_df[, full_cols, drop = FALSE], full_con, row.names = FALSE); close(full_con)
  }

  list(
    dds = dds,
    results = final_df,
    base_mean_vec = base_mean_vec,
    hc_p_threshold = hc_p_threshold_dataset,
    hbfss_threshold = hbfss_threshold_dataset,
    ape_prior_scale = ape_scale_used
  )
}

build_final_volcano_df <- function(df, y_col = "neglog10_empirical_p") {
  df <- finite_plot_df(df, "lfc_shrunk", y_col)

  # Volcano labels are gene symbols only. Numeric PAS/feature identifiers are
  # never substituted into the figure when a gene symbol is absent.
  df$gene_symbol_plot <- if ("gene_symbol" %in% names(df)) {
    trimws(as.character(df$gene_symbol))
  } else {
    rep(NA_character_, nrow(df))
  }

  df$has_valid_gene_symbol <- !is.na(df$gene_symbol_plot) &
    nzchar(df$gene_symbol_plot) &
    grepl("[A-Za-z]", df$gene_symbol_plot) &
    !df$gene_symbol_plot %in% c("-", ".", "NA", "N/A")

  df[order(df$neglog10_empirical_p, na.last = TRUE), , drop = FALSE]
}

select_final_volcano_labels <- function(df, y_col, n_labels = n_top_labels_volcano) {
  if (!nrow(df)) return(df[0, , drop = FALSE])

  lab_df <- df[
    df$has_valid_gene_symbol &
      !is.na(df$final_significant_flag) &
      df$final_significant_flag,
    ,
    drop = FALSE
  ]

  if (!nrow(lab_df)) return(lab_df[0, , drop = FALSE])

  # Rank final discoveries by the evidence actually used on the HBFSS plotting
  # coordinates, then by effect magnitude. This does not change significance.
  emp <- suppressWarnings(as.numeric(lab_df$empirical_p))
  emp[!is.finite(emp)] <- Inf
  hscore <- suppressWarnings(as.numeric(lab_df$HBFSS))
  hscore[!is.finite(hscore)] <- -Inf

  ord <- order(emp, -hscore, -abs(lab_df$lfc_shrunk), na.last = TRUE)
  lab_df <- lab_df[ord, , drop = FALSE]
  lab_df <- lab_df[seq_len(min(as.integer(n_labels), nrow(lab_df))), , drop = FALSE]

  pas_id <- if ("orig_id" %in% names(lab_df)) {
    as.character(lab_df$orig_id)
  } else {
    as.character(lab_df$feature_id)
  }
  bad_pas <- is.na(pas_id) | !nzchar(trimws(pas_id))
  pas_id[bad_pas] <- as.character(lab_df$feature_id[bad_pas])

  gene_label <- as.character(lab_df$gene_symbol_plot)
  duplicate_gene <- duplicated(gene_label) | duplicated(gene_label, fromLast = TRUE)
  lab_df$plot_label <- ifelse(
    duplicate_gene,
    paste0(gene_label, " [", pas_id, "]"),
    gene_label
  )

  lab_df
}


make_hbfss_boundary_df <- function(plot_df, hbfss_threshold, y_limit) {
  if (!is.finite(hbfss_threshold) || is.na(hbfss_threshold) || hbfss_threshold < 0) {
    return(NULL)
  }

  x_max <- max(
    max(abs(plot_df$lfc_shrunk), na.rm = TRUE),
    lfc_boundary * 1.1
  )

  x_min <- max(0.05, hbfss_threshold / max(y_limit, 1e-6))

  x_abs <- seq(
    x_min,
    x_max,
    length.out = 600
  )

  # HBFSS significance is score-threshold driven. HCp is shown separately as a
  # reference line because it is used to calculate Htau, not as a second gate.
  y_curve <- hbfss_threshold / x_abs

  keep <- is.finite(y_curve) &
    y_curve >= 0 &
    y_curve <= y_limit

  if (!any(keep)) {
    return(NULL)
  }

  x_abs <- x_abs[keep]
  y_curve <- y_curve[keep]

  rbind(
    data.frame(x = -rev(x_abs), y = rev(y_curve), branch = "down"),
    data.frame(x = x_abs, y = y_curve, branch = "up")
  )
}

plot_final_volcano <- function(df, dataset_name, short_title = NULL, label_genes = TRUE, y_limit_override = NULL, n_labels = n_top_labels_volcano) {
  plot_df <- build_final_volcano_df(df, y_col = "neglog10_empirical_p")
  if (!nrow(plot_df)) stop("No finite volcano plotting rows for ", dataset_name)

  method_df <- build_significance_plot_long(plot_df)
  lab_df <- if (isTRUE(label_genes)) {
    select_final_volcano_labels(plot_df, y_col = "neglog10_empirical_p", n_labels = n_labels)
  } else {
    plot_df[0, , drop = FALSE]
  }

  hc_raw <- suppressWarnings(as.numeric(df$hc_p_threshold_dataset[1]))
  htau <- suppressWarnings(as.numeric(df$hbfss_threshold_dataset[1]))
  hc_y <- if (is.finite(hc_raw) && !is.na(hc_raw) && hc_raw > 0 && hc_raw <= 1) {
    safe_neglog10(hc_raw)
  } else NA_real_

  # A shared y_limit_override (computed once across every comparison/view)
  # keeps all manuscript volcano panels on the same vertical scale, so
  # significance magnitudes are visually comparable across timepoints
  # instead of each panel silently rescaling to its own local maximum.
  y_limit <- if (!is.null(y_limit_override) && is.finite(y_limit_override)) {
    y_limit_override
  } else {
    max(plot_df$neglog10_empirical_p, na.rm = TRUE) * 1.05
  }
  boundary_df <- make_hbfss_boundary_df(plot_df, htau, y_limit)

  std_n <- sum(df$standard_flag, na.rm = TRUE)
  str_n <- sum(df$strong_cnh_flag, na.rm = TRUE)
  wk_n <- sum(df$weak_significant_flag, na.rm = TRUE)
  hbfss_n <- sum(df$hbfss_flag, na.rm = TRUE)
  ovlp_n <- sum(df$any_overlap, na.rm = TRUE)

  count_text <- paste0(
    "Std=", std_n,
    "  Str=", str_n,
    "  Wk=", wk_n,
    "  HBFSS=", hbfss_n,
    "  Ovlp=", ovlp_n,
    if (is.finite(hc_raw) && !is.na(hc_raw)) paste0("  HCp=", signif(hc_raw, 3)) else "",
    if (is.finite(htau) && !is.na(htau)) paste0("  Hτ=", signif(htau, 3)) else ""
  )

  plot_title <- if (is.null(short_title)) {
    compact_title(pretty_dataset_label(dataset_name), width = 42)
  } else short_title

  p <- ggplot() +
    geom_point(
      data = plot_df,
      aes(x = lfc_shrunk, y = neglog10_empirical_p),
      color = plot_palette$background,
      shape = 16,
      size = 0.48,
      alpha = 0.22
    ) +
    geom_point(
      data = method_df,
      aes(
        x = lfc_shrunk,
        y = neglog10_empirical_p,
        color = Method,
        shape = Method,
        size = Method
      ),
      alpha = 0.98,
      stroke = 0.90
    ) +
    scale_color_manual(
      values = significance_method_colors,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method",
      guide = guide_legend(
        nrow = 1,
        byrow = TRUE,
        override.aes = list(
          shape = unname(significance_method_shapes[significance_method_levels]),
          color = unname(significance_method_colors[significance_method_levels]),
          size = rep(3.4, length(significance_method_levels)),
          alpha = rep(1, length(significance_method_levels)),
          stroke = rep(0.85, length(significance_method_levels))
        )
      )
    ) +
    scale_shape_manual(
      values = significance_method_shapes,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method",
      guide = "none"
    ) +
    scale_size_manual(
      values = significance_method_sizes,
      breaks = significance_method_levels,
      guide = "none"
    ) +
    geom_vline(
      xintercept = c(-lfc_boundary, lfc_boundary),
      linetype = "dashed",
      linewidth = 0.55,
      colour = plot_palette$threshold
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "solid",
      linewidth = 0.35,
      colour = "grey55"
    ) +
    labs(
      title = plot_title,
      x = "apeglm shrunken log2FC",
      y = expression(-log[10]("Empirical p")),
      caption = compact_caption(count_text, width = 96)
    ) +
    coord_cartesian(clip = "off", ylim = c(0, y_limit)) +
    manuscript_theme() +
    plot_expand_xy() +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.caption = element_text(
        size = base_theme_size - 2,
        hjust = 0.5,
        margin = margin(t = 4)
      ),
      plot.caption.position = "plot",
      plot.margin = margin(10, 12, 10, 10)
    )

  if (!is.na(hc_y) && is.finite(hc_y)) {
    p <- p + geom_hline(
      yintercept = hc_y,
      linetype = "dotted",
      linewidth = 0.65,
      color = plot_palette$hc
    )
  }

  if (!is.null(boundary_df)) {
    p <- p + geom_line(
      data = boundary_df,
      aes(x, y, group = branch),
      inherit.aes = FALSE,
      color = plot_palette$hbfss_line,
      linewidth = 0.80
    )
  }

  if (nrow(lab_df) > 0L) {
    p <- p + ggrepel::geom_text_repel(
      data = lab_df,
      aes(x = lfc_shrunk, y = neglog10_empirical_p, label = plot_label),
      inherit.aes = FALSE,
      show.legend = FALSE,
      size = 2.05,
      color = "black",
      seed = 1,
      # A finite max.overlaps lets ggrepel silently drop the labels it
      # genuinely cannot place without collision, rather than forcing every
      # requested label onto the page and producing illegible overlapping
      # text in dense regions (this matters most in the narrow 5-panel
      # manuscript figures, where each subplot has limited width).
      max.overlaps = 15,
      force = 2.2,
      force_pull = 0.25,
      box.padding = 0.45,
      point.padding = 0.18,
      min.segment.length = 0,
      segment.alpha = 0.60,
      segment.size = 0.22
    )
  }

  p
}

# =============================================================================
# EVS c1 / c2 FIGURES (descriptive; do not change any call or count)
# For each comparison and EVS track, using that track's own PC1 rankings and k:
#   c1 = boundary of the Remainder (outside the top k in both conditions).
#   c2 = per condition, where PASs (walking down that condition's |PC1|
#        ranking) switch to clearly fitting the Leading Edge dispersion trend:
#        each PAS scores 1 if its gene-wise dispersion fits the Leading Edge
#        power trend better than the Remainder power trend (lower gamma
#        deviance), else 0; a three-segment least-squares fit gives c2 as the
#        first breakpoint. SEQUENCE_C2_THETA=<share> uses a threshold instead.
#   Regions: Remainder (inside c1), Divergence (inside c2 in both conditions,
#   not Remainder), Leading Edge regime outside c2 (joint / disjoint).
# Outputs: Combined_Figures/EVS_c1_c2/*.png (in the figures ZIP),
#   Summary_Tables/Table_EVS_c1_c2_*.csv. Used only by the pareto k method;
#   the fixed5000 method is a plain fixed cutoff and never runs any c1/c2 step.
# =============================================================================
C2_THETA <- suppressWarnings(as.numeric(Sys.getenv("SEQUENCE_C2_THETA", unset = "")))
c1c2_summary_rows <- list()
figure_failures <- list()   # figure steps that failed; reported at the end of the run
record_figure_failure <- function(step, e) {
  msg <- conditionMessage(e)
  figure_failures[[length(figure_failures) + 1L]] <<- data.frame(Step = step, Error = msg, stringsAsFactors = FALSE)
  message("FIGURE FAILED [", step, "]: ", msg)
}

c1c2_power_fit <- function(bm, ge) {
  dev <- function(p, x, y) { f <- exp(p[1]) + exp(p[2]) * x^(-exp(p[3])); sum(y / f - log(y / f) - 1) }
  p <- c(log(0.1), log(1), log(1)); keep <- rep(TRUE, length(ge))
  for (it in 1:20) {
    pn <- stats::optim(p, dev, x = bm[keep], y = ge[keep], method = "Nelder-Mead", control = list(maxit = 5000))$par
    f <- exp(pn[1]) + exp(pn[2]) * bm^(-exp(pn[3])); keep <- ge / f > 1e-4 & ge / f < 15
    done <- sum((pn - p)^2) < 1e-6; p <- pn; if (done) break
  }
  co <- exp(p); function(q) co[1] + co[2] * q^(-co[3])
}

c1c2_three_segments <- function(f, n_grid = 400L, min_len = 50L) {
  n <- length(f); cs <- c(0, cumsum(f)); cs2 <- c(0, cumsum(f^2))
  sse <- function(i, j) (cs2[j + 1] - cs2[i + 1]) - (cs[j + 1] - cs[i + 1])^2 / pmax(j - i, 1)
  grid <- unique(round(seq(min_len, n - min_len, length.out = n_grid))); best <- c(Inf, NA, NA)
  for (a in grid) {
    b <- grid[grid > a + min_len]; if (!length(b)) next
    s <- sse(0, a) + sse(a, b) + sse(b, n); i <- which.min(s)
    if (s[i] < best[1]) best <- c(s[i], a, b[i])
  }
  as.integer(best[2])
}

# Every PAS on the two condition PC1 loadings, coloured only by its EVS class
# (joint, disjoint treatment, disjoint control, Remainder); no boundaries drawn.
# Left: raw loadings. Right: the same sites on the rank scale. Made for every
# k method and shape, one figure per comparison and track.
evs_sites_figure <- function(comparison_name, track_key, evs) {
  track <- unname(track_short[track_key]); k <- as.integer(evs$fit_trt$top_n_used)
  ids <- rownames(evs$raw_dataset); n <- length(ids)
  lt <- evs$fit_trt$loading_table; lu <- evs$fit_untrt$loading_table
  r_t <- lt$rank[match(ids, lt$feature_id)]; r_u <- lu$rank[match(ids, lu$feature_id)]
  l_t <- as.numeric(evs$fit_trt$pca_fit$rotation[ids, 1]); l_u <- as.numeric(evs$fit_untrt$pca_fit$rotation[ids, 1])
  if (stats::cor(l_t, l_u) < 0) l_u <- -l_u                            # align the two PC1 signs (display only)
  cls <- ifelse(ids %in% evs$joint_ids, "Joint",
         ifelse(ids %in% evs$disjoint_trt_ids, "Disjoint (treatment)",
         ifelse(ids %in% evs$disjoint_untrt_ids, "Disjoint (control)", "Remainder")))
  lev <- c("Remainder", "Disjoint (treatment)", "Disjoint (control)", "Joint")
  COL <- c("Remainder" = "#C9C9C9", "Disjoint (treatment)" = "#2E6BBF", "Disjoint (control)" = "#E08A1E", "Joint" = "#5B3A8C")
  n_by <- table(factor(cls, levels = lev))
  lab <- paste0(lev, " (", trimws(format(as.integer(n_by), big.mark = ",")), ")")
  d <- data.frame(raw_t = l_t, raw_u = l_u,
                  rk_t = sign(l_t) * evs_rank_z(r_t, n), rk_u = sign(l_u) * evs_rank_z(r_u, n),
                  cls = factor(cls, levels = lev))
  d <- d[order(d$cls), ]                                                  # Remainder drawn first
  lim_raw <- stats::quantile(abs(c(l_t, l_u)), 0.999); lim_rk <- 3.8
  one <- function(x, y, lim, ttl, xl, yl, legend) {
    ggplot2::ggplot(d, ggplot2::aes(.data[[x]], .data[[y]], colour = cls)) +
      ggplot2::geom_hline(yintercept = 0, colour = "#EEEEEE") + ggplot2::geom_vline(xintercept = 0, colour = "#EEEEEE") +
      ggplot2::geom_point(size = 0.45, alpha = 0.8, stroke = 0) +
      ggplot2::scale_colour_manual(values = COL, breaks = lev, labels = lab, name = NULL, drop = FALSE) +
      ggplot2::coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
      ggplot2::labs(title = ttl, x = xl, y = yl) +
      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1))) +
      ggplot2::theme_classic(base_size = 11) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                     legend.position = if (legend) c(0.02, 0.98) else "none", legend.justification = c(0, 1),
                     legend.background = ggplot2::element_rect(fill = grDevices::adjustcolor("white", 0.85), colour = NA))
  }
  p_raw <- one("raw_t", "raw_u", lim_raw, "Raw PC1 loadings", "Treatment PC1 loading", "Control PC1 loading", FALSE)
  p_rk <- one("rk_t", "rk_u", lim_rk, "Same sites on the rank scale", "Treatment PC1 loading (rank scale)",
              "Control PC1 loading (rank scale)", TRUE)
  g <- gridExtra::arrangeGrob(p_raw, p_rk, ncol = 2,
         top = grid::textGrob(sprintf("%s %s, k = %s (%s): every PAS coloured by its EVS class", comparison_name, track,
                                      format(k, big.mark = ","), EVS_SHAPE),
                              x = 0.01, hjust = 0, gp = grid::gpar(fontface = "bold", fontsize = 13)))
  fig_dir <- file.path(paper_fig_dir, "EVS_sites"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(fig_dir, paste0("Figure_EVS_Sites_", comparison_name, "_", track, ".png")), g,
                  width = 14, height = 7.4, dpi = 300, bg = "white")
  invisible(TRUE)
}

evs_c1_c2_figures <- function(comparison_name, track_key, evs, coldata) {
  track <- unname(track_short[track_key]); k <- as.integer(evs$fit_trt$top_n_used)
  ids <- rownames(evs$raw_dataset)
  rk <- function(fit) { lt <- fit$loading_table; as.integer(lt$rank[match(ids, lt$feature_id)]) }
  ld <- function(fit) as.numeric(fit$pca_fit$rotation[ids, 1])
  r_trt <- rk(evs$fit_trt); r_untrt <- rk(evs$fit_untrt)
  dds <- DESeq2::DESeqDataSetFromMatrix(evs$raw_dataset, coldata, make_design_formula(coldata))
  dds <- DESeq2::estimateSizeFactors(dds); dds <- suppressMessages(DESeq2::estimateDispersionsGeneEst(dds))
  bm <- S4Vectors::mcols(dds)$baseMean; ge <- S4Vectors::mcols(dds)$dispGeneEst
  use <- is.finite(ge) & ge >= 1e-6 & is.finite(bm) & bm > 0
  n_ids <- length(ids); z_t <- evs_rank_z(r_trt, n_ids); z_u <- evs_rank_z(r_untrt, n_ids); R_k <- evs_rank_z(k, n_ids)
  circ <- identical(EVS_SHAPE, "circle"); score <- sqrt(z_t^2 + z_u^2)
  le <- evs_le_mask(r_trt, r_untrt, k, n_ids)
  fL <- c1c2_power_fit(bm[use & le], ge[use & le]); fR <- c1c2_power_fit(bm[use & !le], ge[use & !le])
  sdv <- function(y, f) y / f - log(y / f) - 1
  fits_le <- as.numeric(use & (sdv(ge, fR(bm)) - sdv(ge, fL(bm)) > 0)); fits_le[is.na(fits_le)] <- 0
  c2_for <- function(r) {
    f <- fits_le[order(r)]
    if (is.finite(C2_THETA)) {
      sm <- stats::filter(f, rep(1 / 600, 600), sides = 2); i <- which(!is.na(sm) & sm < C2_THETA)[1]
      if (is.na(i)) length(f) else as.integer(i)
    } else c1c2_three_segments(f)
  }
  if (!circ) {
    c2_trt <- min(c2_for(r_trt), k); c2_untrt <- min(c2_for(r_untrt), k)   # c2 must lie outside c1
    rem <- r_trt > k & r_untrt > k; in2 <- r_trt > c2_trt & r_untrt > c2_untrt; joint <- r_trt <= k & r_untrt <= k
    R2 <- NA_real_
  } else {
    # Circle: one c2 for both conditions, along the combined score (largest first).
    n_le <- sum(le); c2_pos <- min(c2_for(-score), n_le)                 # c2 must lie outside c1
    R2 <- max(sort(score, decreasing = TRUE)[max(1L, c2_pos)], R_k)
    c2_trt <- c2_untrt <- c2_pos
    rem <- !le; in2 <- score < R2; joint <- le & z_t >= R_k / sqrt(2) & z_u >= R_k / sqrt(2)
  }
  region <- ifelse(rem, "Remainder", ifelse(in2, "Divergence",
                   ifelse(joint, "Leading Edge regime, joint", "Leading Edge regime, disjoint")))
  Z <- as.matrix(evs$rank_matrix[ids, colnames(evs$raw_dataset), drop = FALSE]); Z <- Z - rowMeans(Z)
  is_trt <- coldata$condition == "trt"
  # Display scale only: each axis is mapped to normal scores by rank, keeping the sign of the loading.
  # The order of sites on every axis is unchanged, so c1 and c2 stay exact boxes, but the heavy-tailed
  # loadings no longer squash the Remainder into a dot.
  rank_normal <- function(v, r) sign(v) * stats::qnorm(1 - (r - 0.5) / (2 * length(r)))
  l_trt <- ld(evs$fit_trt); l_untrt <- ld(evs$fit_untrt)
  if (stats::cor(l_trt, l_untrt) < 0) l_untrt <- -l_untrt            # display only: align PC1 signs
  t_contrast <- drop(Z %*% (ifelse(is_trt, 1, -1) / sqrt(ncol(Z))))
  P <- data.frame(treatment = stats::qnorm((rank(t_contrast) - 0.5) / length(t_contrast)),
                  recovery = rank_normal(l_trt, r_trt), control = rank_normal(l_untrt, r_untrt))
  pc_share <- function(fit) { v <- fit$pca_fit$sdev^2; v[1] / sum(v) }
  out <- data.frame(Comparison = comparison_name, Track = track, PAS = ids, P, rank_trt = r_trt, rank_untrt = r_untrt,
                    region = region, fits_LE_trend = fits_le, stringsAsFactors = FALSE)
  save_csv(out, file.path(summary_table_dir, paste0("Table_EVS_c1_c2_Sites_", comparison_name, "_", track, ".csv")))
  row <- data.frame(Comparison = comparison_name, Track = track, Shape = EVS_SHAPE, k = k, c2_trt = c2_trt, c2_untrt = c2_untrt,
                    c1_radius = if (circ) R_k else NA_real_, c2_radius = R2,
                    Remainder = sum(region == "Remainder"), Divergence = sum(region == "Divergence"),
                    LE_regime_joint = sum(region == "Leading Edge regime, joint"),
                    LE_regime_disjoint = sum(region == "Leading Edge regime, disjoint"), PC1_share_trt = pc_share(evs$fit_trt),
                    PC1_share_untrt = pc_share(evs$fit_untrt))
  c1c2_summary_rows[[paste(comparison_name, track)]] <<- row
  save_csv(do.call(rbind, c1c2_summary_rows), file.path(summary_table_dir, "Table_EVS_c1_c2_Summary.csv"))

  COL <- c(Remainder = "#8A8A8A", Divergence = "#16A085",
           "Leading Edge regime, disjoint" = "#B03A2E", "Leading Edge regime, joint" = "#5B2C83")
  box <- function(m) {
    if (!any(m)) return(data.frame(x = numeric(0), y = numeric(0)))   # empty region: draw nothing
    x <- range(P$recovery[m]); y <- range(P$control[m])               # tight box (raw-count loadings can be one-signed)
    data.frame(x = x[c(1, 2, 2, 1, 1)], y = y[c(1, 1, 2, 2, 1)])
  }
  ring <- function(R) { th <- seq(0, 2 * pi, length.out = 361); data.frame(x = R * cos(th), y = R * sin(th)) }   # circle shape: exact boundary
  lim <- c(stats::quantile(abs(P$recovery), 0.998), stats::quantile(abs(P$control), 0.998))
  n_by <- table(factor(region, levels = names(COL)))
  ord <- order(match(region, names(COL)))
  p2 <- ggplot2::ggplot(out[ord, ], ggplot2::aes(recovery, control, colour = region)) +
    ggplot2::geom_point(size = 0.35, alpha = 0.55, stroke = 0) +
    ggplot2::geom_path(data = if (circ) ring(R2) else box(in2), ggplot2::aes(x, y), inherit.aes = FALSE, colour = "#F39C12", linewidth = 1.3) +
    ggplot2::geom_path(data = if (circ) ring(R_k) else box(rem), ggplot2::aes(x, y), inherit.aes = FALSE, colour = "#2E6BBF", linewidth = 1.3) +
    ggplot2::scale_colour_manual(values = COL, breaks = names(COL), name = NULL,
      labels = paste0(names(COL), " (", trimws(format(as.integer(n_by), big.mark = ",")), ")")) +
    ggplot2::coord_equal(xlim = c(-lim[1], lim[1]), ylim = c(-lim[2], lim[2])) +
    ggplot2::labs(title = sprintf("%s %s: c1 (blue) and c2 (orange), k = %s", comparison_name, track, format(k, big.mark = ",")),
                  subtitle = if (circ) sprintf("Circle. c1 radius %.2f, c2 radius %.2f (%s PASs outside c2).\nPC1 = %.0f%% / %.0f%% of variance.",
                                               R_k, R2, format(sum(score >= R2), big.mark = ","), 100 * pc_share(evs$fit_trt), 100 * pc_share(evs$fit_untrt))
                             else sprintf("c2 = %s (treatment) / %s (control). PC1 = %.0f%% / %.0f%% of variance.",
                                     format(c2_trt, big.mark = ","), format(c2_untrt, big.mark = ","),
                                     100 * pc_share(evs$fit_trt), 100 * pc_share(evs$fit_untrt)),
                  x = "Treatment-condition PC1 loading (rank-normal scale)", y = "Control-condition PC1 loading (rank-normal scale)") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 2)) +
    ggplot2::theme_classic(base_size = 11) + ggplot2::theme(legend.position = "bottom")
  fig_dir <- file.path(paper_fig_dir, "EVS_c1_c2"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(fig_dir, paste0("Figure_EVS_c1_c2_", comparison_name, "_", track, ".png")), p2,
                  width = 7.5, height = 8.2, dpi = 300, bg = "white")

  message("[", comparison_name, " ", track, "] c1/c2 (", EVS_SHAPE, "): k = ", k, ", c2 = ", c2_trt, " / ", c2_untrt,
          ", Remainder ", sum(region == "Remainder"), ", Divergence ", sum(region == "Divergence"),
          ", LE regime ", sum(grepl("^Leading Edge", region)))
  invisible(row)
}

run_one_evs_track <- function(comparison_name, track_key, count_matrix, coldata, annot_df) {
  evs <- build_eigenvector_split(
    count_matrix = count_matrix,
    coldata = coldata,
    track_key = track_key
  )

  message(
    "EVS track ", unname(track_short[track_key]),
    ": top-", evs$fit_trt$top_n_used, " selected independently from each condition PC1 eigenvector (", EVS_K_METHOD, "); downstream Lead/Rem DESeq2 analyses use the corresponding raw-count subsets."
  )

  dataset_list <- list(
    raw_dataset = evs$raw_dataset,
    leading_edge_dataset = evs$leading_edge_dataset,
    remainder_dataset = evs$remainder_dataset
  )

  paper_registry[[registry_key(comparison_name, track_key)]] <<- list(
    comparison_name = comparison_name,
    track_key = track_key,
    evs = evs,
    dataset_list = dataset_list,
    coldata = coldata
  )

  tryCatch(evs_sites_figure(comparison_name, track_key, evs),
           error = function(e) record_figure_failure(paste0("EVS sites ", comparison_name, " ", unname(track_short[track_key])), e))

  if (!identical(EVS_K_METHOD, "fixed5000")) {        # c1/c2 belongs to the data-driven k methods only
    tryCatch(evs_c1_c2_figures(comparison_name, track_key, evs, coldata),
             error = function(e) record_figure_failure(paste0("c1/c2 ", comparison_name, " ", unname(track_short[track_key])), e))
  }

  # Original is independent of the EVS preprocessing path and is analyzed once.
  analysis_dataset_list <- dataset_list
  if (!identical(track_key, ORIGINAL_TRACK)) analysis_dataset_list$raw_dataset <- NULL

  analysis_results <- list()
  shared_scale <- NULL
  # The Original runs first so its adaptive apeglm prior can be shared with the EVS views.
  for (nm in c(intersect("raw_dataset", names(analysis_dataset_list)), setdiff(names(analysis_dataset_list), "raw_dataset"))) {
    dataset_name <- paste(comparison_name, unname(track_short[track_key]), nm, sep = "_")
    fit <- run_core_analysis(
      count_mat = analysis_dataset_list[[nm]],
      coldata = coldata,
      dataset_name = dataset_name,
      annot_df = annot_df,
      ape_prior_scale = if (!identical(nm, "raw_dataset")) shared_scale else NULL
    )
    if (identical(nm, "raw_dataset") && is.finite(fit$ape_prior_scale)) shared_scale <- fit$ape_prior_scale

    analysis_results[[nm]] <- list(
      dds = fit$dds,
      results = fit$results,
      dataset_mat = analysis_dataset_list[[nm]]
    )
  }

  reg <- paper_registry[[registry_key(comparison_name, track_key)]]
  reg$analysis_results <- analysis_results
  paper_registry[[registry_key(comparison_name, track_key)]] <<- reg
  TRUE
}

analysis_view_label <- function(track_key, dataset_key) {
  if (identical(dataset_key, "raw_dataset")) {
    return("Original (No EVS)")
  }

  paste0(
    unname(track_short[track_key]),
    " ",
    ifelse(dataset_key == "leading_edge_dataset", "Lead", "Rem")
  )
}

get_registered_result <- function(comparison_name, track_key, dataset_key) {
  obj <- paper_registry[[registry_key(comparison_name, track_key)]]

  if (is.null(obj) || is.null(obj$analysis_results) ||
      is.null(obj$analysis_results[[dataset_key]])) {
    return(NULL)
  }

  obj$analysis_results[[dataset_key]]$results
}

build_support_label <- function(df) {
  if (!nrow(df)) {
    return(character(0))
  }

  vapply(seq_len(nrow(df)), function(i) {
    tags <- character(0)

    if (isTRUE(df$standard_flag[i])) tags <- c(tags, "Std")
    if (isTRUE(df$strong_cnh_flag[i])) tags <- c(tags, "Strong")
    if (isTRUE(df$weak_significant_flag[i])) tags <- c(tags, "Weak")
    if (isTRUE(df$hbfss_flag[i])) tags <- c(tags, "HBFSS")

    if (!length(tags)) "" else paste(tags, collapse = "+")
  }, character(1))
}

comparison_analysis_views <- function() {
  data.frame(
    track_key = c(ORIGINAL_TRACK, rep(EVS_TRACKS, each = 2L)),
    dataset_key = c("raw_dataset", rep(c("leading_edge_dataset", "remainder_dataset"), times = length(EVS_TRACKS))),
    stringsAsFactors = FALSE
  )
}

analysis_view_folder_name <- function(track_key, dataset_key) {
  if (identical(dataset_key, "raw_dataset")) return("Original_No_EVS")
  paste0(
    unname(track_short[track_key]),
    "_",
    ifelse(dataset_key == "leading_edge_dataset", "Lead", "Rem")
  )
}

analysis_view_paths <- function(comparison_name, track_key, dataset_key) {
  base <- file.path(
    output_dir,
    comparison_name,
    analysis_view_folder_name(track_key, dataset_key)
  )
  fig <- file.path(base, "figures")
  tab <- file.path(base, "tables")
  dir.create(fig, recursive = TRUE, showWarnings = FALSE)
  dir.create(tab, recursive = TRUE, showWarnings = FALSE)
  list(base = base, figures = fig, tables = tab)
}

export_comparison_manuscript_tables <- function(comparison_name) {
  views <- comparison_analysis_views()
  comparison_counts <- list()
  comparison_sig_rows <- list()

  for (i in seq_len(nrow(views))) {
    track_key <- views$track_key[i]
    dataset_key <- views$dataset_key[i]
    df <- get_registered_result(comparison_name, track_key, dataset_key)
    if (is.null(df) || !nrow(df)) next

    paths <- analysis_view_paths(comparison_name, track_key, dataset_key)
    analysis_label <- analysis_view_label(track_key, dataset_key)
    hc <- suppressWarnings(as.numeric(df$hc_p_threshold_dataset[1]))
    htau <- suppressWarnings(as.numeric(df$hbfss_threshold_dataset[1]))

    method_counts <- data.frame(
      Comparison = comparison_name,
      Analysis = analysis_label,
      PAS_tested = nrow(df),
      Std = sum(df$standard_flag, na.rm = TRUE),
      Strong = sum(df$strong_cnh_flag, na.rm = TRUE),
      Weak = sum(df$weak_significant_flag, na.rm = TRUE),
      HBFSS = sum(df$hbfss_flag, na.rm = TRUE),
      Ovlp = sum(df$any_overlap, na.rm = TRUE),
      stringsAsFactors = FALSE
    )

    expected_overlap <- sum(
      df$hbfss_flag & (df$standard_flag | df$strong_cnh_flag | df$weak_cnh_flag),
      na.rm = TRUE
    )
    if (method_counts$Ovlp[1] != expected_overlap) {
      stop("Overlap-count export mismatch: ", comparison_name, " / ", analysis_label)
    }

    save_csv(method_counts, file.path(paths$tables, "Table_Method_Counts.csv"))
    comparison_counts[[length(comparison_counts) + 1L]] <- method_counts

    sig <- df[
      !is.na(df$final_significant_flag) & df$final_significant_flag,
      ,
      drop = FALSE
    ]

    expected_sig_n <- sum(df$final_significant_flag, na.rm = TRUE)
    if (nrow(sig) != expected_sig_n) {
      stop("Significant-PAS export mismatch: ", comparison_name, " / ", analysis_label)
    }

    if (nrow(sig)) {
      pas <- if ("orig_id" %in% names(sig)) as.character(sig$orig_id) else as.character(sig$feature_id)
      bad_pas <- is.na(pas) | !nzchar(trimws(pas))
      pas[bad_pas] <- as.character(sig$feature_id[bad_pas])

      gene <- if ("gene_symbol" %in% names(sig)) as.character(sig$gene_symbol) else rep(NA_character_, nrow(sig))
      gene[is.na(gene) | !nzchar(trimws(gene))] <- NA_character_

      sig_out <- data.frame(
        Comparison = comparison_name,
        Analysis = analysis_label,
        PAS = pas,
        Gene = gene,
        Direction = as.character(sig$regulation_direction),
        Apeglm_LFC = as.numeric(sig$lfc_shrunk),
        Std_p = as.numeric(sig$pvalue),
        Std_BH = as.numeric(sig$padj),
        Strong_p = as.numeric(sig$resGA_pvalue),
        Strong_BH = as.numeric(sig$resGA_padj),
        Weak_p = as.numeric(sig$resLA_pvalue),
        Weak_BH = as.numeric(sig$resLA_padj),
        EmpP = as.numeric(sig$empirical_p),
        HBFSS = as.numeric(sig$HBFSS),
        HCp = hc,
        Htau = htau,
        Std = as.logical(sig$standard_flag),
        Strong = as.logical(sig$strong_cnh_flag),
        Weak = as.logical(sig$weak_significant_flag),
        HBFSS_sig = as.logical(sig$hbfss_flag),
        Ovlp = as.logical(sig$any_overlap),
        Support = build_support_label(sig),
        stringsAsFactors = FALSE
      )

      sig_out <- sig_out[
        order(sig_out$EmpP, -sig_out$HBFSS, -abs(sig_out$Apeglm_LFC), na.last = TRUE),
        ,
        drop = FALSE
      ]
    } else {
      sig_out <- data.frame()
    }

    save_csv(sig_out, file.path(paths$tables, "Table_Significant_Sites.csv"))
    if (nrow(sig_out)) comparison_sig_rows[[length(comparison_sig_rows) + 1L]] <- sig_out

    # Individual view figures are optional. Journal-ready review uses the
    # comparison-level panels generated after all five analysis views are fit.
    if (isTRUE(EXPORT_INDIVIDUAL_VIEW_FIGURES)) {
      dataset_name <- paste(comparison_name, unname(track_short[track_key]), dataset_key, sep = "_")
      volcano <- plot_final_volcano(
        df,
        dataset_name = dataset_name,
        short_title = paste0(comparison_name, " | ", analysis_label),
        label_genes = TRUE
      )
      save_grob(volcano, file.path(paths$figures, "Volcano.png"), width = 8.2, height = 6.4)
      save_grob(volcano, file.path(paths$figures, "Volcano.pdf"), width = 8.2, height = 6.4)
    }
  }

  comparison_counts <- if (length(comparison_counts)) dplyr::bind_rows(comparison_counts) else data.frame()
  if (nrow(comparison_counts)) {
    save_csv(
      comparison_counts,
      file.path(output_dir, comparison_name, "Table_Method_Counts_All_Views.csv")
    )
  }

  comparison_sig <- if (length(comparison_sig_rows)) {
    dplyr::bind_rows(comparison_sig_rows)
  } else {
    data.frame()
  }
  save_csv(
    comparison_sig,
    file.path(
      output_dir,
      comparison_name,
      paste0("Table_", comparison_name, "_Significant_Sites_All_Views.csv")
    )
  )

  invisible(comparison_counts)
}

build_overall_manuscript_summary <- function() {
  rows <- list()
  views <- comparison_analysis_views()

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    for (i in seq_len(nrow(views))) {
      track_key <- views$track_key[i]
      dataset_key <- views$dataset_key[i]
      df <- get_registered_result(comparison_name, track_key, dataset_key)
      if (is.null(df) || !nrow(df)) next

      rows[[length(rows) + 1L]] <- data.frame(
        Comparison = comparison_name,
        Analysis = analysis_view_label(track_key, dataset_key),
        PAS_tested = nrow(df),
        Std = sum(df$standard_flag, na.rm = TRUE),
        Strong = sum(df$strong_cnh_flag, na.rm = TRUE),
        Weak = sum(df$weak_significant_flag, na.rm = TRUE),
        HBFSS = sum(df$hbfss_flag, na.rm = TRUE),
        Ovlp = sum(df$any_overlap, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  }

  if (!length(rows)) data.frame() else dplyr::bind_rows(rows)
}

write_methods_note <- function() {
  methods_text <- c(
    "# Manuscript Methods",
    "",
    "## Study unit and comparisons",
    "The analytical unit was the polyadenylation-site (PAS) feature defined by OrigID in the WTTS-Seq raw-count matrix. PASs were retained as separate observations throughout differential testing and gene symbols were retained as annotation. Four comparisons were analyzed: RT0 versus ZT6, RT2 versus ZT8, RT4 versus ZT10, and RT8 versus ZT14. Within each pairwise comparison, PASs with zero counts across every treatment and control sample were removed before EVS and differential-expression analysis; all remaining nonzero PASs were retained.",
    "",
    "## Eigenvector splitting",
    sprintf("PASs were ranked on the DESeq2 variance-stabilizing transformation (blind) of the full comparison matrix. In pareto mode k was chosen from this ranking (the knee of the cumulative good-versus-cost Pareto front, where good and cost PASs fit the Leading Edge or Remainder dispersion trend better at the trend peak). Within each condition, prcomp was applied to the transposed feature-by-sample matrix with centering and without scaling. PASs were ranked by absolute PC1 loading within each condition, with k = %s. Ranks were put on a common normal scale, z = qnorm(1 - (rank - 0.5) / (2N)); with the %s shape the Leading Edge was %s, and all other PASs formed the Remainder. The Original, Leading Edge and Remainder were each analysed with DESeq2 (own size factors and gene-wise dispersions, power dispersion trend, BH within the view); the Leading Edge and Remainder were shrunk with the apeglm prior estimated on the Original of the same comparison.", if (identical(EVS_K_METHOD, "pareto")) "k* (chosen per comparison by the Pareto knee; Table_EVS_Trend_K.csv)" else format(top_n_target), EVS_SHAPE,
            if (identical(EVS_SHAPE, "circle")) "every PAS with sqrt(z_trt^2 + z_untrt^2) at or beyond the radius of rank k" else "the union of the two conditions' top-k sets"),
    paste0("PASs present in both condition-specific top-loading sets were classified as Joint; PASs present in only one set were classified as Disjoint for that condition. Joint plus both Disjoint sets formed the Leading Edge, and all other PASs formed the Remainder. EVS defined PAS membership only. Downstream DESeq2 analyses received the corresponding raw-count subset and estimated normalization and dispersion parameters within that analysis view. The reported views were ", paste(analysis_view_levels, collapse = ", "), "."),
    "",
    "## DESeq2 model and log2 fold-change shrinkage",
    "Each analysis view was modeled independently with DESeq2 using a negative-binomial generalized linear model with design ~ condition and ZT/untrt as the reference. DESeq2 estimated median-of-ratios size factors, gene-wise dispersions, the mean-dispersion relationship, final dispersions, and Wald statistics for the RT/trt coefficient. Log2 fold changes were then shrunken with apeglm. The Original used apeglm's adaptive prior (heavy-tailed Cauchy, scale estimated from its own MLE fold changes and standard errors); the Leading Edge and Remainder of the same comparison used that same prior (one prior estimated from all PASs; apeAdapt = FALSE with the Original's prior scale), so a PAS's shrinkage did not depend on which EVS subset it was assigned to. The apeglm-shrunken log2 fold change was the reported effect estimate, the effect term in HBFSS, the direction indicator, and the x-coordinate for all significance figures.",
    "",
    "## Standard effect",
    sprintf("The Standard effect used the ordinary two-sided DESeq2 Wald p-value with Benjamini-Hochberg adjustment at FDR %.2f and the prespecified manuscript effect boundary on the apeglm-shrunken estimate. A PAS was reported as Standard when padj < %.2f and |apeglm LFC| >= %.1f. The ordinary DESeq2 Wald p-value/padj were retained separately from the empirical-null p-value used for HBFSS.", BH_FDR_STANDARD, BH_FDR_STANDARD, lfc_boundary),
    "",
    "## Strong (decoupled) composite-null effect",
    sprintf("Strong (decoupled) effects were tested with DESeq2 results(..., lfcThreshold=%.1f, altHypothesis='greaterAbs'), followed by Benjamini-Hochberg adjustment at FDR %.2f. Reported Strong PASs additionally had |apeglm LFC| >= %.1f so the plotted/reported shrunken effect remained outside the stated effect boundary.", lfc_boundary, BH_FDR_STRONG, lfc_boundary),
    "",
    "## Weak composite-null effect",
    sprintf("Weak-effect support was tested with DESeq2 results(..., lfcThreshold=%.1f, altHypothesis='lessAbs'). Weak-CNH support required Benjamini-Hochberg adjusted p-value < %.2f and |apeglm LFC| < %.1f. A lessAbs rejection alone was not reported as differential expression. A PAS was reported as final Weak only when the same sub-boundary PAS also passed HBFSS.", lfc_boundary, BH_FDR_WEAK, lfc_boundary),
    "",
    "## Empirical-null calibration, higher criticism, and HBFSS",
    "The ordinary DESeq2 Wald statistics were supplied to fdrtool with statistic='normal' to estimate an empirical null distribution and empirical p-values. These empirical p-values were distinct from the ordinary DESeq2 Wald p-values and from the greaterAbs/lessAbs p-values. Higher criticism was applied to the empirical p-values with fdrtool::hc.thresh to obtain the dataset-specific HCp threshold.",
    sprintf("For each PAS, HBFSS = |apeglm-shrunken LFC| x [-log10(empirical p)]. With c=%.1f, Htau = -log10(HCp) x c. A PAS was HBFSS-significant when HBFSS > Htau. HBFSS significance did not use a DESeq2 adjusted-p-value gate.", lfc_boundary),
    "",
    "## Overlap",
    "Overlap was the number of unique HBFSS-significant PASs that also satisfied at least one DESeq2 criterion (Standard, Strong, or Weak-CNH). Overlap was a comparison quantity, not a separate significance test. Because final Weak required HBFSS, every final Weak PAS contributed to the overlap set.",
    "",
    "## PCA comparison after eigenvector splitting",
    "PCA comparison figures used the same matrix that defined EVS: the full-comparison variance-stabilized matrix. No additional log transformation or post-split re-normalization was applied. Original, Leading Edge, and Remainder were compared within the same preprocessing scale. For each view, the full PCA eigenspectrum was used to calculate the percentage of total variance explained by PC1 and PC2. PC1 eigenvalue retention was calculated as the first eigenvalue of the view divided by the first eigenvalue of the corresponding Original matrix. Original-PC1 loading energy captured by a feature subset was calculated as the sum of squared Original PC1 loadings for that subset divided by the sum of squared Original PC1 loadings for all PASs. Leading Edge and Remainder loading-energy fractions were required to sum to 100%. Treatment-control separation was summarized in the PC1-PC2 plane as centroid distance divided by pooled within-group root-mean-square distance. PCA panels reported PAS count, PC1 explained variance, PC1 eigenvalue retention, Original-PC1 loading-energy fraction, and the separation ratio.",
    "",
    "## Volcano figures and tables",
    sprintf("All significance volcanoes used the HBFSS plotting coordinates: apeglm-shrunken log2 fold change on the x-axis and -log10(empirical-null p) on the y-axis. Standard DESeq2, Strong greaterAbs, and Weak lessAbs significance were determined from their own DESeq2 p-values and BH-adjusted p-values, then their markers were projected onto these common HBFSS coordinates only for visual comparison. The HBFSS boundary y=Htau/|LFC| and HCp reference were drawn on the same axes. The same key was used throughout: Std = green diamond, Strong = red square, Weak = blue triangle, HBFSS = purple star. Multiple method markers were superimposed at the same PAS coordinate. LessAbs-only PASs remained background. Each volcano reported the number of significant PASs for Std, Strong, Weak, HBFSS, and their HBFSS/DESeq2 overlap and labeled at most %d final significant PASs.", n_top_labels_volcano),
    "Each comparison/view folder contained one significant-PAS table and one method-count table. Significant-PAS tables contained only the union of final Standard, Strong, Weak, and HBFSS discoveries and reported the DESeq2 p-values/BH-adjusted p-values used by the applicable DESeq2 tests together with empirical p, HBFSS, HCp, Htau, apeglm LFC, and explicit method indicators.",
    "",
    "## 3'aTWAS ortholog overlap",
    "Human 3'aTWAS gene symbols were mapped to rat gene symbols by combining database-supported babelgene human-to-rat ortholog mappings (top=FALSE) with direct case-insensitive symbol-equivalent matches present in the WTTS annotation. For every comparison and analysis view, mapped TWAS orthologs were intersected with Standard, Strong, Weak, and HBFSS WTTS discoveries. Concise TWAS tables reported the human TWAS symbol, rat ortholog, total TWAS records, distinct TWAS transcript count, TWAS multi-transcript/APA status, total WTTS PAS count, WTTS multi-PAS/APA status, significant WTTS PAS identifiers, significant multi-PAS status, and the method(s) and analysis view in which significance was observed.",
    "",
    "## Additional analyses",
    sprintf("Validation, alternative polyadenylation, 3'aTWAS enrichment and the time-course model ran after all results above and did not change them. Every validation re-analysis repeated the complete procedure on its own counts (VST ranking, k by the %s method, %s split, power dispersion trend, apeglm, BH) with nothing reused from the observed data. (1) Simulation: negative-binomial counts were drawn from the fitted means, size factors and dispersion trends (with their prior variances) of %s, with a shared animal-level effect for PASs of the same gene; scenarios: no true changes; 6%% of PASs changed (|log2FC| 0.5, 1 and 2, 2%% each) with one dispersion population, with the Leading Edge and Remainder trends, with continuous dispersion heterogeneity, and with two random dispersion populations plus a latent factor unrelated to dispersion that dominates PC1; %d data sets per scenario. Empirical FDR was the mean false discovery proportion of the Standard call, with an empirical-Bernstein 95%% interval; power was the share of true changes called. (2) Real-data null: wild-type mouse liver 3' mRNA-seq (GSE151173), six animals at each of six time points, split 3 vs 3 within one time point (10 splits per time point), so every call is false. (3) Stability: every leave-one-animal-out-per-group subset (25 per comparison) was re-analysed; k, Leading Edge overlap (Jaccard) and the share of full-data Standard calls reproduced were recorded.", EVS_K_METHOD, EVS_SHAPE, SIM_BASE, SIM_REPS),
    sprintf("Alternative polyadenylation: gene units were gene symbol, chromosome and strand, with PASs ordered 5' to 3' by peak position. Relative PAS usage was tested with edgeR quasi-likelihood GLMs (robust dispersion) with offsets from the Original DESeq2 size factors and diffSpliceDGE (gene-level Simes, BH). The two most used PASs of each gene (mean normalized count >= %d each) formed a proximal/distal pair; RED = treatment log2FC of the distal minus the proximal PAS, tested by the gene-level diffSpliceDGE test of the pair, BH < %.2f; RED > 0 is a distal shift (longer 3' end), RED < 0 a proximal shift.", APA_MIN_MEAN, APA_FDR),
    "3'aTWAS enrichment: per comparison, Firth logistic regression (logistf, profile-likelihood intervals) of a gene-level outcome on 3'aTWAS ortholog status, adjusted for log1p(PASs per gene) and log1p(mean count). Outcomes: differential APA (gene Simes FDR < 0.10) and a Standard abundance call at any PAS of the gene, Original and VSTEVS, on the same gene background (genes with a human ortholog). BH across all tests.",
    sprintf("Time course: all 40 animals in one DESeq2 model, ~ time + condition + time:condition, with the power dispersion trend. The recovery effect at each time was the Wald test of the condition effect at that time; the time-varying effect was the likelihood-ratio test against ~ time + condition; BH < %.2f.", BH_FDR_STANDARD),
    "",
    "## Output organization",
    "Original (No EVS), VSTEVS Lead, and VSTEVS Rem were written to separate folders within each comparison for view-specific tables. Manuscript figures were organized as comparison-level panels so related volcano, PCA/EVS, and 3'aTWAS results could be reviewed side by side without redundant individual images. The curated figure archive SEQUENCE_ALL_FIGURES.zip contained manuscript PNG panels only. The separate archive SEQUENCE_ALL_TABLES.zip contained the overall differential-expression method-count table, quantitative EVS/PCA evidence table, one all-view significant-PAS table and method-count table for each comparison, and the combined 3'aTWAS PAS-, gene-, and method-summary tables."
  )

  writeLines(methods_text, file.path(output_dir, "Methods_Manuscript.md"), useBytes = TRUE)
  invisible(TRUE)
}

run_full_comparison_pipeline <- function(comparison_name, count_matrix, coldata, annot_df) {
  dir.create(file.path(output_dir, comparison_name), recursive = TRUE, showWarnings = FALSE)

  for (track_key in EVS_TRACKS) {
    message("Running ", comparison_name, " ", unname(track_short[track_key]))
    ok <- run_one_evs_track(
      comparison_name = comparison_name,
      track_key = track_key,
      count_matrix = count_matrix,
      coldata = coldata,
      annot_df = annot_df
    )
    if (!isTRUE(ok)) stop("Analysis track failed: ", comparison_name, " / ", track_key)
  }

  export_comparison_manuscript_tables(comparison_name)
  TRUE
}


# -----------------------------------------------------------------------------
# Paper-ready multi-comparison volcano panels
# -----------------------------------------------------------------------------

read_result_table_for_panel <- function(comparison_name, track_key, dataset_key) {
  df <- get_registered_result(
    comparison_name = comparison_name,
    track_key = track_key,
    dataset_key = dataset_key
  )

  if (is.null(df)) {
    warning(
      "Missing registered result for manuscript panel: ",
      comparison_name, " / ", track_key, " / ", dataset_key
    )
    return(NULL)
  }

  df
}


compute_global_volcano_y_limit <- function() {
  views <- comparison_analysis_views()
  running_max <- NA_real_

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    for (i in seq_len(nrow(views))) {
      df <- read_result_table_for_panel(
        comparison_name = comparison_name,
        track_key = views$track_key[i],
        dataset_key = views$dataset_key[i]
      )
      if (is.null(df)) next

      plot_df <- tryCatch(
        build_final_volcano_df(df, y_col = "neglog10_empirical_p"),
        error = function(e) NULL
      )
      if (is.null(plot_df) || !nrow(plot_df)) next

      this_max <- suppressWarnings(max(plot_df$neglog10_empirical_p, na.rm = TRUE))
      if (is.finite(this_max)) {
        running_max <- if (is.na(running_max)) this_max else max(running_max, this_max)
      }
    }
  }

  if (is.na(running_max)) return(NULL)
  running_max * 1.05
}

save_paper_volcano_panels <- function() {
  dir.create(paper_fig_dir, recursive = TRUE, showWarnings = FALSE)
  views <- comparison_analysis_views()
  short_view <- view_short

  # Computed once so every comparison/view volcano in the manuscript shares
  # the same y-axis scale (see plot_final_volcano's y_limit_override).
  shared_y_limit <- compute_global_volcano_y_limit()

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    plots <- list()
    for (i in seq_len(nrow(views))) {
      track_key <- views$track_key[i]
      dataset_key <- views$dataset_key[i]
      df <- read_result_table_for_panel(comparison_name, track_key, dataset_key)
      if (is.null(df)) next
      analysis_label <- analysis_view_label(track_key, dataset_key)
      dataset_name <- paste(comparison_name, unname(track_short[track_key]), dataset_key, sep = "_")

      plots[[length(plots) + 1L]] <- plot_final_volcano(
        df = df,
        dataset_name = dataset_name,
        short_title = unname(short_view[analysis_label]),
        label_genes = TRUE,
        y_limit_override = shared_y_limit,
        n_labels = 10L
      ) +
        theme(
          plot.title = element_text(size = base_theme_size, face = "bold"),
          axis.title = element_text(size = base_theme_size - 1),
          axis.text = element_text(size = base_theme_size - 2),
          plot.caption = element_text(size = base_theme_size - 3)
        )
    }

    plots <- Filter(Negate(is.null), plots)
    if (!length(plots)) next

    panel <- assemble_one_legend_panel(
      plots,
      panel_title = paste0(comparison_name, " | significance across ", length(plots), " analysis views"),
      ncol = panel_ncol(length(plots))
    )

    panel_dir <- file.path(output_dir, comparison_name, "Panels")
    dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
    base <- file.path(panel_dir, paste0("Figure_", comparison_name, "_Volcano_AllViews"))
    vw <- 5.0 * panel_ncol(length(plots)); vh <- 1.6 + 6.0 * panel_nrow(length(plots))
    save_grob(panel, paste0(base, ".png"), width = vw, height = vh)
    save_grob(panel, paste0(base, ".pdf"), width = vw, height = vh)
  }

  invisible(TRUE)
}

pca_variance_stats <- function(value_df, coldata) {
  x <- as.matrix(value_df)
  storage.mode(x) <- "numeric"

  common_samples <- intersect(colnames(x), rownames(coldata))
  x <- x[, common_samples, drop = FALSE]
  coldata_use <- coldata[common_samples, , drop = FALSE]

  keep <- rowSums(is.finite(x)) == ncol(x) & apply(x, 1, stats::var) > 0
  x_use <- x[keep, , drop = FALSE]

  if (nrow(x_use) < 2L || ncol(x_use) < 3L) return(NULL)

  # Full PCA is used here so PC1/PC2 explained-variance percentages use the
  # complete non-zero eigenspectrum rather than only the first two components.
  fit <- stats::prcomp(
    t(x_use),
    center = TRUE,
    scale. = FALSE
  )

  eig <- fit$sdev^2
  total_var <- sum(eig)
  if (!is.finite(total_var) || total_var <= 0) return(NULL)

  score_df <- data.frame(
    Sample = rownames(fit$x),
    PC1 = fit$x[, 1],
    PC2 = fit$x[, 2],
    Condition = factor(
      as.character(coldata_use[rownames(fit$x), "condition"]),
      levels = c("untrt", "trt")
    ),
    stringsAsFactors = FALSE
  )

  centroids <- stats::aggregate(cbind(PC1, PC2) ~ Condition, data = score_df, FUN = mean)
  centroid_distance <- NA_real_
  if (nrow(centroids) == 2L) {
    centroid_distance <- sqrt(
      (centroids$PC1[1] - centroids$PC1[2])^2 +
        (centroids$PC2[1] - centroids$PC2[2])^2
    )
  }

  centroid_lookup <- merge(
    score_df,
    centroids,
    by = "Condition",
    suffixes = c("", "_centroid"),
    sort = FALSE
  )
  within_distance <- sqrt(
    (centroid_lookup$PC1 - centroid_lookup$PC1_centroid)^2 +
      (centroid_lookup$PC2 - centroid_lookup$PC2_centroid)^2
  )
  within_group_rms <- sqrt(mean(within_distance^2, na.rm = TRUE))
  separation_ratio <- if (
    is.finite(centroid_distance) && is.finite(within_group_rms) && within_group_rms > 0
  ) {
    centroid_distance / within_group_rms
  } else {
    NA_real_
  }

  list(
    fit = fit,
    coldata = coldata_use,
    score_df = score_df,
    centroids = centroids,
    n_features_input = nrow(x),
    n_features_pca = nrow(x_use),
    pc1_var = eig[1],
    pc2_var = if (length(eig) >= 2L) eig[2] else NA_real_,
    total_var = total_var,
    pc1_fraction = eig[1] / total_var,
    pc2_fraction = if (length(eig) >= 2L) eig[2] / total_var else NA_real_,
    centroid_distance = centroid_distance,
    within_group_rms = within_group_rms,
    separation_ratio = separation_ratio
  )
}

pc1_loading_energy_pct <- function(original_fit, feature_ids) {
  if (is.null(original_fit) || is.null(original_fit$rotation) || !ncol(original_fit$rotation)) {
    return(NA_real_)
  }

  load <- original_fit$rotation[, 1]
  denom <- sum(load^2, na.rm = TRUE)
  if (!is.finite(denom) || denom <= 0) return(NA_real_)

  ids <- intersect(as.character(feature_ids), names(load))
  100 * sum(load[ids]^2, na.rm = TRUE) / denom
}

pca_track_matrix <- function(registry_obj, dataset_key) {
  if (is.null(registry_obj) || is.null(registry_obj$evs)) return(NULL)
  evs <- registry_obj$evs
  mat <- as.data.frame(evs$rank_matrix)

  if (identical(dataset_key, "raw_dataset")) return(mat)
  if (identical(dataset_key, "leading_edge_dataset")) {
    return(mat[evs$leading_edge_ids, , drop = FALSE])
  }
  if (identical(dataset_key, "remainder_dataset")) {
    return(mat[evs$remainder_ids, , drop = FALSE])
  }
  stop("Unknown PCA dataset key: ", dataset_key)
}

compute_pca_support_plot <- function(value_df, coldata, short_title,
                                     original_stats = NULL) {
  stats_obj <- pca_variance_stats(value_df, coldata)
  if (is.null(stats_obj)) return(NULL)

  pca_df <- stats_obj$score_df
  centroid_df <- stats_obj$centroids

  retained <- if (
    !is.null(original_stats) &&
      is.finite(original_stats$pc1_var) &&
      original_stats$pc1_var > 0
  ) {
    100 * stats_obj$pc1_var / original_stats$pc1_var
  } else {
    100
  }

  energy <- if (!is.null(original_stats)) {
    pc1_loading_energy_pct(original_stats$fit, rownames(value_df))
  } else {
    100
  }

  # Segments from each sample to its condition centroid visualize within-group
  # dispersion; centroid crosses summarize treatment/control separation.
  segment_df <- merge(
    pca_df,
    centroid_df,
    by = "Condition",
    suffixes = c("", "_centroid"),
    sort = FALSE
  )

  cap <- paste0(
    "n=", stats_obj$n_features_input,
    " | PC1=", round(100 * stats_obj$pc1_fraction, 1), "%",
    " | λ1=", round(retained, 1), "% Orig",
    " | E1=", round(energy, 1), "%",
    " | Sep=", ifelse(is.finite(stats_obj$separation_ratio),
                       format(round(stats_obj$separation_ratio, 2), trim = TRUE), "NA")
  )

  ggplot(
    pca_df,
    aes(PC1, PC2, label = Sample, shape = Condition, fill = Condition)
  ) +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dashed", colour = "grey78") +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dashed", colour = "grey78") +
    geom_segment(
      data = segment_df,
      aes(
        x = PC1,
        y = PC2,
        xend = PC1_centroid,
        yend = PC2_centroid,
        color = Condition
      ),
      inherit.aes = FALSE,
      linewidth = 0.32,
      alpha = 0.42,
      show.legend = FALSE
    ) +
    geom_point(size = 2.9, colour = "white", stroke = 0.55) +
    geom_point(
      data = centroid_df,
      aes(PC1, PC2, color = Condition),
      inherit.aes = FALSE,
      shape = 4,
      stroke = 1.15,
      size = 3.5,
      show.legend = FALSE
    ) +
    ggrepel::geom_text_repel(
      size = 1.65,
      max.overlaps = 10,
      force = 0.9,
      box.padding = 0.16,
      point.padding = 0.08,
      min.segment.length = 0,
      segment.alpha = 0.45,
      segment.size = 0.16
    ) +
    scale_shape_manual(values = condition_shapes, labels = condition_labels, name = "Condition") +
    scale_fill_manual(values = condition_fills, labels = condition_labels, name = "Condition") +
    scale_color_manual(values = condition_fills, guide = "none") +
    labs(
      title = short_title,
      x = "PC1",
      y = "PC2",
      caption = cap
    ) +
    coord_cartesian(clip = "off") +
    manuscript_theme() +
    theme(
      legend.position = "bottom",
      plot.caption = element_text(size = base_theme_size - 3, hjust = 0.5),
      plot.margin = margin(8, 10, 8, 10)
    )
}

build_evs_pca_evidence_table <- function(comparison_name) {
  rows <- list()

  for (track_key in EVS_TRACKS) {
    obj <- paper_registry[[registry_key(comparison_name, track_key)]]
    if (is.null(obj) || is.null(obj$evs)) next

    original_mat <- pca_track_matrix(obj, "raw_dataset")
    original_stats <- pca_variance_stats(original_mat, obj$coldata)
    if (is.null(original_stats)) next

    track_rows <- list()

    for (dataset_key in c("raw_dataset", "leading_edge_dataset", "remainder_dataset")) {
      mat <- pca_track_matrix(obj, dataset_key)
      st <- pca_variance_stats(mat, obj$coldata)
      if (is.null(st)) next

      energy <- pc1_loading_energy_pct(original_stats$fit, rownames(mat))
      dataset_label <- c(
        raw_dataset = "Orig",
        leading_edge_dataset = "Lead",
        remainder_dataset = "Rem"
      )[[dataset_key]]

      track_rows[[dataset_key]] <- data.frame(
        Comparison = comparison_name,
        Track = unname(track_short[track_key]),
        Dataset = dataset_label,
        PAS_n = nrow(mat),
        PCA_PAS_n = st$n_features_pca,
        PC1_explained_pct = 100 * st$pc1_fraction,
        PC2_explained_pct = 100 * st$pc2_fraction,
        PC1_eigenvalue = st$pc1_var,
        PC1_eigenvalue_retained_pct = 100 * st$pc1_var / original_stats$pc1_var,
        Original_PC1_loading_energy_pct = energy,
        Centroid_distance_PC1_PC2 = st$centroid_distance,
        Within_group_RMS_PC1_PC2 = st$within_group_rms,
        Separation_ratio = st$separation_ratio,
        stringsAsFactors = FALSE
      )
    }

    track_tbl <- dplyr::bind_rows(track_rows)

    # Lead and Rem form a partition of the Original feature set. Their shares of
    # Original PC1 squared-loading energy must therefore sum to 100% apart from
    # floating-point tolerance. This assertion catches membership or ID errors.
    lr <- track_tbl[track_tbl$Dataset %in% c("Lead", "Rem"), , drop = FALSE]
    if (nrow(lr) == 2L && all(is.finite(lr$Original_PC1_loading_energy_pct))) {
      energy_sum <- sum(lr$Original_PC1_loading_energy_pct)
      if (abs(energy_sum - 100) > 1e-6) {
        stop(
          comparison_name, " ", unname(track_short[track_key]),
          ": Lead + Rem Original-PC1 loading energy did not sum to 100%."
        )
      }
    }

    rows[[length(rows) + 1L]] <- track_tbl
  }

  if (!length(rows)) data.frame() else dplyr::bind_rows(rows)
}

plot_evs_pca_evidence <- function(comparison_name) {
  tbl <- build_evs_pca_evidence_table(comparison_name)
  if (!nrow(tbl)) return(NULL)

  tbl$Dataset <- factor(tbl$Dataset, levels = c("Orig", "Lead", "Rem"))

  # Three directly interpretable quantities are shown together: PC1 explained
  # variance, PC1 eigenvalue retained relative to Orig, and the fraction of the
  # Original PC1 squared-loading energy contained in each feature subset.
  long <- tbl %>%
    dplyr::select(
      Comparison, Track, Dataset,
      PC1_explained_pct,
      PC1_eigenvalue_retained_pct,
      Original_PC1_loading_energy_pct
    ) %>%
    tidyr::pivot_longer(
      cols = c(
        PC1_explained_pct,
        PC1_eigenvalue_retained_pct,
        Original_PC1_loading_energy_pct
      ),
      names_to = "Metric",
      values_to = "Percent"
    ) %>%
    dplyr::mutate(
      Track = factor(Track, levels = unname(track_short[EVS_TRACKS])),
      Metric = factor(
        Metric,
        levels = c(
          "PC1_explained_pct",
          "PC1_eigenvalue_retained_pct",
          "Original_PC1_loading_energy_pct"
        ),
        labels = c("PC1 explained", "λ1 vs Orig", "Orig PC1 energy")
      )
    )

  ggplot(long, aes(Dataset, Percent, group = Metric, shape = Metric)) +
    geom_hline(yintercept = 100, linewidth = 0.3, linetype = "dashed", colour = "grey70") +
    geom_line(aes(linetype = Metric), linewidth = 0.55, position = position_dodge(width = 0.08)) +
    geom_point(size = 2.6, position = position_dodge(width = 0.08)) +
    geom_text(
      aes(label = paste0(round(Percent, 1), "%")),
      position = position_dodge(width = 0.08),
      vjust = -0.7,
      size = 2.5,
      check_overlap = TRUE
    ) +
    facet_wrap(~ Track, nrow = 1) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
    labs(
      title = paste0(comparison_name, " | quantitative EVS/PC1 evidence"),
      x = NULL,
      y = "Percent",
      shape = NULL,
      linetype = NULL
    ) +
    manuscript_theme() +
    theme(legend.position = "bottom")
}

save_paper_pca_panels <- function() {
  if (!isTRUE(EXPORT_SUPPORT_FIGURES)) return(invisible(FALSE))

  all_evidence <- list()

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    plots <- list()

    for (track_key in EVS_TRACKS) {
      obj <- paper_registry[[registry_key(comparison_name, track_key)]]
      if (is.null(obj) || is.null(obj$evs)) next

      original_mat <- pca_track_matrix(obj, "raw_dataset")
      original_stats <- pca_variance_stats(original_mat, obj$coldata)
      if (is.null(original_stats)) next

      track_lab <- sub("EVS$", "", unname(track_short[track_key]))

      for (dataset_key in c("raw_dataset", "leading_edge_dataset", "remainder_dataset")) {
        mat <- pca_track_matrix(obj, dataset_key)
        ds_abbr <- c(
          raw_dataset = "Orig",
          leading_edge_dataset = "Lead",
          remainder_dataset = "Rem"
        )[[dataset_key]]

        plots[[length(plots) + 1L]] <- compute_pca_support_plot(
          value_df = mat,
          coldata = obj$coldata,
          short_title = paste0(track_lab, "-", ds_abbr),
          original_stats = original_stats
        )
      }
    }

    plots <- Filter(Negate(is.null), plots)
    panel_dir <- file.path(output_dir, comparison_name, "Panels")
    dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)

    if (length(plots)) {
      panel <- assemble_one_legend_panel(
        plots,
        panel_title = paste0(comparison_name, " | PCA structure before and after EVS"),
        ncol = 3,
        legend_source = "first_plot"
      )
      base <- file.path(panel_dir, paste0("Figure_", comparison_name, "_PCA_EVS_AllTracks"))
      ph <- 1.2 + 4.8 * ceiling(length(plots) / 3)
      save_grob(panel, paste0(base, ".png"), width = 16.5, height = ph)
      save_grob(panel, paste0(base, ".pdf"), width = 16.5, height = ph)
    }

    evidence_tbl <- build_evs_pca_evidence_table(comparison_name)
    if (nrow(evidence_tbl)) {
      all_evidence[[comparison_name]] <- evidence_tbl
      save_csv(
        evidence_tbl,
        file.path(output_dir, comparison_name, paste0("Table_", comparison_name, "_EVS_PCA_Evidence.csv"))
      )
    }

    pevidence <- plot_evs_pca_evidence(comparison_name)
    if (!is.null(pevidence)) {
      base <- file.path(panel_dir, paste0("Figure_", comparison_name, "_EVS_PC1_Evidence"))
      save_grob(pevidence, paste0(base, ".png"), width = 11.0, height = 5.2)
      save_grob(pevidence, paste0(base, ".pdf"), width = 11.0, height = 5.2)
    }
  }

  evidence_all <- if (length(all_evidence)) dplyr::bind_rows(all_evidence) else data.frame()
  if (nrow(evidence_all)) {
    save_csv(evidence_all, file.path(summary_table_dir, "Table_EVS_PCA_Evidence.csv"))
  }

  invisible(evidence_all)
}

build_discovery_long_table <- function(summary_df) {
  if (!is.data.frame(summary_df) || nrow(summary_df) == 0L) return(data.frame())

  rows <- lapply(seq_len(nrow(summary_df)), function(i) {
    sm <- summary_df[i, , drop = FALSE]
    data.frame(
      Comparison = sm$Comparison,
      Analysis = sm$Analysis,
      Method = factor(
        c("Standard", "Strong", "Weak", "HBFSS"),
        levels = significance_method_levels
      ),
      Count = as.numeric(c(sm$Std, sm$Strong, sm$Weak, sm$HBFSS)),
      Ovlp = as.numeric(sm$Ovlp),
      stringsAsFactors = FALSE
    )
  })

  dplyr::bind_rows(rows)
}


save_discovery_count_panel <- function(summary_df) {
  if (!isTRUE(EXPORT_SUPPORT_FIGURES)) return(invisible(FALSE))
  long_df <- build_discovery_long_table(summary_df)
  if (!nrow(long_df)) return(invisible(FALSE))

  long_df$Method <- factor(long_df$Method, levels = significance_method_levels)
  view_order <- analysis_view_levels
  long_df$Analysis <- factor(long_df$Analysis, levels = c(intersect(view_order, unique(long_df$Analysis)),
                                                          setdiff(unique(long_df$Analysis), view_order)))

  p <- ggplot(
    long_df,
    aes(Comparison, Count, color = Method, shape = Method)
  ) +
    geom_point(
      position = position_dodge(width = 0.58),
      size = 3.2,
      alpha = 0.98,
      stroke = 0.90
    ) +
    geom_text(
      aes(label = Count),
      position = position_dodge(width = 0.58),
      vjust = -0.65,
      size = 2.7,
      color = "black",
      show.legend = FALSE
    ) +
    facet_wrap(~ Analysis, scales = "free_y", ncol = panel_ncol(length(unique(long_df$Analysis)))) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.16))) +
    scale_color_manual(
      values = significance_method_colors,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method",
      guide = guide_legend(override.aes = list(size = 3.0, stroke = 0.95))
    ) +
    scale_shape_manual(
      values = significance_method_shapes,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method"
    ) +
    labs(
      title = "Significant PAS counts by method",
      x = NULL,
      y = "Significant PASs",
      caption = "Ovlp is reported separately; method totals are not mutually exclusive."
    ) +
    manuscript_theme() +
    theme(
      legend.position = "bottom",
      axis.text.x = element_text(angle = 35, hjust = 1),
      strip.text = element_text(face = "bold")
    )

  dn <- length(unique(long_df$Analysis)); dw <- 4.2 * panel_ncol(dn); dh <- 1.5 + 5.0 * panel_nrow(dn)
  save_grob(p, file.path(paper_fig_dir, "Figure_Manuscript_Discovery_Counts.png"), width = dw, height = dh)
  save_grob(p, file.path(paper_fig_dir, "Figure_Manuscript_Discovery_Counts.pdf"), width = dw, height = dh)
  invisible(TRUE)
}

save_paper_support_figures <- function(summary_df) {
  if (!isTRUE(EXPORT_SUPPORT_FIGURES)) {
    return(invisible(FALSE))
  }

  support_steps <- list(
    PCA = function() save_paper_pca_panels(),
    Counts = function() save_discovery_count_panel(summary_df)
  )

  for (nm in names(support_steps)) {
    tryCatch(
      support_steps[[nm]](),
      error = function(e) record_figure_failure(paste0("Support figure ", nm), e)
    )
  }

  invisible(TRUE)
}


# =============================================================================
# FINAL 3'aTWAS ORTHOLOG COMPARISON
# =============================================================================

ensure_babelgene <- function() {
  if (requireNamespace("babelgene", quietly = TRUE)) {
    return(TRUE)
  }

  message("Installing CRAN package 'babelgene' for database-supported human-to-rat ortholog mapping...")
  suppressWarnings(
    try(
      utils::install.packages(
        "babelgene",
        repos = "https://cloud.r-project.org",
        quiet = TRUE
      ),
      silent = TRUE
    )
  )

  if (!requireNamespace("babelgene", quietly = TRUE)) {
    warning(
      "babelgene could not be installed. TWAS overlap will still run using direct case-insensitive human/rat symbol matches, but database-supported non-identical ortholog symbols cannot be added in this run."
    )
    return(FALSE)
  }

  TRUE
}

read_twas_study <- function(path) {
  twas <- utils::read.csv(
    path,
    skip = 1,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  assert_required_columns(
    twas,
    c("Disease", "PANEL", "Transcript ID", "Gene symbol", "3'aTWAS.Z", "3'aTWAS.P"),
    object_name = "3'aTWAS file"
  )

  twas %>%
    dplyr::transmute(
      Disease = trimws(as.character(Disease)),
      Panel = trimws(as.character(PANEL)),
      TWAS_Transcript = trimws(as.character(`Transcript ID`)),
      Human_TWAS_Gene = trimws(as.character(`Gene symbol`)),
      TWAS_Z = suppressWarnings(as.numeric(`3'aTWAS.Z`)),
      TWAS_P = suppressWarnings(as.numeric(`3'aTWAS.P`)),
      COLOC_PP4 = if ("COLOC.PP4" %in% names(twas)) suppressWarnings(as.numeric(COLOC.PP4)) else NA_real_
    ) %>%
    dplyr::filter(valid_gene_symbol(Human_TWAS_Gene))
}

build_twas_ortholog_map <- function(twas) {
  human_genes <- sort(unique(twas$Human_TWAS_Gene))

  # Direct symbol equivalence is retained for genes whose human symbol differs
  # from the rat WTTS symbol only by capitalization. This preserves obvious
  # one-to-one symbol matches and is combined with database-supported orthology.
  rat_symbols <- sort(unique(OrigID_Symbol$gene_symbol[valid_gene_symbol(OrigID_Symbol$gene_symbol)]))
  rat_lookup <- data.frame(
    gene_key = gene_key(rat_symbols),
    Rat_Ortholog = rat_symbols,
    stringsAsFactors = FALSE
  ) %>% dplyr::filter(!is.na(gene_key)) %>% dplyr::distinct(gene_key, .keep_all = TRUE)

  direct <- data.frame(
    Human_TWAS_Gene = human_genes,
    gene_key = gene_key(human_genes),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::inner_join(rat_lookup, by = "gene_key") %>%
    dplyr::transmute(
      Human_TWAS_Gene,
      Rat_Ortholog,
      Ortholog_support_n = NA_integer_,
      Ortholog_support = "case-insensitive symbol match",
      Mapping_source = "symbol"
    )

  babel <- data.frame()
  if (ensure_babelgene()) {
    orth <- tryCatch(
      babelgene::orthologs(
        genes = human_genes,
        species = TWAS_TARGET_SPECIES,
        human = TRUE,
        min_support = TWAS_ORTHOLOG_MIN_SUPPORT,
        top = FALSE
      ),
      error = function(e) {
        warning("babelgene ortholog mapping failed; continuing with direct symbol matches: ", conditionMessage(e))
        NULL
      }
    )

    if (!is.null(orth) && nrow(orth)) {
      orth <- as.data.frame(orth, stringsAsFactors = FALSE)
      assert_required_columns(
        orth,
        c("human_symbol", "symbol", "support_n"),
        object_name = "babelgene ortholog output"
      )

      babel <- data.frame(
        Human_TWAS_Gene = as.character(orth$human_symbol),
        Rat_Ortholog = as.character(orth$symbol),
        Ortholog_support_n = suppressWarnings(as.integer(orth$support_n)),
        Ortholog_support = if ("support" %in% names(orth)) as.character(orth$support) else NA_character_,
        Mapping_source = "babelgene",
        stringsAsFactors = FALSE
      ) %>%
        dplyr::filter(
          Human_TWAS_Gene %in% human_genes,
          valid_gene_symbol(Rat_Ortholog)
        )
    }
  }

  dplyr::bind_rows(babel, direct) %>%
    dplyr::mutate(gene_key = gene_key(Rat_Ortholog)) %>%
    dplyr::filter(!is.na(gene_key)) %>%
    dplyr::arrange(Human_TWAS_Gene, dplyr::desc(Ortholog_support_n), Mapping_source) %>%
    dplyr::distinct(Human_TWAS_Gene, Rat_Ortholog, .keep_all = TRUE)
}

build_twas_rat_metadata <- function(twas, mapping) {
  mapped <- twas %>%
    dplyr::left_join(mapping, by = "Human_TWAS_Gene") %>%
    dplyr::filter(!is.na(gene_key))

  mapped %>%
    dplyr::group_by(gene_key) %>%
    dplyr::summarise(
      Rat_Ortholog = dplyr::first(Rat_Ortholog[valid_gene_symbol(Rat_Ortholog)]),
      Human_TWAS_Genes = collapse_unique(Human_TWAS_Gene),
      TWAS_Diseases = collapse_unique(Disease),
      TWAS_n = dplyr::n(),
      TWAS_Panel_n = dplyr::n_distinct(Panel),
      TWAS_Transcript_n = dplyr::n_distinct(TWAS_Transcript),
      TWAS_APA = dplyr::n_distinct(TWAS_Transcript) >= 2L,
      TWAS_min_P = safe_min_numeric(TWAS_P),
      TWAS_max_abs_Z = safe_max_numeric(abs(TWAS_Z)),
      TWAS_max_COLOC_PP4 = safe_max_numeric(COLOC_PP4),
      Ortholog_support_n = safe_max_numeric(Ortholog_support_n),
      Ortholog_mapping_source = collapse_unique(Mapping_source),
      .groups = "drop"
    ) %>%
    dplyr::left_join(WTTS_gene_pas_summary, by = "gene_key")
}

collect_twas_analysis_results <- function() {
  views <- comparison_analysis_views()
  rows <- list()

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    for (i in seq_len(nrow(views))) {
      track_key <- views$track_key[i]
      dataset_key <- views$dataset_key[i]
      df <- get_registered_result(comparison_name, track_key, dataset_key)
      if (is.null(df) || !nrow(df)) next

      pas <- if ("orig_id" %in% names(df)) as.character(df$orig_id) else as.character(df$feature_id)
      bad_pas <- is.na(pas) | !nzchar(trimws(pas))
      pas[bad_pas] <- as.character(df$feature_id[bad_pas])

      rows[[length(rows) + 1L]] <- data.frame(
        Comparison = comparison_name,
        Analysis = analysis_view_label(track_key, dataset_key),
        feature_id = as.character(df$feature_id),
        PAS = pas,
        WTTS_Gene = as.character(df$gene_symbol),
        gene_key = gene_key(df$gene_symbol),
        Apeglm_LFC = suppressWarnings(as.numeric(df$lfc_shrunk)),
        Std_p = suppressWarnings(as.numeric(df$pvalue)),
        Std_BH = suppressWarnings(as.numeric(df$padj)),
        Strong_p = suppressWarnings(as.numeric(df$resGA_pvalue)),
        Strong_BH = suppressWarnings(as.numeric(df$resGA_padj)),
        Weak_p = suppressWarnings(as.numeric(df$resLA_pvalue)),
        Weak_BH = suppressWarnings(as.numeric(df$resLA_padj)),
        EmpP = suppressWarnings(as.numeric(df$empirical_p)),
        HBFSS_score = suppressWarnings(as.numeric(df$HBFSS)),
        HCp = suppressWarnings(as.numeric(df$hc_p_threshold_dataset)),
        Htau = suppressWarnings(as.numeric(df$hbfss_threshold_dataset)),
        Std = !is.na(df$standard_flag) & df$standard_flag,
        Strong = !is.na(df$strong_cnh_flag) & df$strong_cnh_flag,
        Weak = !is.na(df$weak_significant_flag) & df$weak_significant_flag,
        HBFSS = !is.na(df$hbfss_flag) & df$hbfss_flag,
        Ovlp = !is.na(df$any_overlap) & df$any_overlap,
        stringsAsFactors = FALSE
      )
    }
  }

  if (!length(rows)) return(data.frame())
  dplyr::bind_rows(rows) %>% dplyr::filter(!is.na(gene_key))
}

build_twas_overlap_pas_table <- function(all_results, twas_rat_meta) {
  if (!nrow(all_results) || !nrow(twas_rat_meta)) return(data.frame())

  all_results %>%
    dplyr::filter(Std | Strong | Weak | HBFSS) %>%
    dplyr::inner_join(twas_rat_meta, by = "gene_key") %>%
    dplyr::mutate(
      Support = vapply(seq_len(dplyr::n()), function(i) {
        tags <- c(
          if (Std[i]) "Std" else NULL,
          if (Strong[i]) "Str" else NULL,
          if (Weak[i]) "Weak" else NULL,
          if (HBFSS[i]) "HBFSS" else NULL
        )
        paste(tags, collapse = "+")
      }, character(1)),
      Analysis = factor(Analysis, levels = analysis_view_levels)
    ) %>%
    dplyr::transmute(
      Comparison,
      Analysis = as.character(Analysis),
      Human_TWAS = Human_TWAS_Genes,
      Rat_Ortholog,
      TWAS_n,
      TWAS_Transcript_n,
      TWAS_APA,
      WTTS_PAS_n,
      WTTS_APA = APA_multi_PAS,
      WTTS_DE_PAS = PAS,
      Apeglm_LFC,
      Std, Strong, Weak, HBFSS, Ovlp,
      Support,
      Std_BH,
      Strong_BH,
      Weak_BH,
      EmpP,
      HBFSS_score
    ) %>%
    dplyr::arrange(
      Comparison,
      factor(Analysis, levels = analysis_view_levels),
      Rat_Ortholog,
      WTTS_DE_PAS
    )
}

build_twas_overlap_gene_table <- function(pas_table) {
  if (!nrow(pas_table)) return(data.frame())

  pas_table %>%
    dplyr::mutate(
      Std_flag = Std,
      Strong_flag = Strong,
      Weak_flag = Weak,
      HBFSS_flag = HBFSS,
      Ovlp_flag = Ovlp
    ) %>%
    dplyr::group_by(
      Comparison,
      Analysis,
      Human_TWAS,
      Rat_Ortholog,
      TWAS_n,
      TWAS_Transcript_n,
      TWAS_APA,
      WTTS_PAS_n,
      WTTS_APA
    ) %>%
    dplyr::summarise(
      Std = any(Std_flag, na.rm = TRUE),
      Strong = any(Strong_flag, na.rm = TRUE),
      Weak = any(Weak_flag, na.rm = TRUE),
      HBFSS = any(HBFSS_flag, na.rm = TRUE),
      Ovlp = any(Ovlp_flag, na.rm = TRUE),
      Std_PAS_n = dplyr::n_distinct(WTTS_DE_PAS[Std_flag]),
      Strong_PAS_n = dplyr::n_distinct(WTTS_DE_PAS[Strong_flag]),
      Weak_PAS_n = dplyr::n_distinct(WTTS_DE_PAS[Weak_flag]),
      HBFSS_PAS_n = dplyr::n_distinct(WTTS_DE_PAS[HBFSS_flag]),
      WTTS_DE_PAS_n = dplyr::n_distinct(WTTS_DE_PAS),
      WTTS_DE_APA = dplyr::n_distinct(WTTS_DE_PAS) >= 2L,
      WTTS_DE_PAS_IDs = collapse_unique(WTTS_DE_PAS),
      Methods = paste(
        c(
          if (any(Std_flag, na.rm = TRUE)) "Std" else NULL,
          if (any(Strong_flag, na.rm = TRUE)) "Str" else NULL,
          if (any(Weak_flag, na.rm = TRUE)) "Weak" else NULL,
          if (any(HBFSS_flag, na.rm = TRUE)) "HBFSS" else NULL
        ),
        collapse = "+"
      ),
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      Comparison,
      factor(Analysis, levels = analysis_view_levels),
      Rat_Ortholog
    )
}

build_twas_overlap_summary <- function(gene_table) {
  if (!nrow(gene_table)) return(data.frame())

  gene_table %>%
    dplyr::group_by(Comparison, Analysis) %>%
    dplyr::summarise(
      Std = sum(Std, na.rm = TRUE),
      Strong = sum(Strong, na.rm = TRUE),
      Weak = sum(Weak, na.rm = TRUE),
      HBFSS = sum(HBFSS, na.rm = TRUE),
      Ovlp = sum(Ovlp, na.rm = TRUE),
      TWAS_APA = sum(TWAS_APA, na.rm = TRUE),
      WTTS_APA = sum(WTTS_APA, na.rm = TRUE),
      WTTS_DE_APA = sum(WTTS_DE_APA, na.rm = TRUE),
      .groups = "drop"
    )
}

plot_twas_gene_support <- function(gene_table, figure_dir) {
  if (!nrow(gene_table)) return(invisible(NULL))

  analysis_map <- view_short
  analysis_levels <- unname(analysis_map)

  method_rows <- list()
  for (method in c("Std", "Strong", "Weak", "HBFSS")) {
    keep <- !is.na(gene_table[[method]]) & gene_table[[method]]
    if (!any(keep)) next
    tmp <- gene_table[keep, , drop = FALSE]
    tmp$Method <- c(Std="Standard", Strong="Strong", Weak="Weak", HBFSS="HBFSS")[[method]]
    method_rows[[method]] <- tmp
  }
  if (!length(method_rows)) return(invisible(NULL))

  long <- dplyr::bind_rows(method_rows) %>%
    dplyr::mutate(
      Analysis = factor(unname(analysis_map[Analysis]), levels = analysis_levels),
      Method = factor(Method, levels = significance_method_levels),
      Gene_label = ifelse(
        toupper(Rat_Ortholog) == toupper(Human_TWAS),
        Rat_Ortholog,
        paste0(Rat_Ortholog, " [", Human_TWAS, "]")
      )
    )

  long$Gene_label <- factor(long$Gene_label, levels = rev(sort(unique(long$Gene_label))))

  p <- ggplot(long, aes(Analysis, Gene_label, color = Method, shape = Method)) +
    geom_point(position = position_dodge(width = 0.42), size = 2.7, alpha = 0.98, stroke = 0.85) +
    facet_wrap(~ Comparison, ncol = 2, scales = "free_y") +
    scale_color_manual(
      values = significance_method_colors,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method",
      guide = guide_legend(override.aes = list(size = 3.2, stroke = 0.95))
    ) +
    scale_shape_manual(
      values = significance_method_shapes,
      breaks = significance_method_levels,
      labels = unname(significance_method_labels[significance_method_levels]),
      drop = FALSE,
      name = "Method"
    ) +
    labs(
      title = "3'aTWAS ortholog genes identified in WTTS-Seq",
      x = NULL,
      y = "Rat ortholog [human TWAS]"
    ) +
    manuscript_theme() +
    theme(
      axis.text.x = element_text(angle = 25, hjust = 1),
      axis.text.y = element_text(size = 6.8),
      legend.position = "bottom",
      plot.margin = margin(10, 18, 10, 18)
    )

  max_genes <- max(table(long$Comparison))
  height <- min(24, max(8.0, 5.0 + 0.17 * max_genes))
  save_grob(p, file.path(figure_dir, "Figure_TWAS_Gene_Support.png"), width = 15.5, height = height)
  save_grob(p, file.path(figure_dir, "Figure_TWAS_Gene_Support.pdf"), width = 15.5, height = height)
  invisible(p)
}

plot_twas_view_counts <- function(summary_row, title) {
  if (!nrow(summary_row)) return(NULL)
  df <- data.frame(
    Method = factor(c("Standard", "Strong", "Weak", "HBFSS"), levels = significance_method_levels),
    n = c(summary_row$Std[1], summary_row$Strong[1], summary_row$Weak[1], summary_row$HBFSS[1]),
    stringsAsFactors = FALSE
  )

  ggplot(df, aes(Method, n, color = Method, shape = Method)) +
    geom_point(size = 3.2, stroke = 0.90) +
    geom_text(aes(label = n), vjust = -0.8, size = 3.0, show.legend = FALSE) +
    scale_color_manual(values = significance_method_colors, breaks = significance_method_levels,
                       labels = unname(significance_method_labels[significance_method_levels]), name = "Method") +
    scale_shape_manual(values = significance_method_shapes, breaks = significance_method_levels,
                       labels = unname(significance_method_labels[significance_method_levels]), name = "Method") +
    scale_x_discrete(labels = unname(significance_method_labels[significance_method_levels])) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.18))) +
    labs(
      title = compact_title(title, width = 42),
      subtitle = paste0("Ovlp=", summary_row$Ovlp[1],
                        "  TWAS-APA=", summary_row$TWAS_APA[1],
                        "  WTTS-DE-APA=", summary_row$WTTS_DE_APA[1]),
      x = NULL,
      y = "TWAS genes"
    ) +
    manuscript_theme() +
    theme(legend.position = "none", plot.margin = margin(10, 14, 10, 14))
}

export_twas_by_view <- function(pas_table, gene_table, summary_table) {
  views <- comparison_analysis_views()

  for (comparison_name in as.character(comparison_table$comparison_name)) {
    for (i in seq_len(nrow(views))) {
      track_key <- views$track_key[i]
      dataset_key <- views$dataset_key[i]
      analysis_label <- analysis_view_label(track_key, dataset_key)
      paths <- analysis_view_paths(comparison_name, track_key, dataset_key)

      pas_sub <- if (nrow(pas_table)) {
        pas_table[
          pas_table$Comparison == comparison_name & pas_table$Analysis == analysis_label,
          ,
          drop = FALSE
        ]
      } else pas_table

      gene_sub <- if (nrow(gene_table)) {
        gene_table[
          gene_table$Comparison == comparison_name & gene_table$Analysis == analysis_label,
          ,
          drop = FALSE
        ]
      } else gene_table

      summary_sub <- summary_table[
        summary_table$Comparison == comparison_name & summary_table$Analysis == analysis_label,
        ,
        drop = FALSE
      ]

      save_csv(pas_sub, file.path(paths$tables, "Table_TWAS_PAS.csv"))
      save_csv(gene_sub, file.path(paths$tables, "Table_TWAS_Genes.csv"))

      if (isTRUE(EXPORT_INDIVIDUAL_VIEW_FIGURES)) {
        p <- plot_twas_view_counts(
          summary_sub,
          paste0(comparison_name, " | ", analysis_label, " | 3'aTWAS")
        )
        if (!is.null(p)) {
          save_grob(p, file.path(paths$figures, "TWAS_Overlap.png"), width = 7.2, height = 5.4)
          save_grob(p, file.path(paths$figures, "TWAS_Overlap.pdf"), width = 7.2, height = 5.4)
        }
      }
    }
  }

  invisible(TRUE)
}

save_twas_comparison_panels <- function(summary_table) {
  for (comparison_name in as.character(comparison_table$comparison_name)) {
    sub <- summary_table[summary_table$Comparison == comparison_name, , drop = FALSE]
    if (!nrow(sub)) next

    views <- analysis_view_levels
    plots <- lapply(views, function(v) {
      one <- sub[sub$Analysis == v, , drop = FALSE]
      if (!nrow(one)) return(NULL)
      short <- view_short[[v]]
      plot_twas_view_counts(one, short)
    })
    plots <- Filter(Negate(is.null), plots)
    if (!length(plots)) next

    panel <- assemble_one_legend_panel(
      lapply(plots, function(p) p + theme(legend.position = "bottom")),
      panel_title = paste0(comparison_name, " | 3'aTWAS overlap across ", length(plots), " views"),
      ncol = panel_ncol(length(plots))
    )
    panel_dir <- file.path(output_dir, comparison_name, "Panels")
    dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
    base <- file.path(panel_dir, paste0("Figure_", comparison_name, "_TWAS_AllViews"))
    tw <- 4.0 * panel_ncol(length(plots)); th <- 1.0 + 5.0 * panel_nrow(length(plots))
    save_grob(panel, paste0(base, ".png"), width = tw, height = th)
    save_grob(panel, paste0(base, ".pdf"), width = tw, height = th)
  }
  invisible(TRUE)
}

run_twas_overlap_analysis <- function() {
  twas_file <- resolve_existing_file(twas_file_candidates, "3'aTWAS file")
  message("Running final 3'aTWAS ortholog overlap: ", twas_file)

  twas <- read_twas_study(twas_file)
  mapping <- build_twas_ortholog_map(twas)
  rat_meta <- build_twas_rat_metadata(twas, mapping)
  all_results <- collect_twas_analysis_results()

  pas_table <- build_twas_overlap_pas_table(all_results, rat_meta)
  gene_table <- build_twas_overlap_gene_table(pas_table)
  summary_table <- build_twas_overlap_summary(gene_table)

  twas_dir <- file.path(output_dir, "TWAS")
  twas_fig_dir <- file.path(twas_dir, "figures")
  twas_tab_dir <- file.path(twas_dir, "tables")
  dir.create(twas_fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(twas_tab_dir, recursive = TRUE, showWarnings = FALSE)

  save_csv(pas_table, file.path(twas_tab_dir, "Table_TWAS_Overlap_PAS.csv"))
  save_csv(gene_table, file.path(twas_tab_dir, "Table_TWAS_Overlap_Genes.csv"))
  save_csv(summary_table, file.path(twas_tab_dir, "Table_TWAS_Method_Counts.csv"))

  plot_twas_gene_support(gene_table, twas_fig_dir)
  export_twas_by_view(pas_table, gene_table, summary_table)
  save_twas_comparison_panels(summary_table)

  invisible(list(mapping = mapping, pas = pas_table, genes = gene_table, summary = summary_table))
}

# =============================================================================
# ADDITIONAL ANALYSES: VALIDATION, APA, 3'aTWAS ENRICHMENT, TIME COURSE
# =============================================================================
# These stages run after the main analysis and the 3'aTWAS overlap. None of
# them changes any call, count, table or figure produced above. Every stage
# uses the pipeline's own rules (VST ranking, the selected k method and shape,
# power dispersion trend, Standard = BH < 0.10 and |apeglm LFC| >= 1).
#   Validation 1  Simulation: counts drawn from one comparison's fitted values
#                 with known true changes; empirical FDR and power of the
#                 Standard call, Original vs VSTEVS.             Figure V1
#   Validation 2  Real-data null: GSE151173 mouse liver, wild type, 3 vs 3
#                 splits within one time point (every call is false). Table V2
#   Validation 3  Leave one animal out per group: k, Leading Edge overlap and
#                 Standard calls reproduced.                      Table V3
#   APA           Relative PAS usage (edgeR diffSpliceDGE, gene-level Simes)
#                 and the proximal/distal pair shift (RED).       Figure A1
#   Enrichment    3'aTWAS genes among genes with differential APA or with a
#                 Standard abundance call (Firth logistic).        Figure T1
#   Time course   One model of all 40 animals:
#                 ~ time + condition + time:condition.             Figure C1
# Settings (environment variables):
#   SEQUENCE_EXTRA=0              skip this whole section
#   SEQUENCE_VALIDATION=0         skip the three validation stages only
#   SEQUENCE_SIM_REPS=10          simulated data sets per scenario
#   SEQUENCE_SIM_BASE=RT4_ZT10    comparison whose fitted values seed the simulation
#   SEQUENCE_NULL_SPLITS=60       GSE151173 null splits (60 = all: 10 per time point)
#   SEQUENCE_STABILITY_SUBSETS=25 leave-one-out subsets per comparison (25 = all)
#   SEQUENCE_EXTERNAL_LIVER       path of GSE151173_PAS_RAW_Table.txt.gz (default: data/)
# =============================================================================

extra_int <- function(name, default) {
  v <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(v) || v < 0L) default else v
}
EXTRA_ON <- !identical(Sys.getenv("SEQUENCE_EXTRA", "1"), "0")
VALIDATION_ON <- !identical(Sys.getenv("SEQUENCE_VALIDATION", "1"), "0")
SIM_REPS <- extra_int("SEQUENCE_SIM_REPS", 10L)
SIM_BASE <- Sys.getenv("SEQUENCE_SIM_BASE", "RT4_ZT10")
NULL_SPLITS <- extra_int("SEQUENCE_NULL_SPLITS", 60L)
STAB_N <- extra_int("SEQUENCE_STABILITY_SUBSETS", 25L)
EXTRA_SEED <- 20261204L
APA_MIN_MEAN <- 5
APA_FDR <- 0.10
extra_status <- character()
extra_note <- function(...) {
  m <- paste0(...)
  extra_status <<- c(extra_status, m)
  message("[extra] ", m)
}
extra_dir <- file.path(paper_fig_dir, "Additional")
extra_results <- list()

# ---- shared figure look ------------------------------------------------------
EF_INK <- "#1F2933"; EF_MUTED <- "#6B7785"; EF_GRID <- "#E6EAEE"; EF_AX <- "#9AA5B1"
EF_ORIG <- "#8A939C"; EF_EVS <- "#2E6BBF"; EF_DIST <- "#C2571A"; EF_PROX <- "#2E6BBF"; EF_NS <- "#C9CED3"
EF_METHOD_COL <- c("Original (no EVS)" = EF_ORIG, "VSTEVS" = EF_EVS)
EF_COND_COL <- c(Control = "#8A939C", Recovery = "#C2571A")
EF_TIME <- c(RT0_ZT6 = "0 h", RT2_ZT8 = "2 h", RT4_ZT10 = "4 h", RT8_ZT14 = "8 h")

theme_evs_extra <- function(base = 11) {
  ggplot2::theme_minimal(base_size = base) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = EF_INK),
      plot.title = ggplot2::element_text(face = "bold", size = base + 2, margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(colour = EF_MUTED, size = base - 0.5, margin = ggplot2::margin(b = 8)),
      plot.caption = ggplot2::element_text(colour = EF_MUTED, size = base - 2.5, hjust = 0),
      plot.title.position = "plot", plot.caption.position = "plot",
      panel.grid.major = ggplot2::element_line(colour = EF_GRID, linewidth = 0.4),
      panel.grid.minor = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(colour = EF_AX, linewidth = 0.4),
      axis.ticks = ggplot2::element_line(colour = EF_AX, linewidth = 0.4),
      axis.text = ggplot2::element_text(colour = EF_MUTED), axis.title = ggplot2::element_text(colour = EF_INK),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0, size = base),
      legend.position = "top", legend.justification = "left", legend.title = ggplot2::element_blank(),
      legend.key.height = grid::unit(10, "pt"),
      plot.margin = ggplot2::margin(10, 14, 8, 10))
}
ef_tag <- function(p, tag) p + ggplot2::labs(tag = tag) + ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 15))
ef_combine <- function(plots, ncol, widths = NULL, title) {
  top <- grid::textGrob(title, x = grid::unit(10, "pt"), y = grid::unit(1, "npc") - grid::unit(6, "pt"), hjust = 0, vjust = 1,
                        gp = grid::gpar(fontsize = 15, fontface = "bold", col = EF_INK))
  body <- do.call(gridExtra::arrangeGrob, c(lapply(plots, ggplot2::ggplotGrob), list(ncol = ncol, widths = widths)))
  gridExtra::arrangeGrob(top, body, ncol = 1, heights = grid::unit.c(grid::unit(30, "pt"), grid::unit(1, "null")))
}
ef_save <- function(g, name, w, h) {
  dir.create(extra_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(extra_dir, paste0(name, ".png")), g, width = w, height = h, dpi = figure_dpi, bg = "white", limitsize = FALSE)
  ggplot2::ggsave(file.path(extra_dir, paste0(name, ".pdf")), g, width = w, height = h, bg = "white", limitsize = FALSE)
  message("Wrote ", name)
}
ensure_cran_package <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) return(TRUE)
  suppressWarnings(try(utils::install.packages(pkg, repos = "https://cloud.r-project.org", quiet = TRUE), silent = TRUE))
  requireNamespace(pkg, quietly = TRUE)
}

# =============================================================================
# VALIDATION
# =============================================================================
# One complete re-analysis of a count matrix with the pipeline's own rules: VST
# ranking, k by the selected method (fresh for this matrix; nothing is reused
# from the observed data), EVS split by the selected shape, then the Original,
# Leading Edge and Remainder DESeq2 analyses (power trend, apeglm, BH).
validation_reanalysis <- function(y, coldata, label, annot_df) {
  y <- coerce_raw_count_matrix_for_deseq2(y, context = label)
  y <- y[rowSums(y) > 0, , drop = FALSE]
  evs <- build_eigenvector_split(y, coldata, "vst_evs", record = FALSE)
  keep <- c("feature_id", "baseMean", "log2FoldChange", "lfc_shrunk", "pvalue", "padj", "standard_flag")
  o <- run_core_analysis(evs$raw_dataset, coldata, paste(label, "Original"), annot_df, write_full = FALSE)
  sc <- if (is.finite(o$ape_prior_scale)) o$ape_prior_scale else NULL
  fit <- function(m, nm) run_core_analysis(m, coldata, paste(label, nm), annot_df, write_full = FALSE, ape_prior_scale = sc)$results[, keep, drop = FALSE]
  list(k = evs$fit_trt$top_n_used, le_ids = evs$leading_edge_ids, n_pas = nrow(y),
       Original = o$results[, keep, drop = FALSE],
       VSTEVS = rbind(fit(evs$leading_edge_dataset, "Lead"), fit(evs$remainder_dataset, "Rem")))
}

# Empirical-Bernstein 95% interval for the mean of a [0, 1] variable
# (Maurer & Pontil 2009); non-zero width even when every value is zero.
eb_interval <- function(x, level = 0.95) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < 2L) return(c(NA_real_, NA_real_))
  l <- log(4 / (1 - level)); m <- mean(x); v <- stats::var(x)
  h <- sqrt(2 * v * l / n) + 7 * l / (3 * (n - 1))
  c(max(0, m - h), min(1, m + h))
}

# ---- Validation 1: simulation ------------------------------------------------
SIM_SCENARIOS <- c(null_homogeneous = "No true changes", effects_homogeneous = "One dispersion population",
                   effects_two_populations = "Two dispersion populations", effects_continuous = "Continuous heterogeneity",
                   effects_pc1_unrelated = "PC1 unrelated to dispersion")
SIM_EFFECTS <- c(weak = 0.5, moderate = 1, strong = 2)
SIM_EFFECT_FRACTION <- 0.02    # of PASs per effect size (6% of PASs change in the effect scenarios)
SIM_GENE_SD <- 0.10            # animal-level effect shared by the PASs of one gene
SIM_CONT_SD <- 0.8             # continuous heterogeneity: SD of a PAS-level shift of log dispersion
SIM_FACTOR_SD <- 0.60          # latent factor that dominates PC1 (pc1_unrelated)
SIM_FACTOR_FRACTION <- 0.10

simulation_base <- function() {
  reg <- paper_registry[[registry_key(SIM_BASE, "vst_evs")]]
  if (is.null(reg) || is.null(reg$analysis_results)) stop("simulation base comparison not found: ", SIM_BASE)
  ar <- reg$analysis_results
  d0 <- ar$raw_dataset$dds
  mc <- S4Vectors::mcols(d0)
  ids <- rownames(d0)[is.finite(mc$baseMean) & mc$baseMean > 0]
  tr <- function(d) {
    f <- DESeq2::dispersionFunction(d); v <- attr(f, "dispPriorVar")
    list(f = f, tau2 = if (is.null(v) || !is.finite(v) || v <= 0) 0.25 else v)
  }
  sym <- OrigID_Symbol$gene_symbol[match(ids, OrigID_Symbol$feature_id)]
  list(ids = ids, mean = stats::setNames(mc$baseMean[match(ids, rownames(d0))], ids),
       unit = stats::setNames(ifelse(valid_gene_symbol(sym), sym, ids), ids),
       in_le = stats::setNames(ids %in% reg$evs$leading_edge_ids, ids),
       sf = DESeq2::sizeFactors(d0), coldata = reg$coldata,
       one = tr(d0), le = tr(ar$leading_edge_dataset$dds), rem = tr(ar$remainder_dataset$dds))
}

simulate_counts <- function(base, scenario, seed) {
  set.seed(seed)
  ids <- base$ids; n <- length(ids); mu <- base$mean[ids]; unit <- base$unit[ids]
  sf <- base$sf; smp <- names(sf); coldata <- base$coldata[smp, , drop = FALSE]
  draw <- function(tr, m) log(pmax(tr$f(m), 1e-8)) + stats::rnorm(length(m), 0, sqrt(tr$tau2))
  la <- if (scenario %in% c("effects_two_populations", "effects_pc1_unrelated")) {
    le <- if (scenario == "effects_two_populations") base$in_le[ids] else sample(base$in_le[ids])
    ifelse(le, draw(base$le, mu), draw(base$rem, mu))
  } else if (scenario == "effects_continuous") {
    draw(base$one, mu) + SIM_CONT_SD * stats::rnorm(n)
  } else draw(base$one, mu)
  alpha <- pmin(pmax(exp(la), 1e-8), 1e3)
  beta <- rep(0, n); cls <- rep("null", n)
  if (grepl("^effects", scenario)) {
    m <- round(n * SIM_EFFECT_FRACTION); idx <- sample.int(n, 3L * m)
    for (j in seq_along(SIM_EFFECTS)) {
      w <- idx[((j - 1L) * m + 1L):(j * m)]
      beta[w] <- SIM_EFFECTS[[j]] * sample(c(-1, 1), m, replace = TRUE); cls[w] <- names(SIM_EFFECTS)[j]
    }
  }
  gu <- unique(unit)
  G <- matrix(stats::rnorm(length(gu) * length(smp), 0, SIM_GENE_SD), length(gu))[match(unit, gu), , drop = FALSE]
  if (scenario == "effects_pc1_unrelated") {
    load <- ifelse(stats::runif(n) < SIM_FACTOR_FRACTION, stats::rnorm(n, 0, SIM_FACTOR_SD), 0)
    G <- G + outer(load, stats::rnorm(length(smp)))
  }
  trt <- as.character(coldata[smp, "condition"]) == "trt"
  M <- outer(mu, sf[smp]) * exp(G) * 2^outer(beta, as.numeric(trt))
  y <- matrix(stats::rnbinom(length(M), mu = as.vector(M), size = rep(1 / alpha, times = ncol(M))),
              nrow = n, dimnames = list(ids, smp))
  list(y = y, coldata = coldata, beta = stats::setNames(beta, ids), class = stats::setNames(cls, ids))
}

simulation_metrics <- function(f, sim) {
  b <- sim$beta[f$feature_id]; cl <- sim$class[f$feature_id]; nz <- b != 0
  one <- function(call) {
    call <- call %in% TRUE
    c(Discoveries = sum(call), FDP = if (sum(call)) sum(call & !nz) / sum(call) else 0,
      Any_false = as.numeric(sum(call & !nz) > 0), TPR = if (sum(nz)) sum(call & nz) / sum(nz) else NA_real_,
      TPR_weak = if (any(cl == "weak")) mean(call[cl == "weak"]) else NA_real_,
      TPR_moderate = if (any(cl == "moderate")) mean(call[cl == "moderate"]) else NA_real_,
      TPR_strong = if (any(cl == "strong")) mean(call[cl == "strong"]) else NA_real_)
  }
  s <- one(f$standard_flag); bh <- one(!is.na(f$padj) & f$padj < BH_FDR_STANDARD)
  names(bh) <- paste0(names(bh), "_BH")
  as.data.frame(as.list(c(PAS = nrow(f), True_changes = sum(nz), s, bh)))
}

run_simulation_validation <- function() {
  base <- simulation_base(); rows <- list()
  for (si in seq_along(SIM_SCENARIOS)) for (r in seq_len(SIM_REPS)) {
    scn <- names(SIM_SCENARIOS)[si]
    sim <- simulate_counts(base, scn, EXTRA_SEED + 1000L * si + r)
    res <- tryCatch(validation_reanalysis(sim$y, sim$coldata, sprintf("Simulation %s %d", scn, r),
                                          data.frame(feature_id = rownames(sim$y), gene_symbol = NA_character_)),
                    error = function(e) { extra_note("Simulation ", scn, " ", r, " failed: ", conditionMessage(e)); NULL })
    if (is.null(res)) next
    for (m in c("Original", "VSTEVS")) rows[[length(rows) + 1L]] <- cbind(
      data.frame(Scenario = unname(SIM_SCENARIOS[scn]), Replicate = r,
                 Method = if (m == "Original") "Original (no EVS)" else "VSTEVS", k = res$k),
      simulation_metrics(res[[m]], sim))
    message(sprintf("[validation] simulation %s %d/%d done", scn, r, SIM_REPS))
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) stop("no simulated data set could be analysed")
  save_csv(d, file.path(summary_table_dir, "Table_Validation_Simulation_Replicates.csv"))
  s <- do.call(rbind, lapply(split(d, list(d$Scenario, d$Method), drop = TRUE), function(z) {
    ci <- eb_interval(z$FDP); se <- function(x) { x <- x[is.finite(x)]; if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_ }
    tpr <- mean(z$TPR, na.rm = TRUE)
    data.frame(Scenario = z$Scenario[1], Method = z$Method[1], Replicates = nrow(z), k_median = stats::median(z$k),
               Discoveries_mean = mean(z$Discoveries), FDR = mean(z$FDP), FDR_lo95 = ci[1], FDR_hi95 = ci[2],
               Prob_any_false = mean(z$Any_false),
               Power = if (is.finite(tpr)) tpr else NA_real_,
               Power_lo95 = if (is.finite(tpr)) tpr - 1.96 * se(z$TPR) else NA_real_,
               Power_hi95 = if (is.finite(tpr)) tpr + 1.96 * se(z$TPR) else NA_real_,
               Power_weak = mean(z$TPR_weak, na.rm = TRUE), Power_moderate = mean(z$TPR_moderate, na.rm = TRUE),
               Power_strong = mean(z$TPR_strong, na.rm = TRUE),
               FDR_BH_only = mean(z$FDP_BH), Power_BH_only = mean(z$TPR_BH, na.rm = TRUE))
  }))
  s$Scenario <- factor(s$Scenario, levels = unname(SIM_SCENARIOS)); s <- s[order(s$Scenario, s$Method), ]
  s$Scenario <- as.character(s$Scenario)
  save_csv(s, file.path(summary_table_dir, "Table_Validation_Simulation_Summary.csv"))
  extra_results$simulation <<- s
  invisible(s)
}

plot_simulation_figure <- function(s) {
  long <- rbind(data.frame(Scenario = s$Scenario, Method = s$Method, Metric = "Share of calls that were false", Value = s$FDR),
                data.frame(Scenario = s$Scenario, Method = s$Method, Metric = "Share of true changes found", Value = s$Power))
  long <- long[is.finite(long$Value), , drop = FALSE]
  long$Metric <- factor(long$Metric, levels = c("Share of calls that were false", "Share of true changes found"))
  long$Scenario <- factor(long$Scenario, levels = rev(unname(SIM_SCENARIOS)))
  long$Method <- factor(long$Method, levels = names(EF_METHOD_COL))
  hi <- stats::ave(long$Value, long$Scenario, long$Metric, FUN = max)
  long$hj <- ifelse(long$Value >= hi & stats::ave(long$Value, long$Scenario, long$Metric, FUN = length) > 1, -0.45, 1.45)
  ref <- data.frame(Metric = factor("Share of calls that were false", levels = levels(long$Metric)), x = BH_FDR_STANDARD)
  p <- ggplot2::ggplot(long, ggplot2::aes(Value, Scenario)) +
    ggplot2::geom_vline(data = ref, ggplot2::aes(xintercept = x), linetype = "dashed", colour = EF_INK, linewidth = 0.5) +
    ggplot2::geom_line(ggplot2::aes(group = Scenario), colour = EF_NS, linewidth = 1.6) +
    ggplot2::geom_point(ggplot2::aes(colour = Method), size = 3.6) +
    ggplot2::geom_text(ggplot2::aes(label = scales::percent(Value, 1), colour = Method, hjust = hj), size = 3.1, show.legend = FALSE) +
    ggplot2::facet_wrap(~ Metric, scales = "free_x") +
    ggplot2::scale_colour_manual(values = EF_METHOD_COL) +
    ggplot2::scale_x_continuous(labels = scales::percent_format(accuracy = 1), expand = ggplot2::expansion(mult = 0.25)) +
    ggplot2::labs(title = "False calls and true changes found by the Standard call",
                  subtitle = sprintf("Counts simulated from the %s fitted means, size factors and dispersion trends; %d data sets per scenario; k: %s, %s. Dashed line: BH %d%% target.",
                                     EF_TIME[SIM_BASE], max(s$Replicates), EVS_K_METHOD, EVS_SHAPE, round(100 * BH_FDR_STANDARD)),
                  x = NULL, y = NULL) +
    theme_evs_extra() + ggplot2::theme(panel.spacing = grid::unit(18, "pt"))
  ef_save(ef_combine(list(p), 1, title = "Figure V1 | Simulation: does EVS control false calls?"), "Figure_V1_Simulation", 12, 5)
}

# ---- Validation 2: real-data null splits (GSE151173) ---------------------------
external_liver_path <- function() {
  cand <- c(Sys.getenv("SEQUENCE_EXTERNAL_LIVER", ""), file.path(repo_root, "data", "GSE151173_PAS_RAW_Table.txt.gz"),
            file.path(repo_root, "GSE151173_PAS_RAW_Table.txt.gz"))
  cand <- cand[nzchar(cand) & file.exists(cand)]
  if (length(cand)) cand[1] else NA_character_
}

read_external_counts <- function(path, sample_pattern) {
  con <- gzfile(path); hdr <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1]]; close(con)
  if (!nzchar(hdr[1])) hdr[1] <- "ID"                     # unnamed identifier column
  d <- utils::read.delim(path, header = FALSE, skip = 1L, quote = "", comment.char = "",
                         check.names = FALSE, stringsAsFactors = FALSE)
  d <- d[, !vapply(d, function(v) all(is.na(v) | v == ""), logical(1)), drop = FALSE]   # trailing tabs
  if (ncol(d) != length(hdr)) stop("header and body widths differ in ", basename(path))
  names(d) <- hdr
  id <- as.character(d[[1]]); smp <- grep(sample_pattern, names(d), value = TRUE)
  x <- as.matrix(d[, smp, drop = FALSE]); storage.mode(x) <- "numeric"
  keep <- !is.na(id) & nzchar(id); x <- x[keep, , drop = FALSE]; id <- id[keep]
  if (anyDuplicated(id)) stop("duplicate PAS identifiers in ", basename(path))
  if (anyNA(x) || any(x < 0) || any(x != round(x))) stop("external counts are not non-negative integers")
  rownames(x) <- id
  x
}

run_null_split_validation <- function() {
  p <- external_liver_path()
  if (is.na(p)) stop("GSE151173_PAS_RAW_Table.txt.gz not found (put it in data/ or set SEQUENCE_EXTERNAL_LIVER)")
  x <- read_external_counts(p, "^WT[0-9]+ZT[0-9]+$")
  zt <- sub("^WT[0-9]+", "", colnames(x))
  if (length(unique(zt)) != 6L || any(table(zt) != 6L)) stop("expected six wild-type animals at each of six time points")
  splits <- do.call(c, lapply(sort(unique(zt)), function(t) {
    s <- colnames(x)[zt == t]
    lapply(Filter(function(g) s[1] %in% g, utils::combn(s, 3L, simplify = FALSE)), function(g) list(t = t, s = s, g = g))
  }))
  set.seed(EXTRA_SEED + 2L)
  use <- if (NULL_SPLITS >= length(splits)) seq_along(splits) else sort(sample.int(length(splits), NULL_SPLITS))
  rows <- list()
  for (j in use) {
    sp <- splits[[j]]
    cd <- data.frame(condition = factor(ifelse(sp$s %in% sp$g, "trt", "untrt"), levels = c("untrt", "trt")), row.names = sp$s)
    r <- tryCatch(validation_reanalysis(x[, sp$s], cd, sprintf("GSE151173 null %s %d", sp$t, j),
                                        data.frame(feature_id = rownames(x), gene_symbol = NA_character_)),
                  error = function(e) { extra_note("Null split ", j, " failed: ", conditionMessage(e)); NULL })
    if (is.null(r)) next
    for (m in c("Original", "VSTEVS")) {
      f <- r[[m]]; pv <- f$pvalue[is.finite(f$pvalue)]
      rows[[length(rows) + 1L]] <- data.frame(Time = sp$t, Split = j, Group1 = paste(sp$g, collapse = ","),
        Method = if (m == "Original") "Original (no EVS)" else "VSTEVS", k = r$k, PAS_tested = nrow(f),
        Standard_calls = sum(f$standard_flag %in% TRUE), BH_calls = sum(!is.na(f$padj) & f$padj < BH_FDR_STANDARD),
        Share_p_below_0.05 = mean(pv < 0.05))
    }
    message(sprintf("[validation] null split %d done", j))
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) stop("no null split could be analysed")
  save_csv(d, file.path(summary_table_dir, "Table_V2_RealData_Null_Splits_All.csv"))
  s <- do.call(rbind, lapply(split(d, list(d$Time, d$Method), drop = TRUE), function(z)
    data.frame(Time = z$Time[1], Method = z$Method[1], Splits = nrow(z), Median_Standard_calls = stats::median(z$Standard_calls),
               Max_Standard_calls = max(z$Standard_calls), Splits_with_zero_Standard = mean(z$Standard_calls == 0),
               Median_BH_calls = stats::median(z$BH_calls), Mean_share_p_below_0.05 = mean(z$Share_p_below_0.05))))
  tot <- do.call(rbind, lapply(split(d, d$Method), function(z)
    data.frame(Time = "All", Method = z$Method[1], Splits = nrow(z), Median_Standard_calls = stats::median(z$Standard_calls),
               Max_Standard_calls = max(z$Standard_calls), Splits_with_zero_Standard = mean(z$Standard_calls == 0),
               Median_BH_calls = stats::median(z$BH_calls), Mean_share_p_below_0.05 = mean(z$Share_p_below_0.05))))
  s <- rbind(s[order(s$Time, s$Method), ], tot)
  save_csv(s, file.path(summary_table_dir, "Table_V2_RealData_Null_Splits.csv"))
  invisible(s)
}

# ---- Validation 3: leave one animal out per group -----------------------------
run_stability_validation <- function() {
  rows <- list()
  for (i in seq_len(nrow(comparison_table))) {
    cmp <- comparison_table$comparison_name[i]
    reg <- paper_registry[[registry_key(cmp, "vst_evs")]]
    if (is.null(reg) || is.null(reg$analysis_results)) next
    raw <- comparison_inputs[[cmp]]$count_matrix; cd <- reg$coldata[colnames(raw), , drop = FALSE]
    trt <- colnames(raw)[cd$condition == "trt"]; ctl <- colnames(raw)[cd$condition == "untrt"]
    pairs <- expand.grid(a = trt, b = ctl, stringsAsFactors = FALSE)
    set.seed(EXTRA_SEED + 3L + i)
    use <- if (STAB_N >= nrow(pairs)) seq_len(nrow(pairs)) else sort(sample.int(nrow(pairs), STAB_N))
    ar <- reg$analysis_results
    full_le <- reg$evs$leading_edge_ids
    full_std <- c(ar$leading_edge_dataset$results$feature_id[ar$leading_edge_dataset$results$standard_flag %in% TRUE],
                  ar$remainder_dataset$results$feature_id[ar$remainder_dataset$results$standard_flag %in% TRUE])
    for (j in use) {
      s <- setdiff(colnames(raw), c(pairs$a[j], pairs$b[j]))
      r <- tryCatch(validation_reanalysis(raw[, s], cd[s, , drop = FALSE], sprintf("%s leave-out %d", cmp, j), OrigID_Symbol),
                    error = function(e) { extra_note(cmp, " leave-out ", j, " failed: ", conditionMessage(e)); NULL })
      if (is.null(r)) next
      std <- r$VSTEVS$feature_id[r$VSTEVS$standard_flag %in% TRUE]
      rows[[length(rows) + 1L]] <- data.frame(Comparison = cmp, Left_out = paste(pairs$a[j], pairs$b[j], sep = ","),
        k = r$k, k_full = reg$evs$fit_trt$top_n_used, Leading_Edge = length(r$le_ids), Leading_Edge_full = length(full_le),
        LE_Jaccard = length(intersect(r$le_ids, full_le)) / length(union(r$le_ids, full_le)),
        Standard = length(std), Standard_full = length(full_std),
        Standard_reproduced = if (length(full_std)) length(intersect(std, full_std)) / length(full_std) else NA_real_)
      message(sprintf("[validation] %s leave-out %d done", cmp, j))
    }
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) stop("no leave-one-out subset could be analysed")
  save_csv(d, file.path(summary_table_dir, "Table_V3_k_Stability_All.csv"))
  q <- function(x, p) as.numeric(stats::quantile(x, p, na.rm = TRUE))
  s <- do.call(rbind, lapply(split(d, d$Comparison), function(z)
    data.frame(Comparison = z$Comparison[1], Subsets = nrow(z), k_full = z$k_full[1], k_median = stats::median(z$k),
               k_min = min(z$k), k_max = max(z$k), LE_Jaccard_median = stats::median(z$LE_Jaccard),
               LE_Jaccard_q025 = q(z$LE_Jaccard, 0.025), LE_Jaccard_q975 = q(z$LE_Jaccard, 0.975),
               Standard_full = z$Standard_full[1], Standard_reproduced_median = stats::median(z$Standard_reproduced, na.rm = TRUE),
               Standard_reproduced_q025 = q(z$Standard_reproduced, 0.025), Standard_reproduced_q975 = q(z$Standard_reproduced, 0.975))))
  save_csv(s, file.path(summary_table_dir, "Table_V3_k_Stability.csv"))
  invisible(s)
}

# =============================================================================
# ALTERNATIVE POLYADENYLATION
# =============================================================================
# Gene unit = gene symbol + chromosome + strand; PASs are ordered along the
# direction of transcription by peak position (proximal = most 5').
#  (i) usage change: edgeR quasi-likelihood GLM (robust) with offsets from the
#      Original DESeq2 size factors of the comparison; diffSpliceDGE tests each
#      PAS against the gene's other PASs; gene-level Simes p-values, BH.
# (ii) direction: the two most used PASs (mean normalized count >= 5 each)
#      form a proximal/distal pair; RED = treatment log2FC of the distal minus
#      that of the proximal PAS, tested by the gene-level diffSpliceDGE test of
#      the pair, BH across genes. RED > 0: distal shift (longer 3' end);
#      RED < 0: proximal shift (shorter 3' end).
pas_annotation <- function() {
  need <- c("Chromosome", "Strand", "Peak")
  if (!all(need %in% names(WTTS_Seq))) stop("the count file lacks PAS coordinates (Chromosome, Strand, Peak)")
  d <- data.frame(feature_id = WTTS_Seq$feature_id, gene = trimws(as.character(WTTS_Seq$Symbol)),
                  chr = as.character(WTTS_Seq$Chromosome), strand = as.character(WTTS_Seq$Strand),
                  pos = suppressWarnings(as.numeric(gsub(",", "", as.character(WTTS_Seq$Peak)))), stringsAsFactors = FALSE)
  d <- d[valid_gene_symbol(d$gene) & d$strand %in% c("+", "-") & is.finite(d$pos), , drop = FALSE]
  d$gene_unit <- paste(d$gene, d$chr, d$strand, sep = "|")
  d$tx_pos <- ifelse(d$strand == "+", d$pos, -d$pos)     # increases 5' -> 3'
  d
}

apa_fit <- function(counts, genes, sf, coldata) {
  X <- stats::model.matrix(make_design_formula(coldata), coldata[colnames(counts), , drop = FALSE])
  yy <- edgeR::DGEList(counts = counts, genes = genes)
  yy$offset <- matrix(log(sf[colnames(counts)]), nrow = nrow(yy), ncol = ncol(yy), byrow = TRUE)
  yy <- edgeR::estimateDisp(yy, X, robust = TRUE)
  fit <- edgeR::glmQLFit(yy, X, robust = TRUE)
  list(fit = fit, coef = ncol(X), ds = edgeR::diffSpliceDGE(fit, coef = ncol(X), geneid = "gene_unit", exonid = "PAS", verbose = FALSE))
}

run_apa_analysis <- function() {
  if (!requireNamespace("edgeR", quietly = TRUE)) stop("the Bioconductor package edgeR is not installed")
  ann <- pas_annotation()
  gene_out <- list(); red_out <- list(); ctx <- list()
  for (cmp in as.character(comparison_table$comparison_name)) {
    reg <- paper_registry[[registry_key(cmp, "vst_evs")]]
    if (is.null(reg) || is.null(reg$analysis_results)) next
    d0 <- reg$analysis_results$raw_dataset$dds
    y <- DESeq2::counts(d0); sf <- DESeq2::sizeFactors(d0); cd <- reg$coldata
    a <- ann[match(rownames(y), as.character(ann$feature_id)), , drop = FALSE]
    ok <- !is.na(a$gene_unit)
    n_per <- table(a$gene_unit[ok]); multi <- ok & a$gene_unit %in% names(n_per[n_per >= 2])
    ctx[[cmp]] <- list(y = y, sf = sf, cd = cd, a = a)
    if (sum(multi) >= 2L) {
      f <- apa_fit(y[multi, , drop = FALSE], data.frame(gene_unit = a$gene_unit[multi], Gene = a$gene[multi], PAS = rownames(y)[multi]), sf, cd)
      gt <- edgeR::topSpliceDGE(f$ds, test = "Simes", number = Inf, FDR = 1)
      npas <- if ("NExons" %in% names(gt)) gt$NExons else as.integer(n_per[as.character(gt$gene_unit)])
      gene_out[[cmp]] <- data.frame(Comparison = cmp, Gene = sub("\\|.*$", "", gt$gene_unit), Gene_unit = gt$gene_unit,
                                    PAS_in_gene = npas, P = gt$P.Value, FDR = stats::p.adjust(gt$P.Value, "BH"))
    }
    nm <- rowMeans(sweep(y, 2, sf[colnames(y)], "/"))
    cand <- data.frame(feature_id = rownames(y)[ok], unit = a$gene_unit[ok], gene = a$gene[ok], tx = a$tx_pos[ok],
                       pos = a$pos[ok], mean = nm[ok], stringsAsFactors = FALSE)
    cand <- cand[cand$mean >= APA_MIN_MEAN, , drop = FALSE]
    cand <- cand[order(cand$unit, -cand$mean, cand$tx), , drop = FALSE]
    top2 <- do.call(rbind, lapply(split(cand, cand$unit), function(z) if (nrow(z) >= 2L) z[1:2, , drop = FALSE] else NULL))
    if (is.null(top2) || nrow(top2) < 4L) next
    top2 <- top2[order(top2$unit, top2$tx), , drop = FALSE]
    top2$role <- rep(c("proximal", "distal"), nrow(top2) / 2)
    f2 <- apa_fit(y[top2$feature_id, , drop = FALSE], data.frame(gene_unit = top2$unit, Gene = top2$gene, PAS = top2$feature_id), sf, cd)
    lfc <- f2$fit$coefficients[, f2$coef] / log(2)
    g2 <- edgeR::topSpliceDGE(f2$ds, test = "gene", number = Inf, FDR = 1)
    prox <- top2[top2$role == "proximal", , drop = FALSE]; dist <- top2[top2$role == "distal", , drop = FALSE]
    red <- data.frame(Comparison = cmp, Gene = prox$gene, Gene_unit = prox$unit, Proximal_PAS = prox$feature_id,
                      Distal_PAS = dist$feature_id, Distance_bp = abs(dist$pos - prox$pos),
                      Mean_proximal = prox$mean, Mean_distal = dist$mean,
                      RED_log2 = unname(lfc[match(dist$feature_id, top2$feature_id)] - lfc[match(prox$feature_id, top2$feature_id)]),
                      stringsAsFactors = FALSE)
    red$P <- g2$P.Value[match(red$Gene_unit, g2$gene_unit)]
    red$FDR <- stats::p.adjust(red$P, "BH")
    red$Significant <- is.finite(red$FDR) & red$FDR < APA_FDR
    red$Direction <- ifelse(red$RED_log2 > 0, "Distal shift", "Proximal shift")
    le <- reg$evs$leading_edge_ids
    red$Proximal_in_LE <- red$Proximal_PAS %in% le; red$Distal_in_LE <- red$Distal_PAS %in% le
    red_out[[cmp]] <- red
  }
  gene_tab <- dplyr::bind_rows(gene_out); red_tab <- dplyr::bind_rows(red_out)
  if (!nrow(red_tab)) stop("no gene had two PASs with enough reads for the proximal/distal test")
  save_csv(gene_tab, file.path(summary_table_dir, "Table_APA_Gene_Usage_Simes.csv"))
  save_csv(red_tab, file.path(summary_table_dir, "Table_APA_Proximal_Distal.csv"))
  summ <- do.call(rbind, lapply(as.character(comparison_table$comparison_name), function(cmp) {
    r <- red_tab[red_tab$Comparison == cmp, , drop = FALSE]; g <- gene_tab[gene_tab$Comparison == cmp, , drop = FALSE]
    data.frame(Comparison = cmp, Genes_usage_tested = nrow(g), Genes_usage_changed = sum(g$FDR < APA_FDR, na.rm = TRUE),
               Genes_pair_tested = nrow(r), Distal_shift = sum(r$Significant & r$Direction == "Distal shift"),
               Proximal_shift = sum(r$Significant & r$Direction == "Proximal shift"),
               Significant_with_PAS_in_LE = sum(r$Significant & (r$Proximal_in_LE | r$Distal_in_LE)))
  }))
  save_csv(summ, file.path(summary_table_dir, "Table_APA_Summary.csv"))
  extra_results$apa <<- list(gene = gene_tab, red = red_tab, summary = summ, ann = ann, ctx = ctx)
  invisible(extra_results$apa)
}

plot_apa_figure <- function(apa, twas_keys) {
  red <- apa$red; summ <- apa$summary
  nsig <- tapply(red$Significant, red$Comparison, sum)
  cmp <- names(nsig)[which.max(nsig)]                    # time point with the most shifts
  v <- red[red$Comparison == cmp & is.finite(red$RED_log2) & is.finite(red$P), , drop = FALSE]
  v$Shift <- factor(ifelse(v$Significant, v$Direction, "Not significant"), levels = c("Distal shift", "Proximal shift", "Not significant"))
  v$TWAS <- gene_key(v$Gene) %in% twas_keys
  sig <- v[v$Significant, , drop = FALSE]
  lab <- unique(rbind(utils::head(sig[order(sig$P), ], 8), sig[sig$TWAS, , drop = FALSE]))
  lab <- utils::head(lab[order(lab$P), , drop = FALSE], 10)
  lab$Label <- ifelse(lab$TWAS, paste0(lab$Gene, " †"), lab$Gene)
  shift_col <- c("Distal shift" = EF_DIST, "Proximal shift" = EF_PROX, "Not significant" = EF_NS)
  xr <- max(abs(v$RED_log2)) * 1.05
  pV <- ggplot2::ggplot(v, ggplot2::aes(RED_log2, -log10(P), colour = Shift)) +
    ggplot2::geom_point(data = v[v$Shift == "Not significant", ], size = 0.9, alpha = 0.6) +
    ggplot2::geom_point(data = v[v$Shift != "Not significant", ], size = 1.6, alpha = 0.9) +
    ggplot2::geom_vline(xintercept = 0, colour = EF_AX, linewidth = 0.4) +
    ggplot2::scale_colour_manual(values = shift_col, drop = FALSE) +
    ggplot2::scale_x_continuous(limits = c(-1.55 * xr, 1.55 * xr), breaks = pretty(c(-xr, xr)), expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::labs(title = "Recovery shifts which poly(A) site is used",
                  subtitle = sprintf("%s. Each dot is a gene (its two most used PASs). Coloured: FDR < %.2f. † = 3'aTWAS gene.", EF_TIME[cmp], APA_FDR),
                  x = "<-  Shift toward proximal site (shorter 3' end)          Shift toward distal site (longer 3' end)  ->",
                  y = expression(-log[10]~italic(p))) +
    theme_evs_extra()
  if (nrow(lab)) {
    pV <- pV + ggplot2::geom_point(data = lab, shape = 21, size = 3.2, colour = EF_INK, fill = NA, stroke = 0.6)
    for (sd in c(-1, 1)) {
      ls <- lab[sign(lab$RED_log2) == sd, , drop = FALSE]
      if (nrow(ls)) pV <- pV + ggrepel::geom_text_repel(
        data = ls, ggplot2::aes(label = Label), colour = EF_INK, fontface = "italic", size = 3.2,
        xlim = if (sd < 0) c(-Inf, -1.05 * xr) else c(1.05 * xr, Inf), direction = "y", hjust = if (sd < 0) 1 else 0,
        min.segment.length = 0, segment.colour = EF_AX, segment.size = 0.3, box.padding = 0.3, max.overlaps = Inf, seed = 3)
    }
  }
  cnt <- data.frame(Comparison = factor(rep(EF_TIME[summ$Comparison], 2), levels = unname(EF_TIME)),
                    Shift = rep(c("Distal shift", "Proximal shift"), each = nrow(summ)), n = c(summ$Distal_shift, summ$Proximal_shift))
  ymax <- max(c(cnt$n, 1))
  pC <- ggplot2::ggplot(cnt, ggplot2::aes(Comparison, ifelse(Shift == "Distal shift", n, -n), fill = Shift)) +
    ggplot2::geom_col(width = 0.62) + ggplot2::geom_hline(yintercept = 0, colour = EF_INK, linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = n, vjust = ifelse(Shift == "Distal shift", -0.4, 1.4)), size = 3.3, colour = EF_INK) +
    ggplot2::annotate("text", x = 0.45, y = c(1.3, -1.3) * ymax, label = c("Longer 3' end", "Shorter 3' end"),
                      hjust = 0, size = 3.1, colour = c(EF_DIST, EF_PROX)) +
    ggplot2::scale_fill_manual(values = shift_col[1:2], guide = "none") +
    ggplot2::scale_y_continuous(labels = function(x) scales::comma(abs(x)), limits = c(-1.4, 1.4) * ymax) +
    ggplot2::labs(title = "Shifts at each recovery time", subtitle = sprintf("Genes with FDR < %.2f", APA_FDR), x = NULL, y = "Genes") +
    theme_evs_extra()
  top_row <- ef_combine(list(ef_tag(pV, "A"), ef_tag(pC, "B")), 2, widths = c(1.6, 1),
                        title = "Figure A1 | Alternative polyadenylation during recovery")
  ex <- c(utils::head(sig$Gene_unit[sig$RED_log2 > 0][order(sig$P[sig$RED_log2 > 0])], 2),
          utils::head(sig$Gene_unit[sig$RED_log2 < 0][order(sig$P[sig$RED_log2 < 0])], 2))
  if (!length(ex)) { ef_save(top_row, "Figure_A1_APA", 13.5, 5.6); return(invisible(TRUE)) }
  cx <- apa$ctx[[cmp]]
  nc <- sweep(cx$y, 2, cx$sf[colnames(cx$y)], "/")
  rows <- lapply(ex, function(u) {
    w <- which(cx$a$gene_unit %in% u); w <- w[order(cx$a$tx_pos[w])]
    sh <- sweep(nc[w, , drop = FALSE], 2, pmax(colSums(nc[w, , drop = FALSE]), 1e-12), "/")
    g <- sub("\\|.*$", "", u); dir <- v$Direction[match(u, v$Gene_unit)]
    data.frame(Gene = sprintf("%s (%s)", g, if (identical(dir, "Distal shift")) "distal" else "proximal"),
               PAS = rep(seq_along(w), times = ncol(sh)), Sample = rep(colnames(sh), each = length(w)),
               Usage = as.vector(sh), stringsAsFactors = FALSE)
  })
  ex_df <- dplyr::bind_rows(rows)
  ex_df$Condition <- ifelse(as.character(cx$cd[ex_df$Sample, "condition"]) == "trt", "Recovery", "Control")
  ex_df$Gene <- factor(ex_df$Gene, levels = unique(ex_df$Gene))
  exm <- stats::aggregate(Usage ~ Gene + PAS + Condition, ex_df, mean)
  pE <- ggplot2::ggplot(ex_df, ggplot2::aes(PAS, Usage, colour = Condition)) +
    ggplot2::geom_line(data = exm, ggplot2::aes(group = Condition), linewidth = 1) +
    ggplot2::geom_point(position = ggplot2::position_jitterdodge(jitter.width = 0.08, jitter.height = 0, dodge.width = 0.35, seed = 4),
                        size = 1.6, alpha = 0.75) +
    ggplot2::facet_wrap(~ Gene, nrow = 1, scales = "free") +
    ggplot2::scale_colour_manual(values = EF_COND_COL) +
    ggplot2::scale_x_continuous(breaks = function(l) seq(ceiling(l[1]), floor(l[2])),
                                labels = function(x) ifelse(x == 1, "Proximal", ifelse(x == max(x), "Distal", as.character(x))),
                                expand = ggplot2::expansion(add = 0.4)) +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    ggplot2::labs(title = "Strongest shifts: share of the gene's reads at each poly(A) site",
                  subtitle = sprintf("Strongest distal and proximal shifts at %s; all PASs of the gene, 5' to 3'. Dots: animals. Lines: group means.", EF_TIME[cmp]),
                  x = NULL, y = "Share of gene's reads") +
    theme_evs_extra() + ggplot2::theme(strip.text = ggplot2::element_text(face = "bold.italic"))
  ef_save(gridExtra::arrangeGrob(top_row, ggplot2::ggplotGrob(ef_tag(pE, "C")), ncol = 1, heights = c(1.15, 1)),
          "Figure_A1_APA", 13.5, 10.5)
}

# =============================================================================
# 3'aTWAS ENRICHMENT
# =============================================================================
# Per comparison, gene-level outcome Y and the 3'aTWAS indicator (rat ortholog
# of a 3'aTWAS gene), Firth logistic regression Y ~ TWAS + log1p(PASs in gene)
# + log1p(mean count), profile-likelihood 95% intervals (logistf; ordinary
# logistic regression with Wald intervals if logistf cannot be installed).
# Outcomes: differential APA (gene Simes FDR < 0.10); Standard abundance call
# at any PAS of the gene, Original and VSTEVS (Leading Edge or Remainder), on
# the same gene background. Background: genes with a human ortholog
# (babelgene), else every annotated gene. BH across all tests.
twas_logistic <- function(g) {
  na <- data.frame(OR = NA_real_, Lower95 = NA_real_, Upper95 = NA_real_, P = NA_real_, Fit = NA_character_)
  if (nrow(g) < 10L || !any(g$TWAS) || all(g$TWAS) || !any(g$Y) || all(g$Y)) { na$Fit <- "not estimable"; return(na) }
  g$TWAS01 <- as.numeric(g$TWAS); g$Y01 <- as.numeric(g$Y)
  form <- Y01 ~ TWAS01 + log1p(nPAS) + log1p(mean_count)
  if (ensure_cran_package("logistf")) {
    f <- tryCatch(logistf::logistf(form, data = g, plconf = 2L), error = function(e) NULL)
    if (!is.null(f)) return(data.frame(OR = exp(unname(f$coefficients["TWAS01"])), Lower95 = exp(unname(f$ci.lower["TWAS01"])),
                                       Upper95 = exp(unname(f$ci.upper["TWAS01"])), P = unname(f$prob["TWAS01"]),
                                       Fit = "Firth logistic (profile CI)"))
  }
  f <- tryCatch(stats::glm(form, data = g, family = stats::binomial()), error = function(e) NULL)
  if (is.null(f)) { na$Fit <- "fit failed"; return(na) }
  cf <- summary(f)$coefficients["TWAS01", ]
  data.frame(OR = exp(cf[1]), Lower95 = exp(cf[1] - 1.96 * cf[2]), Upper95 = exp(cf[1] + 1.96 * cf[2]), P = cf[4],
             Fit = "logistic (Wald CI; logistf unavailable)")
}

run_twas_enrichment <- function(mapping) {
  hit <- unique(mapping$gene_key[!is.na(mapping$gene_key)])
  rat <- unique(OrigID_Symbol$gene_symbol[valid_gene_symbol(OrigID_Symbol$gene_symbol)])
  bgkey <- NULL
  if (requireNamespace("babelgene", quietly = TRUE)) {
    bg <- tryCatch(as.data.frame(babelgene::orthologs(genes = rat, species = TWAS_TARGET_SPECIES, human = FALSE,
                                                      min_support = TWAS_ORTHOLOG_MIN_SUPPORT, top = FALSE)), error = function(e) NULL)
    if (!is.null(bg) && "symbol" %in% names(bg)) bgkey <- unique(gene_key(bg$symbol))
  }
  if (is.null(bgkey)) extra_note("3'aTWAS enrichment: ortholog background unavailable; every annotated gene used as background")
  rows <- list()
  add <- function(g, cmp, endpoint) {
    if (!is.null(bgkey)) g <- g[g$gene_key %in% bgkey, , drop = FALSE]
    g$TWAS <- g$gene_key %in% hit
    rows[[length(rows) + 1L]] <<- cbind(data.frame(Comparison = cmp, Endpoint = endpoint, Genes = nrow(g), TWAS_genes = sum(g$TWAS),
      Positive_genes = sum(g$Y), Overlap = sum(g$Y & g$TWAS),
      Overlap_genes = paste(sort(unique(g$gene[g$Y & g$TWAS])), collapse = ";")), twas_logistic(g))
  }
  for (cmp in as.character(comparison_table$comparison_name)) {
    reg <- paper_registry[[registry_key(cmp, "vst_evs")]]
    if (is.null(reg) || is.null(reg$analysis_results)) next
    ar <- reg$analysis_results
    o <- ar$raw_dataset$results
    e_std <- c(ar$leading_edge_dataset$results$feature_id[ar$leading_edge_dataset$results$standard_flag %in% TRUE],
               ar$remainder_dataset$results$feature_id[ar$remainder_dataset$results$standard_flag %in% TRUE])
    d <- data.frame(feature_id = o$feature_id, gene = o$gene_symbol, bm = o$baseMean,
                    s_o = o$standard_flag %in% TRUE, s_e = o$feature_id %in% e_std, stringsAsFactors = FALSE)
    d <- d[valid_gene_symbol(d$gene), , drop = FALSE]; d$gene_key <- gene_key(d$gene)
    for (m in c("Original", "VSTEVS")) {
      col <- if (m == "Original") "s_o" else "s_e"
      g <- d |> dplyr::group_by(gene_key) |>
        dplyr::summarise(gene = dplyr::first(gene), Y = any(.data[[col]]), nPAS = dplyr::n(),
                         mean_count = mean(bm, na.rm = TRUE), .groups = "drop")
      add(as.data.frame(g), cmp, paste("Abundance:", m))
    }
    if (!is.null(extra_results$apa)) {
      z <- extra_results$apa$gene[extra_results$apa$gene$Comparison == cmp, , drop = FALSE]
      if (nrow(z)) {
        z <- z[valid_gene_symbol(z$Gene), , drop = FALSE]; z$gene_key <- gene_key(z$Gene)
        um <- tapply(d$bm, d$gene_key, mean)
        g <- z |> dplyr::group_by(gene_key) |>
          dplyr::summarise(gene = dplyr::first(Gene), Y = any(FDR < APA_FDR, na.rm = TRUE), nPAS = sum(PAS_in_gene), .groups = "drop")
        g <- as.data.frame(g); g$mean_count <- as.numeric(um[g$gene_key]); g$mean_count[!is.finite(g$mean_count)] <- 0
        add(g, cmp, "Differential APA")
      }
    }
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) stop("no enrichment test could be set up")
  d$BH <- NA_real_; w <- is.finite(d$P); d$BH[w] <- stats::p.adjust(d$P[w], "BH")
  save_csv(d, file.path(summary_table_dir, "Table_TWAS_Enrichment.csv"))
  extra_results$enrichment <<- d
  invisible(d)
}

plot_twas_enrichment_figure <- function(d) {
  ep <- c("Differential APA", "Abundance: Original", "Abundance: VSTEVS")
  d <- d[d$Endpoint %in% ep, , drop = FALSE]
  d$Endpoint <- factor(d$Endpoint, levels = rev(ep)); d$Time <- factor(EF_TIME[d$Comparison], levels = unname(EF_TIME))
  d$l2 <- ifelse(is.finite(d$OR), pmax(-2, pmin(2, log2(d$OR))), NA_real_)
  d$lab <- ifelse(is.finite(d$OR), sprintf("%.1f%s\n%d %s", d$OR, ifelse(is.finite(d$BH) & d$BH < 0.05, "*", ""), d$Overlap,
                                           ifelse(d$Overlap == 1, "gene", "genes")),
                  sprintf("n/a\n%d %s", d$Overlap, ifelse(d$Overlap == 1, "gene", "genes")))
  p <- ggplot2::ggplot(d, ggplot2::aes(Time, Endpoint, fill = l2)) +
    ggplot2::geom_tile(colour = "white", linewidth = 2) +
    ggplot2::geom_text(ggplot2::aes(label = lab, colour = !is.na(l2) & abs(l2) > 1), size = 3.6, lineheight = 0.95, fontface = "bold") +
    ggplot2::scale_fill_gradient2(low = EF_PROX, mid = "#F4F5F7", high = EF_DIST, midpoint = 0, limits = c(-2, 2), na.value = "#E6EAEE",
                                  breaks = log2(c(0.25, 0.5, 1, 2, 4)), labels = c("0.25", "0.5", "1", "2", "4"), name = "Odds ratio") +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = EF_INK), guide = "none") +
    ggplot2::scale_x_discrete(position = "top", expand = c(0, 0)) + ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(title = "Are 3'aTWAS genes over-represented among genes that respond to recovery?",
                  subtitle = "Odds ratio from logistic regression (adjusted for PASs per gene and expression). * BH q < 0.05. Genes = 3'aTWAS genes called.",
                  x = NULL, y = NULL) +
    theme_evs_extra() + ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
                                       axis.ticks = ggplot2::element_blank(), axis.text = ggplot2::element_text(colour = EF_INK, size = 11),
                                       legend.position = "right", legend.title = ggplot2::element_text(colour = EF_INK, size = 9),
                                       legend.key.height = grid::unit(26, "pt"))
  ef_save(ef_combine(list(p), 1, title = "Figure T1 | 3'aTWAS enrichment"), "Figure_T1_3aTWAS_Enrichment", 10.5, 4.6)
}

# =============================================================================
# 40-SAMPLE TIME-COURSE MODEL
# =============================================================================
# All 40 animals in one DESeq2 model, ~ time + condition + time:condition (time
# = recovery time point, each with its own control group), power dispersion
# trend as in the pairwise analyses. Per-time recovery effect: Wald test of the
# condition effect at that time (main + interaction). Time-varying effect: LRT
# of the full model against ~ time + condition. BH < 0.10 throughout.
run_time_course <- function() {
  arm <- sub("_[0-9]+$", "", meta_all$id)
  tmap <- c(R0 = "T0", ZT6 = "T0", R2 = "T2", ZT8 = "T2", R4 = "T4", ZT10 = "T4", R8 = "T8", ZT14 = "T8")
  cd <- data.frame(time = factor(unname(tmap[arm]), levels = c("T0", "T2", "T4", "T8")),
                   condition = meta_all$condition, row.names = meta_all$id)
  raw <- coerce_raw_count_matrix_for_deseq2(WTTS_Seq[, meta_all$id, drop = FALSE], context = "time-course matrix")
  raw <- raw[rowSums(raw) > 0, , drop = FALSE]
  dds <- DESeq2::DESeqDataSetFromMatrix(raw, colData = cd, design = ~ time + condition + time:condition)
  dds <- DESeq2::estimateSizeFactors(dds)
  dds <- DESeq2::estimateDispersionsGeneEst(dds)
  trend <- tryCatch(fit_power_trend(dds, "TimeCourse"), error = function(e) NULL)
  if (is.null(trend)) dds <- DESeq2::estimateDispersionsFit(dds, fitType = "parametric") else DESeq2::dispersionFunction(dds) <- trend
  dds <- DESeq2::estimateDispersionsMAP(dds)
  lrt <- DESeq2::nbinomLRT(dds, reduced = ~ time + condition)
  int <- as.data.frame(DESeq2::results(lrt, alpha = BH_FDR_STANDARD))
  w <- DESeq2::nbinomWaldTest(dds)
  rn <- DESeq2::resultsNames(w); main <- grep("^condition_", rn, value = TRUE)
  out <- data.frame(feature_id = rownames(raw), gene_symbol = OrigID_Symbol$gene_symbol[match(rownames(raw), OrigID_Symbol$feature_id)],
                    baseMean = S4Vectors::mcols(w)$baseMean, LRT_time_varying_p = int$pvalue, LRT_time_varying_padj = int$padj,
                    stringsAsFactors = FALSE)
  for (tl in c("T0", "T2", "T4", "T8")) {
    inter <- grep(paste0("^time", tl, "\\.condition"), rn, value = TRUE)
    r <- DESeq2::results(w, contrast = list(c(main, inter)), alpha = BH_FDR_STANDARD)
    out[[paste0("LFC_", tl)]] <- r$log2FoldChange; out[[paste0("padj_", tl)]] <- r$padj
  }
  sig <- function(q) sum(!is.na(q) & q < BH_FDR_STANDARD)
  pair <- function(cmp, m) {
    ar <- paper_registry[[registry_key(cmp, "vst_evs")]]$analysis_results
    if (is.null(ar)) return(NA_integer_)
    if (m == "Original") sig(ar$raw_dataset$results$padj) else sig(ar$leading_edge_dataset$results$padj) + sig(ar$remainder_dataset$results$padj)
  }
  cmps <- as.character(comparison_table$comparison_name)
  summ <- data.frame(Comparison = cmps, Time = unname(EF_TIME[cmps]),
                     Joint_model_40 = vapply(c("T0", "T2", "T4", "T8"), function(tl) sig(out[[paste0("padj_", tl)]]), integer(1)),
                     Original_10 = vapply(cmps, pair, integer(1), m = "Original"),
                     VSTEVS_10 = vapply(cmps, pair, integer(1), m = "VSTEVS"),
                     Time_varying_LRT = sig(out$LRT_time_varying_padj), PAS_tested = nrow(out), row.names = NULL)
  save_csv(out, file.path(summary_table_dir, "Table_TimeCourse_PAS.csv"))
  save_csv(summ, file.path(summary_table_dir, "Table_TimeCourse_Summary.csv"))
  extra_results$time_course <<- list(pas = out, summary = summ)
  invisible(extra_results$time_course)
}

plot_time_course_figure <- function(tc, twas_keys) {
  s <- tc$summary
  lv <- c("Original (no EVS), 10 animals", "VSTEVS, 10 animals", "Joint model, 40 animals")
  bars <- data.frame(Time = factor(rep(s$Time, 3), levels = unname(EF_TIME)), Model = factor(rep(lv, each = nrow(s)), levels = lv),
                     n = c(s$Original_10, s$VSTEVS_10, s$Joint_model_40))
  pT <- ggplot2::ggplot(bars, ggplot2::aes(Time, n, fill = Model)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.74) +
    ggplot2::geom_text(ggplot2::aes(label = scales::comma(n)), position = ggplot2::position_dodge(width = 0.8), vjust = -0.4, size = 3, colour = EF_INK) +
    ggplot2::scale_fill_manual(values = stats::setNames(c("#C9CED3", "#9DBBE3", "#1F4E89"), lv)) +
    ggplot2::scale_y_sqrt(labels = scales::comma, expand = ggplot2::expansion(mult = c(0, 0.1))) +
    ggplot2::labs(title = "PASs with a recovery effect at each time",
                  subtitle = sprintf("BH < %.2f; square-root axis. Pairwise analyses use the 10 animals of that time point.", BH_FDR_STANDARD),
                  x = "Hours of recovery", y = "PASs") +
    theme_evs_extra() + ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1))
  pas <- tc$pas
  sig <- pas[!is.na(pas$LRT_time_varying_padj) & pas$LRT_time_varying_padj < BH_FDR_STANDARD, , drop = FALSE]
  lfc_cols <- paste0("LFC_", c("T0", "T2", "T4", "T8"))
  sig <- sig[stats::complete.cases(sig[, lfc_cols]), , drop = FALSE]
  if (nrow(sig) < 3L) {
    ef_save(ef_combine(list(ef_tag(pT + ggplot2::labs(caption = sprintf("Time-varying effect (LRT): %d PASs at BH < %.2f; no heatmap.", nrow(sig), BH_FDR_STANDARD)), "A")), 1,
                       title = "Figure C1 | Joint time-course model across all 40 animals (~ time + recovery + time:recovery)"),
            "Figure_C1_Time_Course", 9, 6.5)
    return(invisible(TRUE))
  }
  sig <- utils::head(sig[order(sig$LRT_time_varying_p), , drop = FALSE], 60)
  hm <- as.matrix(sig[, lfc_cols]); colnames(hm) <- unname(EF_TIME); rownames(hm) <- sig$feature_id
  ord <- stats::hclust(stats::dist(hm))$order
  hd <- data.frame(PAS = factor(rep(rownames(hm), 4), levels = rownames(hm)[ord]),
                   Time = factor(rep(colnames(hm), each = nrow(hm)), levels = colnames(hm)), LFC = as.vector(hm))
  tw <- sig[gene_key(sig$gene_symbol) %in% twas_keys, , drop = FALSE]
  tw <- utils::head(tw[order(tw$LRT_time_varying_p), , drop = FALSE], 12)
  pH <- ggplot2::ggplot(hd, ggplot2::aes(Time, PAS, fill = pmax(-2.5, pmin(2.5, LFC)))) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = EF_PROX, mid = "white", high = EF_DIST, midpoint = 0, limits = c(-2.5, 2.5),
                                  name = "log2 fold change\n(recovery vs control)") +
    ggplot2::scale_x_discrete(expand = c(0, 0)) + ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = "Recovery effects that change over time",
                  subtitle = sprintf("%d PASs with the strongest time-by-recovery interaction (of %d at BH < %.2f), clustered. † = 3'aTWAS gene.",
                                     nrow(sig), tc$summary$Time_varying_LRT[1], BH_FDR_STANDARD),
                  x = "Hours of recovery", y = NULL) +
    theme_evs_extra() + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                                       panel.grid = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
                                       legend.position = "right", legend.title = ggplot2::element_text(size = 9),
                                       plot.margin = ggplot2::margin(10, 90, 8, 10))
  if (nrow(tw)) pH <- pH + ggrepel::geom_text_repel(
    data = data.frame(PAS = factor(tw$feature_id, levels = rownames(hm)[ord]), lab = paste0(tw$gene_symbol, " †")),
    ggplot2::aes(x = 4.5, y = PAS, label = lab), inherit.aes = FALSE, hjust = 0, nudge_x = 0.25, direction = "y",
    xlim = c(4.6, NA), size = 2.9, fontface = "italic", colour = EF_INK, segment.colour = EF_AX, segment.size = 0.3,
    min.segment.length = 0, max.overlaps = Inf, seed = 5)
  ef_save(ef_combine(list(ef_tag(pT, "A"), ef_tag(pH, "B")), 2, widths = c(1, 1.25),
                     title = "Figure C1 | Joint time-course model across all 40 animals (~ time + recovery + time:recovery)"),
          "Figure_C1_Time_Course", 13.5, 7)
}

# ---- driver ------------------------------------------------------------------
run_additional_analyses <- function(twas_results) {
  if (!EXTRA_ON) { extra_note("Additional analyses skipped (SEQUENCE_EXTRA=0)."); return(invisible(NULL)) }
  mapping <- if (is.null(twas_results)) NULL else twas_results$mapping
  twas_keys <- if (is.null(mapping)) character() else unique(mapping$gene_key[!is.na(mapping$gene_key)])
  stage <- function(name, expr) {
    t0 <- proc.time()[["elapsed"]]
    ok <- tryCatch({ force(expr); TRUE }, error = function(e) { extra_note(name, " FAILED: ", conditionMessage(e)); FALSE })
    if (ok) extra_note(sprintf("%s done (%.1f min)", name, (proc.time()[["elapsed"]] - t0) / 60))
    ok
  }
  fig <- function(name, expr) tryCatch(force(expr), error = function(e) record_figure_failure(name, e))
  if (stage("APA", run_apa_analysis())) fig("Figure A1 APA", plot_apa_figure(extra_results$apa, twas_keys))
  if (stage("Time course", run_time_course())) fig("Figure C1 time course", plot_time_course_figure(extra_results$time_course, twas_keys))
  if (is.null(mapping)) extra_note("3'aTWAS enrichment skipped: no ortholog mapping") else
    if (stage("3'aTWAS enrichment", run_twas_enrichment(mapping))) fig("Figure T1 3'aTWAS enrichment", plot_twas_enrichment_figure(extra_results$enrichment))
  if (VALIDATION_ON) {
    if (stage("Validation 1 simulation", run_simulation_validation())) fig("Figure V1 simulation", plot_simulation_figure(extra_results$simulation))
    stage("Validation 2 real-data null splits", run_null_split_validation())
    stage("Validation 3 leave one animal out", run_stability_validation())
  } else extra_note("Validation stages skipped (SEQUENCE_VALIDATION=0).")
  writeLines(extra_status, file.path(output_dir, "Additional_Analyses_Status.txt"))
  invisible(extra_results)
}

comparison_inputs <- lapply(seq_len(nrow(comparison_table)), function(i) {
  prepare_comparison_data(
    comparison_name = comparison_table$comparison_name[i],
    group1_prefix = comparison_table$group1_prefix[i],
    group2_prefix = comparison_table$group2_prefix[i],
    WTTS_Seq = WTTS_Seq,
    meta_all = meta_all
  )
})
names(comparison_inputs) <- comparison_table$comparison_name

failed_comparisons <- list()

for (cmp in names(comparison_inputs)) {
  message("\n=====================================================")
  message("Running comparison: ", cmp)
  message("=====================================================")

  input_obj <- comparison_inputs[[cmp]]
  out <- tryCatch(
    run_full_comparison_pipeline(
      comparison_name = input_obj$comparison_name,
      count_matrix = input_obj$count_matrix,
      coldata = input_obj$coldata,
      annot_df = OrigID_Symbol
    ),
    error = function(e) {
      failed_comparisons[[cmp]] <<- data.frame(
        comparison_name = cmp,
        error_message = conditionMessage(e),
        stringsAsFactors = FALSE
      )
      NULL
    }
  )

  if (is.null(out) && is.null(failed_comparisons[[cmp]])) {
    failed_comparisons[[cmp]] <- data.frame(
      comparison_name = cmp,
      error_message = "Comparison did not complete.",
      stringsAsFactors = FALSE
    )
  }
}

if (length(failed_comparisons) > 0L) {
  failed_df <- dplyr::bind_rows(failed_comparisons)
  writeLines(
    apply(failed_df, 1, function(x) paste(x, collapse = " | ")),
    file.path(output_dir, "Failed_Comparisons.txt")
  )
  stop("One or more comparisons failed. See Failed_Comparisons.txt.")
}

overall_summary <- build_overall_manuscript_summary()
if (nrow(overall_summary) > 0L) {
  save_csv(overall_summary, file.path(summary_table_dir, "Table_DE_Method_Counts.csv"))
}

write_methods_note()
save_paper_volcano_panels()
save_paper_support_figures(overall_summary)

# Final analytical stage: 3'aTWAS ortholog overlap with every reported WTTS method.
twas_results <- run_twas_overlap_analysis()

# Additional analyses (validation, APA, 3'aTWAS enrichment, time course); see the section above.
extra_out <- run_additional_analyses(twas_results)

figure_zip <- create_all_figures_zip()
table_zip <- create_all_tables_zip()

cat("\n=====================================================\n")
cat("Pipeline complete.\n")
cat("Build: ", PIPELINE_BUILD, "\n", sep = "")
cat("Repository root:\n", repo_root, "\n", sep = "")
cat("Output directory:\n", output_dir, "\n", sep = "")
cat("3'aTWAS overlap: complete\n")
cat("Figure ZIP:\n", figure_zip, "\n", sep = "")
cat("Table ZIP:\n", table_zip, "\n", sep = "")
cat("=====================================================\n\n")

if (nrow(overall_summary) > 0L) print(overall_summary)

if (length(figure_failures)) {
  fail_df <- do.call(rbind, figure_failures)
  save_csv(fail_df, file.path(output_dir, "Figure_Failures.csv"))
  cat("\n*** ", nrow(fail_df), " FIGURE STEP(S) FAILED - analysis tables are complete, these figures are missing: ***\n", sep = "")
  for (i in seq_len(nrow(fail_df))) cat("  ", fail_df$Step[i], ": ", fail_df$Error[i], "\n", sep = "")
  cat("See Figure_Failures.csv\n")
} else cat("All figures generated.\n")
