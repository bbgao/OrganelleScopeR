# =============================================================================
# File: R/utils_enrichment.R
# Project: OrganelleScopeR
# Version: 1.0.0
# Date: 2026-12-23
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Local gene-set enrichment utilities.
# =============================================================================

prepare_mr_table_for_enrichment <- function(mr_result) {
  gene_col <- guess_column(mr_result, c("Gene.Name", "gene_symbol"))
  if (is.null(gene_col)) stop("MR results need a gene-symbol column for enrichment.", call. = FALSE)
  need <- c("Combined_P", "FDR", "M_score", "R_score", "Hit")
  if (!all(need %in% names(mr_result))) stop("Incomplete MR results.", call. = FALSE)
  out <- data.frame(gene_symbol = trimws(as.character(mr_result[[gene_col]])),
    pvalue = mr_result$Combined_P, fdr = mr_result$FDR,
    significant_hit = mr_result$Hit %in% TRUE,
    rank_score = mr_result$M_score * pmax(mr_result$R_score, 0))
  # Ambiguous multi-gene groups are omitted rather than counted as a fictitious gene.
  keep <- !is.na(out$gene_symbol) & nzchar(out$gene_symbol) &
    !grepl("[;,|[:space:]]", out$gene_symbol) & is.finite(out$pvalue) & is.finite(out$rank_score)
  out[keep, , drop = FALSE]
}

make_ranked_gene_list <- function(mr_df) {
  x <- mr_df$rank_score
  names(x) <- mr_df$gene_symbol
  x <- x[!is.na(x)]
  x <- x[!is.na(names(x)) & names(x) != ""]
  x <- tapply(x, names(x), function(v) v[which.max(abs(v))])
  x <- stats::setNames(as.numeric(x), names(x))
  sort(x, decreasing = TRUE)
}

get_ora_genes <- function(mr_df, use_hit = TRUE, p_cutoff = 0.10, fdr_cutoff = NULL) {
  if (isTRUE(use_hit)) {
    genes <- mr_df$gene_symbol[mr_df$significant_hit %in% TRUE]
  } else if (!is.null(fdr_cutoff)) {
    genes <- mr_df$gene_symbol[!is.na(mr_df$fdr) & mr_df$fdr < fdr_cutoff]
  } else {
    genes <- mr_df$gene_symbol[!is.na(mr_df$pvalue) & mr_df$pvalue < p_cutoff]
  }
  unique(genes[!is.na(genes) & genes != ""])
}

get_gene_universe <- function(mr_df) {
  unique(mr_df$gene_symbol[!is.na(mr_df$gene_symbol) & mr_df$gene_symbol != ""])
}

standardize_term2gene <- function(term2gene) {
  term2gene <- as.data.frame(term2gene, stringsAsFactors = FALSE)
  if (all(c("term", "gene") %in% colnames(term2gene))) {
    out <- data.frame(term = term2gene$term, gene = term2gene$gene, stringsAsFactors = FALSE)
  } else if (all(c("gs_name", "gene_symbol") %in% colnames(term2gene))) {
    out <- data.frame(term = term2gene$gs_name, gene = term2gene$gene_symbol, stringsAsFactors = FALSE)
  } else if (all(c("gs_name", "db_gene_symbol") %in% colnames(term2gene))) {
    out <- data.frame(term = term2gene$gs_name, gene = term2gene$db_gene_symbol, stringsAsFactors = FALSE)
  } else if (all(c("gs_name", "SYMBOL") %in% colnames(term2gene))) {
    out <- data.frame(term = term2gene$gs_name, gene = term2gene$SYMBOL, stringsAsFactors = FALSE)
  } else {
    stop("TERM2GENE must contain term/gene, gs_name/gene_symbol, gs_name/db_gene_symbol, or gs_name/SYMBOL.", call. = FALSE)
  }
  out <- out[!is.na(out$term) & out$term != "" & !is.na(out$gene) & out$gene != "", ]
  unique(out)
}

load_term2gene_file <- function(path, filename = path) {
  ext <- tolower(tools::file_ext(filename))
  x <- switch(ext, rds = readRDS(path), csv = utils::read.csv(path, check.names = FALSE),
    tsv = utils::read.delim(path, check.names = FALSE), txt = utils::read.delim(path, check.names = FALSE),
    stop("TERM2GENE file must be RDS, CSV, TSV or TXT.", call. = FALSE))
  standardize_term2gene(x)
}

run_gsea_term2gene <- function(ranked_gene_list, term2gene,
                               min_gs_size = 10, max_gs_size = 500, p_cutoff = 1, seed = 1701) {
  check_packages("fgsea", stop_on_missing = TRUE)
  withr::local_seed(seed)
  t2g <- standardize_term2gene(term2gene)
  if (length(ranked_gene_list) < min_gs_size || !any(ranked_gene_list > 0))
    stop("Insufficient positive movement scores for enrichment.", call. = FALSE)
  res <- fgsea::fgseaMultilevel(pathways = split(t2g$gene, t2g$term), stats = ranked_gene_list,
    minSize = min_gs_size, maxSize = max_gs_size, scoreType = "pos", nproc = 1)
  res <- as.data.frame(res)
  if (!nrow(res)) return(data.frame())
  res$ID <- res$pathway; res$Description <- res$pathway
  res$pvalue <- res$pval; res$p.adjust <- res$padj
  res$Count <- lengths(res$leadingEdge)
  res$geneID <- vapply(res$leadingEdge, paste, collapse = "/", character(1))
  res$leadingEdge <- NULL
  res[is.finite(res$p.adjust) & res$p.adjust <= p_cutoff, , drop = FALSE]
}

run_ora_term2gene <- function(sig_genes, universe_genes, term2gene,
                              min_gs_size = 10, max_gs_size = 500, p_cutoff = 1, q_cutoff = 1) {
  t2g <- standardize_term2gene(term2gene)
  # Keep the complete eligible measured universe, including genes absent from this collection.
  universe <- unique(as.character(universe_genes))
  universe <- universe[!is.na(universe) & nzchar(universe)]
  hits <- intersect(unique(sig_genes), universe)
  if (!length(hits) || !length(universe)) return(data.frame())
  sets <- lapply(split(t2g$gene, t2g$term), intersect, y = universe)
  sets <- sets[lengths(sets) >= min_gs_size & lengths(sets) <= max_gs_size]
  if (!length(sets)) return(data.frame())
  K <- lengths(sets); overlap <- lapply(sets, intersect, y = hits); k <- lengths(overlap)
  N <- length(universe); n <- length(hits)
  p <- stats::phyper(k - 1, K, N - K, n, lower.tail = FALSE)
  out <- data.frame(ID = names(sets), Description = names(sets),
    GeneRatio = paste0(k, "/", n), BgRatio = paste0(K, "/", N),
    pvalue = p, p.adjust = stats::p.adjust(p, "BH"), Count = k,
    geneID = vapply(overlap, paste, collapse = "/", character(1)), row.names = NULL)
  out <- out[order(out$p.adjust, -out$Count), , drop = FALSE]
  out[out$p.adjust <= p_cutoff, , drop = FALSE]
}

run_local_enrichment <- function(mr_result, term2gene, method = c("ORA", "GSEA"),
                                 use_hit_for_ora = TRUE, min_gs_size = 10, max_gs_size = 500,
                                 gsea_p_cutoff = 1, ora_p_cutoff = 1, ora_q_cutoff = 1) {
  method <- match.arg(method)
  if (min_gs_size < 1 || max_gs_size < min_gs_size) stop("Invalid gene-set sizes.", call. = FALSE)
  mr <- prepare_mr_table_for_enrichment(mr_result)
  ranked <- make_ranked_gene_list(mr)
  hits <- get_ora_genes(mr, use_hit = use_hit_for_ora)
  universe <- get_gene_universe(mr)
  res <- if (method == "GSEA") run_gsea_term2gene(ranked, term2gene, min_gs_size, max_gs_size, gsea_p_cutoff) else
    run_ora_term2gene(hits, universe, term2gene, min_gs_size, max_gs_size, ora_p_cutoff)
  list(result = res, result_df = res, ranked_gene_list = ranked, ora_genes = hits,
    universe = universe, term2gene = standardize_term2gene(term2gene), settings = list(method = method, min_gs_size = min_gs_size,
    max_gs_size = max_gs_size, ranking = "M_score * max(R_score, 0); positive-tail movement enrichment",
    tested_genes = length(universe), hit_genes = length(hits), seed = 1701))
}

plot_enrichment_dotplot <- function(enrichment_result, show_category = 20) {
  d <- as.data.frame(enrichment_result)
  if (!nrow(d)) stop("No terms pass the current adjusted P cutoff.", call. = FALSE)
  d <- head(d[order(d$p.adjust, -d$Count), , drop = FALSE], show_category)
  d$Description <- factor(d$Description, levels = rev(unique(d$Description)))
  ggplot2::ggplot(d, ggplot2::aes(x = -log10(pmax(.data$p.adjust, .Machine$double.xmin)),
      y = .data$Description, size = .data$Count, color = .data$p.adjust)) +
    ggplot2::geom_point() + ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(x = "-log10 adjusted P", y = NULL, size = "Genes", color = "Adjusted P")
}

