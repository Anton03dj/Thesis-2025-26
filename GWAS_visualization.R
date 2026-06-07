#!/usr/bin/env Rscript
# =============================================================================
# GWAS Visualization for GEMMA .assoc.txt output
# Compatible with LMM output (lm, lmm) and BSLMM output
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(scales)
  library(ggrepel)   # optional: for SNP labels
})

# =============================================================================
# CONFIGURATION — edit these as needed
# =============================================================================

INPUT_FILE      <- "baseline_pheno.assoc.txt"
PHENOTYPE_LABEL <- "baseline"          # used in plot titles / filenames
OUTPUT_DIR      <- "gwas_plots"              # directory to save figures
OUT_SNPs        <- "GWAS_SNPs"
PVAL_COL        <- "p_lrt"                   # p-value column: p_lrt | p_wald | p_score
BONFERRONI      <- TRUE                      # if TRUE, compute threshold as 0.05 / n_snps
BONFERRONI_ALPHA <- 0.05                     # alpha for Bonferroni correction
SIGNIF_THRESH   <- NULL                      # fallback if BONFERRONI = FALSE (e.g. 5e-8)
SUGGESTIVE      <- 1e-5                      # suggestive significance line
SAVE_PLOTS      <- TRUE                      # set FALSE to only display
PLOT_FORMAT     <- "png"                     # "png" | "pdf" | "svg"
PLOT_WIDTH      <- 14                        # inches
PLOT_HEIGHT     <- 5                         # inches (Manhattan), 5 (QQ/beta)
TOP_N_LABEL     <- 10                        # label top N SNPs on Manhattan
# =============================================================================
# HELPER: save or print a ggplot
# =============================================================================

save_plot <- function(p, name, w = PLOT_WIDTH, h = PLOT_HEIGHT) {
  if (!SAVE_PLOTS) { print(p); return(invisible(NULL)) }
  dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
  fname <- file.path(OUTPUT_DIR,
                     paste0(PHENOTYPE_LABEL, "_", name, ".", PLOT_FORMAT))
  ggsave(fname, plot = p, width = w, height = h, dpi = 150)
  message("Saved: ", fname)
}

# =============================================================================
# 1. READ GEMMA .assoc.txt
# =============================================================================

read_gemma <- function(path, pval_col = PVAL_COL) {
  message("Reading: ", path)
  df <- read.table(path, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, comment.char = "")
  
  # Standardise column names (GEMMA uses lowercase)
  names(df) <- tolower(names(df))
  
  required <- c("chr", "ps", pval_col)
  missing  <- setdiff(required, names(df))
  if (length(missing) > 0)
    stop("Missing expected columns: ", paste(missing, collapse = ", "),
         "\nAvailable columns: ", paste(names(df), collapse = ", "))
  
  # Rename to canonical names used throughout this script
  df <- df %>%
    rename(CHR = chr, BP = ps, P = !!sym(pval_col)) %>%
    filter(!is.na(P), P > 0, P <= 1)
  
  # SNP identifier: use rs column if present, else chr:pos
  if ("rs" %in% names(df)) {
    df <- rename(df, SNP = rs)
  } else {
    df$SNP <- paste0(df$CHR, ":", df$BP)
  }
  
  # Numeric chromosome (handle "chr1" style prefixes)
  df$CHR <- as.integer(gsub("[^0-9]", "", df$CHR))
  df <- filter(df, !is.na(CHR)) %>% arrange(CHR, BP)
  
  message(sprintf("  %d SNPs on %d chromosomes", nrow(df), n_distinct(df$CHR)))
  df
}

gwas <- read_gemma(INPUT_FILE)

gwas <- read_gemma(INPUT_FILE)

# Compute significance threshold
if (BONFERRONI) {
  n_snps <- nrow(gwas)
  SIGNIF_THRESH <- BONFERRONI_ALPHA / n_snps
  message(sprintf("Bonferroni threshold: %.3e (%.2f / %d SNPs)",
                  SIGNIF_THRESH, BONFERRONI_ALPHA, n_snps))
} else {
  if (is.null(SIGNIF_THRESH)) stop("Set SIGNIF_THRESH or enable BONFERRONI.")
  message(sprintf("Using fixed significance threshold: %.3e", SIGNIF_THRESH))
}

# =============================================================================
# 2. MANHATTAN PLOT
# =============================================================================

make_manhattan <- function(df,
                           sig   = SIGNIF_THRESH,
                           sugg  = SUGGESTIVE,
                           top_n = TOP_N_LABEL) {
  
  # Cumulative base-pair positions across chromosomes
  chr_offsets <- df %>%
    group_by(CHR) %>%
    summarise(chr_len = max(BP), .groups = "drop") %>%
    arrange(CHR) %>%
    mutate(bp_add = lag(cumsum(chr_len), default = 0))
  
  df2 <- df %>%
    left_join(chr_offsets, by = "CHR") %>%
    mutate(BP_cum = BP + bp_add,
           LOG10P = -log10(P))
  
  # Chromosome midpoints for x-axis labels
  axis_df <- df2 %>%
    group_by(CHR) %>%
    summarise(centre = mean(range(BP_cum)), .groups = "drop")
  
  # Alternating chromosome colours
  chr_colours <- setNames(
    rep(c("#2C6E9B", "#74B3CE"), length.out = n_distinct(df2$CHR)),
    sort(unique(df2$CHR))
  )
  
  # Top SNPs to label
  top_snps <- df2 %>%
    filter(P < sig) %>%
    arrange(P) %>%
    slice_head(n = top_n)
  
  p <- ggplot(df2, aes(x = BP_cum, y = LOG10P, colour = factor(CHR))) +
    geom_point(size = 0.6, alpha = 0.75, show.legend = FALSE) +
    scale_colour_manual(values = chr_colours) +
    # significance lines
    geom_hline(yintercept = -log10(sig),  linetype = "dashed",
               colour = "#D62828", linewidth = 0.6) +
    geom_hline(yintercept = -log10(sugg), linetype = "dotted",
               colour = "#F4A261", linewidth = 0.5) +
    # highlight significant SNPs
    geom_point(data = filter(df2, P < sig),
               colour = "#D62828", size = 1.5, alpha = 0.9) +
    # optional labels
    {if (nrow(top_snps) > 0)
      ggrepel::geom_text_repel(
        data = top_snps,
        aes(label = SNP),
        colour = "black", size = 2.5, max.overlaps = 20,
        segment.size = 0.3, box.padding = 0.3)
    } +
    scale_x_continuous(
      breaks = axis_df$centre,
      labels = axis_df$CHR,
      expand = expansion(mult = 0.01)
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(
      title    = paste("Manhattan Plot —", PHENOTYPE_LABEL),
      subtitle = sprintf("%s: p < %.2e  |  Suggestive: p < %.2e",
                         ifelse(BONFERRONI, "Bonferroni", "Significance"),
                         sig, sugg),
      x        = "Chromosome",
      y        = expression(-log[10](italic(p)))
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      axis.text.x        = element_text(size = 9),
      plot.title         = element_text(face = "bold"),
      plot.subtitle      = element_text(colour = "grey40", size = 10)
    )
  
  p
}

p_manhattan <- make_manhattan(gwas)
save_plot(plot, "manhattan", w = PLOT_WIDTH, h = PLOT_HEIGHT)

# =============================================================================
# 3. QQ PLOT
# =============================================================================

make_qq <- function(df) {
  n      <- nrow(df)
  pvals  <- sort(df$P)
  expected <- (seq_along(pvals) - 0.5) / n
  
  # Genomic inflation factor λ
  lambda <- median(qchisq(1 - pvals, df = 1)) /
    qchisq(0.5, df = 1)
  
  qq_df <- data.frame(
    expected = -log10(expected),
    observed = -log10(pvals)
  )
  
  # Confidence band (Simes method)
  conf_df <- data.frame(
    expected = -log10(expected),
    lower    = -log10(qbeta(0.975, seq_along(pvals), n - seq_along(pvals) + 1)),
    upper    = -log10(qbeta(0.025, seq_along(pvals), n - seq_along(pvals) + 1))
  )
  
  p <- ggplot(qq_df, aes(x = expected, y = observed)) +
    geom_ribbon(data = conf_df,
                aes(x = expected, ymin = lower, ymax = upper),
                inherit.aes = FALSE,
                fill = "#AED6F1", alpha = 0.4) +
    geom_abline(slope = 1, intercept = 0,
                colour = "#D62828", linetype = "dashed", linewidth = 0.7) +
    geom_point(size = 0.8, alpha = 0.6, colour = "#2C6E9B") +
    annotate("text", x = 0, y = max(qq_df$observed) * 0.95,
             label = sprintf("\u03bb = %.3f", lambda),
             hjust = 0, size = 4, colour = "grey30") +
    labs(
      title    = paste("QQ Plot —", PHENOTYPE_LABEL),
      subtitle = "Shading: 95% confidence band",
      x        = expression("Expected " ~ -log[10](italic(p))),
      y        = expression("Observed " ~ -log[10](italic(p)))
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(face = "bold"),
      plot.subtitle = element_text(colour = "grey40", size = 10)
    )
  
  list(plot = p, lambda = lambda)
}

qq_result <- make_qq(gwas)
message(sprintf("Genomic inflation factor \u03bb = %.4f", qq_result$lambda))
save_plot(qq_result$plot, "qq", w = 6, h = 6)

# =============================================================================
# 4. EFFECT SIZE (BETA) DISTRIBUTION
# =============================================================================

make_beta_plot <- function(df, sig = SIGNIF_THRESH) {
  if (!"beta" %in% names(df)) {
    message("No 'beta' column found — skipping effect size plot.")
    return(invisible(NULL))
  }
  
  df2 <- df %>%
    mutate(sig_group = case_when(
      P < sig         ~ paste0("p < ", formatC(sig, format = "e", digits = 0)),
      P < SUGGESTIVE  ~ paste0("p < ", formatC(SUGGESTIVE, format = "e", digits = 0)),
      TRUE            ~ "NS"
    ))
  
  colours <- c(
    "NS"     = "grey70",
    setNames(c("#F4A261", "#D62828"),
             c(paste0("p < ", formatC(SUGGESTIVE,  format = "e", digits = 0)),
               paste0("p < ", formatC(sig, format = "e", digits = 0))))
  )
  
  p <- ggplot(df2, aes(x = beta, fill = sig_group, colour = sig_group)) +
    geom_histogram(bins = 80, alpha = 0.6, position = "identity",
                   linewidth = 0.2) +
    scale_fill_manual(values   = colours, name = "Significance") +
    scale_colour_manual(values = colours, guide = "none") +
    geom_vline(xintercept = 0, linetype = "dashed",
               colour = "black", linewidth = 0.5) +
    labs(
      title    = paste("Effect Size Distribution —", PHENOTYPE_LABEL),
      subtitle = "Colours indicate significance thresholds",
      x        = expression(beta ~ "(effect size)"),
      y        = "Count"
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "top",
      plot.title      = element_text(face = "bold"),
      plot.subtitle   = element_text(colour = "grey40", size = 10)
    )
  
  p
}

p_beta <- make_beta_plot(gwas)
if (!is.null(p_beta)) save_plot(p_beta, "beta_distribution", w = 8, h = 5)

# =============================================================================
# 5. SUMMARY TABLE OF SIGNIFICANT SNPs
# =============================================================================

# create directory if it doesn't exist
if (!dir.exists(OUT_SNPs)) {
  dir.create(OUT_SNPs, recursive = TRUE)
}


sig_snps <- gwas %>%
  filter(P < SIGNIF_THRESH) %>%
  arrange(P) %>%
  dplyr::select(SNP, CHR, BP, P, any_of(c("beta", "se", "af", "logl_h1")))
if (nrow(sig_snps) > 0) {
  message(sprintf("\n%d genome-wide significant SNPs (p < %.0e):",
                  nrow(sig_snps), SIGNIF_THRESH))
  print(sig_snps, row.names = FALSE)
  
  if (SAVE_PLOTS) {
    out_csv <- file.path(OUT_SNPs,
                         paste0(PHENOTYPE_LABEL, "_significant_snps.csv"))
    write.csv(sig_snps, out_csv, row.names = FALSE)
    message("Saved significant SNPs to: ", out_csv)
  }
} else {
  message("\nNo SNPs reached genome-wide significance (p < ", SIGNIF_THRESH, ").")
  suggestive_n <- sum(gwas$P < SUGGESTIVE)
  message(sprintf("%d suggestive SNPs (p < %.0e)", suggestive_n, SUGGESTIVE))
}

message("\nDone.")




# Suggestive SNPs
suggestive_snps <- gwas %>%
  filter(P < SUGGESTIVE & P >= SIGNIF_THRESH) %>%  # avoids overlap
  arrange(P) %>%
  dplyr::select(SNP, CHR, BP, P, any_of(c("beta", "se", "af", "logl_h1")))
OUT_SNPs <- "GWAS_SNPs"


if (SAVE_PLOTS) {
  if (nrow(suggestive_snps) > 0) {
    out_csv_sugg <- file.path(OUT_SNPs,
                              paste0(PHENOTYPE_LABEL, "_suggestive_snps.csv"))
    write.csv(suggestive_snps, out_csv_sugg, row.names = FALSE)
    message("Saved suggestive SNPs to: ", out_csv_sugg)
  } else {
    message("No suggestive SNPs to save.")
  }
}

