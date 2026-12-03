#!/usr/env/R

#=======================================================================================================================
# Title: get_iCF_gCF_association_test_rvexcaliber.R
#=======================================================================================================================
#    This file is part of RV-EXCALIBER.
#
#    RV-EXCALIBER is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    RV-EXCALIBER is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#
#    You should have received a copy of the GNU General Public License
#    along with RV-EXCALIBER.  If not, see <https://www.gnu.org/licenses/>.

# Authors: Ricky Lali, Michael Chong, Arghavan Omidi, Pedrum Mohammadi-Shemirani, Ann Le, Edward Cui, and Guillaum Pare
#=======================================================================================================================

# Combined iCF / gCF association test (replaces get_iCF_ and get_gCF_association_test_rvexcaliber.R)
#
# Inputs: the 22 per-chromosome chunk directories (*_variant_gene_matrix_<tag>) in outdir, each holding
# internal (<chunk>.sscore) and gnomAD (<chunk>_gnomAD.sscore) burden matrices: #IID + one <GENE>_SUM column per gene.
# All chunks are combined genome-wide (samples x genes) before any adjustment.
#
# adjust_type = "iCFadjust" (controls; ranking_file = NA):
#   iCF-adjusted gnomAD matrix + summary associations (no allele filter, no plots).
#   The summary association file is the ranking file for the cases.
# adjust_type = "fulladjust" (cases; ranking_file = control iCFadjust summary association file):
#   iCF step as for the controls, then the gCF (as in the original get_gCF_association_test_rvexcaliber.R).
#   Genes in both the ranking file and the case iCF results are binned by quintiles of control
#   iCF-adjusted gnomAD count, then deciles of control P-value (50 bins); the controls only define the
#   bins. gCF per bin = sum(case obs count) / sum(case iCF-adjusted gnomAD count) over the bin's genes.
#   Each case gene gets its bin's gCF (genes not in the ranking file get gCF = 1), applied to the
#   case iCF-adjusted gnomAD matrix. Allele filter, genomic inflation, QQ and mountain plots are
#   generated for the iCF+gCF results only.
# tau2 calibration (fulladjust with a pathogenicity FUNC_SCORE only, i.e. syn_file is not NA):
#   tau2 (between-gene variance of the case/expected log ratio beyond Poisson noise) and mu (remaining
#   average bias) are estimated from the case SYN_0 summary association file (syn_file) with a Poisson
#   random-intercept model (lme4): O_g ~ Poisson(E_g * exp(u_g)), u_g ~ N(mu, tau2).
#   Each gene's statistic then becomes Z_tau = (O - E) / sqrt(V_base + E^2 * tau2), with
#   V_base = n * sd(delta)^2, so Z_base = (O - E) / sqrt(V_base) is the original statistic.
#   The iCF+gCF (base) outputs are unchanged; the tau2 outputs (tau2 estimate, summary associations,
#   genomic inflation and QQ plot) are written separately with "iCFgCFtau2adjust" in the file name.
#   tau2 summary association columns: Gene, obs_count, gnomAD_count_iCFgCFadjust,
#   OR = O / E, log_beta = log(OR), log_beta_se_base = sqrt(1 / O), log_beta_se_tau = sqrt(1 / O + tau2), p_base, p_tau.

# Load packages
if (!"ggplot2" %in% installed.packages()) {
  stop("Please ensure the 'ggplot2' R package is installed")
} else if (!"dplyr" %in% installed.packages()) {
  stop("Please ensure the 'dplyr' R package is installed")
} else if (!"data.table" %in% installed.packages()) {
  stop("Please ensure the 'data.table' R package is installed")
}
suppressMessages(library(ggplot2))
suppressMessages(library(dplyr))
suppressMessages(library(data.table))

# Main arguments
args <-
  commandArgs(TRUE)
if (length(args) != 6) {
  stop(
    "Invalid number of arguments. Expected 6:\n",
    "outdir internal_dataset tag adjust_type ranking_file syn_file\n",
    "adjust_type is one of < iCFadjust, fulladjust >; ranking_file is NA for iCFadjust; ",
    "syn_file is NA for iCFadjust and for the SYN_0 run"
  )
}
outdir <-
  args[1]
internal_dataset <-
  args[2]
tag <-
  args[3]
adjust_type <-
  args[4]
ranking_file <-
  args[5]
# Case summary association file from the synonymous (SYN_0) run: technical (non-pathogenic) error
syn_file <-
  args[6]
if (!adjust_type %in% c("iCFadjust", "fulladjust")) {
  stop("adjust_type must be one of < iCFadjust, fulladjust >. Got: ", adjust_type)
}
if (adjust_type == "fulladjust" && (toupper(ranking_file) == "NA" || !file.exists(ranking_file))) {
  stop(
    "adjust_type = fulladjust requires the control (ranking) iCFadjust summary association file. ",
    "Not found: ", ranking_file
  )
}
if (toupper(syn_file) != "NA" && !file.exists(syn_file)) {
  stop("Synonymous (SYN_0) summary association file not found: ", syn_file)
}
# tau2 calibration only runs for the cases with a pathogenicity FUNC_SCORE (fulladjust + syn_file)
run_tau2 <-
  adjust_type == "fulladjust" && toupper(syn_file) != "NA"
if (run_tau2) {
  if (!"lme4" %in% installed.packages()) {
    stop("Please ensure the 'lme4' R package is installed")
  }
  suppressMessages(library(lme4))
}
assoc_mod <-
  "rvexcaliber_base"
filter_names <- function(adj) {
  paste0(tag, "_", adj, "_", assoc_mod)
}

# Define functions
read_sscore <- function(f) {
  # plink2 .sscore (#IID + <GENE>_SUM columns) -> samples x genes matrix
  df <-
    fread(file = f, header = TRUE, sep = "\t", check.names = FALSE, data.table = FALSE)
  mat <-
    as.matrix(df[, -1, drop = FALSE])
  rownames(mat) <-
    as.character(df[, 1])
  colnames(mat) <-
    sub("_SUM$", "", colnames(mat))
  mat
}

read_chunk_dir <- function(d) {
  # Internal and matching gnomAD chunk matrices in one chunk directory, combined across chunks
  internal_files <-
    list.files(d, pattern = "_chunk_[0-9]+\\.sscore$", full.names = TRUE)
  if (length(internal_files) == 0) {
    stop("No internal chunk .sscore files found in ", d)
  }
  gnomAD_files <-
    sub("\\.sscore$", "_gnomAD.sscore", internal_files)
  if (!all(file.exists(gnomAD_files))) {
    stop("Missing gnomAD .sscore file(s): ", paste(gnomAD_files[!file.exists(gnomAD_files)], collapse = ", "))
  }
  internal <-
    do.call("cbind", lapply(internal_files, read_sscore))
  gnomAD <-
    do.call("cbind", lapply(gnomAD_files, read_sscore))
  if (!identical(dimnames(internal), dimnames(gnomAD))) {
    stop("Internal and gnomAD chunk matrices do not have the same samples and genes in ", d)
  }
  list(internal = internal, gnomAD = gnomAD)
}

write_matrix <- function(mat, file) {
  # samples x genes matrix -> #IID + gene columns (gzip-compressed when file ends in .gz)
  fwrite(
    data.frame("#IID" = rownames(mat), mat, check.names = FALSE),
    file = file, sep = "\t", quote = FALSE
  )
}

matrix_to_df <- function(input_matrix, colID) {
  gene_count_df <-
    data.frame(Gene = colnames(input_matrix), count = colSums(input_matrix), stringsAsFactors = FALSE)
  colnames(gene_count_df)[2] <-
    colID
  rownames(gene_count_df) <-
    c()
  gene_count_df
}

rvexcaliber_base_stats <- function(p_mat, obs_mat) {
  # Per gene (column): one-sided z-test on the per-individual delta count (obs - expected).
  # Z = mean(delta) / (sd(delta) / sqrt(n)) per column, computed for all genes at once.
  # On the count scale this is Z = (O - E) / sqrt(V_base), with V_base = n * sd(delta)^2
  delta <-
    obs_mat - p_mat
  delta_count_mean <-
    colMeans(delta)
  delta_count_sd <-
    sqrt(colSums(sweep(delta, 2, delta_count_mean)^2) / (nrow(delta) - 1))
  z_score <-
    delta_count_mean / (delta_count_sd / (sqrt(nrow(delta))))
  data.frame(
    Gene = colnames(p_mat),
    Z_base = z_score,
    V_base = nrow(delta) * delta_count_sd^2,
    p_base = 1 - pnorm(z_score),
    stringsAsFactors = FALSE
  )
}

rvexcaliber_base <- function(p_mat, obs_mat) {
  rvexcaliber_base_stats(p_mat, obs_mat)$p_base
}

estimate_tau2 <- function(syn) {
  # Poisson random-intercept model on the synonymous genes: O ~ Poisson(E * exp(u)), u ~ N(mu, tau2).
  # One row per gene, so (1 | Gene) is the gene-level calibration error u
  syn <-
    subset(syn, E > 0)
  fit <-
    glmer(O ~ 1 + offset(log(E)) + (1 | Gene), data = syn, family = poisson, nAGQ = 20)
  tau2 <-
    as.numeric(VarCorr(fit)$Gene)
  mu <-
    fixef(fit)[[1]]
  # Approximate SEs from the numerical Hessian of the deviance in (theta = tau, beta = mu);
  # covariance = 2 * inverse Hessian, then SE(tau2) = 2 * tau * SE(tau) (delta method)
  se <-
    c(tau2 = NA_real_, mu = summary(fit)$coefficients[1, 2])
  if (tau2 > 1e-8) {
    se <-
      tryCatch(
        {
          devf <-
            update(fit, devFunOnly = TRUE)
          par <-
            c(getME(fit, "theta"), fixef(fit))
          h <-
            1e-4 * pmax(abs(par), 1)
          H <-
            matrix(0, 2, 2)
          for (i in 1:2) {
            for (j in 1:2) {
              ei <- replace(numeric(2), i, h[i])
              ej <- replace(numeric(2), j, h[j])
              H[i, j] <-
                (devf(par + ei + ej) - devf(par + ei - ej) - devf(par - ei + ej) + devf(par - ei - ej)) /
                (4 * h[i] * h[j])
            }
          }
          V <-
            2 * solve(H)
          c(tau2 = 2 * par[[1]] * sqrt(V[1, 1]), mu = sqrt(V[2, 2]))
        },
        error = function(e) se
      )
  }
  data.frame(
    n_genes = nrow(syn),
    tau2 = tau2,
    tau2_se = se[["tau2"]],
    tau = sqrt(tau2),
    mu = mu,
    mu_se = se[["mu"]],
    singular = isSingular(fit),
    stringsAsFactors = FALSE
  )
}

inflation_factors <- function(p) {
  # Genomic inflation at the median and the 95th percentile of the gene-based P-values:
  # observed 1-df chi-square quantile / expected chi-square quantile under the null
  p <-
    p[!is.na(p)]
  chisq <-
    qchisq(p, df = 1, lower.tail = FALSE)
  c(
    median = median(chisq) / qchisq(0.5, df = 1),
    p95 = as.numeric(quantile(chisq, 0.95)) / qchisq(0.95, df = 1)
  )
}

get_SummaryAssociations <- function(obs_mat, p_mat, adj) {
  # Gene-based observed counts, expected (gnomAD) counts, and P-values, ordered by P-value
  gene_P <-
    data.frame(Gene = colnames(p_mat), P = rvexcaliber_base(p_mat, obs_mat), stringsAsFactors = FALSE)
  names(gene_P)[2] <-
    paste0("P_rvexcaliber_base_", adj)
  rvexcaliber_fin_df <-
    merge(
      merge(matrix_to_df(obs_mat, "obs_count"), matrix_to_df(p_mat, paste0("gnomAD_count_", adj)), by = "Gene"),
      gene_P,
      by = "Gene"
    )
  rvexcaliber_fin_df[order(rvexcaliber_fin_df[, 4]), ]
}

gco_prop <- function(df) {
  original_gco <-
    nrow(df)
  testing_pdiff <-
    0.55
  new_gco <-
    original_gco * ((1 - (testing_pdiff / 2))) / (1 + (testing_pdiff / 2))
  # Calculate 99% CI of new_gco proportion using binomial exact test
  z <-
    qnorm(0.995)
  gene_prop <-
    new_gco / original_gco
  lb_prop <-
    gene_prop - (z * sqrt(gene_prop * (1 - gene_prop) / original_gco))
  ub_prop <-
    gene_prop + (z * sqrt(gene_prop * (1 - gene_prop) / original_gco))
  lb_gco <-
    lb_prop * original_gco
  ub_gco <-
    ub_prop * original_gco
  c(new_gco, lb_gco, ub_gco)
}

find_allele_filt <- function(df, lb_prop, ub_prop) {
  fin <-
    0
  allele_filt <-
    0
  # allele_filt <= 10 guards against an endless loop when no filter lands inside the CI
  while ((fin < lb_prop || fin > ub_prop) && allele_filt <= 10) {
    df_filt <-
      df[df[, 3] >= allele_filt, ]
    fin <-
      nrow(df_filt)
    allele_filt <-
      allele_filt + 0.01
  }
  if (allele_filt > 10) {
    allele_filt <-
      10
  }
  allele_filt
}

QQplot <- function(Pvals, cqq, cci, titleC, out_file) {
  observed <-
    -log10(sort(Pvals, decreasing = FALSE))
  expected <-
    -log10(seq_along(observed) / length(observed))
  conf95 <-
    qbeta(0.95, seq_along(expected), length(expected) - seq_along(expected) + 1)
  conf05 <-
    qbeta(0.05, seq_along(expected), length(expected) - seq_along(expected) + 1)
  dfqq <-
    data.frame(observed = observed, expected = expected, conf05 = conf05, conf95 = conf95)
  id_max <-
    max(-log10(conf05), observed)
  ggplot(dfqq, aes(x = expected, y = observed)) +
    geom_point(shape = 16, size = 1.2, colour = cqq) +
    geom_line(aes(x = expected, y = expected), colour = cci) +
    geom_ribbon(aes(ymax = -log10(conf05), ymin = -log10(conf95)), fill = cci, alpha = 0.2) +
    ggtitle(titleC) +
    scale_x_continuous(limits = c(0, max(expected))) +
    scale_y_continuous(limits = c(0, id_max)) +
    ylab(expression(Observed ~ ~ -log[10](italic(p)))) +
    xlab(expression(Theoretical ~ ~ -log[10](italic(p)))) +
    theme_light() +
    theme(
      plot.title = element_text(size = 9, hjust = 0),
      axis.title.y = element_text(size = 20),
      axis.title.x = element_text(size = 20),
      axis.text.y = element_text(size = 18, colour = "black"),
      axis.text.x = element_text(size = 18, colour = "black"),
      panel.background = element_rect(colour = "black", linewidth = 1),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  ggsave(out_file)
}

Mountainplot <- function(df, titleC) {
  ggplot(df, aes(x = .data$Gene_index, y = .data$cumulative_distribution, colour = .data$Model)) +
    geom_point(size = 0.2, colour = "grey50") +
    geom_smooth(method = "loess", se = FALSE, lwd = 1.5) +
    ggtitle(titleC) +
    xlab("Gene Index") +
    ylab("Cumulative sum\nof delta allele count") +
    theme_light() +
    theme(
      plot.title = element_text(size = 9, hjust = 0),
      axis.title.y = element_text(size = 20),
      axis.title.x = element_text(size = 20),
      axis.text.y = element_text(size = 18, colour = "black"),
      axis.text.x = element_text(size = 18, colour = "black"),
      legend.title = element_text(size = 14, colour = "black"),
      legend.text = element_text(size = 14, colour = "black"),
      panel.background = element_rect(colour = "black", linewidth = 1),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  ggsave(paste0("rvexcaliber_", internal_dataset, "_MountainPlot_", filter_names("iCFgCFadjust"), ".png"))
}
# End of functions

# Load in the internal and gnomAD rare variant burden matrices (all chunks, all chromosomes)
setwd(outdir)
# One chunk directory per autosome: chr<N>_<internal_dataset>_variant_gene_matrix_<tag>
# (matched by dataset name and tag, so cases and controls can share an outdir)
chunk_dirs <-
  file.path(outdir, paste0("chr", 1:22, "_", internal_dataset, "_variant_gene_matrix_", tag))
if (!all(dir.exists(chunk_dirs))) {
  stop(
    "Expected 22 chunk directories (one per autosome) named chr<N>_", internal_dataset, "_variant_gene_matrix_", tag,
    " in ", outdir, ". Missing:\n", paste(basename(chunk_dirs)[!dir.exists(chunk_dirs)], collapse = "\n")
  )
}
chunks <-
  lapply(chunk_dirs, read_chunk_dir)

# Align samples across chromosomes to the sample order of the first directory
samples <-
  rownames(chunks[[1]]$internal)
chunks <-
  lapply(
    chunks,
    function(x) {
      if (!setequal(rownames(x$internal), samples)) {
        stop("Samples differ between chunk directories; all chromosomes must contain the same samples")
      }
      list(internal = x$internal[samples, , drop = FALSE], gnomAD = x$gnomAD[samples, , drop = FALSE])
    }
  )
obs_RVBurdenMatrix <-
  do.call("cbind", lapply(chunks, function(x) x$internal))
gnomAD_RVBurdenMatrix <-
  do.call("cbind", lapply(chunks, function(x) x$gnomAD))
rm(chunks)
# A gene name seen on more than one chromosome is kept once (first occurrence)
dup_genes <-
  duplicated(colnames(obs_RVBurdenMatrix))
if (any(dup_genes)) {
  message(sum(dup_genes), " duplicated gene column(s) across chunks removed (first occurrence kept)")
  obs_RVBurdenMatrix <-
    obs_RVBurdenMatrix[, !dup_genes, drop = FALSE]
  gnomAD_RVBurdenMatrix <-
    gnomAD_RVBurdenMatrix[, !dup_genes, drop = FALSE]
}
message(
  "Combined burden matrices: ", nrow(obs_RVBurdenMatrix), " samples x ", ncol(obs_RVBurdenMatrix),
  " genes from ", length(chunk_dirs), " chunk directories"
)

# Prune out genes that are under-powerered to inform the iCF (i.e. genes with observed or expected counts <1)
keep_genes <-
  intersect(
    colnames(obs_RVBurdenMatrix)[colSums(obs_RVBurdenMatrix) >= 1],
    colnames(gnomAD_RVBurdenMatrix)[colSums(gnomAD_RVBurdenMatrix) >= 1]
  )
obs_RVBurdenMatrix_pruned <-
  obs_RVBurdenMatrix[, keep_genes, drop = FALSE]
gnomAD_RVBurdenMatrix_pruned <-
  gnomAD_RVBurdenMatrix[, keep_genes, drop = FALSE]
rm(obs_RVBurdenMatrix, gnomAD_RVBurdenMatrix)
message("Genes retained after pruning (observed and expected counts >= 1): ", length(keep_genes))

# Calculate per-individual iCF and apply it to the expected count matrix
# (multiplying a samples x genes matrix by a per-sample vector scales each row by that sample's iCF)
iCF <-
  rowSums(obs_RVBurdenMatrix_pruned) / rowSums(gnomAD_RVBurdenMatrix_pruned)
gnomAD_RVBurdenMatrix_pruned_iCFadjust <-
  gnomAD_RVBurdenMatrix_pruned * iCF

# Write iCF-adjusted gnomAD matrix and iCF summary associations
write_matrix(
  gnomAD_RVBurdenMatrix_pruned_iCFadjust,
  paste0("rvexcaliber_", internal_dataset, "_gnomAD_RVBurdenMatrix_pruned_", filter_names("iCFadjust"), ".txt.gz")
)
SummaryAssociations_iCFadjust <-
  get_SummaryAssociations(obs_RVBurdenMatrix_pruned, gnomAD_RVBurdenMatrix_pruned_iCFadjust, "iCFadjust")
write.table(
  SummaryAssociations_iCFadjust,
  paste0("rvexcaliber_", internal_dataset, "_SummaryAssociations_", filter_names("iCFadjust"), ".txt"),
  quote = FALSE,
  row.names = FALSE,
  sep = "\t"
)
if (adjust_type == "iCFadjust") {
  message("iCFadjust complete")
  quit(save = "no")
}

# fulladjust: bin genes by the controls (ranking file), calculate the gCF per bin in the cases, and apply it
ranking_SummaryAssociations_df <-
  read.delim(file = ranking_file, header = TRUE, sep = "\t")
colnames(ranking_SummaryAssociations_df) <-
  c("Gene", "rank_obs_count", "rank_gnomAD_count_iCFadjust", "rank_P_rvexcaliber_base_iCFadjust")

# Merge the control (ranking) and case (testing) iCF summary associations; only genes in both are binned
testing_SummaryAssociations_df <-
  SummaryAssociations_iCFadjust[, 1:3]
colnames(testing_SummaryAssociations_df) <-
  c("Gene", "test_obs_count", "test_gnomAD_count_iCFadjust")
rank_test_df <-
  merge(ranking_SummaryAssociations_df, testing_SummaryAssociations_df, by = "Gene")

# Assign bin structure according to control expected allele count (quintiles) and then control P-value (deciles)
rank_test_df$rank_gnomAD_count_iCFadjust_quantile <-
  ntile(rank_test_df$rank_gnomAD_count_iCFadjust, 5)
rank_test_df <-
  do.call(
    "rbind",
    lapply(
      split(rank_test_df, rank_test_df$rank_gnomAD_count_iCFadjust_quantile),
      function(x) {
        x$rank_P_rvexcaliber_base_iCFadjust_quantile <-
          ntile(x$rank_P_rvexcaliber_base_iCFadjust, 10)
        x
      }
    )
  )
rownames(rank_test_df) <-
  c()
rank_test_df$gCF_index <-
  paste0(
    rank_test_df$rank_gnomAD_count_iCFadjust_quantile, ".",
    rank_test_df$rank_P_rvexcaliber_base_iCFadjust_quantile
  )

# Calculate gCF per bin from the case observed and case iCF-adjusted expected counts
gCF_bin <-
  tapply(rank_test_df$test_obs_count, rank_test_df$gCF_index, sum) /
  tapply(rank_test_df$test_gnomAD_count_iCFadjust, rank_test_df$gCF_index, sum)
rank_test_df$gCF <-
  as.numeric(gCF_bin[rank_test_df$gCF_index])
message(
  "gCF calculated in ", length(gCF_bin), " bins from ", nrow(rank_test_df),
  " genes in both the controls and cases (range ", signif(min(gCF_bin), 3), " to ", signif(max(gCF_bin), 3), ")"
)

# Assign gCF to the case genes; genes not in the controls are left unadjusted (gCF = 1)
gCF <-
  rank_test_df$gCF[
    match(colnames(gnomAD_RVBurdenMatrix_pruned_iCFadjust), rank_test_df$Gene)
  ]
message(sum(is.na(gCF)), " of ", length(gCF), " case gene(s) not in the ranking file; gCF set to 1")
gCF[is.na(gCF)] <-
  1

# Apply the gCF to the iCF-adjusted gnomAD matrix (each gene column scaled by its gCF)
gnomAD_RVBurdenMatrix_pruned_iCFgCFadjust <-
  sweep(gnomAD_RVBurdenMatrix_pruned_iCFadjust, 2, gCF, "*")

# Write iCF+gCF-adjusted gnomAD matrix and summary associations
write_matrix(
  gnomAD_RVBurdenMatrix_pruned_iCFgCFadjust,
  paste0("rvexcaliber_", internal_dataset, "_gnomAD_RVBurdenMatrix_pruned_", filter_names("iCFgCFadjust"), ".txt.gz")
)
rvexcaliber_fin_df_P_order <-
  get_SummaryAssociations(obs_RVBurdenMatrix_pruned, gnomAD_RVBurdenMatrix_pruned_iCFgCFadjust, "iCFgCFadjust")
write.table(
  rvexcaliber_fin_df_P_order,
  paste0("rvexcaliber_", internal_dataset, "_SummaryAssociations_", filter_names("iCFgCFadjust"), ".txt"),
  quote = FALSE,
  row.names = FALSE,
  sep = "\t"
)

# Allele filter (iCF+gCF results only), skipped for the synonymous run (FUNC_SCORE = SYN_0 in the tag):
# the allele filter, genomic inflation and QQ plot are only generated for the pathogenicity FUNC_SCORE runs
is_syn <-
  grepl("_SYN_0_", paste0("_", tag, "_"), fixed = TRUE)
if (is_syn) {
  message("FUNC_SCORE = SYN_0: allele filter, genomic inflation and QQ plot skipped")
} else {
  allele_filt_prop_stats <-
    gco_prop(rvexcaliber_fin_df_P_order)
  allele_filt <-
    find_allele_filt(rvexcaliber_fin_df_P_order, allele_filt_prop_stats[2], allele_filt_prop_stats[3])
  rvexcaliber_fin_df_P_order_allele_filt <-
    rvexcaliber_fin_df_P_order[rvexcaliber_fin_df_P_order$gnomAD_count_iCFgCFadjust >= allele_filt, ]
  write.table(
    rvexcaliber_fin_df_P_order_allele_filt,
    paste0("rvexcaliber_", internal_dataset, "_SummaryAssociations_allele_filter_", filter_names("iCFgCFadjust"), ".txt"),
    quote = FALSE,
    row.names = FALSE,
    sep = "\t"
  )
}

# Genomic inflation (median and 95th percentile) of the allele-filtered gene-based P-values, and QQ plot
write_inflation_and_QQ <- function(p, adj, extra_title = "") {
  GIF <-
    inflation_factors(p)
  write.table(
    data.frame(
      assoc_mod = assoc_mod,
      adjust_type = adj,
      allele_filt = allele_filt,
      n_genes = sum(!is.na(p)),
      GenomicInflationFactor_median = GIF[["median"]],
      GenomicInflationFactor_p95 = GIF[["p95"]]
    ),
    paste0("rvexcaliber_", internal_dataset, "_GenomicInflationFactor_allele_filter_", filter_names(adj), ".txt"),
    quote = FALSE,
    row.names = FALSE,
    sep = "\t"
  )
  suppressMessages(
    QQplot(
      p[!is.na(p) & p != 0],
      "black",
      "red",
      paste0(
        "internal_dataset = ", internal_dataset, "\n",
        "association model = ", assoc_mod, "\n",
        "adjustment type = ", adj, "\n",
        extra_title,
        "gnomAD count threshold = ", round(allele_filt, 3), "\n",
        "GenomicInflationFactor_median = ", round(GIF[["median"]], 3), "\n",
        "GenomicInflationFactor_p95 = ", round(GIF[["p95"]], 3), "\n",
        "tag = ", tag, "\n",
        "n genes = ", sum(!is.na(p))
      ),
      paste0("rvexcaliber_", internal_dataset, "_QQPlot_allele_filter_", filter_names(adj), ".png")
    )
  )
  GIF
}
if (!is_syn) {
  write_inflation_and_QQ(rvexcaliber_fin_df_P_order_allele_filt$P_rvexcaliber_base_iCFgCFadjust, "iCFgCFadjust")
}

# Generate mountain plots for 'iCFadjust' and 'iCFgCFadjust' models
# (genes in both cases and controls, ordered by control (ranking) P-value)
mountain <-
  merge(
    merge(
      ranking_SummaryAssociations_df[, c("Gene", "rank_P_rvexcaliber_base_iCFadjust")],
      SummaryAssociations_iCFadjust,
      by = "Gene"
    ),
    rvexcaliber_fin_df_P_order,
    by = c("Gene", "obs_count")
  )
mountain_sorted <-
  mountain[order(mountain$rank_P_rvexcaliber_base_iCFadjust), ]
mountain_cumulative_sums <-
  rbind(
    data.frame(
      Gene_index = seq_len(nrow(mountain_sorted)),
      cumulative_distribution = cumsum(mountain_sorted$obs_count - mountain_sorted$gnomAD_count_iCFadjust),
      Model = rep("iCF", nrow(mountain_sorted))
    ),
    data.frame(
      Gene_index = seq_len(nrow(mountain_sorted)),
      cumulative_distribution = cumsum(mountain_sorted$obs_count - mountain_sorted$gnomAD_count_iCFgCFadjust),
      Model = rep("iCF and gCF", nrow(mountain_sorted))
    )
  )
suppressMessages(
  Mountainplot(mountain_cumulative_sums, paste0("internal_dataset = ", internal_dataset, "\n", "tag = ", tag))
)

# tau2 calibration (fulladjust with a pathogenicity FUNC_SCORE only)
if (run_tau2) {
  # Estimate tau2 and mu from the case SYN_0 summary associations (iCF+gCF-adjusted expected counts).
  # The SYN_0 genes are those retained by the observed and expected count >= 1 pruning in that run
  syn_df <-
    read.delim(file = syn_file, header = TRUE, sep = "\t")
  syn_cols <-
    c("Gene", "obs_count", "gnomAD_count_iCFgCFadjust")
  if (!all(syn_cols %in% colnames(syn_df))) {
    stop(
      "syn_file must contain the columns ", paste(syn_cols, collapse = ", "),
      " (case SYN_0 fulladjust summary association file): ", syn_file
    )
  }
  syn_df <-
    data.frame(Gene = syn_df$Gene, O = syn_df$obs_count, E = syn_df$gnomAD_count_iCFgCFadjust)
  tau2_est <-
    estimate_tau2(syn_df)
  message(
    "tau2 = ", signif(tau2_est$tau2, 4), " (SE ", signif(tau2_est$tau2_se, 3), "), mu = ",
    signif(tau2_est$mu, 4), " (SE ", signif(tau2_est$mu_se, 3), ") from ", tau2_est$n_genes, " synonymous genes"
  )
  # mu should be close to 0 after the gCF; |mu| > 0.1 (~10% average bias) suggests a remaining global bias
  mu_flag <-
    abs(tau2_est$mu) > 0.1
  if (mu_flag) {
    warning("|mu| = ", signif(abs(tau2_est$mu), 3), " > 0.1: the gCF may have left a global bias in the synonymous genes")
  }
  write.table(
    data.frame(
      internal_dataset = internal_dataset,
      tag = tag,
      syn_file = basename(syn_file),
      tau2_est,
      mu_flag = mu_flag
    ),
    paste0("rvexcaliber_", internal_dataset, "_tau2_", filter_names("iCFgCFtau2adjust"), ".txt"),
    quote = FALSE,
    row.names = FALSE,
    sep = "\t"
  )

  # Z_tau = (O - E) / sqrt(V_base + E^2 * tau2); p_base is the original iCF+gCF P-value
  tau2_stats <-
    rvexcaliber_base_stats(gnomAD_RVBurdenMatrix_pruned_iCFgCFadjust, obs_RVBurdenMatrix_pruned)
  SummaryAssociations_tau2 <-
    merge(rvexcaliber_fin_df_P_order[, c("Gene", "obs_count", "gnomAD_count_iCFgCFadjust")], tau2_stats, by = "Gene")
  SummaryAssociations_tau2$Z_tau <-
    (SummaryAssociations_tau2$obs_count - SummaryAssociations_tau2$gnomAD_count_iCFgCFadjust) /
    sqrt(SummaryAssociations_tau2$V_base + SummaryAssociations_tau2$gnomAD_count_iCFgCFadjust^2 * tau2_est$tau2)
  SummaryAssociations_tau2$p_tau <-
    1 - pnorm(SummaryAssociations_tau2$Z_tau)
  # Effect size: OR = O / E and log_beta = log(OR), with approximate SEs sqrt(1 / O) (base) and sqrt(1 / O + tau2) (tau2)
  SummaryAssociations_tau2$OR <-
    SummaryAssociations_tau2$obs_count / SummaryAssociations_tau2$gnomAD_count_iCFgCFadjust
  SummaryAssociations_tau2$log_beta <-
    log(SummaryAssociations_tau2$OR)
  SummaryAssociations_tau2$log_beta_se_base <-
    sqrt(1 / SummaryAssociations_tau2$obs_count)
  SummaryAssociations_tau2$log_beta_se_tau <-
    sqrt(1 / SummaryAssociations_tau2$obs_count + tau2_est$tau2)
  SummaryAssociations_tau2 <-
    SummaryAssociations_tau2[
      order(SummaryAssociations_tau2$p_tau),
      c("Gene", "obs_count", "gnomAD_count_iCFgCFadjust", "OR", "log_beta", "log_beta_se_base", "log_beta_se_tau", "p_base", "p_tau")
    ]
  write.table(
    SummaryAssociations_tau2,
    paste0("rvexcaliber_", internal_dataset, "_SummaryAssociations_", filter_names("iCFgCFtau2adjust"), ".txt"),
    quote = FALSE,
    row.names = FALSE,
    sep = "\t"
  )

  # Same allele filter (gnomAD count threshold) as the iCF+gCF results
  SummaryAssociations_tau2_allele_filt <-
    SummaryAssociations_tau2[SummaryAssociations_tau2$gnomAD_count_iCFgCFadjust >= allele_filt, ]
  write.table(
    SummaryAssociations_tau2_allele_filt,
    paste0(
      "rvexcaliber_", internal_dataset, "_SummaryAssociations_allele_filter_", filter_names("iCFgCFtau2adjust"), ".txt"
    ),
    quote = FALSE,
    row.names = FALSE,
    sep = "\t"
  )
  write_inflation_and_QQ(
    SummaryAssociations_tau2_allele_filt$p_tau,
    "iCFgCFtau2adjust",
    paste0("tau2 = ", signif(tau2_est$tau2, 3), ", mu = ", signif(tau2_est$mu, 3), "\n")
  )
}

# FIN
