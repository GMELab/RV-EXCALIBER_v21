#!/usr/env/R

#===============================================================================================================================
# Title: get_RVBurdenMatrix_gnomAD_chunks_rvexcaliber.R
#===============================================================================================================================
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

# Copyright 2021 Ricky Lali, Michael Chong, Arghavan Omidi, Pedrum Mohammadi-Shemirani, Ann Le, Edward Cui, and Guillaume Pare
#===============================================================================================================================

# For each internal chunk burden matrix (plink2 .sscore: #IID + one <GENE>_SUM
# column per gene), write a matching gnomAD burden matrix with the same IIDs,
# the same gene columns in the same order, and each gene column filled with the
# gene's gnomAD_CMAC (sum of 2 * gnomAD MAF over qualifying gnomAD variants).
# Genes with no qualifying gnomAD variants are imputed with the mean gnomAD_CMAC.
#
# Output: <internal chunk>.sscore -> <internal chunk>_gnomAD.sscore (same dir)

# Load packages
if (!"data.table" %in% installed.packages()) {
  stop("Please ensure the 'data.table' R package is installed")
}

suppressMessages(library(data.table))

args <-
  commandArgs(TRUE)
if (length(args) != 3) {
  stop(
    "Invalid number of arguments. Expected 3:\n",
    "chunk_dir sscore_prefix gnomAD_variant_list"
  )
}
# Directory holding the internal chunk .sscore files
chunk_dir <-
  args[1]
# File name prefix of the internal chunk .sscore files (up to "_chunk_")
sscore_prefix <-
  args[2]
# gnomAD variant list from get_Varlist_rvexcaliber.R (is_gnomAD = "Y"):
# space-separated, no header: ID ALT 1 Gene gnomAD_MAF gnomAD_CMAC
gnomAD_varlist <-
  args[3]

# Per-gene gnomAD_CMAC (one value per gene; repeated on every variant row)
gnomAD_vars <-
  fread(
    gnomAD_varlist,
    header = FALSE,
    sep = " ",
    col.names = c("ID", "ALT", "N", "Gene", "gnomAD_MAF", "gnomAD_CMAC"),
    data.table = FALSE
  )
gnomAD_CMAC <-
  unique(gnomAD_vars[, c("Gene", "gnomAD_CMAC")])
if (anyDuplicated(gnomAD_CMAC$Gene)) {
  stop("gnomAD variant list has more than one gnomAD_CMAC value for a gene")
}
CMAC_lookup <-
  setNames(gnomAD_CMAC$gnomAD_CMAC, gnomAD_CMAC$Gene)

# Internal chunk burden matrices, read in as a list of data frames
sscore_files <-
  list.files(
    chunk_dir,
    pattern = paste0("^", sscore_prefix, "_chunk_[0-9]+\\.sscore$"),
    full.names = TRUE
  )
if (length(sscore_files) == 0) {
  stop(
    "No internal chunk .sscore files found in ", chunk_dir,
    " with prefix ", sscore_prefix
  )
}
internal_chunks <-
  lapply(
    sscore_files,
    fread,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    data.table = FALSE
  )
names(internal_chunks) <-
  sscore_files

# Genes with no qualifying gnomAD variants get the mean gnomAD_CMAC of all
# other genes in this chromosome's burden matrices (all chunks), not 0
all_genes <-
  unique(sub("_SUM$", "", unlist(lapply(internal_chunks, function(x) setdiff(colnames(x), "#IID")))))
CMAC_impute <-
  mean(CMAC_lookup[intersect(all_genes, names(CMAC_lookup))])
if (is.na(CMAC_impute)) {
  stop("No gene in the internal burden matrices has a gnomAD_CMAC value")
}

# Build and write the matching gnomAD matrix for each chunk
for (f in names(internal_chunks)) {
  internal <-
    internal_chunks[[f]]
  gene_cols <-
    setdiff(colnames(internal), "#IID")
  genes <-
    sub("_SUM$", "", gene_cols)
  cmac <-
    unname(CMAC_lookup[genes])
  n_missing <-
    sum(is.na(cmac))
  if (n_missing > 0) {
    message(
      basename(f), ": ", n_missing, " of ", length(genes),
      " gene(s) have no qualifying gnomAD variants; set to the mean gnomAD_CMAC (",
      signif(CMAC_impute, 4), ")"
    )
    cmac[is.na(cmac)] <-
      CMAC_impute
  }
  # Samples x genes matrix: every row is the gene-level gnomAD_CMAC vector
  cmac_mat <-
    matrix(
      rep(cmac, each = nrow(internal)),
      nrow = nrow(internal),
      ncol = length(cmac),
      dimnames = list(NULL, gene_cols)
    )
  gnomAD <-
    data.frame(
      internal[, "#IID", drop = FALSE],
      cmac_mat,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  stopifnot(identical(colnames(gnomAD), colnames(internal)))
  out_file <-
    sub("\\.sscore$", "_gnomAD.sscore", f)
  fwrite(gnomAD, out_file, sep = "\t", quote = FALSE)
  message("Wrote ", out_file)
}
