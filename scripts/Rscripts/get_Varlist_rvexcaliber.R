#!/usr/env/R

# RVEX variant extraction

options(scipen = 2)

# Load packages
if (!"dplyr" %in% installed.packages()) {
  stop("Please ensure the 'dplyr' R package is installed")
}

suppressMessages(library(dplyr))
if (!"reshape2" %in% installed.packages()) {
  stop("Please ensure the 'reshape2' R package is installed")
}

# Score configuration
# Standard FUNC_SCORE score IDs; each maps to the annotation column <score>_score
PATH_SCORE_COLS <-
  c(
    MCAP          = "MCAP_score",
    CADDphred     = "CADDphred_score",
    REVEL         = "REVEL_score",
    PrimateAI3D   = "PrimateAI3D_score",
    RovHer        = "RovHer_score"
  )

# Helper functions

parse_numeric <- function(x, label) {
  # One value only: run multiple thresholds as separate calls from the shell script
  if (grepl(",", x)) {
    stop("Only one ", label, " is allowed (no comma-separated lists): ", x)
  }
  val <-
    suppressWarnings(as.numeric(x))
  if (is.na(val)) {
    stop("Invalid ", label, ": ", x)
  }
  val
}

format_threshold_label <- function(x) {
  # Thresholds are written into output file names, so allow at most 3
  # significant figures (e.g. 0.312, 0.025, 20)
  if (!isTRUE(all.equal(signif(as.numeric(x), 3), as.numeric(x)))) {
    stop(
      "FUNC_SCORE threshold ", x, " has more than 3 significant figures.\n",
      "Please use at most 3 significant figures (e.g. 0.312, 0.025, 20)."
    )
  }
  out <-
    format(as.numeric(x), scientific = FALSE, trim = TRUE, digits = 3)
  if (grepl("\\.", out)) out <- sub("0+$", "", out)
  if (grepl("\\.", out)) out <- sub("\\.$", "", out)
  out
}

format_maf_label <- function(x) {
  out <-
    format(as.numeric(x), scientific = FALSE, trim = TRUE)
  if (grepl("\\.", out)) out <- sub("0+$", "", out)
  if (grepl("\\.", out)) out <- sub("\\.$", "", out)
  out
}

parse_pathogenicity_token <- function(token) {
  token <-
    trimws(as.character(token))

  if(!grepl("_",token)) {
    stop(
      "Please ensure that the 'FUNC_SCORE' variable separates the functional ",
      "score ID and threshold by a '_' (e.g. REVEL_0.7). ",
      "See the script header for accepted FUNC_SCORE values."
    )
  }
  parts <-
    trimws(strsplit(token, "_", fixed = TRUE)[[1]])
  if (length(parts) != 2) {
    stop(
      "Malformed FUNC_SCORE token: ", token,
      "\nExpected format: SCORE_THRESHOLD, e.g. REVEL_0.7"
    )
  }
  score_token <-
    parts[1]
  threshold_string <-
    parts[2]
  # SYN_0: synonymous SNVs only; there is no score column and the threshold is not used
  if (score_token == "SYN") {
    if (threshold_string != "0") {
      stop("Synonymous-only mode must be given as FUNC_SCORE=SYN_0. Got: ", token)
    }
    return(list(
      score = "SYN",
      score_col = NA_character_,
      threshold = 0,
      threshold_label = "0"
    ))
  }
  if(!score_token %in% names(PATH_SCORE_COLS)) {
    stop(
      "The score ID is not an available pathogencity score. ",
      "See the script header for accepted score ID values"
    )
  }
  list(
    score = score_token,
    score_col = PATH_SCORE_COLS[[score_token]],
    threshold = parse_numeric(
      threshold_string,
      label = "FUNC_SCORE threshold"
    ),
    threshold_label = format_threshold_label(threshold_string)
  )
}

# Core functions
getethbreak <- function(ethf, dfMAFf = dfMAF) {
  maineth <-
    unlist(strsplit(ethf, ""))
  ind_perc <-
    which(!is.na(suppressWarnings(as.numeric(unlist(strsplit(ethf, ""))))))
  perc <-
    as.numeric(paste(maineth[ind_perc], collapse = ""))
  char_ind <-
    which(is.na(suppressWarnings(as.numeric(unlist(strsplit(ethf, ""))))))
  char <-
    paste(maineth[char_ind], collapse = "")
  gnomAD_eth_indf <-
    which(grepl(char, colnames(dfMAFf)))
  if (length(gnomAD_eth_indf) != 1) {
    stop(
      "Could not uniquely match ancestry token '", ethf,
      "' to gnomAD AF columns. Matched columns: ",
      paste(colnames(dfMAFf)[gnomAD_eth_indf], collapse = ", ")
    )
  }
  c(gnomAD_eth_indf, perc)
}

getWeightedeth <- function(gnomAD_eth_indf, perc, dfMAFf = dfMAF) {
  f1 <- function(x, y) {
    dfMAFf[, x] * (y / 100)
  }
  dfMAFf$AF_weighted <-
    apply(
      do.call("cbind", mapply(f1, gnomAD_eth_indf, perc, SIMPLIFY = FALSE)),
      1,
      sum
    )
  dfMAFf
}

getBinary <- function(
  df, threshold, filter, score_col,
  pathogenicity_score_col_f=pathogenicity_score_col,
  int_MAF = internal_MAF_threshold
) {
  if (filter == "MAF") {
    # df columns: 5 gnomAD AFs, then AF_int (last). All variants are in gnomAD
    # (non-gnomAD variants are removed upstream), so every row has gnomAD AFs.
    f1 <- function(y) {
      transform(
        df,
        binary = ifelse(
          apply(df[, -ncol(df)], 1, function(x) all(x < y)) &
            df[, ncol(df)] < int_MAF,
          1,
          0
        )
      )
    }
  } else {
    f1 <- function(y) {
      # SYN_0: qualifying variants are synonymous SNVs only (no score, no LoF)
      if (filter == "SYN") {
        return(transform(
          df,
          binary = ifelse(df$ExonicFunc.refGene == "synonymous_SNV", 1, 0)
        ))
      }
      disruptive <-
        c(
          "splicing",
          "stoploss",
          "stopgain",
          "frameshift_deletion",
          "frameshift_insertion"
        )
      # filter is a validated score ID (parse_pathogenicity_token), and the
      # column's presence is checked with PATH_fields before getBinary runs
      # Already numeric (converted when dfPATH is built)
      score <-
        df[[pathogenicity_score_col_f]]
      score[is.na(score)] <-
        0
      is_lof_variant <-
        df$Func.refGene %in% disruptive |
        df$ExonicFunc.refGene %in% disruptive
      # Exclude LOFTEE low-confidence (LC) and unannotated (".") LoF variants
      loftee_hc <-
        df$LOFTEE_annotation %in% "HC"
      # Non-LoF variants qualify on score only if nonsynonymous SNVs;
      # synonymous, startloss and other classes never qualify here
      is_score_passing_nonlof <-
        !is_lof_variant & df$ExonicFunc.refGene == "nonsynonymous_SNV" & score > y
      is_loftee_passing_lof <-
        is_lof_variant & loftee_hc
      transform(
        df,
        binary = ifelse(is_score_passing_nonlof | is_loftee_passing_lof, 1, 0)
      )
    }
  }
  df_binary <-
    matrix(f1(threshold)[, ncol(df) + 1], ncol = 1)
  stopifnot(nrow(df_binary) == nrow(ID))
  colnames(df_binary) <-
    paste0(filter, "_", threshold)
  # Data frame: ID, Gene.refGene, then one 0/1 column for the threshold (e.g. MAF_0.001)
  data.frame(
    ID = ID$ID,
    Gene.refGene = ID$Gene,
    df_binary,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

getExtract <- function(
  threshold_a, threshold_b, mat_a, mat_b, score_name_b = pathogenicity_score
) {
  if (!is.numeric(threshold_a) || !is.numeric(threshold_b)) {
    stop("Thresholds must be numeric")
  }
  col_a <-
    paste0("MAF_", threshold_a)
  col_b <-
    paste0(score_name_b, "_", threshold_b)
  if (!col_a %in% colnames(mat_a)) stop("Missing MAF threshold column: ", col_a)
  if (!col_b %in% colnames(mat_b)) stop("Missing pathogenicity threshold column: ", col_b)
  # Variants passing both the MAF and the pathogenicity filter
  MAF_ids <-
    mat_a$ID[mat_a[[col_a]] == 1]
  PATH_ids <-
    mat_b$ID[mat_b[[col_b]] == 1]
  int <-
    as.character(intersect(MAF_ids, PATH_ids))
  ID_int <-
    ID[ID$ID %in% int, ]
  # gnomAD_CMAC: expected minor-allele count per individual in the gene,
  # i.e. sum of 2 * MAF over qualifying variants (a summed frequency, not an observed allele count)
  cmac <-
    tapply(ID_int$gnomAD_MAF, ID_int$Gene, function(n) sum(n) * 2)
  CMAC <-
    data.frame(Gene = names(cmac), gnomAD_CMAC = as.numeric(cmac))
  out <-
    merge(ID_int, CMAC, by = "Gene")
  out[, -1]
}

getWrite <- function(x, y) {
  write.table(
    x,
    file = y,
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE,
    sep = " "
  )
}

# Variant x gene candidate indicator (wide format)
getCandidate <- function(df_a, df_b, col_a, col_b) {
  # One row per variant (same order/format as dfMAF_binary): 1 if the variant
  # passes both the MAF and the pathogenicity filter, else 0
  stopifnot(identical(df_a$ID, df_b$ID))
  out <-
    data.frame(
      ID = df_a$ID,
      Gene.refGene = df_a$Gene.refGene,
      candidate = as.integer(df_a[[col_a]] == 1 & df_b[[col_b]] == 1),
      stringsAsFactors = FALSE
    )
  colnames(out)[3] <-
    paste0(col_a, "_", col_b)
  out
}

getWide <- function(df_cand, genes_chunk) {
  # Rows: candidate variants in this chunk's genes
  # Columns: ID (chr:pos:ref:alt), ALT, then every gene in the chunk,
  # including genes with no candidate (all 0)
  value_col <-
    colnames(df_cand)[3]
  df_chunk <-
    df_cand[df_cand$Gene.refGene %in% genes_chunk & df_cand[[value_col]] == 1, ]
  if (nrow(df_chunk) == 0) {
    wide <-
      data.frame(ID = character(0), ALT = character(0), stringsAsFactors = FALSE)
    for (g in genes_chunk) wide[[g]] <- integer(0)
    return(wide)
  }
  df_chunk$Gene.refGene <-
    factor(df_chunk$Gene.refGene, levels = genes_chunk)
  wide <-
    reshape2::dcast(
      df_chunk,
      ID ~ Gene.refGene,
      value.var = value_col,
      fun.aggregate = max,
      fill = 0,
      drop = FALSE
    )
  # Keep input (genomic) order for variants and chunk order for genes
  wide <-
    wide[match(unique(df_chunk$ID), wide$ID), c("ID", genes_chunk), drop = FALSE]
  # Full ID is "chr:pos:ref:alt ALT 1 Gene": keep fields 1 (ID) and 2 (ALT)
  id_parts <-
    strsplit(wide$ID, " ", fixed = TRUE)
  wide <-
    data.frame(
      ID = vapply(id_parts, `[`, character(1), 1),
      ALT = vapply(id_parts, `[`, character(1), 2),
      wide[, genes_chunk, drop = FALSE],
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  rownames(wide) <-
    NULL
  wide
}

getWrite2 <- function(x, chunk_name, out_subdir, file_prefix) {
  # Tab-separated with a header: the ID column contains spaces
  write.table(
    x,
    file = file.path(out_subdir, paste0(file_prefix, "_", chunk_name, ".txt")),
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    sep = "\t"
  )
}

# Main arguments
args <-
  commandArgs(TRUE)
if (length(args) != 9) {
  stop(
    "Invalid number of arguments. Expected 9:\n",
    "outdir study input gnomAD_MAF_threshold internal_MAF_threshold ",
    "FUNC_SCORE eth coverage is_gnomAD\n",
    "Expected one MAF threshold and one FUNC_SCORE token, ",
    "e.g. 0.01 and REVEL_0.7."
  )
}
outdir <-
  args[1]
study <-
  args[2]
input <-
  args[3]
if (any(grepl(",", args[4:6]))) {
  stop("gnomAD_MAF_threshold, internal_MAF_threshold and FUNC_SCORE take one value each (no commas)")
}
gnomAD_MAF_threshold <-
  parse_numeric(args[4], label = "gnomAD MAF threshold")
gnomAD_MAF_label <-
  format_maf_label(gnomAD_MAF_threshold)
if (toupper(as.character(args[9])) == "Y" &&
      toupper(as.character(args[5])) == "NA") {
  internal_MAF_threshold <-
    args[5]
} else {
  internal_MAF_threshold <-
    as.numeric(args[5])
  if (is.na(internal_MAF_threshold)) {
    stop("Invalid internal MAF threshold: ", args[5])
  }
}
path_cfg <-
  parse_pathogenicity_token(args[6])
pathogenicity_score <-
  path_cfg$score
pathogenicity_score_col <-
  path_cfg$score_col
pathogenicity_threshold <-
  path_cfg$threshold
pathogenicity_threshold_label <-
  path_cfg$threshold_label
if (grepl("_", args[7])) {
  eth <-
    as.character(unlist(strsplit(args[7], "_")))
} else {
  eth <-
    args[7]
}
coverage <-
  args[8]
is_gnomAD <-
  args[9]

# Read input
dfAll <-
  read.table(file = input, header = TRUE, sep = "\t")
if (is_gnomAD == "Y" && !("AF_int" %in% colnames(dfAll))) {
  dfAll$AF_int <-
    rep(as.numeric(0), nrow(dfAll))
}

# Extract fields
MAF_fields <-
  c("AF_nfe", "AF_afr", "AF_sas", "AF_eas", "AF_amr", "AF_int")
missing_maf_fields <-
  setdiff(MAF_fields, colnames(dfAll))
if (length(missing_maf_fields) > 0) {
  stop(
    "Missing required MAF fields: ",
    paste(missing_maf_fields, collapse = ", ")
  )
}

# Only variants that intersect gnomAD are used (non-gnomAD variants are removed
# upstream). Drop any remaining rows with a missing AF so none pass the MAF filter.
MAF_missing <-
  !complete.cases(suppressWarnings(
    as.data.frame(lapply(dfAll[, MAF_fields], function(x) as.numeric(as.character(x))))
  ))
if (any(MAF_missing)) {
  message("Removing ", sum(MAF_missing), " variant(s) with a missing AF value")
  dfAll <-
    dfAll[!MAF_missing, ]
}
PATH_fields <-
  c("Func.refGene", "ExonicFunc.refGene", "LOFTEE_annotation", pathogenicity_score_col)
PATH_fields <-
  PATH_fields[!is.na(PATH_fields)]
missing_PATH_fields <-
  setdiff(PATH_fields, colnames(dfAll))
if (length(missing_PATH_fields) > 0) {
  stop(
    "Missing required functional score fields for ",
    pathogenicity_score,
    ": ",
    paste(missing_PATH_fields, collapse = ", ")
  )
}
dfMAF <-
  dfAll[, MAF_fields]
dfPATH <-
  dfAll[, PATH_fields]

# Numeric conversion
dfMAF <-
  suppressWarnings(mutate_all(dfMAF, function(x) as.numeric(as.character(x))))
if (!is.na(pathogenicity_score_col)) {
  dfPATH[[pathogenicity_score_col]] <-
    suppressWarnings(as.numeric(as.character(dfPATH[[pathogenicity_score_col]])))
}

# Ancestry matching
if (length(eth) > 1) {
  eth_l <-
    as.list(eth)
  eth_break <-
    unlist(lapply(eth_l, function(x) getethbreak(x)))
  eth_ind_break_l <-
    as.list(eth_break[seq(1, length(eth_break), 2)])
  perc_break_l <-
    as.list(eth_break[seq(2, length(eth_break), 2)])
  if (sum(as.numeric(perc_break_l)) != 100) {
    stop(
      "Weighted ancestry percentages must add to 100. Current sum: ",
      sum(as.numeric(perc_break_l))
    )
  }
  # Kept separate from dfMAF so getBinary still sees AF_int as the last column
  dfMAF_weighted <-
    getWeightedeth(eth_ind_break_l, perc_break_l)
  gnomAD_MAF <-
    dfMAF_weighted[, "AF_weighted", drop = FALSE]
} else if (length(eth) == 1) {
  gnomAD_eth_ind <-
    which(grepl(eth[[1]], names(dfMAF)))
  if (length(gnomAD_eth_ind) != 1) {
    stop(
      "Could not uniquely match ancestry '",
      eth[[1]],
      "' to gnomAD AF columns. Matched columns: ",
      paste(names(dfMAF)[gnomAD_eth_ind], collapse = ", ")
    )
  }
  gnomAD_MAF <-
    dfMAF[, gnomAD_eth_ind, drop = FALSE]
}

# Variant IDs
required_variant_cols <-
  c("Chr", "Pos", "Ref", "Alt", "Alt2", "Gene.refGene")
missing_variant_cols <-
  setdiff(required_variant_cols, colnames(dfAll))
if (length(missing_variant_cols) > 0) {
  stop(
    "Missing required variant columns: ",
    paste(missing_variant_cols, collapse = ", ")
  )
}
if (grepl("chr", dfAll$Chr)[1]) {
  id_chr <-
    gsub("chr", "", dfAll$Chr)
} else {
  id_chr <-
    dfAll$Chr
}
ID <-
  suppressWarnings(
    data.frame(
      ID = paste0(
        id_chr, ":", dfAll$Pos, ":", dfAll$Ref, ":", dfAll$Alt, " ",
        dfAll$Alt2, " ", 1, " ", dfAll$Gene.refGene
      ),
      Gene = dfAll$Gene.refGene,
      gnomAD_MAF = gnomAD_MAF[[1]]
    )
  )

# Binary filters
dfMAF_binary <-
  getBinary(dfMAF, gnomAD_MAF_threshold, "MAF")
dfPATH_binary <-
  getBinary(
    dfPATH,
    pathogenicity_threshold,
    pathogenicity_score
  )
if (length(eth) > 1) {
  eth <-
    paste(eth, collapse = "_")
}

# Output file tag, e.g. 0.001_RovHer_0.15 (score part dropped if the study name already has it)
score_threshold_label <-
  paste0(pathogenicity_score, "_", pathogenicity_threshold_label)
if (grepl(score_threshold_label, study, fixed = TRUE)) {
  file_name <-
    gnomAD_MAF_label
} else {
  file_name <-
    paste0(gnomAD_MAF_label, "_", score_threshold_label)
}

# Write output
setwd(outdir)
getWrite(
  getExtract(
    gnomAD_MAF_threshold,
    pathogenicity_threshold,
    dfMAF_binary,
    dfPATH_binary,
    pathogenicity_score
  ),
  paste0(
    study, "_", "variant_list_extracted_", file_name, "_", eth, "_",
    coverage, ".txt"
  )
)

# Write chunked variant x gene candidate matrices (1000 genes per chunk)
# Internal datasets only: skipped when is_gnomAD = "Y"
if (toupper(is_gnomAD) != "Y") {
  df_candidate <-
    getCandidate(
      dfMAF_binary,
      dfPATH_binary,
      paste0("MAF_", gnomAD_MAF_threshold),
      paste0(pathogenicity_score, "_", pathogenicity_threshold)
    )
  genes <-
    unique(df_candidate$Gene.refGene)
  gene_chunks <-
    split(genes, ceiling(seq_along(genes) / 1000))
  names(gene_chunks) <-
    paste0("chunk_", names(gene_chunks))
  # Subdirectory name avoids the "variant_list_extracted" prefix so the shell
  # scripts' rm -f globs in outdir do not match it
  chunk_subdir <-
    file.path(
      outdir,
      paste0(study, "_variant_gene_matrix_", file_name, "_", eth, "_", coverage)
    )
  dir.create(chunk_subdir, showWarnings = FALSE, recursive = TRUE)
  set_chunks <-
    mapply(
      getWrite2,
      lapply(gene_chunks, function(x) getWide(df_candidate, x)),
      names(gene_chunks),
      MoreArgs = list(
        out_subdir = chunk_subdir,
        file_prefix = paste0(
          study, "_", "variant_list_extracted_", file_name, "_", eth, "_",
          coverage
        )
      ),
      SIMPLIFY = FALSE
    )
}
