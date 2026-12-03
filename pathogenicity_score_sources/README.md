# Pathogenicity score resources

RV-EXCALIBER Version 2.1 includes compressed RovHer and PrimateAI3D pathogenicity-score lookup resources directly in this repository.

Directory structure:

pathogenicity_score_sources/
  RovHer_derived_key_score/
    chr1_RovHer.key_score.sorted.tsv.gz
    ... chr22
  PrimateAI3D_derived_key_score/
    chr1_PrimateAI3D.key_score.sorted.tsv.gz
    ... chr22

RV-EXCALIBER resolves this directory automatically from path_to_rvexcaliber. No additional pathogenicity-score path needs to be configured.

RV-EXCALIBER automatically decompresses the `.tsv.gz` score resources on first use while retaining the original compressed files.
