# Pathogenicity score resources

RV-EXCALIBER Version 2.1 includes compressed RovHer and PrimateAI3D pathogenicity-score lookup resources directly in this repository.

Directory structure:

```
pathogenicity_score_sources/
  RovHer_derived_key_score/
    chr1_RovHer.key_score.sorted.tsv.gz
    ... chr22
  PrimateAI3D_derived_key_score/
    chr1_PrimateAI3D.key_score.sorted.tsv.gz
    ... chr22
```

RV-EXCALIBER resolves this directory automatically from path_to_rvexcaliber. No additional pathogenicity-score path needs to be configured.

`gen_RV_matrix.sh` decompresses the chromosome-specific score resources into temporary files in `outdir` during variant annotation. The original compressed files are retained.
