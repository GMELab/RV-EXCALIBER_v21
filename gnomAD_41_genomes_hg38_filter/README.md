# gnomAD v4.1 genomes FILTER resource

This directory must contain 22 gzip-compressed, per-autosome gnomAD v4.1 genomes FILTER files (GRCh38/hg38), approximately 2.2 GB in total:

```
chr1_gnomAD_41_filter.txt.gz
chr2_gnomAD_41_filter.txt.gz
...
chr22_gnomAD_41_filter.txt.gz
```

Download all 22 files from the associated Zenodo record and place them directly in this directory (keep them compressed).
[https://doi.org/10.5281/zenodo.24792237](https://doi.org/10.5281/zenodo.24792237)

Each file is space-delimited with no header and two columns: the variant ID (```chr:pos:ref:alt```, without a ```chr``` prefix, e.g. ```21:5030601:T:TA```) and the gnomAD FILTER value (```PASS```).

```gen_RV_matrix.sh``` unzips the file for the chromosome being processed into a temporary copy in ```outdir``` (removed when the step finishes) and keeps only internal variants whose ID is listed as ```PASS```.
