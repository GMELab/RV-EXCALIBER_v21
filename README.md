

# RV-EXCALIBER Version 2.1

## Table of Contents

 - [Welcome](#welcome)
 - [Definitions](#definitions)
 - [Download](#download)
 - [Directory architecture](#directory-architecture)
 - [Quality control of genetic data](#quality-control-of-genetic-data)
 - [Input data required for
   RV-EXCALIBER](#input-data-required-for-rv-excaliber)
 - [Essential dependencies](#essential-dependencies)
 - [Retained dependency-generated
   files](#retained-dependency-generated-files)
 - [Definitions of script inputs](#definitions-of-script-inputs)
 - [Preparing the RV-EXCALIBER
   scripts](#preparing-the-rv-excaliber-scripts)
 - [Running the RV-EXCALIBER scripts](#running-the-rv-excaliber-scripts)
 - [Expected outputs from the RV-EXCALIBER
   scripts](#expected-outputs-from-the-rv-excaliber-scripts)
 - [A note on result interpretation](#a-note-on-result-interpretation)
 - [Contact information](#contact-information)
 - [Citation](#citation)

## Welcome

Welcome to the official GitHub repository for **R**are **V**ariant **EX**ome **CALIB**ration using **E**xternal **R**epositories (RV-EXCALIBER), a comprehensive framework for conducting rare variant association testing by leveraging large sequencing repositories as external controls.

**Version 2.1 update:** This implementation uses GRCh38/hg38, gnomAD v4.1 genomes, difficult-region exclusion, multiple pathogenicity-score options, and LOFTEE-supported loss-of-function filtering.

### **Overarching aim:**

The summary-level allele frequencies derived from publicly available sequencing databases, such as the genome Aggregation Database (gnomAD), represent those expected to be found the general population and can therefore be leveraged as a control distribution. However, using such databases in their raw form will lead to biased genetic associations.

### **High-level methodological overview:**

RV-EXCALIBER works by instituting **1)** a correction that accounts for the increased variance due to the presence of rare variants in linkage disequilibrium, **2)** an individual-level correction factor (iCF) that accounts for global variations in population substructure and sequencing technology, and **3)** a gene-level correction factor (gCF) that accounts for granular deviations in allele burden bias amongst gene sets. For the case association test with a pathogenicity score, an additional variance component (tau2) is estimated using synonymous variants.

## Definitions

**gnomAD**: the gnomAD v4.1 genomes resource containing _summary-level_ allele-count and allele-frequency information on GRCh38/hg38 that is used as the external comparator dataset in RV-EXCALIBER Version 2.1

**internal testing dataset**: a whole-genome sequencing dataset containing _individual-level_ genotypes that will be used in conjunction with the summary-level allele frequencies from gnomAD to conduct a gene-based rare variant association test using RV-EXCALIBER

**internal ranking dataset**: a whole-genome sequencing dataset containing _individual-level_ genotypes that will be used to calibrate association signals from the gene-based rare variant association test that was conducted using your testing dataset and gnomAD (see definition of testing dataset above)


## Download

Clone the repository using Git. All paths in this README are examples.

```bash
cd /genetics
git clone https://github.com/GMELab/RV-EXCALIBER_v21.git
```

Allow approximately 1.6 GiB for the checked-out repository, excluding Git metadata, plus 2.2 GB for the separately distributed FILTER files. Additional space is needed for databases, decompressed resources, temporary files and analysis outputs.

Download all 22 FILTER files from https://doi.org/10.5281/zenodo.24792237 and place them in `gnomAD_41_genomes_hg38_filter/` without decompressing them.

## Directory architecture

```sh
# Enter the cloned RV-EXCALIBER directory

cd /genetics/RV-EXCALIBER_v21

# View directory architecture

ls -l | awk '{ print $9 }'
gnomAD_41_genomes_hg38
gnomAD_41_genomes_hg38_coverage
gnomAD_41_genomes_hg38_filter
exclusion_beds_hg38
pathogenicity_score_sources
scripts
```
### ```/gnomAD_41_genomes_hg38```
Contains 22 gzip-compressed, per-autosomal-chromosome gnomAD v4.1 genomes annotation files on GRCh38/hg38. These pruned files provide the summary-level gnomAD information used to construct ancestry-specific or ancestry-weighted external comparator rare variant burden matrices.

### ```/gnomAD_41_genomes_hg38_coverage```
Contains the GRCh38/hg38 high-coverage coding-region BED resource derived from gnomAD genomes r3.0.1. A high-coverage coding region is defined as an exon where a read depth of at least 10X was achieved for at least 90% of individuals in the source coverage resource. This file is used when the ```coverage``` input is set to **hcc**.

### ```/gnomAD_41_genomes_hg38_filter```
Contains instructions for obtaining the 22 gzip-compressed, per-autosomal-chromosome gnomAD v4.1 genomes FILTER files (```chr1_gnomAD_41_filter.txt.gz``` to ```chr22_gnomAD_41_filter.txt.gz```). This approximately 2.2 GB resource is distributed separately through Zenodo. After downloading, place the files directly inside this directory and keep them compressed; ```gen_RV_matrix.sh``` unzips the file for each chromosome into a temporary copy at run time. Only internal variants listed as ```PASS``` in these files are retained.

### ```/exclusion_beds_hg38```
Contains ```union_alldifficultregions.bed6.gz```, the compressed GRCh38/hg38 union mask used to exclude variants located within difficult genomic regions.

The compressed BED6 file is temporarily decompressed by `gen_RV_matrix.sh` during the difficult-region exclusion step. No manual decompression is required.

### `/pathogenicity_score_sources`

Contains chromosome-specific compressed RovHer and PrimateAI3D lookup resources. These are located automatically using `path_to_rvexcaliber`.

### ```/scripts```
Contains the RV-EXCALIBER shell and Rscripts.

## Quality control of genetic data
The quality-control of genetic data is essential towards achieving robust downstream results. A thorough description of the _variant-level_ and _sample-level_ quality control procedures that we implemented on our exome sequencing datasets can be found in the **Supplementary Appendix (Section 4-6) from our bioRxiv preprint**:
https://www.biorxiv.org/content/10.1101/2020.02.03.931519v1

## Input data required for RV-EXCALIBER

Use separate QCed case (testing) and control (ranking) datasets in PLINK binary format (.bed, .bim and .fam) on GRCh38/hg38. Both are required for the complete four-run workflow. Each must be split into autosomes 1-22, with names such as `chr1_example_controls.bed` and `chr1_example_cases.bed` and their matching BIM and FAM files.

For example, split an existing genome-wide PLINK binary control dataset using PLINK2:

```bash
plink="/genetics/tools/plink2"

mkdir -p /genetics/inData/controls

for chr in {1..22}; do
    "$plink" --bfile /genetics/inData/example_controls --chr "$chr" --make-bed --out "/genetics/inData/controls/chr${chr}_example_controls"
done
```

Repeat for the cases with the corresponding paths and dataset name. VCF inputs must first be converted to compatible PLINK binary files.

## Essential dependencies

RV-EXCALIBER makes use of the following dependencies to prepare the rare variant burden matrices that are used as input for rare variant association testing. Please ensure to have these dependencies downloaded to directories with appropriate read/write privileges.
| Dependency | Purpose in RV-EXCALIBER &emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp; | Version &emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp; | Download page | Reference&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp;&emsp; |
| ------ | ------ | ------ | ------ | ------ |
| **ANNOVAR** | Region and filter-based annotation | version release: 2019-10-24 | https://annovar.openbioinformatics.org/en/latest/user-guide/download/ | Wang K, Li M, Hakonarson H. ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data. Nucleic Acids Res. 2010;38(16):e164. doi:10.1093/nar/gkq603
| **PLINK** | Storage and filtering of genetic sequencing data, calculating rare variant burden scores | version 2.0 | https://www.cog-genomics.org/plink/2.0/ | Chang CC, Chow CC, Tellier LC, Vattikuti S, Purcell SM, Lee JJ. Second-generation PLINK: rising to the challenge of larger and richer datasets. Gigascience. 2015;4(1):7. doi:10.1186/s13742-015-0047-8 |
| **bedtools2** | Variant and region-based intersection with gnomAD PASS sites and gnomAD high coverage coding sites | version 2.25.0 | https://github.com/arq5x/bedtools2/releases | Quinlan AR and Hall IM, 2010. BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 26, 6, pp. 841–842 |
| **The R Project for Statistical Computing** | Statistical analysis | version 3.6.0 "Planting of a Tree" | https://www.r-project.org/ | R Core Team (2019). R: A language and environment for statistical computing. R Foundation for Statistical Computing, Vienna, Austria. URL https://www.R-project.org/ |

### Essential R packages to be installed
The following package versions are historical; verify compatibility with your installation. Please select the appropriate CRAN mirror during the install.
| R package | Previously tested version | Package install | Reference |
| ------ | ------ | ------ |------ |
| ggplot2 | version 3.3.2 | ```install.packages("ggplot2")``` |  H. Wickham. ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New York, 2016. |
| dplyr | version 1.0.2 | ```install.packages("dplyr")``` | Hadley Wickham, Romain François, Lionel Henry and Kirill Müller (2020). dplyr: A Grammar of Data Manipulation. R package version 1.0.2. https://CRAN.R-project.org/package=dplyr |
| data.table | version 1.13.0 | ```install.packages("data.table")``` |   Matt Dowle and Arun Srinivasan (2020). data.table: Extension of `data.frame`. R package version 1.13.0. https://CRAN.R-project.org/package=data.table |
| reshape2 | Not specified | ```install.packages("reshape2")``` | https://CRAN.R-project.org/package=reshape2 |
| lme4 | Not specified | ```install.packages("lme4")``` | https://CRAN.R-project.org/package=lme4 |

Version information for ANNOVAR, bedtools and R is retained from the previous implementation. RV-EXCALIBER Version 2.1 uses PLINK2.

## Retained dependency-generated files
| File name | Dependency | File contents |
| ------ | ------ | ------ |
| ```.hg38_multianno.txt``` | ANNOVAR | Per-variant annotations from refGene, gnomAD v4.1 genomes, and dbNSFP v4.2a databases |
| ```.hg38_multianno_updated.txt.gz``` | ANNOVAR / RV-EXCALIBER | Per-variant annotations with appended RovHer, PrimateAI3D, and LOFTEE annotations |

## Definitions of script inputs

RV-EXCALIBER Version 2.1 uses two shell scripts: `gen_RV_matrix.sh` for chromosome-specific processing and genome-wide association testing, and `exec_gen_RV_matrix.clean.sh` to coordinate the four runs across all 22 autosomes.

This section functions to clearly define the necessary inputs for each RV-EXCALIBER shell script. For examples on how to run the following scripts, please refer to the [Running the RV-EXCALIBER scripts](#running-the-rv-excaliber-scripts) section

### ```gen_RV_matrix.sh``` (per-chromosome burden matrices and association test)
**Purpose:** For one chromosome of the internal dataset: annotate and filter variants, generate the internal and matching gnomAD rare variant burden matrices, and, once all 22 chromosomes of the dataset are complete, run the genome-wide iCF (controls) or iCF + gCF (cases) association test. The tool paths are given as arguments, so no paths need to be edited in the script header.
**Number of required input variables:** 16

| # | Variable name | Variable category | Variable description | Required input |
| ------ | ------ | ------ | ------ | ------ |
| 1 | ```indir``` | Directory & naming | full path to the directory containing the input binary plink files (```.bed```, ```.fam```, ```.bim```) | character string |
| 2 | ```outdir``` | Directory & naming | full path to the directory to where all output files will be directed; cases and controls can share one ```outdir```, as all outputs are named by dataset | character string |
| 3 | ```internal_dataset``` | Directory & naming | name of the binary plink files for one chromosome, including the ```chr<N>_``` prefix (e.g. **chr1_MyStudy_cases** for ```chr1_MyStudy_cases.bed/.bim/.fam```) | character string |
| 4 | ```gnomAD_MAF_threshold``` | Filter | upper-limit minor allele frequency threshold from **gnomAD** used to filter variants | single numeric value (e.g. **0.001**) |
| 5 | ```internal_MAF_threshold``` | Filter | upper-limit minor allele frequency threshold from your internal dataset used to filter variants | single numeric value (e.g. **0.01**) |
| 6 | ```FUNC_SCORE``` | Filter | pathogenicity score and lower-limit threshold used to select qualifying non-loss-of-function variants, or **SYN_0** for synonymous SNVs only | one ```SCORE_THRESHOLD``` token (e.g. **RovHer_0.15**, **MCAP_0.025**), or **SYN_0** |
| 7 | ```eth``` | Filter | ethnic group of the comparator gnomAD frequencies | **"nfe"**, **"afr"**, **"sas"**, **"eas"** or **"amr"**, or a weighted mix (e.g. **"nfe90_afr10"**) whose weights add to 100 |
| 8 | ```coverage``` | Filter | conduct site-based intersection with gnomAD high-coverage coding regions | **"hcc"** for high-coverage coding, or **"rcc"** for regular-coverage coding. The gnomAD annotation files provided in this repository correspond to **"hcc"**; use of **"rcc"** requires the corresponding gnomAD annotation files. |
| 9 | ```chr``` | Miscellaneous | chromosome of ```internal_dataset``` | single integer from 1 to 22, without the ```chr``` prefix |
| 10 | ```adjust_type``` | Association test | type of adjustment applied to the gnomAD counts in the association test | **"iCFadjust"** for the controls (iCF only), or **"fulladjust"** for the cases (iCF, followed by gCF calculated from the case counts using gene bins defined by the controls) |
| 11 | ```ranking_file``` | Association test | control iCFadjust summary association file used to define the gene bins for gCF calculation | **NA** when ```adjust_type``` = iCFadjust; full path to the control file when ```adjust_type``` = fulladjust |
| 12 | ```syn_file``` | Association test | case SYN_0 summary association file, used to estimate the calibration variance (tau2) added to the case test statistics | **NA** for the controls and for the SYN_0 runs; full path to the case SYN_0 file for the cases with a pathogenicity ```FUNC_SCORE``` |
| 13 | ```path_to_rvexcaliber``` | Tool & resource path | full path to the cloned ```/RV-EXCALIBER_v21``` directory (see [Download](#download)) | character string (e.g. **/genetics/RV-EXCALIBER_v21**) |
| 14 | ```annovar``` | Tool & resource path | full path to the directory containing the ANNOVAR perl scripts; refGene, gnomad41_genome and dbnsfp42a must be in its ```/humandb``` directory | character string (e.g. **/genetics/tools/annovar**) |
| 15 | ```plink``` | Tool & resource path | full path to the ```plink``` command-line executable | character string (e.g. **/genetics/tools/plink2**) |
| 16 | ```bedtools``` | Tool & resource path | full path to the ```intersectBed``` command-line executable in bedtools (version 2.25.0 or later); required for every run, as the difficult-region filter always uses it | character string (e.g. **/genetics/tools/bedtools2/bin/intersectBed**) |

**Run order:** each dataset is run in 4 steps, and every step must be complete for all 22 chromosomes before the next one starts:

| Run | Dataset | ```FUNC_SCORE``` | ```adjust_type``` | ```ranking_file``` | ```syn_file``` |
| ------ | ------ | ------ | ------ | ------ | ------ |
| 1 | controls | SYN_0 | iCFadjust | NA | NA |
| 2 | cases | SYN_0 | fulladjust | control summary association file from run 1 | NA |
| 3 | controls | pathogenicity score (e.g. RovHer_0.15) | iCFadjust | NA | NA |
| 4 | cases | pathogenicity score (e.g. RovHer_0.15) | fulladjust | control summary association file from run 3 | case summary association file from run 2 |

The allele filter, genomic inflation and QQ plots are generated for run 4 only; run 4 also writes a second set of outputs with the tau2 calibration (named ```iCFgCFtau2adjust```).

**Execution script:** ```exec_gen_RV_matrix.clean.sh``` runs the 4 steps in this order for chromosomes 1-22, at most ```max_jobs``` chromosomes at a time, and builds the ```ranking_file``` and ```syn_file``` paths automatically. Fill in the variables in its **PREPARING THE SCRIPT** section (the 4 tool paths, the input directories and dataset names for cases and controls, ```outdir```, the filter variables and ```max_jobs```), then run:

```sh
nohup bash exec_gen_RV_matrix.clean.sh > exec_gen_RV_matrix.clean.log 2>&1 &
```

Per-chromosome logs are written to ```${outdir}/logs/```.



### Pathogenicity-score and LOFTEE filtering

RV-EXCALIBER Version 2.1 uses the `FUNC_SCORE` input to specify both the pathogenicity score and its lower-limit threshold. Use the format `SCORE_THRESHOLD`, for example `MCAP_0.025` or `REVEL_0.7`.

Supported pathogenicity scores are `MCAP`, `REVEL`, `PrimateAI3D`, `CADDphred`, and `RovHer`. `FUNC_SCORE` can also be set to `SYN_0` to select synonymous SNVs only (no pathogenicity score or loss-of-function variants are used).

The execution script uses `RovHer_0.15` for illustration. Any supported pathogenicity score can be specified through `FUNC_SCORE` using the `SCORE_THRESHOLD` format.


Non-loss-of-function variants pass when they are classified as nonsynonymous SNVs and the selected pathogenicity score is greater than the specified threshold. Candidate loss-of-function variants (`splicing`, `stoploss`, `stopgain`, `frameshift_deletion`, and `frameshift_insertion`) pass only when `LOFTEE_annotation` is `HC` (high confidence); the pathogenicity score is not used for them. Low-confidence (`LC`) and unannotated (`.`) candidate loss-of-function variants do not pass. For internal variants, LOFTEE annotations are obtained from the corresponding chromosome-specific gnomAD annotation file.

## Preparing the RV-EXCALIBER scripts

### ANNOVAR databases

Install ANNOVAR and prepare the following GRCh38 databases in its humandb directory if they are not already installed. Replace the example path with your actual installation path.

```bash
annovar="/genetics/tools/annovar"

mkdir -p "$annovar/humandb"

for db in refGene gnomad41_genome dbnsfp42a; do
    perl "$annovar/annotate_variation.pl" -buildver hg38 -downdb -webfrom annovar "$db" "$annovar/humandb/"
done
```

### Configure the execution script

Edit the PREPARING THE SCRIPT section of `exec_gen_RV_matrix.clean.sh`:

```bash
path_to_rvexcaliber="/genetics/RV-EXCALIBER_v21"
annovar="/genetics/tools/annovar"
plink="/genetics/tools/plink2"
bedtools="/genetics/tools/bedtools2/bin/intersectBed"

indir_controls="/genetics/inData/controls"
indir_cases="/genetics/inData/cases"

internal_dataset_controls="example_controls"
internal_dataset_cases="example_cases"

outdir="/genetics/outData"

gnomAD_MAF_threshold=0.001
internal_MAF_threshold=0.01
FUNC_SCORE="RovHer_0.15"
eth="nfe"
coverage="hcc"

max_jobs=8
```

Replace paths and dataset names, select appropriate filter settings and ancestry comparator, and set concurrency to suit available resources. Use separate output directories when repeating an analysis with a different `internal_MAF_threshold`, as this threshold is not included in the output file tag.

Ensure that the compressed exclusion BED, all FILTER files and the required ANNOVAR databases are present.

The executor receives its tool paths as arguments; its header does not need editing.

## Running the RV-EXCALIBER scripts

After configuration, run the caller:

```bash
cd /genetics/RV-EXCALIBER_v21/scripts/shell

nohup bash exec_gen_RV_matrix.clean.sh > exec_gen_RV_matrix.clean.log 2>&1 &
```

The caller coordinates the four runs described in the input definitions. Each stage must complete for all 22 chromosomes before the next begins. Ranking and synonymous calibration file paths are supplied automatically.

Per-chromosome logs are saved under `${outdir}/logs/`.

## Expected outputs from the RV-EXCALIBER scripts

The pipeline generates variant annotations, filtered variant lists, internal and external rare-variant burden matrices, and gene-based association statistics.

The following examples use gnomAD MAF 0.001, RovHer_0.15, nfe and hcc.

| Run | Dataset | Main association output |
| --- | --- | --- |
| 1 | Controls, synonymous | iCFadjust |
| 2 | Cases, synonymous | iCFgCFadjust |
| 3 | Controls, functional | iCFadjust |
| 4 | Cases, functional | iCFgCFadjust and iCFgCFtau2adjust |

Example association filenames:

```text
rvexcaliber_example_controls_SummaryAssociations_0.001_SYN_0_nfe_hcc_iCFadjust_rvexcaliber_base.txt
rvexcaliber_example_cases_SummaryAssociations_0.001_SYN_0_nfe_hcc_iCFgCFadjust_rvexcaliber_base.txt
rvexcaliber_example_controls_SummaryAssociations_0.001_RovHer_0.15_nfe_hcc_iCFadjust_rvexcaliber_base.txt
rvexcaliber_example_cases_SummaryAssociations_0.001_RovHer_0.15_nfe_hcc_iCFgCFadjust_rvexcaliber_base.txt
rvexcaliber_example_cases_SummaryAssociations_0.001_RovHer_0.15_nfe_hcc_iCFgCFtau2adjust_rvexcaliber_base.txt
```

The association script also provides the following outputs where applicable:

| Output identifier | Format | Description |
| --- | --- | --- |
| SummaryAssociations_allele_filter | TXT | Association results after the gnomAD allele-count filter |
| GenomicInflationFactor_allele_filter | TXT | Median and 95th-percentile genomic inflation diagnostics |
| QQPlot_allele_filter | PNG | Quantile-quantile plot |
| MountainPlot | PNG | Cumulative differences between observed and expected allele counts following iCF and iCF + gCF adjustment |
| tau2 | TXT | Estimated synonymous calibration variance (tau2), associated standard error, mean bias (mu), and calibration diagnostics |

The tau2-adjusted association file includes the observed and adjusted expected allele counts, odds ratio, log effect estimate, standard-error estimates, and P-values before and after tau2 calibration.

## A note on result interpretation
The genomic inflation factor (GIF) measures the calibration of the distribution of the observed P-values to a null uniform distribution of P-values. While GIF values closer to 1 are desired, the extent of the calibration is largely a function of sample size, variant filtering criteria, and the comparator gnomAD ethnicity.

Therefore, if your internal testing dataset has a small sample size (i.e. n < 500), is filtered against stringent gnomAD MAF and/or pathogenicity score and thresholds, or is assessed against a more genetically diverse ethnic group in gnomAD, then the RV-EXCALIBER rare variant association test will be inherently underpowered, which will result in deflation of the GIF.

## Contact information
Any queries pertaining to the RV-EXCALIBER scripts or methodological framework can be addressed to either:
**Ricky Lali (lalir@mcmaster.ca)** or **Guillaume Paré (pareg@mcmaster.ca)**

## Citation

### _Nature Communications_
[Lali, R., Chong, M., Omidi, A. et al. Calibrated rare variant genetic risk scores for complex disease prediction using large exome sequence repositories. Nat Commun 12, 5852 (2021). https://doi.org/10.1038/s41467-021-26114-0](https://www.nature.com/articles/s41467-021-26114-0#citeas)

 ### Original software archive
 [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.5104893.svg)](https://doi.org/10.5281/zenodo.5104893)
