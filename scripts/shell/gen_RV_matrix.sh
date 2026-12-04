#!/bin/bash

#===============================================================================================================================
# Title: get_RVBurdenMatrix_internal_rvexcaliber.clean.sh
# Generate a rare variant burden matrix for your internal testing and/or ranking dataset using user defined gnomAD MAF, internal
# MAF, and MCAP thresholds
#
# Migrated for hg38 + gnomAD v4.1 genomes.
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
# ESSENTIAL DEPENDENCIES:

# 1. ANNOVAR (version release: 2019-10-24)
# reference: Wang K, Li M, Hakonarson H. ANNOVAR: functional annotation of
#            genetic variants from high-throughput sequencing data. Nucleic Acids Res.
#            2010;38(16):e164. doi:10.1093/nar/gkq603

# 2. plink version 1.9;
# reference: Chang CC, Chow CC, Tellier LC, Vattikuti S, Purcell SM, Lee JJ.
#            Second-generation PLINK: rising to the challenge of larger and
#            richer datasets. Gigascience. 2015;4(1):7.
#            doi:10.1186/s13742-015-0047-8

# 3. bedtools version 2.25.0 or later;
# reference: Quinlan AR and Hall IM, 2010. BEDTools: a flexible suite of
#            utilities for comparing genomic features. Bioinformatics. 26, 6,
#            pp. 841–842)
#===============================================================================================================================




#-------------------------------------------------------------------------------------------------------------------------------
#	EXPLANATION OF INPUT ARGUMENTS:
#-------------------------------------------------------------------------------------------------------------------------------

# indir

# Description:     full path to the directory containing the input binary plink files (.bed, .fam, .bim)

# Expected input:  character input

#-------------------------------------------------------------------------------------------------------------------------------

# outdir

# Description:     full path to the directory to where all output files will be directed

# Expected input:  character input

#-------------------------------------------------------------------------------------------------------------------------------

# internal_dataset

# Description:     name of the binary plink files for your internal ** testing ** or ** ranking ** dataset (i.e. identical to
#                  what is specified with the plink --bfile or --out commands)

# Expected input:  character input

# Notes:           all output files will be named using the 'internal_dataset' variable

#-------------------------------------------------------------------------------------------------------------------------------

# gnomAD_MAF_threshold

# Description:     upper-limit minor allele frequency threshold from ** gnomAD ** used to filter variants

# Expected input:  comma separated numeric value for multiple thresholds (e.g. 0.001,0.01)

#                  OR

#                  single numeric value for a single threshold (e.g. 0.001)

# Notes:           The gnomAD minor allele frequency thresholds must be greater than 1e-05 and less than 1

#-------------------------------------------------------------------------------------------------------------------------------

# internal_MAF_threshold

# Description:     upper-limit minor allele frequency threshold from your testing or ranking dataset used to filter variants

# Expected input:  single numeric value for a single threshold (e.g. 0.001)

# Notes:           if your internal dataset has a small sample size (typically < 1000), the 'internal_MAF_threshold' should
#                  be higher than the 'gnomAD_MAF_threshold'

#-------------------------------------------------------------------------------------------------------------------------------

# FUNC_SCORE

# Description:     functional/pathogenicity score and lower-limit threshold used
#                  to select qualifying non-loss-of-function variants

# Expected input:  one SCORE_THRESHOLD token, for example:
#                  MCAP_0.025
#                  REVEL_0.7
#                  PrimateAI3D_0.5
#                  CADDphred_20
#                  RovHer_0.5

#                  OR

#                  SYN_0: select synonymous SNVs only (the threshold must be 0; it is not used). All other variant classes
#                  (missense, LoF, splicing, indels) are excluded. Must be the only FUNC_SCORE token.

#-------------------------------------------------------------------------------------------------------------------------------

# eth

# Description:     ethnic group of the comparator gnomAD frequency you selected in the
#                  get_RVBurdenMatrix_internal_rvexcaliber.clean.sh script

# Expected input:  character input, can be one of < "nfe", "afr", "sas", "eas", "amr" >
#                  "nfe" = non-Finnish Euroepean, "afr" = African, "sas" = South Asian, "eas" = East Asian; "amr" = Latino

#                  OR

#                  If you selected multiple 'eth' variables to generate a weighted comparator gnomAD allele frequency,
#                  please separate the variables and their percentage weights with with an underscore (e.g. "nfe90_afr10")

# Notes:           gene-based gnomAD allele counts will be calculated based on the selected comparator ethnic group in gnomAD

#-------------------------------------------------------------------------------------------------------------------------------

# coverage

# Description:     conduct site-based intersection of input internal_dataset with high coverage coding (hcc) regions in gnomAD

# Expected input:  can be one of < "hcc", "rcc" >
#                  "hcc" = high-coverage coding; "rcc" = regular-coverage coding

# Notes:           high coverage coding regions are defined as sites in gnomAD that have at least 10X coverage in at least 90% of individuals

#-------------------------------------------------------------------------------------------------------------------------------

# chr

# Description:     chromosome number of the input internal dataset (this script runs on a per-chromosome basis)

# Expected input:  whole-number integer from 1 to 22, without the "chr" prefix (e.g. 19)

# Notes:           used to select the per-chromosome gnomAD filter file and the RovHer/PrimateAI3D score files

#-------------------------------------------------------------------------------------------------------------------------------

# adjust_type

# Description:     type of adjustment applied to the gnomAD counts in the genome-wide association test
#                  (run once all 22 chromosomes of the dataset are complete)

# Expected input:  character input, one of < "iCFadjust", "fulladjust" >
#                  "iCFadjust"  = controls: iCF-adjusted gnomAD counts and summary associations (no allele filter or plots)
#                  "fulladjust" = cases: iCF, then gCF (genes binned by the controls in ranking_file; gCF per bin calculated from the case counts)

# Notes:           controls must be run first (iCFadjust); their summary association file is the ranking_file for the cases
#                  Run order (adjust_type / FUNC_SCORE -> ranking_file, syn_file):
#                    1. controls  iCFadjust  / SYN_0       -> NA, NA
#                    2. cases     fulladjust / SYN_0       -> control file from 1, NA
#                    3. controls  iCFadjust  / score mask  -> NA, NA
#                    4. cases     fulladjust / score mask  -> control file from 3, case file from 2
#                  The allele filter is applied only in run 4 (fulladjust with a score FUNC_SCORE)

#-------------------------------------------------------------------------------------------------------------------------------

# ranking_file

# Description:     control (ranking) iCFadjust summary association file used to calculate the gCF

# Expected input:  "NA" when adjust_type = "iCFadjust"; full path to the control file when adjust_type = "fulladjust"
#                  (i.e. ${outdir}/rvexcaliber_<control dataset>_SummaryAssociations_<tag>_iCFadjust_rvexcaliber_base.txt)

#-------------------------------------------------------------------------------------------------------------------------------

# syn_file

# Description:     case summary association file from the synonymous (FUNC_SCORE = SYN_0) run, i.e. the technical
#                  (non-pathogenic) error, used in the case association test with the pathogenicity FUNC_SCORE

# Expected input:  "NA" when adjust_type = "iCFadjust" (controls) or FUNC_SCORE = "SYN_0" (the run that creates it);
#                  full path to the case SYN_0 summary association file when adjust_type = "fulladjust" with a score FUNC_SCORE

#-------------------------------------------------------------------------------------------------------------------------------

# path_to_rvexcaliber

# Description:     full path to the cloned RV-EXCALIBER directory (all resource directories are derived from it)

# Expected input:  character input, e.g. "/genetics/rvexcaliber"

#-------------------------------------------------------------------------------------------------------------------------------

# annovar

# Description:     full path to the directory containing the ANNOVAR perl scripts (version release: 2019-10-24)

# Expected input:  character input, e.g. "/genetics/tools/annovar"

# Notes:           the following annotation databases must be in ${annovar}/humandb/:
#                  perl ${annovar}/annotate_variation.pl -buildver hg38 -downdb -webfrom annovar refGene ${annovar}/humandb/
#                  perl ${annovar}/annotate_variation.pl -buildver hg38 -downdb -webfrom annovar gnomad41_genome ${annovar}/humandb/
#                  perl ${annovar}/annotate_variation.pl -buildver hg38 -downdb -webfrom annovar dbnsfp42a ${annovar}/humandb/

#-------------------------------------------------------------------------------------------------------------------------------

# plink

# Description:     full path to the plink command-line executable

# Expected input:  character input, e.g. "/genetics/tools/plink2"

#-------------------------------------------------------------------------------------------------------------------------------

# bedtools

# Description:     full path to the 'intersectBed' command-line executable from bedtools (version 2.25.0 or later)

# Expected input:  character input, e.g. "/genetics/tools/bedtools2/bin/intersectBed"

# Notes:           required for every run: the difficult-region filter always uses it, and the "hcc" coverage step also does

#-------------------------------------------------------------------------------------------------------------------------------


#-------------------------------------------------------------------------------------------------------------------------------
# Directory and naming variables
#-------------------------------------------------------------------------------------------------------------------------------

indir=$1
outdir=$2
internal_dataset=$3


#-------------------------------------------------------------------------------------------------------------------------------
# Filter variables
#-------------------------------------------------------------------------------------------------------------------------------

gnomAD_MAF_threshold=$4
internal_MAF_threshold=$5
FUNC_SCORE=$6
eth=$7
coverage=$8


#-------------------------------------------------------------------------------------------------------------------------------
# Miscellaneous variables
#-------------------------------------------------------------------------------------------------------------------------------

chr=$9
adjust_type=${10}
ranking_file=${11}
syn_file=${12}
tag=${gnomAD_MAF_threshold}_${FUNC_SCORE}_${eth}_${coverage}

#-------------------------------------------------------------------------------------------------------------------------------
# Tool and resource paths (arguments 13-16; checked below, after the argument number check)
#-------------------------------------------------------------------------------------------------------------------------------

path_to_rvexcaliber=$(echo ${13} | sed 's/\/$//g')
annovar=$(echo ${14} | sed 's/\/$//g')
plink=${15}
bedtools=${16}

# Defaulted directories (must come after path_to_rvexcaliber is set)
scripts="${path_to_rvexcaliber}/scripts"
gnomAD="${path_to_rvexcaliber}/gnomAD_41_genomes_hg38"
gnomAD_filter="${path_to_rvexcaliber}/gnomAD_41_genomes_hg38_filter"
gnomAD_coverage="${path_to_rvexcaliber}/gnomAD_41_genomes_hg38_coverage"
SCORE_BASE="${path_to_rvexcaliber}/pathogenicity_score_sources"


#-------------------------------------------------------------------------------------------------------------------------------
# Default changes and variables
#-------------------------------------------------------------------------------------------------------------------------------

indir=$(echo ${indir} | sed 's/\/$//g')
outdir=$(echo ${outdir} | sed 's/\/$//g')

reference="hg38"


# Script start


# Check 'user entered' input variables


if [[ $# = 16 ]]; then

    # Check the tool and resource paths (arguments 13-16)

    if [[ ! -d ${path_to_rvexcaliber} ]]; then

        echo -e "\n"
        echo "Error: The full path to the RV-EXCALIBER directory (i.e. 'path_to_rvexcaliber') does not exist: ${path_to_rvexcaliber}"
        echo "See 'Explanation of input arguments' for further information"
        exit 1

    elif [[ ! -d ${annovar} ]]; then

        echo -e "\n"
        echo "Error: The full path to the ANNOVAR directory (i.e. 'annovar') does not exist: ${annovar}"
        echo "See 'Explanation of input arguments' for further information"
        exit 1

    elif [[ ! -f ${plink} ]]; then

        echo -e "\n"
        echo "Error: The full path to the plink command-line executable (i.e. 'plink') does not exist: ${plink}"
        echo "See 'Explanation of input arguments' for further information"
        exit 1

    elif [[ ! -f ${bedtools} ]]; then

        echo -e "\n"
        echo "Error: The full path to the bedtools 'intersectBed' command-line executable (i.e. 'bedtools') does not exist: ${bedtools}"
        echo "See 'Explanation of input arguments' for further information"
        exit 1

    fi

    if [[ -f ${indir}/${internal_dataset}.bed ]] && [[ -f ${indir}/${internal_dataset}.bim ]] && [[ -f ${indir}/${internal_dataset}.fam ]]; then

        dig='^[0-9]+(\.[0-9]+)?$'
        digw='^[0-9]+$'

        # Check variables for gnomAD MAF thresholds

        gnomAD_MAF_ge_lim=$(echo ${gnomAD_MAF_threshold} | awk '$1>=1' | awk 'END { print NR}')

        gnomAD_MAF_le_lim=$(echo ${gnomAD_MAF_threshold} | awk '$1<1e-05' | awk 'END { print NR}')

       # Check variables for internal MAF thresholds

        internal_MAF_ge_lim=$(echo ${internal_MAF_threshold} | awk '$1>=1' | awk 'END { print NR}')

        internal_MAF_le_lim=$(echo ${internal_MAF_threshold} | awk '$1<1e-05' | awk 'END { print NR}')

        # Check variables for FUNC_SCORE (SCORE_THRESHOLD, e.g. RovHer_0.15, or SYN_0)

        FUNC_SCORE_count=$(echo ${FUNC_SCORE} | awk -F"_" '{ print NF }')

        FUNC_SCORE_name=$(echo ${FUNC_SCORE} | awk -F"_" '{ print $1 }')

        FUNC_SCORE_threshold=$(echo ${FUNC_SCORE} | awk -F"_" '{ print $2 }')


        # Check variables for gnomAD ethnicity

        eth_count=$(echo ${eth} | awk -F"_" '{for(i=1;i<=NF;i++) print $i}' | awk 'END { print NR }')

        eth_check=$(echo ${eth} | awk -F"_" '{for(i=1;i<=NF;i++) print $i}' | sed 's/[^a-z]*//g' | grep -Ewc "nfe|afr|sas|eas|amr")

        eth_num_check=$(echo ${eth} | awk -F"_" '{for(i=1;i<=NF;i++) print $i}' | sed 's/[^0-9.]*//g' | awk 'NF>0' | awk 'END { print NR}')

        eth_num_sum=$(echo ${eth} | awk -F"_" '{for(i=1;i<=NF;i++) print $i}' | sed 's/[^0-9.]*//g' | awk '{ sum += $1} END { print sum}')

        if [[ ! ${gnomAD_MAF_threshold} =~ ${dig} ]]; then

            echo -e "\n"
            echo "Error: Ensure that the gnomAD MAF threshold (i.e. 'gnomAD_MAF_threshold') is a single numeric value"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${gnomAD_MAF_ge_lim} -ge 1 ]]; then

            echo -e "\n"
            echo "Error: Ensure that the gnomAD MAF threshold (i.e. 'gnomAD_MAF_threshold') is less than 1"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${gnomAD_MAF_le_lim} -ge 1 ]]; then

            echo -e "\n"
            echo "Error: Ensure that the gnomAD MAF threshold (i.e. 'gnomAD_MAF_threshold') is greater than 1e-05"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ! ${internal_MAF_threshold} =~ ${dig} ]]; then

            echo -e "\n"
            echo "Error: Ensure that the internal MAF threshold (i.e. 'internal_MAF_threshold') is a single numeric value"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${internal_MAF_ge_lim} -ge 1 ]]; then

            echo -e "\n"
            echo "Error: Ensure that the internal MAF threshold (i.e. 'internal_MAF_threshold') is less than 1"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${internal_MAF_le_lim} -ge 1 ]]; then

            echo -e "\n"
            echo "Error: Ensure that the internal MAF threshold (i.e. 'internal_MAF_threshold') is greater than 1e-05"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${FUNC_SCORE_count} -ne 2 ]]; then

            echo -e "\n"
            echo "Error: Ensure that FUNC_SCORE is a single SCORE_THRESHOLD entry separated by one underscore (e.g. RovHer_0.15 or SYN_0)"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ! ${FUNC_SCORE_name} =~ ^(MCAP|CADDphred|REVEL|PrimateAI3D|RovHer|SYN)$ ]]; then

            echo -e "\n"
            echo "Error: Ensure that the FUNC_SCORE score name is one of < MCAP, CADDphred, REVEL, PrimateAI3D, RovHer, SYN >"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ! ${FUNC_SCORE_threshold} =~ ${dig} ]]; then

            echo -e "\n"
            echo "Error: Ensure that the FUNC_SCORE threshold is a single numeric value"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${FUNC_SCORE_name} = "SYN" ]] && [[ ! ${FUNC_SCORE_threshold} = "0" ]]; then

            echo -e "\n"
            echo "Error: Ensure that the FUNC_SCORE threshold is 0 when the score name is SYN (i.e. SYN_0)"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${eth_count} -ne ${eth_check} ]]; then

            echo -e "\n"
            echo "Error: Ensure that the comparator gnomAD ethnicity variable (i.e. 'eth') is one of < "nfe", "afr", "sas", "eas", "amr" >"
            echo "or"
            echo "If you wish to generate a weighted comparator gnomAD allele frequency based on 2 or more individual 'eth' variables, please ensure they are separated by an underscore (_)"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${eth_count} -gt 1 ]] && [[ ${eth_check} -ne ${eth_num_check} ]]; then

            echo -e "\n"
            echo "If you wish to generate a weighted comparator gnomAD allele frequency based on 2 or more individual comparator gnomAD ethnicity variables (i.e. 'eth'), please ensure there is a percentage weight is assigned to each 'eth' variable"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${eth_count} -gt 1 ]] && [[ ${eth_num_sum} -ne 100 ]]; then

            echo -e "\n"
            echo "Error: If you wish to generate a weighted comparator gnomAD allele frequency based on 2 or more individual comparator gnomAD ethnicity variables (i.e. 'eth'), please ensure that their corresponding percentage weights add to 100"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ! ${coverage} = "hcc" ]] && [[ ! ${coverage} = "rcc" ]]; then

            echo -e "\n"
            echo "Error: Ensure that the 'site-based intersection' variable (i.e. 'coverage') is one of < "hcc" or "rcc" >"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ! ${chr} =~ ${digw} ]] || [[ ${chr} -lt 1 ]] || [[ ${chr} -gt 22 ]]; then

            echo -e "\n"
            echo "Error: Ensure that the chromosome number (i.e. 'chr') is a single integer from 1 to 22, without the 'chr' prefix"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ! ${adjust_type} = "iCFadjust" ]] && [[ ! ${adjust_type} = "fulladjust" ]]; then

            echo -e "\n"
            echo "Error: Ensure that the type of adjustment (i.e. 'adjust_type') is one of < "iCFadjust" or "fulladjust" >"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${adjust_type} = "iCFadjust" ]] && [[ ! ${ranking_file} = "NA" ]]; then

            echo -e "\n"
            echo "Error: Ensure that the ranking file (i.e. 'ranking_file') is NA when adjust_type = iCFadjust (controls)"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${adjust_type} = "fulladjust" ]] && [[ ! -f ${ranking_file} ]]; then

            echo -e "\n"
            echo "Error: adjust_type = fulladjust requires the control (ranking) iCFadjust summary association file (i.e. 'ranking_file'); not found: ${ranking_file}"
            echo "Please run the controls with adjust_type = iCFadjust first"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${adjust_type} = "iCFadjust" || ${FUNC_SCORE} = "SYN_0" ]] && [[ ! ${syn_file} = "NA" ]]; then

            echo -e "\n"
            echo "Error: Ensure that the synonymous file (i.e. 'syn_file') is NA when adjust_type = iCFadjust (controls) or FUNC_SCORE = SYN_0"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ${adjust_type} = "fulladjust" ]] && [[ ! ${FUNC_SCORE} = "SYN_0" ]] && [[ ! -f ${syn_file} ]]; then

            echo -e "\n"
            echo "Error: adjust_type = fulladjust with a pathogenicity FUNC_SCORE requires the case SYN_0 summary association file (i.e. 'syn_file'); not found: ${syn_file}"
            echo "Please run the cases with FUNC_SCORE = SYN_0 first"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        elif [[ ! -d ${outdir} ]]; then

            echo -e "\n"
            echo "Error: output directory (i.e. 'outdir' does not exist)"
            echo "See 'Explanation of input arguments' for further information"
            exit 1

        else

            echo -e "\n"
            echo "Input variables successfully entered. Proceeding..."
            sleep 2s

        fi

        # From here on, stop the whole run if any step fails (replaces stop_if_error)
        set -eou pipefail


        # Post check variable assignments

        if [[ ${eth_count} -eq 1 ]]; then

            eth=$(echo ${eth} | sed 's/[^a-z]*//g')

        fi

        # Re-assign ID column in .bim file for the internal testing or ranking
        # dataset

        function convert_bim {(
          set -eou pipefail
          awk 'BEGIN { FS=OFS="\t" } {
              $2=$1":"$4":"$6":"$5
          }1' ${indir}/${internal_dataset}.bim > ${outdir}/${internal_dataset}_re.bim
          cp -r ${indir}/${internal_dataset}.bed ${outdir}/${internal_dataset}_re.bed
          cp -r ${indir}/${internal_dataset}.fam ${outdir}/${internal_dataset}_re.fam
        )}
        convert_bim


        # For all variants that are mutually observed in the internal
        # testing/ranking dataset and gnomAD, remove those that do not have a
        # FILTER status of PASS in gnomAD


        function gnomAD_PASS_crossref {(
            set -eou pipefail
            echo -e "\n"
            echo "Cross-referencing variants with gnomAD PASS sites"
            rm -f ${outdir}/${internal_dataset}_preprocessed.bed
            rm -f ${outdir}/${internal_dataset}_preprocessed.bim
            rm -f ${outdir}/${internal_dataset}_preprocessed.fam
            # Remove the temporary files (the _re copies from convert_bim and the unzipped gnomAD FILTER file) when this function exits, even on failure
            trap 'rm -f ${outdir}/${internal_dataset}_sites.txt ${outdir}/${internal_dataset}_re.bed ${outdir}/${internal_dataset}_re.bim ${outdir}/${internal_dataset}_re.fam ${outdir}/${internal_dataset}_gnomAD_PASS_extract ${outdir}/${internal_dataset}_gnomAD_41_filter.txt' EXIT
            # Unzip this chromosome's gnomAD FILTER file into a dataset-specific copy (cases and controls jobs share outdir)
            gzip -dc ${gnomAD_filter}/chr${chr}_gnomAD_41_filter.txt.gz > ${outdir}/${internal_dataset}_gnomAD_41_filter.txt
            # Print ID column and remove asterisk alleles (if any)
            awk '{
                if (($5!="*") && ($6!="*"))
                    print $2
            }' ${outdir}/${internal_dataset}_re.bim > ${outdir}/${internal_dataset}_sites.txt
            # Keep only sites that are PASS in gnomAD (sites not observed in gnomAD are labelled Not_obs and dropped)
            awk 'NR==FNR {
                 FILTER[$1]=$2; next
            }
            {
                print $0, ($1 in FILTER ? FILTER[$1] : "Not_obs")
            }' ${outdir}/${internal_dataset}_gnomAD_41_filter.txt ${outdir}/${internal_dataset}_sites.txt |
            grep -Ew "PASS" |
            awk '{
                print $1
            }' > ${outdir}/${internal_dataset}_gnomAD_PASS_extract
            ${plink} --silent \
            --bfile ${outdir}/${internal_dataset}_re \
            --extract ${outdir}/${internal_dataset}_gnomAD_PASS_extract \
            --keep-allele-order \
            --make-bed \
            --out ${outdir}/${internal_dataset}_preprocessed
        )}
        gnomAD_PASS_crossref


        # Intersect regions in the internal testing or ranking dataset with the
        # high coverage coding regions in gnomAD


        function coverage {(
            set -eou pipefail
            if [[ ! ${coverage} = "hcc" ]]; then
                echo -e "\n"
                echo "No coverage intersection selected. Will not intersect ${internal_dataset} with gnomAD high coverage coding regions"
                sleep 2s
            else
                echo -e "\n"
                echo "Intersecting ${internal_dataset} with gnomAD high coverage coding regions"
                sleep 2s
                # Remove the temporary files and leftover *_coverage_complete* plink files (e.g. .log) when this function exits
                trap 'rm -f ${outdir}/${internal_dataset}_preprocessed_hold.bed ${outdir}/${internal_dataset}_gnomAD_coverage_extract ${outdir}/${internal_dataset}_*preprocessed_coverage_complete*' EXIT
                awk '{
                    print $2
                }' ${outdir}/${internal_dataset}_preprocessed.bim |
                awk -F":" '{
                    print $1"\t"$2"\t"$2"\t"$0
                }' > ${outdir}/${internal_dataset}_preprocessed_hold.bed
                ${bedtools} \
                -a ${gnomAD_coverage}/ALL_CHROM_CDS_refGene_canonical_transcripts_high_cov_conf_gnomad.genomes.r3.0.1.0.9_10X_coverage.bed \
                -b ${outdir}/${internal_dataset}_preprocessed_hold.bed \
                -wb |
                cut -f 10 - |
                awk -F":" '!seen[$1,$2,$3,$4]++' > ${outdir}/${internal_dataset}_gnomAD_coverage_extract
                ${plink} --silent \
                --bfile ${outdir}/${internal_dataset}_preprocessed \
                --extract ${outdir}/${internal_dataset}_gnomAD_coverage_extract \
                --keep-allele-order \
                --make-bed \
                --out ${outdir}/${internal_dataset}_preprocessed_coverage_complete
                # Rename *_preprocessed_coverage_complete.bed, .bim, and .fam
                # back to *_preprocessed.bed, .bim, and .fam, respectively.
                mv ${outdir}/${internal_dataset}_preprocessed_coverage_complete.bed ${outdir}/${internal_dataset}_preprocessed.bed
                mv ${outdir}/${internal_dataset}_preprocessed_coverage_complete.bim ${outdir}/${internal_dataset}_preprocessed.bim
                mv ${outdir}/${internal_dataset}_preprocessed_coverage_complete.fam ${outdir}/${internal_dataset}_preprocessed.fam
            fi
        )}
        coverage

        # no-difficult-regions: remove union difficult-region variants from the internal data, using
        # the same bed and the same [Pos-1, Pos) representation applied to the
        # gnomAD genomes pruned files, so identical variants are removed from
        # both the observed (internal) and expected (gnomAD) sides.

        nohp_filter_bed_dir="${path_to_rvexcaliber}/exclusion_beds_hg38"

        # The repository stores the difficult-region BED in compressed form.
        # Create a temporary uncompressed copy only while this filter runs.
        nohp_filter_bed_gz="${nohp_filter_bed_dir}/union_alldifficultregions.bed6.gz"

        function nohp_filter {(
            set -eou pipefail
            nohp_filter_bed_tmp="${outdir}/${internal_dataset}_union_alldifficultregions.bed6"
            # Remove the temporary uncompressed BED, the temporary files and leftover *_excl_complete* plink files
            # (e.g. .log) when the filter exits (one EXIT trap per subshell, so all files are listed here)
            trap 'rm -f "${nohp_filter_bed_tmp}" ${outdir}/${internal_dataset}_preprocessed_excl_hold.bed ${outdir}/${internal_dataset}_excl_drop_extract ${outdir}/${internal_dataset}_*preprocessed_excl_complete*' EXIT
            if [[ ! -s "${nohp_filter_bed_gz}" ]]; then
                echo "Error: Compressed difficult-region BED resource not found:"
                echo "${nohp_filter_bed_gz}"
                exit 1
            fi
            echo "Temporarily decompressing difficult-region BED resource"
            gzip -dc "${nohp_filter_bed_gz}" > "${nohp_filter_bed_tmp}"
            echo -e "\n"
            echo "Removing union difficult-region variants from ${internal_dataset}"
            sleep 2s
            awk '{
                print $2
            }' ${outdir}/${internal_dataset}_preprocessed.bim |
            awk -F":" '{
                print $1"\t"$2-1"\t"$2"\t"$0
            }' > ${outdir}/${internal_dataset}_preprocessed_excl_hold.bed
            # Same layout as coverage(): -a regions, -b variants, -wb, then cut the
            # variant ID (bed6 regions + 4 variant columns -> column 10). Here the
            # overlapping variants are the ones to REMOVE, hence --exclude below.
            # Variant intervals stay [Pos-1, Pos) to match the gnomAD side.
            ${bedtools} \
            -a ${nohp_filter_bed_tmp} \
            -b ${outdir}/${internal_dataset}_preprocessed_excl_hold.bed \
            -wb |
            cut -f 10 - |
            awk -F":" '!seen[$1,$2,$3,$4]++' > ${outdir}/${internal_dataset}_excl_drop_extract
            ${plink} --silent \
            --bfile ${outdir}/${internal_dataset}_preprocessed \
            --exclude ${outdir}/${internal_dataset}_excl_drop_extract \
            --keep-allele-order \
            --make-bed \
            --out ${outdir}/${internal_dataset}_preprocessed_excl_complete
            mv ${outdir}/${internal_dataset}_preprocessed_excl_complete.bed ${outdir}/${internal_dataset}_preprocessed.bed
            mv ${outdir}/${internal_dataset}_preprocessed_excl_complete.bim ${outdir}/${internal_dataset}_preprocessed.bim
            mv ${outdir}/${internal_dataset}_preprocessed_excl_complete.fam ${outdir}/${internal_dataset}_preprocessed.fam
        )}
        nohp_filter


# Generate ANNOVAR-ready file

# ----------------------------
# ANNOVAR (hg38 + gnomAD v4.1)
# ----------------------------

reference="hg38"

function prep_for_annovar {(
    set -eou pipefail
    rm -f ${outdir}/${internal_dataset}.annovarInput*
    echo -e "\n"
    echo "Initiating refGene, gnomAD v4.1 exome, and dbNSFP annotations for ${internal_dataset}"
    awk 'BEGIN {FS=OFS="\t"} {
        print $1, $4, $4, $6, $5
    }' ${outdir}/${internal_dataset}_preprocessed.bim |
    awk 'BEGIN {FS=OFS="\t"} {
        if (length($4) > length($5)) $3=$3+(length($4)-length($5))
    }1' > ${outdir}/${internal_dataset}.annovarInput
)}
prep_for_annovar

# ------------------------------------------------------------------------------------------------------------------
# Annotate variants in the internal testing or ranking dataset with
# refGene, gnomAD v4.1 exome, and dbNSFP (hg38).
# ------------------------------------------------------------------------------------------------------------------

function annovar_annotation {(
    set -eou pipefail
    rm -f ${outdir}/${internal_dataset}.${reference}_multianno*
    perl ${annovar}/table_annovar.pl \
        -buildver hg38 \
        ${outdir}/${internal_dataset}.annovarInput \
        -remove \
        -protocol refGene,gnomad41_genome,dbnsfp42a \
        -operation g,f,f \
        -nastring . \
        -polish \
        ${annovar}/humandb/ \
        -out ${outdir}/${internal_dataset}
    gzip -f ${outdir}/${internal_dataset}.annovarInput
)}
annovar_annotation


function add_pathogenicity_score_columns {(
    set -eou pipefail
    echo -e "\n"
    echo "Appending RovHer, PrimateAI3D, and LOFTEE annotations to the ANNOVAR multianno file for chr${chr}"
    MULTIANNO="${outdir}/${internal_dataset}.${reference}_multianno.txt"
    ROVHER_GZ="${SCORE_BASE}/RovHer_derived_key_score/chr${chr}_RovHer.key_score.sorted.tsv.gz"
    PRIMATEAI3D_GZ="${SCORE_BASE}/PrimateAI3D_derived_key_score/chr${chr}_PrimateAI3D.key_score.sorted.tsv.gz"
    LOFTEE_GZ="${gnomAD}/${chr}_gnomAD_41_pruned_annotation_for_R_input_${coverage}.update3.txt.gz"
    ROVHER_TMP="${outdir}/${internal_dataset}_chr${chr}_RovHer.key_score.tsv"
    PRIMATEAI3D_TMP="${outdir}/${internal_dataset}_chr${chr}_PrimateAI3D.key_score.tsv"
    LOFTEE_TMP="${outdir}/${internal_dataset}_chr${chr}_gnomAD_LOFTEE.txt"
    # Remove the temporary uncompressed files when the function exits.
    trap 'rm -f "${ROVHER_TMP}" "${PRIMATEAI3D_TMP}" "${LOFTEE_TMP}"' EXIT
    for F in "${MULTIANNO}" "${ROVHER_GZ}" "${PRIMATEAI3D_GZ}" "${LOFTEE_GZ}"; do
        if [[ ! -s "${F}" ]]; then
            echo "Error: Required file not found:"
            echo "${F}"
            #exit 1
        fi
    done
    gzip -dc "${ROVHER_GZ}" > "${ROVHER_TMP}"
    gzip -dc "${PRIMATEAI3D_GZ}" > "${PRIMATEAI3D_TMP}"
    gzip -dc "${LOFTEE_GZ}" > "${LOFTEE_TMP}"
    # Score files:     chr:pos:ref:alt <tab> score (no header)
    # gnomAD LOFTEE:   Chr, Pos, Ref, Alt are tab-separated columns 1-4; LOFTEE_annotation is column 20 (with header)
    # Multianno:       Chr, Start, End, Ref, Alt are tab-separated columns 1, 2, 4, 5
    # All lookups use the same chr:pos:ref:alt key.
    awk 'BEGIN { FS=OFS="\t" }
    FILENAME==ARGV[1] {
        ROVHER[$1]=$2; next
    }
    FILENAME==ARGV[2] {
        PRIMATEAI3D[$1]=$2; next
    }
    FILENAME==ARGV[3] {
        if (FNR==1) next
        LOFTEE[$1":"$2":"$3":"$4]=$20; next
    }
    FNR==1 {
        print $0, "RovHer_score", "PrimateAI3D_score", "LOFTEE_annotation"; next
    }
    {
        key=$1":"$2":"$4":"$5
        print $0, (key in ROVHER ? ROVHER[key] : "."), (key in PRIMATEAI3D ? PRIMATEAI3D[key] : "."), (key in LOFTEE ? LOFTEE[key] : ".")
    }' ${ROVHER_TMP} ${PRIMATEAI3D_TMP} ${LOFTEE_TMP} ${MULTIANNO} > ${outdir}/${internal_dataset}.${reference}_multianno_updated.txt
    rm -f ${MULTIANNO}
)}
add_pathogenicity_score_columns

# Extract allele frequencies from the internal testing or ranking dataset.

function get_internal_AF {(
    set -eou pipefail
    ${plink} --silent \
        --bfile ${outdir}/${internal_dataset}_preprocessed \
        --freq \
        --keep-allele-order \
        --out ${outdir}/${internal_dataset}_preprocessed
    awk 'OFS="\t" {$1=$1}1' ${outdir}/${internal_dataset}_preprocessed.afreq |
    awk -F"[\t:]" 'BEGIN {
        print "Chr", "Pos", "Ref", "Alt", "AF_int"
    } NR>1 {
        print $2, $3, $4, $5, $8
    }' |
    awk 'OFS="\t" {$1=$1}1' > ${outdir}/${internal_dataset}_preprocessed.mod.frq
    rm -f ${outdir}/${internal_dataset}_preprocessed.afreq
)}
get_internal_AF

function prep_for_R_input {(
    set -eou pipefail
    rm -f ${outdir}/${internal_dataset}_pruned_annotation_for_R_input_${coverage}*
    echo -e "\n"
    echo "Re-arranging annovar annotation file to a format used for R-script filtering"
    # Keep the header and variants whose Func.refGene (column 6 with refGene,gnomad41_genome,dbnsfp42a) is exactly
    # "exonic" or "splicing"; ambiguous values such as exonic;splicing are dropped. A word match over the whole row
    # also caught intronic/ncRNA rows whose other columns (e.g. Interpro_domain) contain "exonic" or "splicing".
    awk 'BEGIN { FS=OFS="\t" } NR==1 || $6 ~ /^(exonic|splicing)$/' ${outdir}/${internal_dataset}.${reference}_multianno_updated.txt |
    awk 'BEGIN { FS=OFS="\t" }
    NR==1 {
        for (i=1;i<=NF;i++) id[$i]=i;
        next
    }
    {
        print $(id["Chr"]), $(id["Start"]), $(id["Ref"]), $(id["Alt"]), $(id["Alt"]),
              $(id["Func.refGene"]), $(id["Gene.refGene"]), $(id["ExonicFunc.refGene"]),
			  $(id["gnomad41_genome_AF_nfe"]),
			  $(id["gnomad41_genome_AF_afr"]),
			  $(id["gnomad41_genome_AF_sas"]),
			  $(id["gnomad41_genome_AF_eas"]),
			  $(id["gnomad41_genome_AF_amr"]),
              $(id["M-CAP_score"]),
              $(id["REVEL_score"]),
              $(id["PrimateAI_score"]),
              $(id["CADD_phred"]),
              $(id["RovHer_score"]),
              $(id["PrimateAI3D_score"]),
              $(id["LOFTEE_annotation"])
    }' |
    awk 'OFS="\t" {$1=$1}1' |
    sed -e 's/nonsynonymous\tSNV/nonsynonymous_SNV/g' \
        -e 's/synonymous\tSNV/synonymous_SNV/g' \
        -e 's/frameshift\tsubstitution/frameshift_substitution/g' \
        -e 's/nonframeshift\tsubstitution/nonframeshift_substitution/g' |
    awk 'OFS="\t" {
        if ((length($3) > length($4)) && ($8=="frameshift_substitution"))
            $8="frameshift_deletion";
        else if ((length($3) < length($4)) && ($8=="frameshift_substitution"))
            $8="frameshift_insertion";
        else if ((length($3) > length($4)) && ($8=="nonframeshift_substitution"))
            $8="nonframeshift_deletion";
        else if ((length($3) < length($4)) && ($8=="nonframeshift_substitution"))
            $8="nonframeshift_insertion"
    }1' |
    # FUNC_SCORE=SYN_0: keep only variants whose ExonicFunc.refGene (column 8) is
    # exactly 'synonymous_SNV'; every other variant class is dropped.
    # Otherwise: drop in-frame indels, synonymous SNVs, and unknown variants.
    # Test ExonicFunc.refGene only: column 8 of the 20 columns selected above
    # (Chr,Pos,Ref,Alt,Alt2,Func.refGene,Gene.refGene,ExonicFunc.refGene,...). Same rule as gnomAD_v4.1_QC.clean.sh.
    awk 'BEGIN { FS=OFS="\t" } $8 !~ /^(nonframeshift_insertion|nonframeshift_deletion|unknown)$/' |
    awk 'BEGIN {
        FS=OFS="\t";
        print "Chr","Pos","Ref","Alt","Alt2",
              "Func.refGene","Gene.refGene","ExonicFunc.refGene",
              "AF_nfe","AF_afr","AF_sas","AF_eas","AF_amr","MCAP_score",
              "REVEL_score","PrimateAI_score","CADDphred_score","RovHer_score",
              "PrimateAI3D_score","LOFTEE_annotation"
    }1' |
    awk 'BEGIN { FS=OFS="\t" }
    NR==FNR {
        AF[$1,$2,$3,$4]=$5; next
    }
    {
        print $0, (($1,$2,$3,$4) in AF ? AF[$1,$2,$3,$4] : "NA")
    }' ${outdir}/${internal_dataset}_preprocessed.mod.frq - |
    # Move AF_int (column 21) directly after the gnomAD AF columns (1-13)
    awk 'BEGIN { FS=OFS="\t" }
    {
        print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,$13,$21,$14,$15,$16,$17,$18,$19,$20
    }' > ${outdir}/${internal_dataset}_pruned_annotation_for_R_input_${coverage}.txt
    gzip -f ${outdir}/${internal_dataset}.${reference}_multianno_updated.txt
    rm -f ${outdir}/${internal_dataset}_preprocessed.frq
    rm -f ${outdir}/${internal_dataset}_preprocessed.mod.frq
)}
prep_for_R_input

# Rename variant IDs in .bim and R_input files.
#
# Indels are converted to abbreviated ID forms so that downstream
# RV-EXCALIBER steps can use compact, unique variant identifiers while
# preserving consistent matching between burden-matrix inputs.


function rename_ID {
    item=$1
    file=$2
    if [[ ${item} = "bim" ]]; then
        outdir_func=${outdir}
        awk 'BEGIN {
            FS=OFS="\t"
        }
        {
            print $2
        }' ${outdir_func}/${file} > ${outdir_func}/${file}.tmp
        file2=${file}.tmp
    elif [[ ${item} = "R_input" ]]; then
        outdir_func=${outdir}
        awk 'NR > 1 {
            print $1":"$2":"$3":"$4
        }' ${outdir_func}/${file} > ${outdir_func}/${file}.tmp
        file2=${file}.tmp
        awk 'NR==1' ${outdir_func}/${file} > ${outdir_func}/${file2}_1
        awk 'NR>1' ${outdir_func}/${file} > ${outdir_func}/${file}_0
        mv ${outdir_func}/${file}_0 ${outdir_func}/${file}
    fi
    sed 's/:/\t/g' ${outdir_func}/${file2} |
    awk 'BEGIN {
        FS=OFS="\t"
    }
    {
        if (length($4)>length($3)) $5="I";
        else if (length($4)<length($3)) $5="D";
        else $5=$3
    }1' |
    awk 'BEGIN { FS=OFS="\t" } {
        print $0, length($4)-length($3)
    }' |
    awk 'BEGIN {
        FS=OFS="\t"
    }
    {
        if ($6==0) $6=$4
    }1' |
    awk 'BEGIN {
        FS=OFS="\t"
    }
    {
        if ($6<0) $6=($6*-1)
    }1' |
    awk '{
        print $1":"$2":"$5":"$6
    }' |
    awk 'dup_id[$1]++ {
        $1=$1"_var_"dup_id[$1]-1
    }1' |
    paste -d"\t" - ${outdir_func}/${file} > ${outdir_func}/${file2}_0
    if [[ ${item} = "bim" ]]; then
        awk 'BEGIN {
            FS=OFS="\t"
        }
        {
            print $2, $1, $4, $5, $6, $7
        }' ${outdir_func}/${file2}_0 > ${outdir_func}/${file2}_1
        mv ${outdir_func}/${file2}_1 ${outdir_func}/${file}
        rm -f ${outdir_func}/${file2}*
    elif [[ ${item} = "R_input" ]]; then
        sed 's/:/\t/g' ${outdir_func}/${file2}_0 |
        cut -f 1-4,9- >> ${outdir_func}/${file2}_1
        mv ${outdir_func}/${file2}_1 ${outdir_func}/${file}
        gzip -f ${outdir_func}/${file}
        rm -f ${outdir_func}/${file2}*
    fi
}


# Execute rename_ID on the .bim file so that indels in the ID column are
# converted to abbreviated forms compatible with downstream RV-EXCALIBER steps.


function execute_rename_ID_bim {(
    set -eou pipefail
    rename_ID bim ${internal_dataset}_preprocessed.bim
)}
execute_rename_ID_bim


# Execute rename_ID on the R_input file so that indels in the variant ID
# column are converted to abbreviated forms consistent with the .bim file.


function execute_rename_ID_R_input {(
    set -eou pipefail
    rename_ID R_input ${internal_dataset}_pruned_annotation_for_R_input_${coverage}.txt
)}
execute_rename_ID_R_input

# Generate a list of variants that meet the user-defined gnomAD MAF
# threshold ('gnomAD_MAF_threshold') and functional score and threshold ('FUNC_SCORE').
# All retained variants must also meet the user-defined internal MAF
# threshold ('internal_MAF_threshold').


function get_Varlist {(
    set -eou pipefail
    echo -e "\n"
    echo -e "Filtering:\ngnomAD MAF:${gnomAD_MAF_threshold}\ninternal MAF:${internal_MAF_threshold}\nFunctional score:${FUNC_SCORE}"
    sleep 2s
    echo -e "\n"
    echo "Filtering will be conducted on ${internal_dataset}"
    sleep 2s
    rm -f ${outdir}/${internal_dataset}_variant_list_extracted_${tag}*
    Rscript ${scripts}/Rscripts/get_Varlist_rvexcaliber.R ${outdir} ${internal_dataset} ${outdir}/${internal_dataset}_pruned_annotation_for_R_input_${coverage}.txt.gz ${gnomAD_MAF_threshold} ${internal_MAF_threshold} ${FUNC_SCORE} ${eth} ${coverage} "N"
    # Same filtering on the matching gnomAD chromosome (no internal MAF filter).
    # Writes ${internal_dataset}_gnomAD_variant_list_extracted_${tag}.txt with per-gene gnomAD_CMAC
    echo -e "\n"
    echo "Filtering will be conducted on gnomAD_41 chr${chr}"
    rm -f ${outdir}/${internal_dataset}_gnomAD_variant_list_extracted_${tag}.txt
    Rscript ${scripts}/Rscripts/get_Varlist_rvexcaliber.R ${outdir} ${internal_dataset}_gnomAD ${gnomAD}/${chr}_gnomAD_41_pruned_annotation_for_R_input_${coverage}.update3.txt.gz ${gnomAD_MAF_threshold} NA ${FUNC_SCORE} ${eth} ${coverage} "Y"
)}
get_Varlist


function get_internal_RVBurden {(
    set -eou pipefail
    echo -e "\n"
    echo "Generating ${internal_dataset} rare variant burden matrices that correspond to ${internal_dataset}"
   nburden=$(ls ${outdir}/${internal_dataset}_variant_gene_matrix_${tag}/*_chunk_*.txt | wc -l)
   for f in $(seq 1 1 ${nburden}); do
     # skip chunks with a header only (no qualifying variants); plink2 errors on them
     if [[ $(wc -l < ${outdir}/${internal_dataset}_variant_gene_matrix_${tag}/${internal_dataset}_variant_list_extracted_${tag}_chunk_${f}.txt) -le 1 ]]; then
       echo "chunk ${f}: no qualifying variants, skipping"
       continue
     fi
     ngenes=$(head -1 ${outdir}/${internal_dataset}_variant_gene_matrix_${tag}/${internal_dataset}_variant_list_extracted_${tag}_chunk_${f}.txt  | awk -F"\t" '{ print NF }')
     ${plink} --silent \
       --bfile ${outdir}/${internal_dataset}_preprocessed \
       --score ${outdir}/${internal_dataset}_variant_gene_matrix_${tag}/${internal_dataset}_variant_list_extracted_${tag}_chunk_${f}.txt  1 2 header-read cols=scoresums no-mean-imputation \
       --score-col-nums 3-${ngenes} \
       --out ${outdir}/${internal_dataset}_variant_gene_matrix_${tag}/${internal_dataset}_variant_gene_matrix_${tag}_chunk_${f}
   done
)}
get_internal_RVBurden
# The preprocessed plink files are only needed for --score above; remove them (as in v1) to save space.
# Not a trap: set -e stops the run if get_internal_RVBurden fails, so on failure they are kept for debugging
rm -f ${outdir}/${internal_dataset}_preprocessed.{bed,bim,fam,log,nosex}


# For each internal chunk .sscore, write a matching gnomAD burden matrix
# (<chunk>_gnomAD.sscore): same IIDs and gene columns, each gene filled with
# its gnomAD_CMAC from the gnomAD variant list made in get_Varlist


function get_gnomAD_RVBurden {(
    set -eou pipefail
    echo -e "\n"
    echo "Generating gnomAD_41 rare variant burden matrices that correspond to ${internal_dataset}"
    rm -f ${outdir}/${internal_dataset}_variant_gene_matrix_${tag}/*_gnomAD.sscore
    rm -f ${outdir}/${internal_dataset}_variant_gene_matrix_${tag}/RVBurden_complete
    Rscript ${scripts}/Rscripts/get_RVBurdenMatrix_gnomAD_chunks_rvexcaliber.R \
        ${outdir}/${internal_dataset}_variant_gene_matrix_${tag} \
        ${internal_dataset}_variant_gene_matrix_${tag} \
        ${outdir}/${internal_dataset}_gnomAD_variant_list_extracted_${tag}.txt
    # Marks this chromosome's internal and gnomAD chunk matrices as complete (used by get_SummaryAssociation)
    touch ${outdir}/${internal_dataset}_variant_gene_matrix_${tag}/RVBurden_complete
)}
get_gnomAD_RVBurden


# Genome-wide iCF (iCFadjust: controls) or iCF + gCF (fulladjust: cases) association test.
# Runs only once all 22 chromosome chunk directories are complete, i.e. in the run of whichever
# chromosome finishes last; earlier chromosomes skip this step.
# Outputs are named with the dataset name without its 'chr<N>_' prefix.


function get_SummaryAssociation {(
    set -eou pipefail
    # || true: ls is given all 22 paths and exits non-zero if any is missing (i.e. fewer than 22 complete);
    # with pipefail and set -e that would end the job before the "N of 22 complete" message and exit 0
    # Only this dataset's chunk directories (chr<N>_<dataset>_variant_gene_matrix_<tag>), so cases and controls can share an outdir
    ncomplete=$(ls ${outdir}/chr{1..22}_${internal_dataset#chr${chr}_}_variant_gene_matrix_${tag}/RVBurden_complete 2> /dev/null | wc -l || true)
    if [[ ${ncomplete} -lt 22 ]]; then
        echo -e "\n"
        echo "${ncomplete} of 22 chromosomes complete for ${tag}; the ${adjust_type} association test will run once all 22 are complete"
        exit 0
    fi
    # Lock: if two chromosome jobs finish together and both see 22 complete, only the one that creates
    # the lock directory (mkdir is atomic) runs the association test. The trap removes the lock when
    # this function's subshell exits (success or failure), so no stale lock is left for later reruns
    lock="${outdir}/${internal_dataset#chr${chr}_}_${tag}_assoc.lock"
    if ! mkdir ${lock} 2> /dev/null; then
        echo -e "\n"
        echo "All 22 chromosomes complete; the ${adjust_type} association test was already started by another chromosome job"
        exit 0
    fi
    trap 'rm -rf ${lock}' EXIT
    echo -e "\n"
    echo "All 22 chromosomes complete. Running the genome-wide ${adjust_type} association test for ${internal_dataset#chr${chr}_}"
    Rscript ${scripts}/Rscripts/get_iCF_gCF_association_test_rvexcaliber.R ${outdir} ${internal_dataset#chr${chr}_} ${tag} ${adjust_type} ${ranking_file} ${syn_file}
    # Run 4 only (cases with a pathogenicity FUNC_SCORE, i.e. a syn_file is given): once its association test has
    # finished, remove the run 1-3 outputs: everything with the SYN_0 tag (runs 1-2) and all controls outputs
    # (runs 1 and 3). The controls dataset name is taken from the ranking_file name
    if [[ ${adjust_type} == "fulladjust" && ${syn_file^^} != "NA" ]]; then
        controls=$(basename ${ranking_file} | sed "s/^rvexcaliber_//; s/_SummaryAssociations_.*//")
        rm -rf ${outdir}/*_SYN_0_* ${outdir}/*${controls}*
    fi
)}
get_SummaryAssociation

    else

        echo -e "\n"
        echo "Error: Ensure all binary plink files are present in the input directory and that the input directory is correct."
        exit 1

    fi

else

    echo "Error: Incorrect number of inputs (expected 16; see 'Explanation of input arguments')"
    exit 1

fi

