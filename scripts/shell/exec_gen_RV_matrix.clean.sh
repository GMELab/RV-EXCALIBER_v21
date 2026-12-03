#!/bin/bash

################################################################################
# exec_gen_RV_matrix.sh
# Runs gen_RV_matrix.sh for chromosomes 1-22 in the 4-run RV-EXCALIBER order.
# Each run finishes for all chromosomes before the next run starts.
#
#   1. controls  iCFadjust  / SYN_0      ranking_file = NA                 syn_file = NA
#   2. cases     fulladjust / SYN_0      ranking_file = control file (1)   syn_file = NA
#   3. controls  iCFadjust  / FUNC_SCORE ranking_file = NA                 syn_file = NA
#   4. cases     fulladjust / FUNC_SCORE ranking_file = control file (3)   syn_file = case file (2)
#
# The genome-wide association test of each run is started by gen_RV_matrix.sh
# itself, in the job of whichever chromosome finishes last.
# Input checks are done by gen_RV_matrix.sh.
#
# Usage: nohup bash exec_gen_RV_matrix.clean.sh > exec_gen_RV_matrix.clean.log 2>&1 &
################################################################################

#### PREPARING THE SCRIPT ######################################################

# Tool and resource paths (passed to gen_RV_matrix.sh as arguments 13-16)
path_to_rvexcaliber="/genetics/RV-EXCALIBER_v21" # REPLACE WITH YOUR PATH
annovar="/genetics/tools/annovar" # REPLACE WITH YOUR PATH
plink="/genetics/tools/plink2" # REPLACE WITH YOUR PATH
bedtools="/genetics/tools/bedtools2/bin/intersectBed" # REPLACE WITH YOUR PATH

# Scripts
script_dir="${path_to_rvexcaliber}/scripts"
gen_RV_matrix="${script_dir}/shell/gen_RV_matrix.sh"

# Directory and naming variables
# Input plink files are <indir>/chr<N>_<internal_dataset>.bed/.bim/.fam
indir_controls="/genetics/inData/controls" # REPLACE WITH YOUR PATH
indir_cases="/genetics/inData/cases" # REPLACE WITH YOUR PATH
internal_dataset_controls="example_controls"   # REPLACE WITH YOUR DATASET NAME
internal_dataset_cases="example_cases"         # REPLACE WITH YOUR DATASET NAME
outdir="/genetics/outData"   # REPLACE WITH YOUR PATH

# Filter variables
gnomAD_MAF_threshold=0.001
internal_MAF_threshold=0.01
FUNC_SCORE="RovHer_0.15"       # pathogenicity FUNC_SCORE for runs 3 and 4 (runs 1 and 2 use SYN_0)
eth="nfe"
coverage="hcc"

# Chromosomes, ordered large/small so concurrent jobs mix sizes; at most max_jobs run at once
chrs=(1 22 2 3 20 4 19 5 18 6 17 7 16 8 15 9 14 10 13 11 12 21)
max_jobs=8

#### DERIVED VARIABLES #########################################################

# Tags as built in gen_RV_matrix.sh: <gnomAD_MAF>_<FUNC_SCORE>_<eth>_<coverage>
tag_syn="${gnomAD_MAF_threshold}_SYN_0_${eth}_${coverage}"
tag_score="${gnomAD_MAF_threshold}_${FUNC_SCORE}_${eth}_${coverage}"

# One log per run and chromosome
logdir="${outdir}/logs"
mkdir -p "${logdir}"

#### FUNCTIONS #################################################################

function run_staggered {
  local func=$1 n=$2 fails=0
  for chr_l in "${chrs[@]}"; do
    ${func} ${chr_l} &
    if (( $(jobs -rp | wc -l) >= n )); then
      wait -n || fails=$((fails + 1))
    fi
  done
  while (( $(jobs -rp | wc -l) > 0 )); do
    wait -n || fails=$((fails + 1))
  done
  (( fails == 0 )) || { echo "${fails} ${func} job(s) failed"; return 1; }
}

# Run 1: controls, SYN_0, iCFadjust
function step1 {
  local chr=$1
  bash ${gen_RV_matrix} ${indir_controls} \
    ${outdir} \
    chr${chr}_${internal_dataset_controls} \
    ${gnomAD_MAF_threshold} \
    ${internal_MAF_threshold} \
    SYN_0 \
    ${eth} \
    ${coverage} \
    ${chr} \
    iCFadjust \
    NA \
    NA \
    ${path_to_rvexcaliber} \
    ${annovar} \
    ${plink} \
    ${bedtools} \
    > ${logdir}/step1_${internal_dataset_controls}_${tag_syn}_chr${chr}.log 2>&1
}

# Run 2: cases, SYN_0, fulladjust (gCF bins from the run 1 control summary associations)
function step2 {
  local chr=$1
  local ranking_file="${outdir}/rvexcaliber_${internal_dataset_controls}_SummaryAssociations_${tag_syn}_iCFadjust_rvexcaliber_base.txt"
  bash ${gen_RV_matrix} ${indir_cases} \
    ${outdir} \
    chr${chr}_${internal_dataset_cases} \
    ${gnomAD_MAF_threshold} \
    ${internal_MAF_threshold} \
    SYN_0 \
    ${eth} \
    ${coverage} \
    ${chr} \
    fulladjust \
    ${ranking_file} \
    NA \
    ${path_to_rvexcaliber} \
    ${annovar} \
    ${plink} \
    ${bedtools} \
    > ${logdir}/step2_${internal_dataset_cases}_${tag_syn}_chr${chr}.log 2>&1
}

# Run 3: controls, FUNC_SCORE, iCFadjust
function step3 {
  local chr=$1
  bash ${gen_RV_matrix} ${indir_controls} \
    ${outdir} \
    chr${chr}_${internal_dataset_controls} \
    ${gnomAD_MAF_threshold} \
    ${internal_MAF_threshold} \
    ${FUNC_SCORE} \
    ${eth} \
    ${coverage} \
    ${chr} \
    iCFadjust \
    NA \
    NA \
    ${path_to_rvexcaliber} \
    ${annovar} \
    ${plink} \
    ${bedtools} \
    > ${logdir}/step3_${internal_dataset_controls}_${tag_score}_chr${chr}.log 2>&1
}

# Run 4: cases, FUNC_SCORE, fulladjust (gCF bins from run 3 controls; tau2 from the run 2 case SYN_0 file)
function step4 {
  local chr=$1
  local ranking_file="${outdir}/rvexcaliber_${internal_dataset_controls}_SummaryAssociations_${tag_score}_iCFadjust_rvexcaliber_base.txt"
  local syn_file="${outdir}/rvexcaliber_${internal_dataset_cases}_SummaryAssociations_${tag_syn}_iCFgCFadjust_rvexcaliber_base.txt"
  bash ${gen_RV_matrix} ${indir_cases} \
    ${outdir} \
    chr${chr}_${internal_dataset_cases} \
    ${gnomAD_MAF_threshold} \
    ${internal_MAF_threshold} \
    ${FUNC_SCORE} \
    ${eth} \
    ${coverage} \
    ${chr} \
    fulladjust \
    ${ranking_file} \
    ${syn_file} \
    ${path_to_rvexcaliber} \
    ${annovar} \
    ${plink} \
    ${bedtools} \
    > ${logdir}/step4_${internal_dataset_cases}_${tag_score}_chr${chr}.log 2>&1
}

#### RUN #######################################################################

for step in step1 step2 step3 step4; do
  echo "[$(date)] ${step}: starting chromosomes ${chrs[*]} (max ${max_jobs} at once)"
  run_staggered ${step} ${max_jobs} || { echo "[$(date)] ${step} failed; see ${logdir}/${step}_*.log"; exit 1; }
  echo "[$(date)] ${step}: all chromosomes complete"
done
echo "[$(date)] All 4 runs done. RV-EXCALIBER pipeline complete."