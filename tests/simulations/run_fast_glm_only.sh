#!/bin/bash
# run_fast_glm_only.sh
# Runs ONLY the fast QuASAR_GLM on simulated data files that already exist in results/data,
# then reruns the aggregation / plotting step (which reads every result file under results/,
# so the methods you already ran are included).
#
# USAGE:
#   sbatch run_fast_glm_only.sh                          # every data file in results/data
#   sbatch run_fast_glm_only.sh --cond N60-300_M100_d0.1 # only one condition (the tag in the file names)
#
# Units that already have a fast-GLM result file are skipped, so it is safe to rerun.
#
#SBATCH -q primary
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -o logs/quasar2_fastglm_%j.out
#SBATCH -e logs/quasar2_fastglm_%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=go7535@wayne.edu

set -euo pipefail
mkdir -p logs

module unload gnu7
module load gnu9 R

# ---- paths and resources (same as run_simulations.sh) --------------------------------------
SCRIPT_DIR="${SCRIPT_DIR:-/rs/rs_grp_scaipgenetic/QuASAR2/tests/simulations}"
RESULTS_DIR="${RESULTS_DIR:-/rs/rs_grp_scaipgenetic/QuASAR2/tests/simulations/results}"
LOG_DIR="${LOG_DIR:-/rs/rs_grp_scaipgenetic/QuASAR2/tests/simulations/logs}"
RSCRIPT="Rscript"
QUEUE="primary"
MEM_METHOD="16G"
MEM_AGG="8G"
TIME_METHOD="04:00:00"
TIME_AGG="01:00:00"
CPUS=1
MAIL_USER="go7535@wayne.edu"

# ---- which data files ------------------------------------------------------------------------
COND_TAG="all"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --cond) COND_TAG="$2"; shift 2 ;;
    *) echo "Unknown arg: $1"; exit 1 ;;
  esac
done
if [[ "${COND_TAG}" == "all" ]]; then
  PATTERN="sim_data_seed*.rds"
else
  PATTERN="sim_data_seed*_${COND_TAG}.rds"
fi

mkdir -p "${RESULTS_DIR}/GLMfast" "${LOG_DIR}"
LIST="${RESULTS_DIR}/GLMfast/file_list_${COND_TAG}.txt"
ls "${RESULTS_DIR}"/data/${PATTERN} > "${LIST}"
N_FILES=$(wc -l < "${LIST}")
if [[ "${N_FILES}" -eq 0 ]]; then
  echo "No data files match ${RESULTS_DIR}/data/${PATTERN}"
  exit 1
fi
echo "Fast GLM on ${N_FILES} data file(s) (condition: ${COND_TAG}); list in ${LIST}"

# ---- step 1: fast GLM, one array task per data file -------------------------------------------
FAST_JOB=$(sbatch \
  --parsable \
  --job-name="qsr_GLMfast_${COND_TAG}" \
  --array="1-${N_FILES}" \
  -q "${QUEUE}" \
  --mem="${MEM_METHOD}" \
  --time="${TIME_METHOD}" \
  -N 1 \
  -n "${CPUS}" \
  --output="${LOG_DIR}/GLMfast_${COND_TAG}_%a.out" \
  --error="${LOG_DIR}/GLMfast_${COND_TAG}_%a.err" \
  --mail-type=FAIL \
  --mail-user="${MAIL_USER}" \
  --wrap="
module unload gnu7; module load gnu9 R
RDS_FILE=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" ${LIST})
OUT_FILE=${RESULTS_DIR}/GLMfast/\$(basename \"\${RDS_FILE}\" .rds)_GLMfast.rds
if [[ -f \"\${OUT_FILE}\" ]]; then
  echo \"Already done: \${OUT_FILE}\"
  exit 0
fi
echo \"[GLMfast] \${RDS_FILE} at: \$(date) on \$(hostname)\"
${RSCRIPT} ${SCRIPT_DIR}/run_fit_QuASAR2_GLM_fast.R \"\${RDS_FILE}\" \"${RESULTS_DIR}/GLMfast\"
echo \"[GLMfast] Done at: \$(date)\"
")
echo "Fast GLM submitted: job ${FAST_JOB} (array 1-${N_FILES})"

# ---- step 2: aggregate + plot (after every fast-GLM task succeeded) ------------------------------
if [[ "${COND_TAG}" == "all" ]]; then
  OUT_PDF="${RESULTS_DIR}/QuASAR2_power_analysis_all_with_GLMfast.pdf"
else
  OUT_PDF="${RESULTS_DIR}/QuASAR2_power_analysis_${COND_TAG}_with_GLMfast.pdf"
fi
AGG_JOB=$(sbatch \
  --parsable \
  --job-name="qsr_agg_GLMfast_${COND_TAG}" \
  --dependency="afterok:${FAST_JOB}" \
  -q "${QUEUE}" \
  --mem="${MEM_AGG}" \
  --time="${TIME_AGG}" \
  -N 1 \
  -n "${CPUS}" \
  --output="${LOG_DIR}/agg_GLMfast_${COND_TAG}.out" \
  --error="${LOG_DIR}/agg_GLMfast_${COND_TAG}.err" \
  --mail-type=END,FAIL \
  --mail-user="${MAIL_USER}" \
  --wrap="
module unload gnu7; module load gnu9 R
echo \"Aggregating results at: \$(date)\"
${RSCRIPT} ${SCRIPT_DIR}/simulation_result_analyses.R ${RESULTS_DIR} ${OUT_PDF}
echo \"Finished at: \$(date)\"
")
echo "Aggregation submitted: job ${AGG_JOB} (runs after ${FAST_JOB})"
echo "Plot will be: ${OUT_PDF}"
