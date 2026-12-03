#!/bin/bash
#SBATCH --job-name=sexlink_sim
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
# ============================================================
# 1e_run_replicates.sh
#
# Runs replicates of the simulation pipeline as a SLURM array. Each array task
# is one replicate:
#   1a with the inversion  -> rep<R>_inv_t<T>.trees  -> 1c -> rep<R>_inv_t<T>.vcf ...
#   1a without (null)      -> rep<R>_null_t<T>.trees -> 1c -> rep<R>_null_t<T>.vcf ...
# The null uses the same seed, so it shares the replicate's history up to T1
# exactly: a paired null.
#
# The same file both submits and runs the tasks:
#   submit:  bash 1e_run_replicates.sh [params.sh]
#   task:    run by SLURM (SLURM_ARRAY_TASK_ID is set)
#
# PROJDIR and SCRIPTDIR must be set, either in the environment or in params.sh.
# Every other parameter has a default below, which can be overridden the same
# ways. Example params.sh:
#   PROJDIR=/data/Wilson_Lab/projects/sex_linkage_benchmarking
#   SCRIPTDIR=${PROJDIR}/scripts/SexLinkageBenchmarking
#   N=2000
#   INV_S=0.1
#   NREPS=100
#
# Logs: ${PROJDIR}/output/logs/sexlink_sim_<jobid>_<task>.out
# ============================================================
set -eo pipefail

# ------------------------------------------------------------ submit mode
if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    if [[ $# -ge 1 ]]; then
        # shellcheck disable=SC1090
        source "$1"
    fi
    : "${PROJDIR:?set PROJDIR (environment or params file)}"
    : "${SCRIPTDIR:?set SCRIPTDIR (environment or params file)}"

    # defaults (override in the environment or the params file)
    : "${N:=2000}"
    : "${L:=1000000}"
    : "${R:=1e-8}"
    : "${SDR_FRAC:=0.5}"
    : "${OLD_FRAC:=0.25}"
    : "${INV_FRAC:=0.25}"
    : "${INV_S:=0.1}"
    : "${SDR_AGE:=$((4 * N))}"
    : "${T2S:=c(0,100,1000,5000)}"
    : "${MAX_FIX_GENS:=$((20 * N))}"
    : "${MU:=1.02e-8}"
    : "${NSAMP:=10}"
    : "${NREPS:=100}"
    : "${FIRST_REP:=1}"                 # e.g. 101 to add a second batch of 100
    : "${RUN_NULL:=T}"                  # T = also run the paired null (INVERSION=F)
    : "${MAX_RUNNING:=}"                # optional limit on simultaneous tasks, e.g. 50
    : "${CONDA_SETUP:=source myconda && mamba activate sexlink}"

    mkdir -p "${PROJDIR}"/output/{logs,trees,vcf,null,plots}
    export PROJDIR SCRIPTDIR N L R SDR_FRAC OLD_FRAC INV_FRAC INV_S SDR_AGE T2S \
           MAX_FIX_GENS MU NSAMP RUN_NULL CONDA_SETUP

    LAST_REP=$((FIRST_REP + NREPS - 1))
    ARRAY="${FIRST_REP}-${LAST_REP}${MAX_RUNNING:+%${MAX_RUNNING}}"
    echo "Submitting replicates ${FIRST_REP}-${LAST_REP}: N=${N} INV_S=${INV_S} T2S=${T2S} RUN_NULL=${RUN_NULL}"
    sbatch --export=ALL --array="${ARRAY}" \
           --output="${PROJDIR}/output/logs/%x_%A_%a.out" \
           "$(readlink -f "${BASH_SOURCE[0]}")"
    exit 0
fi

# ------------------------------------------------------------ task mode
eval "${CONDA_SETUP}"
REP=${SLURM_ARRAY_TASK_ID}
TREEDIR=${PROJDIR}/output/trees
VCFDIR=${PROJDIR}/output/vcf
echo "replicate ${REP} on $(hostname) at $(date)"
echo "N=${N} L=${L} R=${R} SDR_FRAC=${SDR_FRAC} OLD_FRAC=${OLD_FRAC} INV_FRAC=${INV_FRAC}"
echo "INV_S=${INV_S} SDR_AGE=${SDR_AGE} T2S=${T2S} MAX_FIX_GENS=${MAX_FIX_GENS} MU=${MU} NSAMP=${NSAMP}"

run_1a () {   # $1 = T (inversion) or F (null)
    slim -d N="${N}" -d L="${L}" -d R="${R}" \
         -d SDR_FRAC="${SDR_FRAC}" -d OLD_FRAC="${OLD_FRAC}" -d INV_FRAC="${INV_FRAC}" \
         -d INV_S="${INV_S}" -d SDR_AGE="${SDR_AGE}" -d "T2S=${T2S}" \
         -d MAX_FIX_GENS="${MAX_FIX_GENS}" \
         -d INVERSION="$1" -d "OUT='rep${REP}'" -d SEED="${REP}" \
         "${SCRIPTDIR}/1a_newly_sex_linked.slim"
}

run_1c () {   # $1 = inv or null
    shopt -s nullglob
    for TREES in "${TREEDIR}/rep${REP}_$1_t"*.trees; do
        BASE=$(basename "${TREES}" .trees)
        python "${SCRIPTDIR}/1c_recap_sample_vcf.py" --trees "${TREES}" --n "${NSAMP}" \
            --mu "${MU}" --seed "${REP}" --prefix "${VCFDIR}/${BASE}"
    done
    shopt -u nullglob
}

cd "${TREEDIR}"

echo "=== 1a: inversion ==="
run_1a T
echo "=== 1c: inversion ==="
run_1c inv

if [[ "${RUN_NULL}" == "T" ]]; then
    echo "=== 1a: null (old block only) ==="
    run_1a F
    echo "=== 1c: null ==="
    run_1c null
fi

echo "replicate ${REP} done at $(date)"
