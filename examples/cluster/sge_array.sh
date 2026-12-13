#!/usr/bin/env bash
#$ -N pimc_array
#$ -t 1-100
#$ -tc 32
#$ -pe smp 1
#$ -l h_rt=02:00:00
#$ -l h_vmem=4G
#$ -cwd
#$ -j y
#$ -o logs/pimc_array.$JOB_ID.$TASK_ID.log

set -euo pipefail

# Each array task runs one independent single-threaded replica (replica_seed(seed, SGE_TASK_ID)).
export JULIA_NUM_THREADS=1
export PIMC_OUTDIR="${PIMC_OUTDIR:-cluster_out}"
export PIMC_SEED="${PIMC_SEED:-1}"
export PIMC_THERM_STEPS="${PIMC_THERM_STEPS:-20000}"
export PIMC_TOTAL_STEPS="${PIMC_TOTAL_STEPS:-1000000}"
export PIMC_CHUNK_STEPS="${PIMC_CHUNK_STEPS:-50000}"
export PIMC_EVERY="${PIMC_EVERY:-10}"
# Soft wall-time guard: leave a 5-minute safety margin before the 2-hour hard limit.
export PIMC_WALL_SECONDS="${PIMC_WALL_SECONDS:-6900}"

mkdir -p logs "${PIMC_OUTDIR}"
SENTINEL="${PIMC_OUTDIR}/.running_${SGE_TASK_ID}"
touch "${SENTINEL}"

cleanup() {
    local status=$?
    rm -f "${SENTINEL}"
    if [[ ${status} -ne 0 ]]; then
        echo "task ${SGE_TASK_ID}: exited with status ${status}; latest atomic checkpoint preserved in ${PIMC_OUTDIR}/state_${SGE_TASK_ID}.bin" >&2
    fi
}
trap cleanup EXIT

julia --project=examples examples/cluster/array_task.jl "${SGE_TASK_ID}" "${PIMC_OUTDIR}"
