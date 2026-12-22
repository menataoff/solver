#!/usr/bin/env bash
#SBATCH --job-name=cfd
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
set -euo pipefail

if [[ $# == 0 ]]; then
    cd "$(dirname "$0")/../.."
    job=$(sbatch --parsable scripts/cluster/submit.sh calculate)
    sbatch --dependency=afterok:"${job%%;*}" scripts/cluster/submit.sh reports
else
    cd "$SLURM_SUBMIT_DIR"
    export JOBS="$SLURM_CPUS_PER_TASK"
    exec ./run.sh "$1"
fi
