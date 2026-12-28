#!/bin/bash
# Slurm array job: task N runs line N of the cases file. Normally launched through slurm/submit.sh.
# EDIT the resources below for your cluster (see README, "Resources").
#SBATCH --job-name=ctw
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
##SBATCH --partition=YOUR_PARTITION
##SBATCH --account=YOUR_ACCOUNT
set -euo pipefail

REPO="${CTW_REPO:-$SLURM_SUBMIT_DIR}"
[ -f "$REPO/slurm/site.sh" ] && source "$REPO/slurm/site.sh"   # CTW_OUTDIR, module load julia, ... (see site.sh.example)
: "${CTW_OUTDIR:?set CTW_OUTDIR in slurm/site.sh or export it}"
: "${CTW_CASES:?CTW_CASES (cases file) is set by submit.sh}"
JULIA="${JULIA:-julia}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export JULIA_NUM_THREADS=1
export MPLBACKEND=Agg

ARGS=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$CTW_CASES")
echo "task ${SLURM_ARRAY_TASK_ID}: $ARGS"
# $ARGS and $CTW_EXTRA are intentionally unquoted so they split into separate options
"$JULIA" --project="$REPO" "$REPO/scripts/run_case.jl" --outdir="$CTW_OUTDIR" ${CTW_EXTRA:-} $ARGS
