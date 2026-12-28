#!/bin/bash
# Build a cases file and submit it as a Slurm array.
#   (one-time) cp slurm/site.sh.example slurm/site.sh, then set CTW_OUTDIR there; or export CTW_OUTDIR instead
#   bash slurm/submit.sh --dy_km=20                    # all 36 quiescent cases at 20 km spacing
#   bash slurm/submit.sh --dy_km=20 --periods=365 --cases=3000:1   # a single case
# Arguments are passed to scripts/make_cases.jl (and from there to every run).
# Optional env: CTW_MAX_CONCURRENT=12 (throttle the array), JULIA=/path/to/julia, CTW_EXTRA="--no-plots".
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
[ -f "$REPO/slurm/site.sh" ] && source "$REPO/slurm/site.sh"      # your CTW_OUTDIR, module load, ...
: "${CTW_OUTDIR:?set CTW_OUTDIR in slurm/site.sh (copy slurm/site.sh.example) or export it}"
JULIA="${JULIA:-julia}"
mkdir -p "$CTW_OUTDIR/slurm_logs" "$CTW_OUTDIR/cases"
CASES="$CTW_OUTDIR/cases/cases_$(date +%Y%m%d_%H%M%S).txt"
"$JULIA" --project="$REPO" "$REPO/scripts/make_cases.jl" --out="$CASES" "$@"
N=$(wc -l < "$CASES")
ARRAY="1-$N${CTW_MAX_CONCURRENT:+%$CTW_MAX_CONCURRENT}"
sbatch --array="$ARRAY" \
       --export=ALL,CTW_CASES="$CASES",CTW_REPO="$REPO",CTW_OUTDIR="$CTW_OUTDIR" \
       --output="$CTW_OUTDIR/slurm_logs/%x_%A_%a.out" --error="$CTW_OUTDIR/slurm_logs/%x_%A_%a.err" \
       "$REPO/slurm/array.sbatch"
echo "cases file: $CASES"
echo "after the jobs finish:  julia --project=$REPO scripts/collect.jl --outdir=$CTW_OUTDIR   (and scripts/plot_heatmaps.jl, same numerics options)"
