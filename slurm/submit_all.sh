#!/bin/bash
# Submit the production sweep as 10 separate Slurm array jobs (one per named job in scripts/make_cases.jl).
#   bash slurm/submit_all.sh --smoke            # FIRST: run only task 1 of every job, to measure time and memory
#   bash slurm/submit_all.sh                    # everything (completed cases are skipped, so re-running is safe)
#   bash slurm/submit_all.sh --only=main_H1500,conv_dy10     # a subset
#   bash slurm/submit_all.sh --dry              # build the cases files and print the sbatch commands only
# Needs CTW_OUTDIR (slurm/site.sh or exported). Optional env: JULIA, CTW_PARTITION, CTW_ACCOUNT.
# Resources below are ESTIMATES (see docs/RUNNING.md); adjust after the smoke test.
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
[ -f "$REPO/slurm/site.sh" ] && source "$REPO/slurm/site.sh"
: "${CTW_OUTDIR:?set CTW_OUTDIR in slurm/site.sh or export it}"
JULIA="${JULIA:-julia}"
SMOKE=0; DRY=0; ONLY=""
for a in "$@"; do case "$a" in --smoke) SMOKE=1;; --dry) DRY=1;; --only=*) ONLY="${a#--only=}";; *) echo "unknown option $a"; exit 1;; esac; done

#  name            cpus  mem   time
JOBS=(
 "main_H4000       4    16G   03:00:00"
 "main_H3250       4    16G   04:00:00"
 "main_H2250       4    16G   04:00:00"
 "main_H1500       4    16G   04:00:00"
 "main_H750        4    16G   04:00:00"
 "conv_dxmax8      4    40G   08:00:00"
 "conv_dy10        8    96G   24:00:00"
 "damping_study    2     8G   01:30:00"
 "source_lat       4    16G   03:00:00"
 "long_period      4    16G   03:00:00"
 "short_strong     4    24G   03:00:00"
)
mkdir -p "$CTW_OUTDIR/slurm_logs" "$CTW_OUTDIR/cases"
for row in "${JOBS[@]}"; do
  read -r name cpus mem tlim <<< "$row"
  if [ -n "$ONLY" ] && [[ ",$ONLY," != *",$name,"* ]]; then continue; fi
  CASES="$CTW_OUTDIR/cases/$name.txt"
  "$JULIA" --project="$REPO" "$REPO/scripts/make_cases.jl" --job="$name" --out="$CASES" > /dev/null
  N=$(wc -l < "$CASES")
  ARRAY=$([ "$SMOKE" = 1 ] && echo "1-1" || echo "1-$N")
  CMD=(sbatch --array="$ARRAY" --job-name="ctw_$name" --cpus-per-task="$cpus" --mem="$mem" --time="$tlim"
       ${CTW_PARTITION:+--partition=$CTW_PARTITION} ${CTW_ACCOUNT:+--account=$CTW_ACCOUNT}
       --export=ALL,CTW_CASES="$CASES",CTW_REPO="$REPO",CTW_OUTDIR="$CTW_OUTDIR"
       --output="$CTW_OUTDIR/slurm_logs/%x_%A_%a.out" --error="$CTW_OUTDIR/slurm_logs/%x_%A_%a.err"
       "$REPO/slurm/array.sbatch")
  printf '%-14s %3d cases  array=%s  cpus=%s mem=%s time=%s\n' "$name" "$N" "$ARRAY" "$cpus" "$mem" "$tlim"
  if [ "$DRY" = 1 ]; then echo "  ${CMD[*]}"; else "${CMD[@]}"; fi
done
echo "monitor: squeue -u \$USER ;  logs: $CTW_OUTDIR/slurm_logs ;  timing of finished cases:  grep -h total_seconds -r $CTW_OUTDIR --include=result.toml"
