# Running the production sweep on the cluster

All times and memory figures below are **estimates** (scaled from the cluster runs at dy 20 / dxmax 30 and local timings at dy 40);
the smoke test (step 2) replaces them with measurements.

## 0. One-time setup
```bash
cd /scratch/cimes/ml1994/CTW/linear_EBC_sparse_solver/linear_ctwave      # the repo (unzip the update on top of it)
cat > slurm/site.sh <<'X'
export CTW_OUTDIR=/scratch/cimes/ml1994/CTW/linear_EBC_sparse_solver/output
export JULIA=julia            # or full path
# export CTW_PARTITION=...    # only if your site needs it
# export CTW_ACCOUNT=...
X
source slurm/site.sh
julia --project=. test/reference_check.jl      # about 1-2 min; must print "reference check passed"
bash slurm/submit_all.sh --dry                 # prints the 10 sbatch commands, writes $CTW_OUTDIR/cases/*.txt
```

## 1. What is submitted (10 separate arrays)
Common to production: `--Hdeep=4000 --damping=v2` (domain depth 4000 m; damping layers v2), source at ~10.3 N, Lx 1400 km.
Main grid: `dy 20 km, dxmax 12 km`. Periods (d): 365 180 120 90 60 45 30 270 540 730.

| job | cases | what | cpus/mem/time requested |
|---|---|---|---|
| main_H4000 | 10 | flat bottom, rank 1, all periods | 4 / 16G / 3 h |
| main_H3250, H2250, H1500, H750 | 20 each | shelf depth, ranks 1 and 2, all periods | 4 / 16G / 4 h |
| conv_dxmax8 | 8 | CS8 subset with dxmax 8 km | 4 / 40G / 8 h |
| conv_dy10 | 8 | CS8 subset at dy 10 km, dxmax 12 km | 8 / 96G / 24 h |
| damping_study | 63 | dy 40 / dxmax 30; 7 damping variants x periods {45,90,365} x 4 cases | 2 / 8G / 1.5 h per task |
| source_lat | 10 | source at yint 500 and 900 km, 5 cases | 4 / 16G / 3 h |
| long_period | 6 | T = 1095, 1460 d | 4 / 16G / 3 h |
| short_strong | 15 | rank-2 at T = 30-60 d + rank-1 spot checks, Lw = 1200 km, Lx = 2600 km, rw = 3e-6 | 4 / 24G / 3 h (estimate: 25-40 min per case) |

CS8 = (4000,rank1,365 d), (4000,1,120), (2250,1,365), (2250,2,120), (1500,1,180), (1500,1,45), (1500,2,365), (750,1,90).

Estimated cost per case (UNMEASURED): main grid ~10-20 min, 6-8 GB; dxmax8 ~20-40 min, 8-16 GB; dy10 ~1-2 h, 25-40 GB.
Total ≈ 200 cases ≈ 60-80 core-hours; wall-clock is set by the slowest array (conv_dy10), or by the cluster queue.

## 2. Smoke test first
```bash
bash slurm/submit_all.sh --smoke     # runs task 1 of every job only (conv_dy10 task 1 is the biggest case)
sacct -j <jobid> --format=JobID,JobName,Elapsed,MaxRSS,State        # measure
```
Adjust the `JOBS` table at the top of `slurm/submit_all.sh` if memory/time are far off, then
```bash
bash slurm/submit_all.sh             # everything; finished cases are skipped, so re-submitting is safe
bash slurm/submit_all.sh --only=conv_dy10      # or a subset
```
Failed or timed-out tasks: just re-run the same command (only missing cases are run).

## 3. What every case writes
`$CTW_OUTDIR/<flat|slope_...>/<numerics>/<case>/`
`result.toml` (partition, budget, modal summary, timing/memory), `params.toml`, `modal_flux.csv` (flux per mode vs latitude, normalised by the incident flux),
`zonal_flux.csv` (sponge arrival per row), `wave_character.csv` (radiated-wave properties at cuts 300/500/700 km), `q.bin` (full complex field, ComplexF32; ~tens of MB at the main grid, ~1 GB at dy 10, so check quota).
`--save-q=false` turns q.bin off.

## 4. Figures after the fact (no solving; a minute or two)
```bash
julia --project=. scripts/make_figures.jl     --outdir=$CTW_OUTDIR --dy=20 --dxmax=12     # F2 partition, F3 heatmaps, F4 transfer, F5 wave character
julia --project=. scripts/numerics_figures.jl --outdir=$CTW_OUTDIR                          # F8 convergence / damping / source latitude + CSV tables
```
Figures go to `$CTW_OUTDIR/figures`. (F1 mode map is the existing theory script; F6 field pictures and F7 local-theory overlay come later.)

## 5. How to read the robustness jobs
- `conv_dxmax8`, `conv_dy10` vs main: radiated fraction and west+south sponge fraction (`convergence_table.csv`, `fig_F8_convergence.png`). Target: differences ≲ 0.01-0.02.
- `damping_study`: radiated fraction by damping variant; the 45 d barotropic case is known not converged and must be flagged until this job says otherwise.
- `source_lat`: expect the offshore fraction to change with source latitude (path length); the transmission ratio is the source-independent quantity.
- Periods ≤ 60 d are barotropic-dominated: treat as absorber-limited until damping_study confirms.
