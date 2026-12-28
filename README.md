# CTWLinear

Frequency-domain linear solver for coastal-trapped waves on an eastern boundary with variable Coriolis
parameter f(y) (no quasi-geostrophic approximation). Two-layer shallow water, Arakawa C-grid, one sparse LU
factorization per forced solve, one-way (total/scattered-field) line source for the incident coastal mode,
and an exact energy partition from the power absorbed in the west, south and north sponges.

**Scope:** the quiescent problem only (no mean flow, no time stepping, no nonlinear terms).
The method is described in `docs/solver_method.tex` (written for the solver in `src/LinSW.jl`).

## Layout

| path | what |
|---|---|
| `src/LinSW.jl` | grid, operators, sparse assembly, line source, modes, energy bookkeeping |
| `src/config.jl` | `RunConfig` (every parameter and its default), command-line parsing, output-directory naming |
| `src/driver.jl` | one forced solve + sponge partition + modal projection of the coastal flux; writes the run files |
| `src/collect.jl` | find finished runs under an output directory, write a summary CSV |
| `src/plotting.jl` | PyPlot figures (loaded only by the scripts, so the solver itself needs no Python) |
| `scripts/` | `run_case.jl`, `make_cases.jl`, `collect.jl`, `plot_heatmaps.jl` |
| `slurm/` | `submit.sh` (builds the cases file and submits an array), `array.sbatch` |
| `test/reference_check.jl` | reproduces the original 40-km partitions (`test/reference_dy40.csv`) |

## Setup (once)

```bash
git clone <your repo> ctw-linear && cd ctw-linear
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```
Tested with Julia 1.10.5. `Manifest.toml` is committed so the package versions are reproducible.

PyPlot needs a Python with matplotlib. If the cluster has one, point PyCall at it before instantiating
(`export PYTHON=$(which python3)`, then `julia --project=. -e 'using Pkg; Pkg.build("PyCall")'`).
If PyPlot cannot be loaded, the numerical results are still written; only the plots are skipped
(a warning is printed). You can also run with `--no-plots` and plot later on your own machine from the saved files.

Check the install (about 3 minutes): `julia --project=. test/reference_check.jl`

## Running one case

```bash
export CTW_OUTDIR=/path/outside/the/repo          # or pass --outdir=...
julia --project=. scripts/run_case.jl --Hshelf=1200 --period_d=365 --dy_km=20
julia --project=. scripts/run_case.jl --Hshelf=1200 --rank=2 --period_d=120 --dry-run    # only print the output directory
```
Any field of `RunConfig` (see `src/config.jl`) can be set as `--name=value`. Lengths are in km, depths in m,
periods in days. Control options: `--outdir`, `--overwrite`, `--no-plots`, `--save-q` (also save the complex field
vector, `q.bin`), `--dry-run`. A case that already has a `result.toml` is skipped unless `--overwrite` is given,
so resubmitting a Slurm array only runs what is missing.

`rank` selects which coastal mode is forced at the line source: 1 is the fastest poleward mode (Kelvin-like);
2 is the next one (the shelf wave in the 1200 m cases).

## Output layout (created automatically)

```
$CTW_OUTDIR/
  <physics>/<numerics>/T<period>d/
      params.toml      every parameter of this run
      result.toml      results + metadata (written last: its presence marks a finished run)
      modal_flux.csv   Kelvin-like / other poleward / equatorward modal flux vs latitude, divided by incident flux
      summary.png      partition bar chart, modal flux vs latitude, field map, coastal vs offshore amplitude
      q.bin            only with --save-q
  summary/
      all_runs.csv                          from scripts/collect.jl
      <numerics>/heatmaps.png, partition_vs_period.png   from scripts/plot_heatmaps.jl
  cases/, slurm_logs/                       from slurm/submit.sh
```
Directory names come from the parameters, for example
`slope_Hshelf1200_xs-50_Ws25_Hdeep3000_Hup500/mode1_dy20km_Lx1400km_phi4-52_sponge400-400-400km/T0365d`.
`<physics>` is `flat` or `slope_Hshelf..._xs..._Ws...` followed by `Hdeep`, `Hup` (upper-layer thickness) and `g`/`gp`
if they differ from the defaults. `<numerics>` always lists the mode, dy, Lx, latitude range and sponge widths, and adds
`rmax`, `yint`, `dx0`, `ratio`, `dxmax`, `latstride` only when they differ from the defaults. Two runs get the
same directory only if all of those match, and `params.toml` always holds the full parameter set.

## The 36-case quiescent set on Slurm

```bash
cp slurm/site.sh.example slurm/site.sh     # once; set CTW_OUTDIR (and module load julia) there. Git-ignored.
# 1. edit slurm/array.sbatch: partition/account lines, memory, time
bash slurm/submit.sh --dy_km=20                    # 3 cases x 12 periods = 36 array tasks
squeue -u $USER
# 2. when finished
source slurm/site.sh                       # sets CTW_OUTDIR in this shell
julia --project=. scripts/collect.jl       --outdir=$CTW_OUTDIR
julia --project=. scripts/plot_heatmaps.jl --outdir=$CTW_OUTDIR --dy_km=20
```
`submit.sh` passes its arguments to `scripts/make_cases.jl`, which also accepts `--cases="Hshelf:rank,..."` and
`--periods="..."`; everything else is passed to every run, e.g.
`bash slurm/submit.sh --dy_km=10 --Lx_km=1400 --periods=365,120 --cases=3000:1`.
`CTW_MAX_CONCURRENT=12` throttles the array. To rerun failed tasks, submit the same command again.

`plot_heatmaps.jl` needs the same numerics options as the runs (`--dy_km`, `--Lx_km`, sponge widths, ...) and
groups the finished runs by (geometry, forced mode). It works with any number of periods ≥ 2.

## Resources (measured on a 2-core, 7 GB machine, 2 BLAS threads)

| dy | unknowns | time per case | peak memory |
|---|---|---|---|
| 40 km | 66 k | ~1 min | 1.3 GB |
| 20 km | 132 k | ~3.5 min | 4.4 GB |
| 10 km | ~265 k | not measured: the run was killed here for lack of memory | expect several times the 20 km value; try `--mem=64G`, `--time=04:00:00` on one case first |

`result.toml` records `solve_seconds` and `peak_rss_MB` for every run, so the real numbers on your cluster are
available after the first jobs finish. The sparse LU is mostly memory-bound; extra cores help little, so 2-4 per task is plenty.

## Things to know

- The modal projection (heatmap data) selects coastally trapped modes by an energy criterion (>85 % within 150 km of the
  coast) and sorts poleward modes into "Kelvin-like" (largest overlap with the flat-bottom internal-Kelvin structure)
  and "other". It is a diagnostic of the local mode content, not a separate solve.
- The partition fractions at 40 km spacing differ by up to ~0.02 from the 20 km values (flat bottom, 365 d: west
  0.618 at 40 km, 0.607 at 20 km). Report results at the finer spacing and show the convergence.
- `P/F` in `result.toml` is the total sponge power divided by the incident flux (0.97-1.0 expected). It is a
  consistency check, not a result.
- The Jacobian-operator cross-check and everything involving a mean flow or time stepping live outside this repo.
