# Heatmaps (period x latitude) and partition-vs-period plots from all finished runs that share the numerics given here.
#   julia --project=. scripts/plot_heatmaps.jl --outdir=/scratch/me/ctw --dy_km=20
# Pass the same numerics options (--dy_km, --Lx_km, sponge widths, ...) as were used for the runs.
using CTWLinear
cfg, ctl = parse_cli(ARGS)
isempty(ctl["outdir"]) && error("give --outdir=PATH or set CTW_OUTDIR")
include(joinpath(@__DIR__, "..", "src", "plotting.jl"))
for f in Base.invokelatest(plot_heatmaps, ctl["outdir"], cfg); println("wrote ", f); end
