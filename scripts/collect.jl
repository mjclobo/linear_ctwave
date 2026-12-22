# Summarise every finished run under an output directory into <outdir>/summary/all_runs.csv
#   julia --project=. scripts/collect.jl --outdir=/scratch/me/ctw
using CTWLinear
_, ctl = parse_cli(ARGS)
runs = collect_runs(ctl["outdir"])
println(length(runs), " finished runs found")
isempty(runs) || println("wrote ", write_summary_csv(runs, joinpath(ctl["outdir"], "summary", "all_runs.csv")))
