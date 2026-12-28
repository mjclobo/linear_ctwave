# Run one forced solve. Example:
#   julia --project=. scripts/run_case.jl --outdir=/scratch/me/ctw --Hshelf=1200 --period_d=365 --dy_km=20
# Options: any RunConfig field as --name=value (see src/config.jl), plus
#   --outdir=PATH (or env CTW_OUTDIR)  --overwrite  --no-plots  --save-q  --dry-run
using CTWLinear, Printf
cfg, ctl = parse_cli(ARGS)
isempty(ctl["outdir"]) && error("give --outdir=PATH (outside the repo) or set CTW_OUTDIR")
dir = rundir(cfg, ctl["outdir"])
if ctl["dry-run"]; println(dir); exit(0); end
if !ctl["overwrite"] && isfile(joinpath(dir, "result.toml"))
    println("already done, skipping (use --overwrite to rerun): $dir"); exit(0)
end
println("run directory: $dir"); flush(stdout)
if !ctl["overwrite"] && isfile(joinpath(dir, "no_mode.txt"))
    println("no such coastal mode (recorded earlier), skipping: $dir"); exit(0)
end
out = try
    run_case(cfg, dir; save_q=ctl["save-q"])
catch e
    if e isa ErrorException && startswith(e.msg, "MODE_NOT_FOUND")
        mkpath(dir); write(joinpath(dir, "no_mode.txt"), e.msg * "\n")
        println("SKIPPED: ", e.msg); exit(0)
    end
    rethrow()
end
p = out.res["partition"]
println(@sprintf("c = %.3f m/s | south %.4f west %.4f north %.4f | P/F %.4f | %.0f s | peak RSS %.0f MB",
        out.res["mode"]["c_ms"], p["south"], p["west"], p["north"], p["power_over_incident"],
        out.res["meta"]["total_seconds"], out.res["meta"]["peak_rss_MB"])); flush(stdout)
if !ctl["no-plots"]
    try
        include(joinpath(@__DIR__, "..", "src", "plotting.jl"))
        println("wrote ", Base.invokelatest(plot_run, dir, cfg, out))
    catch e
        @warn "plotting failed (numerical results are already saved; rerun with --no-plots to silence)" exception=(e, catch_backtrace())
    end
end
