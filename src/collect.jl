# Gather finished runs under an output directory.

"""All completed runs (those with a result.toml) under `outdir`, as Dicts with the parsed TOML plus "dir"."""
function collect_runs(outdir::AbstractString)
    runs = Dict{String,Any}[]
    for (root, _, files) in walkdir(outdir)
        "result.toml" in files || continue
        d = TOML.parsefile(joinpath(root, "result.toml")); d["dir"] = root
        push!(runs, d)
    end
    return runs
end

"""A run matches a config if every numerics/physics field except the ones in `ignore` is equal."""
function matches(run, cfg::RunConfig; ignore=(:Hshelf, :xs_km, :Ws_km, :rank, :period_d))
    for k in fieldnames(RunConfig)
        k in ignore && continue
        haskey(run["params"], string(k)) || return false
        isapprox(run["params"][string(k)], getfield(cfg, k); rtol=1e-12) || return false
    end
    return true
end

"""Write one CSV row per run (all parameters + key results). Returns the path."""
function write_summary_csv(runs, path)
    pk = string.(fieldnames(RunConfig))
    cols = vcat(pk, ["c_ms", "west", "south", "north", "power_over_incident", "solve_seconds", "peak_rss_MB", "git", "dir"])
    sort!(runs; by = r -> (r["params"]["Hshelf"], r["params"]["rank"], r["params"]["period_d"]))
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, join(cols, ","))
        for r in runs
            row = vcat([string(r["params"][k]) for k in pk],
                       [string(r["mode"]["c_ms"]), string(r["partition"]["west"]), string(r["partition"]["south"]),
                        string(r["partition"]["north"]), string(r["partition"]["power_over_incident"]),
                        string(r["meta"]["solve_seconds"]), string(r["meta"]["peak_rss_MB"]), r["meta"]["git"], r["dir"]])
            println(io, join(row, ","))
        end
    end
    return path
end
