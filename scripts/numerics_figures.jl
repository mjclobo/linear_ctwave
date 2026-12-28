# Numerical-robustness figures/tables (F8) from the conv_*, damping_study and source_lat jobs.
#   julia --project=. scripts/numerics_figures.jl --outdir=$CTW_OUTDIR --figdir=$CTW_OUTDIR/figures
using CTWLinear, Printf, DelimitedFiles
include(joinpath(@__DIR__, "..", "src", "plotting.jl"))
opt = Dict{String,String}(); for a in ARGS; m = match(r"^--(\w+)=(.*)$", a); m === nothing || (opt[m[1]] = m[2]); end
outdir = opt["outdir"]; figdir = get(opt, "figdir", joinpath(outdir, "figures")); mkpath(figdir)
runs = CTWLinear.collect_runs(outdir)
const PDEF = Dict("damping"=>"legacy", "rw"=>1e-6, "rns"=>3e-5, "rnsoff"=>1e-6, "xc_km"=>300.0, "Lw_km"=>400.0, "Lx_km"=>1400.0,
                  "yint_km"=>700.0, "Hdeep"=>3000.0, "dxmax_km"=>30.0, "dy_km"=>20.0)
P(r, k) = get(r["params"], k, get(PDEF, k, nothing))
key(r) = (P(r,"Hshelf"), P(r,"rank"), P(r,"period_d"))
rad(r) = r["modal"]["radiated_fraction_last_section"]
ws(r) = r["partition"]["west"] + r["partition"]["south"]
base(r) = P(r,"damping") == "v2" && P(r,"Hdeep") == 4000 && P(r,"Lx_km") == 1400 && P(r,"yint_km") == 700 && P(r,"rw") == 1e-6 && P(r,"rnsoff") == 1e-6 && P(r,"Lw_km") == 400

# ---- grid convergence: (dy, dxmax) variants of the same case
open(joinpath(figdir, "convergence_table.csv"), "w") do io
    println(io, "Hshelf,rank,period_d,dy_km,dxmax_km,west,south,north,west_plus_south,radiated_last_section,P_over_F,solve_s,total_s,rss_MB")
    for r in sort(filter(r -> base(r) && P(r,"dy_km") <= 20, runs); by = r -> (key(r), -P(r,"dy_km"), -P(r,"dxmax_km")))
        @printf(io, "%g,%d,%g,%g,%g,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.0f,%.0f,%.0f\n", key(r)..., P(r,"dy_km"), P(r,"dxmax_km"),
                r["partition"]["west"], r["partition"]["south"], r["partition"]["north"], ws(r), rad(r), r["partition"]["power_over_incident"],
                r["meta"]["solve_seconds"], r["meta"]["total_seconds"], r["meta"]["peak_rss_MB"])
    end
end
cases = sort(unique(key(r) for r in runs if base(r) && P(r,"dy_km") <= 20 && P(r,"dxmax_km") == 8 || (base(r) && P(r,"dy_km") == 10)))
if !isempty(cases)
    cfgs = [(20.0, 12.0, "dy20 dxmax12"), (20.0, 8.0, "dy20 dxmax8"), (10.0, 12.0, "dy10 dxmax12")]
    fig, ax = subplots(1, 2, figsize=(12, 4))
    for (c, (lab_, f)) in enumerate((("radiated fraction at last section", rad), ("west + south sponge fraction", ws)))
        for (i, (dyv, dxv, lab)) in enumerate(cfgs)
            ys = [begin rr = [r for r in runs if base(r) && key(r) == k && P(r,"dy_km") == dyv && P(r,"dxmax_km") == dxv]; isempty(rr) ? NaN : f(rr[1]) end for k in cases]
            ax[c].plot(1:length(cases), ys, "o", label=lab, ms=7 - 1.5i)
        end
        ax[c].set_xticks(1:length(cases)); ax[c].set_xticklabels([@sprintf("H%g r%d\nT%g", k...) for k in cases], fontsize=7); ax[c].set_title(lab_, fontsize=9)
    end
    ax[1].legend(fontsize=8); tight_layout(); savefig(joinpath(figdir, "fig_F8_convergence.png"), dpi=130); close(fig)
end

# ---- damping study (dy 40): variants of the damping layers at fixed case
function variant(r)
    P(r,"damping") == "legacy" && return "legacy 3e-5"
    P(r,"Lx_km") == 2600 && return "REF Lw1200 rw3e-7"
    P(r,"Lw_km") == 800 && return "Lw800"
    P(r,"rw") == 3e-7 && return "rw3e-7"; P(r,"rw") == 3e-6 && return "rw3e-6"; P(r,"rnsoff") == 1e-5 && return "rnsoff1e-5"
    return "default (rw1e-6)"
end
ds = [r for r in runs if P(r,"dy_km") == 40 && P(r,"dxmax_km") == 30 && P(r,"Hdeep") == 4000 && P(r,"yint_km") == 700]
if !isempty(ds)
    vnames = ["default (rw1e-6)", "rw3e-7", "rw3e-6", "rnsoff1e-5", "Lw800", "REF Lw1200 rw3e-7", "legacy 3e-5"]
    ks = sort(unique(key(r) for r in ds))
    open(joinpath(figdir, "damping_table.csv"), "w") do io
        println(io, "Hshelf,rank,period_d,variant,west,south,north,radiated_last_section,P_over_F")
        for k in ks, v in vnames, r in ds
            key(r) == k && variant(r) == v && @printf(io, "%g,%d,%g,%s,%.4f,%.4f,%.4f,%.4f,%.4f\n", k..., v, r["partition"]["west"], r["partition"]["south"], r["partition"]["north"], rad(r), r["partition"]["power_over_incident"])
        end
    end
    fig, ax = subplots(1, length(ks), figsize=(2.3length(ks), 3.8), sharey=true, squeeze=false)
    for (a, k) in zip(ax[1,:], ks)
        for (i, v) in enumerate(vnames)
            rr = [r for r in ds if key(r) == k && variant(r) == v]; isempty(rr) || a.plot(i, rad(rr[1]), "o")
        end
        a.set_xticks(1:length(vnames)); a.set_xticklabels(vnames, rotation=80, fontsize=6); a.set_title(@sprintf("H%g r%d T%g", k...), fontsize=7)
    end
    ax[1,1].set_ylabel("radiated fraction (last section)"); tight_layout(); savefig(joinpath(figdir, "fig_F8_damping.png"), dpi=130); close(fig)
end

# ---- source latitude
sl = [r for r in runs if base(r) && P(r,"dy_km") == 20 && P(r,"dxmax_km") == 12 && P(r,"Hdeep") == 4000]
cs = sort(unique(key(r) for r in sl if P(r,"yint_km") != 700))
if !isempty(cs)
    fig, ax = subplots(1, length(cs), figsize=(3.4length(cs), 3.4), squeeze=false)
    for (a, k) in zip(ax[1,:], cs), r in sort([r for r in sl if key(r) == k]; by = r -> P(r,"yint_km"))
        d = readdlm(joinpath(r["dir"], "modal_flux.csv"), ','; comments=true, skipstart=2)
        a.plot(d[:,1], 1 .- d[:,5] ./ r["partition"]["power_over_incident"], label=@sprintf("source %.1f N", r["mode"]["forcing_lat_deg"]))
        a.set_title(@sprintf("H%g r%d T%g", k...), fontsize=8); a.set_xlabel("latitude")
    end
    ax[1,1].set_ylabel("cumulative radiated fraction"); ax[1,1].legend(fontsize=6); tight_layout(); savefig(joinpath(figdir, "fig_F8_source_latitude.png"), dpi=130); close(fig)
end
println("numerics figures/tables written to $figdir")
