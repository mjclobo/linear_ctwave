# Plotting (PyPlot). Included by the scripts, not by the CTWLinear module, so the solver does not need Python.
# Requires `using CTWLinear` in Main first.
ENV["MPLBACKEND"] = get(ENV, "MPLBACKEND", "Agg")
using PyPlot, Printf, DelimitedFiles
using CTWLinear: LinSW, RunConfig, collect_runs, matches, numerics_name, baroclinic_speed

"""Four-panel summary of one run, saved as <dir>/summary.png."""
function plot_run(dir, cfg::RunConfig, out)
    G, p, r, M = out.G, out.p, out.r, out.M
    phi = G.phi0 .+ G.yc ./ LinSW.Rearth .* 180/pi
    _, _, (u, v, h, pr) = LinSW.flux_maps(G, p, r.q)
    fig, ax = subplots(2, 2, figsize=(13, 9.5))
    # (1) where the input energy is absorbed
    a = ax[1,1]; fr = [r.diss[2], r.diss[1], r.diss[3]] ./ r.tot
    a.bar(["south", "west", "north"], fr, color=["C0", "C1", "C2"])
    for (i, x) in enumerate(fr); a.text(i-1, x + 0.01, @sprintf("%.3f", x), ha="center"); end
    a.set_ylim(0, 1.05); a.set_ylabel("fraction of absorbed power"); a.set_title(@sprintf("sponge partition (P/F_inc = %.3f)", r.Pin_over_Finc))
    # (2) modal flux vs latitude
    a = ax[1,2]
    if size(M, 1) > 0
        a.plot(M[:,1], M[:,2], "o-", label="Kelvin-like family"); a.plot(M[:,1], M[:,3], "s-", label="other (shelf-wave) family")
        a.plot(M[:,1], M[:,2] .+ M[:,3], "k--", label="total poleward"); a.plot(M[:,1], M[:,4], ":", color="gray", label="equatorward")
        a.legend(fontsize=8)
    end
    a.set_xlabel("latitude (deg N)"); a.set_ylabel("modal flux / incident flux"); a.grid(alpha=.3); a.set_title("coastal modal energy flux")
    # (3) interface displacement map
    a = ax[2,1]; hh = real.(h[2]); near = G.xc .> -300e3
    vm = maximum(abs.(hh[near, :])); im = a.pcolormesh(G.xc./1e3, phi, hh', cmap="RdBu_r", vmin=-vm, vmax=vm, shading="nearest")
    colorbar(im, ax=a); a.set_xlabel("x (km), coast at 0"); a.set_ylabel("latitude (deg N)"); a.set_xlim(-600, 0)
    a.set_title("Re(interface displacement h2) [m], clipped to near-coast max")
    # (4) coastal vs offshore amplitude
    a = ax[2,2]
    a.plot(maximum(abs.(h[2][G.xc .> -100e3, :]), dims=1)[:], phi, label="max |h2|, within 100 km of coast")
    a.plot(maximum(abs.(h[2][G.xc .< -500e3, :]), dims=1)[:] .+ 1e-12, phi, label="max |h2|, beyond 500 km")
    a.set_xscale("log"); a.set_xlabel("|h2| (m)"); a.set_ylabel("latitude (deg N)"); a.legend(fontsize=8); a.grid(alpha=.3)
    a.set_title("coastal vs radiated amplitude")
    suptitle(@sprintf("%s | %s | T = %g d | forced c = %.3f m/s", CTWLinear.physics_name(cfg), CTWLinear.numerics_name(cfg), cfg.period_d, r.km.c), fontsize=10)
    tight_layout(rect=(0, 0, 1, 0.96)); savefig(joinpath(dir, "summary.png"), dpi=110); close(fig)
    return joinpath(dir, "summary.png")
end

"""Heatmaps of modal flux (period x latitude) and sponge partition vs period for every group of runs under `outdir`
that matches `cfg` in all numerics/physics fields except slope geometry, mode rank and period."""
function plot_heatmaps(outdir, cfg::RunConfig)
    runs = [r for r in collect_runs(outdir) if matches(r, cfg)]
    isempty(runs) && (println("no matching runs under $outdir"); return String[])
    key(r) = (r["params"]["Hshelf"] == r["params"]["Hdeep"] ? (r["params"]["Hshelf"], 0.0, 0.0) :
              (r["params"]["Hshelf"], r["params"]["xs_km"], r["params"]["Ws_km"]), r["params"]["rank"])
    groups = sort(unique(key.(runs)); by = k -> (k[1][1] == cfg.Hdeep ? 0 : 1, -k[1][1], k[2]))
    sumdir = joinpath(outdir, "summary", numerics_name(cfg; with_mode=false)); mkpath(sumdir)
    label(k) = (k[1][2] == 0.0 && k[1][3] == 0.0 ? "flat bottom" : @sprintf("shelf %g m", k[1][1])) * ", forced mode $(k[2])"
    outfiles = String[]
    c1 = baroclinic_speed(LinSW.Params(g=cfg.g, gp=cfg.gp, H1=cfg.H1, Hdeep=cfg.Hdeep, Hshelf=cfg.Hdeep))
    # ---- sponge partition vs period
    fig, ax = subplots(1, 3, figsize=(15, 4.3), sharey=true)
    for (i, nm) in enumerate(("south", "west", "north"))
        for k in groups
            rs = sort([r for r in runs if key(r) == k]; by = r -> r["params"]["period_d"])
            ax[i].plot([r["params"]["period_d"] for r in rs], [r["partition"][nm] for r in rs], "o-", label=label(k), ms=4)
        end
        ax[i].set_xscale("log"); ax[i].set_xlabel("forcing period (days)"); ax[i].set_title("absorbed in $nm sponge"); ax[i].grid(alpha=.3)
    end
    ax[1].set_ylabel("fraction of absorbed power"); ax[1].legend(fontsize=8)
    tight_layout(); f = joinpath(sumdir, "partition_vs_period.png"); savefig(f, dpi=110); close(fig); push!(outfiles, f)
    # ---- modal-flux heatmaps (period x latitude)
    cols = ["Kelvin-like family", "other (shelf-wave) family", "total coastal-mode flux"]
    nper = Dict(k => length([r for r in runs if key(r) == k]) for k in groups)
    if maximum(values(nper)) >= 2
        fig, ax = subplots(length(groups), 3, figsize=(15, 3.7*length(groups) + 1.5), sharex=true, sharey=true, squeeze=false)
        im = nothing
        for (rI, k) in enumerate(groups)
            rs = sort([r for r in runs if key(r) == k && isfile(joinpath(r["dir"], "modal_flux.csv"))]; by = r -> r["params"]["period_d"])
            length(rs) >= 2 || continue
            Ms = [readdlm(joinpath(r["dir"], "modal_flux.csv"), ',', Float64; comments=true, skipstart=2) for r in rs]
            all(size(M, 1) == size(Ms[1], 1) for M in Ms) || continue
            # normalise by the power actually injected (P/F_inc * F_inc), not the nominal incident flux: the launched amplitude just north
            # of the source differs from 1 by the near-source scattered field, so P/F_inc != 1 (see docs/paper_A_plan.md)
            for (i, r) in enumerate(rs); Ms[i][:, 2:4] ./= r["partition"]["power_over_incident"]; end
            periods = [r["params"]["period_d"] for r in rs]; lat = Ms[1][:, 1]
            for c in 1:3
                Z = zeros(length(periods), length(lat))
                for (i, M) in enumerate(Ms); Z[i, :] = c == 3 ? M[:,2] .+ M[:,3] : M[:,c+1]; end
                a = ax[rI, c]; im = a.pcolormesh(lat, periods, Z, cmap="viridis", vmin=0, vmax=1, shading="nearest")
                φc = atand.(c1 .* periods .* 86400 ./ (4π*LinSW.Rearth)); a.plot(φc, periods, "w--", lw=1.5, label="flat-bottom critical latitude")
                a.set_yscale("log"); a.set_xlim(minimum(lat), maximum(lat)); a.set_ylim(minimum(periods), maximum(periods))
                rI == 1 && a.set_title(cols[c], fontsize=10)
                c == 1 && a.set_ylabel("$(label(k))\nperiod (days)", fontsize=9)
                rI == length(groups) && a.set_xlabel("latitude (deg N)")
            end
        end
        ax[1,1].legend(fontsize=7, loc="upper left")
        cb = fig.colorbar(im, ax=vec(ax), shrink=0.8, pad=0.02); cb.set_label("poleward modal energy flux / injected power")
        f = joinpath(sumdir, "heatmaps.png"); savefig(f, dpi=110, bbox_inches="tight"); close(fig); push!(outfiles, f)
    end
    # ---- ranked-mode figure: cumulative radiated fraction R(phi) and flux in the two fastest trapped modes (rank = phase-speed order)
    if maximum(values(nper)) >= 2
        fig, ax = subplots(length(groups), 3, figsize=(15, 3.7*length(groups) + 1.5), sharex=true, sharey=true, squeeze=false)
        im = nothing; drew = false
        for (rI, k) in enumerate(groups)
            rs = sort([r for r in runs if key(r) == k && isfile(joinpath(r["dir"], "modal_flux.csv"))]; by = r -> r["params"]["period_d"])
            length(rs) >= 2 || continue
            Ms = [readdlm(joinpath(r["dir"], "modal_flux.csv"), ',', Float64; comments=true, skipstart=2) for r in rs]
            all(size(M, 2) >= 14 && size(M, 1) == size(Ms[1], 1) for M in Ms) || continue
            periods = [r["params"]["period_d"] for r in rs]; lat = Ms[1][:, 1]
            PF = [r["partition"]["power_over_incident"] for r in rs]
            Z = [zeros(length(periods), length(lat)) for _ in 1:5]       # R, F1, F2, ov1, ov2
            for (i, M) in enumerate(Ms)
                Z[1][i, :] = 1 .- M[:, 5] ./ PF[i]; Z[2][i, :] = M[:, 7] ./ PF[i]; Z[3][i, :] = M[:, 10] ./ PF[i]
                Z[4][i, :] = M[:, 8]; Z[5][i, :] = M[:, 11]
            end
            titles = ["radiated fraction R = 1 - F_trapped / P", "flux in fastest trapped mode (rank 1) / P", "flux in rank-2 mode / P"]
            for c in 1:3
                a = ax[rI, c]; im = a.pcolormesh(lat, periods, Z[c], cmap="viridis", vmin=0, vmax=1, shading="nearest")
                φc = atand.(c1 .* periods .* 86400 ./ (4π*LinSW.Rearth)); a.plot(φc, periods, "w--", lw=1.5)
                c >= 2 && a.contour(lat, periods, Z[c+2], levels=[0.5], colors="r", linewidths=1.2)   # red: Kelvin overlap = 0.5
                a.set_yscale("log"); a.set_xlim(minimum(lat), maximum(lat)); a.set_ylim(minimum(periods), maximum(periods))
                rI == 1 && a.set_title(titles[c], fontsize=10)
                c == 1 && a.set_ylabel("$(label(k))\nperiod (days)", fontsize=9)
                rI == length(groups) && a.set_xlabel("latitude (deg N)")
            end
            drew = true
        end
        if drew
            cb = fig.colorbar(im, ax=vec(ax), shrink=0.8, pad=0.02); cb.set_label("fraction of injected power")
            f = joinpath(sumdir, "heatmaps_ranked.png"); savefig(f, dpi=110, bbox_inches="tight"); push!(outfiles, f)
        end
        close(fig)
    end
    return outfiles
end
