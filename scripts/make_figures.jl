# Figures F2-F5 from a finished sweep.
#   julia --project=. scripts/make_figures.jl --outdir=$CTW_OUTDIR --figdir=$CTW_OUTDIR/figures --dy=20 --dxmax=12 [--damping=v2] [--Hdeep=4000]
# Reads only result.toml / modal_flux.csv / wave_character.csv of completed runs (no solving).
#   F2  fig_F2_partition_H<h>.png : Kelvin-like / shelf-like / radiated fractions of the injected power vs latitude, one panel per period (rank-1 source)
#   F3  fig_F3_heatmaps.png       : cumulative radiated fraction R(lat,T) and radiation rate dR/dlat, one row per slope, with critical latitude and Kelvin-overlap=0.5 contour
#   F4  fig_F4_transfer.png       : where the energy of a rank-1 / rank-2 source is at a fixed far latitude: rank-1 mode, rank-2 mode, other trapped, radiated
#   F5  fig_F5_character_H<h>.png : radiated-wave character: barotropic energy fraction, zonal wavelength, group-velocity direction, wave flux
using CTWLinear, Printf, DelimitedFiles, Statistics
include(joinpath(@__DIR__, "..", "src", "plotting.jl"))
opt = Dict{String,String}(); for a in ARGS; m = match(r"^--(\w+)=(.*)$", a); m === nothing || (opt[m[1]] = m[2]); end
outdir = opt["outdir"]; figdir = get(opt, "figdir", joinpath(outdir, "figures")); mkpath(figdir)
dy = parse(Float64, get(opt, "dy", "20")); dxmax = parse(Float64, get(opt, "dxmax", "12"))
damping = get(opt, "damping", "v2"); Hdeep = parse(Float64, get(opt, "Hdeep", "4000")); yint = parse(Float64, get(opt, "yint", "700"))
phi_far = parse(Float64, get(opt, "phi_far", "36"))
Rearth = 6.371e6; Ω = 7.2921e-5

PD = Dict("damping"=>"legacy", "Hdeep"=>3000.0, "yint_km"=>700.0, "Lx_km"=>1400.0, "dxmax_km"=>30.0, "rw"=>1e-6)
getp(r, k) = get(r["params"], k, get(PD, k, nothing))
runs = [r for r in CTWLinear.collect_runs(outdir) if
        getp(r,"dy_km") == dy && getp(r,"dxmax_km") == dxmax && getp(r,"damping") == damping &&
        getp(r,"Hdeep") == Hdeep && getp(r,"yint_km") == yint && getp(r,"Lx_km") == 1400.0]
isempty(runs) && error("no matching runs under $outdir")
# Strong-absorber substitution (docs/paper_A_plan.md, rank-2 diagnosis): where a run with the same (Hshelf, rank, period) exists with
# the thick west absorber (Lw = 1200 km, Lx = 2600 km, rw = 3e-6 /s) it replaces the default-sponge run, because the default west
# sponge is biased for rank 2 at T <= 60 d and for rank 1 on the 750 m shelf at T <= 45 d. Disable with --no_strong=1.
function substitute_strong!(runs)
    strong = Dict{Tuple{Float64,Int,Float64},Any}()
    for r in CTWLinear.collect_runs(outdir)
        (getp(r,"dy_km") == dy && getp(r,"dxmax_km") == dxmax && getp(r,"damping") == damping && getp(r,"Hdeep") == Hdeep &&
         getp(r,"yint_km") == yint && getp(r,"Lx_km") == 2600.0 && getp(r,"Lw_km") == 1200.0 && getp(r,"rw") == 3e-6) || continue
        strong[(r["params"]["Hshelf"], r["params"]["rank"], r["params"]["period_d"])] = r
    end
    key(r) = (r["params"]["Hshelf"], r["params"]["rank"], r["params"]["period_d"])
    nrep = 0
    for i in eachindex(runs)
        haskey(strong, key(runs[i])) && (runs[i] = strong[key(runs[i])]; nrep += 1)
    end
    for k in sort(collect(keys(strong))); any(r -> key(r) == k, runs) || push!(runs, strong[k]); end
    println("strong-absorber substitution: ", length(strong), " strong runs available, ", nrep, " default runs replaced")
    return runs
end
get(opt, "no_strong", "0") == "0" && substitute_strong!(runs)
Hs_list = sort(unique(r["params"]["Hshelf"] for r in runs); rev=true)
pick(H, rk) = sort([r for r in runs if r["params"]["Hshelf"] == H && r["params"]["rank"] == rk]; by = r -> r["params"]["period_d"])
readmf(r) = (d = readdlm(joinpath(r["dir"], "modal_flux.csv"), ','; comments=true, skipstart=2); d)
readwc(r) = readdlm(joinpath(r["dir"], "wave_character.csv"), ','; comments=true, skipstart=2)
ptot(r) = r["partition"]["power_over_incident"]
phic(r) = (c1 = r["mode"]["c1_internal_kelvin_ms"]; ω = r["mode"]["omega"]; atan(c1/(2Rearth*ω))*180/pi)    # critical latitude (deg N)
nz(x) = isnan(x) ? 0.0 : x

"""replace isolated single-row outliers (modal projection losing a mode at a crossing) by the mean of the neighbours"""
function despike(v; tol=0.05)
    # rows departing from the running 5-row median by more than tol (interior rows only) are replaced by linear
    # interpolation between the nearest unflagged rows; monotone data are never altered (median of a monotone window = centre)
    n = length(v); bad = falses(n)
    for i in 3:n-2
        m = sort(v[i-2:i+2])[3]
        abs(v[i] - m) > tol && (bad[i] = true)
    end
    w = copy(v)
    for i in findall(bad)
        l = i; while l > 1 && bad[l]; l -= 1; end
        r = i; while r < n && bad[r]; r += 1; end
        w[i] = v[l] + (v[r] - v[l]) * (i - l) / (r - l)
    end
    return w
end
"""source-independent radiative loss rate kappa = -d ln F_trapped / d lat (per degree), from the despiked trapped flux"""
function kappa_curve(lat, Ftr)
    F = despike(Ftr); k = fill(NaN, length(lat))
    for i in 2:length(lat)-1
        (F[i-1] > 0.03 && F[i+1] > 0.03) || continue
        k[i] = -(log(F[i+1]) - log(F[i-1])) / (lat[i+1] - lat[i-1])
    end
    return k
end
"""fractions of P vs latitude: Kelvin-like (overlap-weighted), shelf-like (rest of trapped), radiated (cumulative)"""
function partition_curves(r)
    M = readmf(r); P = ptot(r); lat = M[:,1]
    F = [M[:,7] M[:,10] M[:,13]] ./ P; ov = [nz.(M[:,8]) nz.(M[:,11]) nz.(M[:,14])]
    Ftr = despike(M[:,5] ./ P); K = despike(vec(sum(F .* ov, dims=2))); S = Ftr .- K; R = 1 .- Ftr
    return lat, K, S, R, F, ov
end

# ---------------------------------------------------------------- F2
for H in Hs_list
    rs = pick(H, 1); isempty(rs) && continue
    n = length(rs); nc = min(n, 5); nr = cld(n, nc)
    fig, ax = subplots(nr, nc, figsize=(3.4nc, 3nr), sharey=true, squeeze=false)
    for (a, r) in zip(permutedims(ax)[:], rs)
        lat, K, S, R, _ = partition_curves(r)
        a.stackplot(lat, max.(K,0), max.(S,0), max.(R,0), colors=["C3","C0","0.75"], labels=["Kelvin-like trapped","shelf-like trapped","radiated (cumulative)"])
        a.axvline(phic(r), color="k", ls="--", lw=0.8); a.set_xlim(extrema(lat)...); a.set_ylim(0, 1.02)
        a.set_title(@sprintf("T = %g d", r["params"]["period_d"]), fontsize=9); a.set_xlabel("latitude")
    end
    ax[1,1].set_ylabel("fraction of injected power"); ax[1,1].legend(fontsize=6, loc="lower left")
    fig.suptitle(@sprintf("F2: shelf depth %g m, rank-1 source; dashed = critical latitude", H), fontsize=10)
    tight_layout(); savefig(joinpath(figdir, @sprintf("fig_F2_partition_H%g.png", H)), dpi=130); close(fig)
end

# ---------------------------------------------------------------- F3
latg = collect(range(12, 48, length=73))
fig, ax = subplots(length(Hs_list), 2, figsize=(11, 3.1*length(Hs_list)), squeeze=false)
for (i, H) in enumerate(Hs_list)
    rs = pick(H, 1); isempty(rs) && continue
    T = [r["params"]["period_d"] for r in rs]
    Rm = zeros(length(latg), length(rs)); O1 = zeros(length(latg), length(rs))
    for (j, r) in enumerate(rs)
        lat, K, S, R, F, ov = partition_curves(r)
        Rm[:, j] = [lat[argmin(abs.(lat .- l))] > l + 3 ? NaN : R[argmin(abs.(lat .- l))] for l in latg]
        O1[:, j] = [ov[argmin(abs.(lat .- l)), 1] for l in latg]
    end
    dR = fill(NaN, length(latg), length(rs))
    for (j, r) in enumerate(rs)
        M = readmf(r); lat = M[:,1]; kc = kappa_curve(lat, M[:,5] ./ ptot(r))
        dR[:, j] = [ (l > lat[1] + 0.5 && l < lat[end] - 0.5) ? kc[argmin(abs.(lat .- l))] : NaN for l in latg]
    end
    for (c, (Z, ttl, cm, lim)) in enumerate(((Rm, "cumulative radiated fraction R (source at 10.3N)", "viridis", (0, 1)), (dR, "loss rate kappa = -dlnF/dlat of trapped flux (per deg; source-independent)", "magma", (0, 0.15))))
        a = ax[i, c]; m = a.pcolormesh(T, latg, Z, cmap=cm, vmin=lim[1], vmax=lim[2], shading="nearest"); colorbar(m, ax=a)
        a.set_xscale("log"); a.plot(T, [phic(r) for r in rs], "w--", lw=1.2)
        H < Hdeep && length(T) > 1 && a.contour(T, latg, O1, levels=[0.5], colors="r", linewidths=1.0)
        a.set_title(@sprintf("H=%g m: %s", H, ttl), fontsize=9); a.set_xlabel("period (d)"); a.set_ylabel("latitude"); a.set_ylim(12, 48)
    end
end
fig.suptitle("F3: white dashed = critical latitude tan(phi_c)=c1/(2 R omega); red = Kelvin overlap of the fastest mode = 0.5", fontsize=9)
tight_layout(); savefig(joinpath(figdir, "fig_F3_heatmaps.png"), dpi=130); close(fig)

# ---------------------------------------------------------------- F4
slopes = [H for H in Hs_list if H < Hdeep]
if !isempty(slopes)
    fig, ax = subplots(length(slopes), 2, figsize=(10, 2.8*length(slopes)), squeeze=false)
    for (i, H) in enumerate(slopes), rk in 1:2
        rs = pick(H, rk); a = ax[i, rk]; isempty(rs) && continue
        T = [r["params"]["period_d"] for r in rs]; vals = zeros(4, length(rs))
        for (j, r) in enumerate(rs)
            lat, K, S, R, F, ov = partition_curves(r); n = argmin(abs.(lat .- phi_far))
            f1, f2 = F[n,1], F[n,2]; ftr = 1 - R[n]
            vals[:, j] = [f1, f2, max(ftr - f1 - f2, 0), R[n]]
        end
        a.bar(1:length(T), vals[1,:], color="C3", label="fastest mode (rank 1)")
        a.bar(1:length(T), vals[2,:], bottom=vals[1,:], color="C0", label="rank 2")
        a.bar(1:length(T), vals[3,:], bottom=vals[1,:] .+ vals[2,:], color="C2", label="other trapped")
        a.bar(1:length(T), vals[4,:], bottom=vals[1,:] .+ vals[2,:] .+ vals[3,:], color="0.75", label="radiated")
        a.set_xticks(1:length(T)); a.set_xticklabels([@sprintf("%g", t) for t in T], fontsize=7)
        a.set_title(@sprintf("H=%g m, source rank %d, at %g N", H, rk, phi_far), fontsize=9); a.set_ylabel("fraction of P"); a.set_xlabel("period (d)")
    end
    ax[1,1].legend(fontsize=6); fig.suptitle("F4: fate of the injected energy at a fixed far latitude (rows of the transfer matrix)", fontsize=10)
    tight_layout(); savefig(joinpath(figdir, "fig_F4_transfer.png"), dpi=130); close(fig)
end

# ---------------------------------------------------------------- F5
cut = parse(Float64, get(opt, "cut", "500"))
for H in Hs_list
    rs = pick(H, 1); isempty(rs) && continue
    T = [r["params"]["period_d"] for r in rs]; nl = length(latg)
    BT = fill(NaN, nl, length(rs)); LX = fill(NaN, nl, length(rs)); ANG = fill(NaN, nl, length(rs)); FW = fill(NaN, nl, length(rs))
    for (j, r) in enumerate(rs)
        d = readwc(r); d = d[d[:,1] .== cut, :]; lat = d[:,2]
        for (i, l) in enumerate(latg)
            n = argmin(abs.(lat .- l)); Ebc, Ebt = d[n,3], d[n,4]
            Ebc + Ebt > 1e-4 && (BT[i,j] = Ebt/(Ebc+Ebt))
            ok = Ebc > 1e-3 && 0.7 < d[n,7] < 1.3 && d[n,5] != 0
            ok && (LX[i,j] = 2π/abs(d[n,5])/1e3; ANG[i,j] = atan(d[n,9], -d[n,8])*180/π)
            FW[i,j] = d[n,10]
        end
    end
    fig, ax = subplots(1, 4, figsize=(17, 3.8))
    for (a, Z, ttl, cm, lim) in ((ax[1], BT, "barotropic share of offshore energy", "coolwarm", (0,1)),
                                 (ax[2], LX, "zonal wavelength of baroclinic long root (km)", "viridis", (200, 1500)),
                                 (ax[3], ANG, "group-velocity direction (deg from west; <0 = equatorward)", "RdBu_r", (-90,90)),
                                 (ax[4], FW, "baroclinic westward flux per row / P", "magma", (0, 0.03)))
        m = a.pcolormesh(T, latg, Z, cmap=cm, vmin=lim[1], vmax=lim[2], shading="nearest"); colorbar(m, ax=a); a.set_xscale("log"); a.set_xticks(T); a.set_xticklabels([@sprintf("%g",t) for t in T], fontsize=6, rotation=60); a.minorticks_off()
        a.plot(T, [phic(r) for r in rs], "k--", lw=1); a.set_ylim(12, 48); a.set_title(ttl, fontsize=8); a.set_xlabel("period (d)")
    end
    ax[1].set_ylabel("latitude (row where the wave crosses x = -$(Int(cut)) km)")
    fig.suptitle(@sprintf("F5: radiated-wave character, H = %g m (blank = estimator not valid: weak signal or not a single plane wave)", H), fontsize=9)
    tight_layout(); savefig(joinpath(figdir, @sprintf("fig_F5_character_H%g.png", H)), dpi=130); close(fig)
end
CTWLinear.write_summary_csv(runs, joinpath(figdir, "summary.csv"))
println("figures written to $figdir")
