# Synthesis figures S1-S4 for the quiescent beta-plane sparse-solver results (paper A "temporary bow").
#   julia --project=. scripts/synthesis_figures.jl --summary=PATH/summary.csv --kappa=PATH/kappa_collapse.csv \
#         --outdir=$CTW_OUTDIR --figdir=$CTW_OUTDIR/figures
# summary.csv : output of collect.jl / make_figures (all runs, incl. strong-absorber rows)
# kappa_collapse.csv : output of scripts/diagnostics/kappa_collapse.jl (flat bottom, H=4000)
# --outdir is only needed for S4a (per-run modal_flux.csv); the run dirs listed in summary.csv are re-rooted
#   onto --outdir (everything up to and including "/output/" is replaced).  S4a is skipped if the files are absent.
# Closed-form flat-bottom prediction (no fitted constants), see McCalpin 1995 eq 6,16,20-21 and docs/paper_A_plan.md:
#   -d ln F/d phi = cot(phi) * sqrt(1 - 4 xi^2),   xi = omega R tan(phi)/c  (zero for xi>0.5; ocean-boundary critical latitude)
using PyPlot, DelimitedFiles, Printf, Statistics

function parse_args()
    a = Dict("summary"=>"summary.csv", "kappa"=>"kappa_collapse.csv", "outdir"=>"", "figdir"=>"figures", "rc"=>"")
    for s in ARGS
        m = match(r"^--(\w+)=(.*)$", s); m === nothing && continue
        a[m.captures[1]] = m.captures[2]
    end
    return a
end
const A = parse_args()
mkpath(A["figdir"])
const Om = 7.2921e-5; const Rearth = 6.371e6

kappa_th(T, latdeg, c) = (ph = deg2rad(latdeg); w = 2pi/(T*86400); xi = w*Rearth*tan(ph)/c;
                          (pi/180)/tan(ph)*sqrt(max(0.0, 1 - 4xi^2)))
function R_th(T, c; lat0=10.2, lat1=50.0, n=2000)       # radiated fraction (1-F/P) integrated from source to lat1
    la = range(lat0, lat1; length=n); k = [kappa_th(T, l, c) for l in la]
    I = sum((k[1:end-1] .+ k[2:end]) ./ 2 .* diff(collect(la)))
    return 1 - exp(-I)
end

# ---------------- read summary.csv (header contains a quoted tuple; parse by position) ----------------
struct Run; H::Float64; T::Float64; rank::Int; Lx::Float64; Lw::Float64; rw::Float64
            c::Float64; west::Float64; south::Float64; north::Float64; PF::Float64; dir::String; end
runs = Run[]
const default_ws = Dict{Tuple{Float64,Float64,Int},Float64}()   # (H,T,rank) -> default-sponge W+S read from sibling run dirs
for (i, ln) in enumerate(eachline(A["summary"]))
    i == 1 && continue
    f = split(ln, ','); length(f) < 36 && continue
    p(j) = parse(Float64, f[j])
    push!(runs, Run(p(5), p(8), Int(p(9)), p(12), p(19), p(23), p(28), p(29), p(30), p(31), p(32), String(f[end])))
end
# strong-absorber runs are not in summary.csv from collect.jl: scan --outdir for *Lx2600km* run dirs (result.toml)
if !isempty(A["outdir"])
    for (root, _, files) in walkdir(A["outdir"])
        "result.toml" in files || continue
        occursin("Lx2600km", root) || continue
        m = match(r"Hshelf([\d.]+)_.*mode(\d)_.*T(\d+)d$", root); m === nothing && continue
        H = parse(Float64, m.captures[1]); rk = parse(Int, m.captures[2]); T = parse(Float64, m.captures[3])
        txt = read(joinpath(root, "result.toml"), String)
        g(k) = (mm = match(Regex("^"*k*" = ([-+0-9.eE]+)", "m"), txt); mm === nothing ? NaN : parse(Float64, mm.captures[1]))
        d = filter(q -> q.H==H && q.T==T && q.rank==rk && q.Lx==1400, runs)
        c = isempty(d) ? 2.0908342 : d[1].c
        push!(runs, Run(H, T, rk, 2600.0, 1200.0, 3e-6, c, g("west"), g("south"), g("north"), g("power_over_incident"), root))
        # matching default-sponge run (sibling dir) for the S4c comparison: summary.csv may already hold substituted values
        sib = replace(root, "Lx2600km" => "Lx1400km", "sponge1200-400-400km" => "sponge400-400-400km", "_rw3e-06" => "")
        fs = joinpath(sib, "result.toml")
        if isfile(fs)
            t2 = read(fs, String)
            g2(k) = (mm = match(Regex("^"*k*" = ([-+0-9.eE]+)", "m"), t2); mm === nothing ? NaN : parse(Float64, mm.captures[1]))
            default_ws[(H, T, rk)] = g2("west") + g2("south")
        end
    end
end
isstrong(r) = r.Lx == 2600 && r.Lw == 1200 && r.rw == 3e-6
isdef(r) = r.Lx == 1400
# best estimate: strong absorber where available, else default
function best(H, T, rank)
    s = filter(r -> r.H==H && r.T==T && r.rank==rank && isstrong(r), runs)
    !isempty(s) && return s[1], true
    d = filter(r -> r.H==H && r.T==T && r.rank==rank && isdef(r), runs)
    return isempty(d) ? (nothing, false) : (d[1], false)
end
Hs = [4000.0, 3250.0, 2250.0, 1500.0, 750.0]
colH = Dict(4000.0=>"#222222", 3250.0=>"#7b3294", 2250.0=>"#2c7bb6", 1500.0=>"#1a9641", 750.0=>"#d95f02")

kc = readdlm(A["kappa"], ','; skipstart=1)
Tk = kc[:,1]; latk = kc[:,2]; xik = kc[:,3]; Fk = kc[:,4]; kapk = kc[:,5]; Kk = kc[:,6]
c1 = 2.0908342

rc("font"; size=9); rc("axes"; linewidth=0.7)

# =========================== S1: regime map ===========================
fig, ax = subplots(1, 2, figsize=(11, 4.2), gridspec_kw=Dict("width_ratios"=>[1.15, 1]))
let a = ax[1]
    Ts = sort(unique(Tk)); lats = sort(unique(latk))
    # flat bottom: trapped fraction F/P on (T, lat): points are on a common latitude grid per T
    Fg = fill(NaN, length(lats), length(Ts))
    for (j, T) in enumerate(Ts)
        m = Tk .== T
        Fg[:, j] = [let i = argmin(abs.(latk[m] .- l)); abs(latk[m][i]-l) < 0.5 ? Fk[m][i] : NaN end for l in lats]
    end
    pcm = a.pcolormesh(Ts, lats, Fg; cmap="viridis", vmin=0, vmax=1, shading="nearest")
    colorbar(pcm, ax=a, label=L"trapped flux $F/P$ (flat bottom, $H=4000$ m)")
    Tg = 10 .^ range(log10(25), log10(1500); length=200)
    for (xi, ls, lab) in ((0.5, "-", L"\xi=0.5\ (\mathrm{critical\ latitude})"), (1.0, "--", L"\xi=1"), (3.0, ":", L"\xi=3"))
        lc = [rad2deg(atan(xi*c1/(Rearth*2pi/(T*86400)))/1) for T in Tg]   # tan(phi)=xi c/(omega R) -> see below
        lc = [rad2deg(atan(xi*c1/(Rearth*(2pi/(T*86400))))) for T in Tg]
        # xi = omega R tan(phi)/c  =>  tan(phi) = xi c /(omega R)
        a.plot(Tg, lc, "w"*ls, lw=1.4, label=lab)
    end
    a.set_xscale("log"); a.set_xlim(25, 1500); a.set_ylim(10, 52)
    a.set_xlabel("forcing period (d)"); a.set_ylabel("latitude (deg N)")
    a.legend(loc="upper right", fontsize=7.5, framealpha=0.85)
    a.set_title("(a) where a poleward Kelvin wave radiates (flat bottom)")
    a.text(40, 33, "ξ≫1: adiabatic,\nKelvin→shelf conversion\n(Allen–Romea 1980)", color="k", fontsize=7.5, ha="left")
    a.text(450, 28, "ξ<0.5:\nradiates\n(Clarke–Shi 1991,\nMcCalpin 1995)", color="w", fontsize=7.5, ha="center")
end
let a = ax[2]
    Tl = [30.0, 45, 60, 90, 120, 180, 270, 365, 540, 730, 1095, 1460]
    Tg = 10 .^ range(log10(28), log10(1500); length=150)
    for H in Hs
        T_ = Float64[]; R_ = Float64[]; Rs = Float64[]; Ts_ = Float64[]
        for T in Tl
            r, st = best(H, T, 1); r === nothing && continue
            push!(T_, T); push!(R_, r.west + r.south)
        end
        a.plot(T_, R_, "o-", color=colH[H], ms=4, lw=1.2, label=@sprintf("H=%d m", H))
    end
    a.plot(Tg, [R_th(T, c1) for T in Tg], "k--", lw=1.0, label="closed form (c fixed)")
    a.set_xscale("log"); a.set_xlabel("forcing period (d)")
    a.set_ylabel("radiated fraction of injected power (W+S sponge)")
    a.set_ylim(-0.02, 0.85); a.legend(fontsize=7.5, ncol=2, loc="upper left"); a.grid(alpha=0.25)
    a.set_title("(b) fraction radiated by 50°N, Kelvin-like source")
end
fig.tight_layout(); fig.savefig(joinpath(A["figdir"], "S1_regime_map.png"), dpi=200); close(fig)

# =========================== S2: flat-bottom theory vs model ===========================
fig, ax = subplots(1, 3, figsize=(13, 3.9))
let a = ax[1]
    for (T, col) in zip((120, 180, 270, 365, 730, 1460), ("#d73027", "#fc8d59", "#fee08b", "#91cf60", "#1a9850", "#2c7bb6"))
        m = Tk .== T; la = latk[m]; kp = kapk[m]
        a.plot(la, kp, ".", color=col, ms=4)
        lt = range(minimum(la), maximum(la); length=300)
        a.plot(lt, [kappa_th(T, l, c1) for l in lt], "-", color=col, lw=1.1, label=@sprintf("%d d", T))
    end
    a.set_xlabel("latitude (deg N)"); a.set_ylabel(L"$\kappa=-d\ln F_{trapped}/d\phi$  (deg$^{-1}$)")
    a.set_ylim(-0.005, 0.085); a.legend(fontsize=7.5, title="period"); a.grid(alpha=0.25)
    a.set_title("(a) loss rate: model (dots) vs closed form (lines)")
end
let a = ax[2]
    sel = [(T=>col) for (T, col) in zip((270, 365, 540, 730, 1095), ("#d73027", "#fc8d59", "#91cf60", "#1a9850", "#2c7bb6"))]
    for (T, col) in sel
        m = (Tk .== T) .& (xik .> 0.03) .& (xik .< 0.5) .& (Fk .> 0.05)
        a.plot(xik[m], Kk[m], ".", color=col, ms=4, label=@sprintf("%d d", T))
    end
    xx = range(0.03, 0.499; length=200)
    for ph in (15.0, 30.0, 45.0)      # theory depends on latitude too -> shows spread of the collapse
        a.plot(xx, cosd(ph)^2 .* sqrt.(1 .- 4 .* xx.^2) ./ xx, "k", lw=0.8, ls=ph==15 ? "-" : (ph==30 ? "--" : ":"),
               label=@sprintf("theory, φ=%d°", ph))
    end
    a.set_yscale("log"); a.set_xlabel(L"$\xi=\omega f/(\beta c)$"); a.set_ylabel(L"$K=-d\ln F/d\xi$")
    a.legend(fontsize=7, ncol=2); a.grid(alpha=0.25)
    a.set_title("(b) ξ-collapse is approximate: φ-dependence (cos²φ)")
end
let a = ax[3]
    Tl = [120.0, 180, 270, 365, 540, 730, 1095, 1460]
    mod_R = Float64[]; th_R = Float64[]
    for T in Tl
        m = (Tk .== T); push!(mod_R, 1 - Fk[m][end]); push!(th_R, R_th(T, c1; lat1=maximum(latk[m])))
    end
    a.plot(Tl, mod_R, "ko", label="model (flat bottom)"); a.plot(Tl, th_R, "r-", label="closed form, no fitted constants")
    a.set_xscale("log"); a.set_xlabel("forcing period (d)"); a.set_ylabel("radiated fraction by 46°N")
    a.set_ylim(0, 0.85); a.legend(fontsize=8, loc="lower right"); a.grid(alpha=0.25)
    for (T, m_, t_) in zip(Tl, mod_R, th_R); a.text(T, m_-0.07, @sprintf("%+.3f", t_-m_), fontsize=6.5, ha="center", color="r"); end
    a.set_title("(c) integrated radiation (labels: theory − model)")
end
fig.tight_layout(); fig.savefig(joinpath(A["figdir"], "S2_flatbottom_theory.png"), dpi=200); close(fig)

# =========================== S3: shelf depth ===========================
fig, ax = subplots(1, 3, figsize=(13, 3.9))
let a = ax[1]
    Tl = [30.0, 45, 60, 90, 120, 180, 270, 365, 540, 730, 1095, 1460]
    for H in Hs
        x = Float64[]; y = Float64[]; yt = Float64[]
        for T in Tl
            r, st = best(H, T, 1); r === nothing && continue
            push!(x, T); push!(y, r.west + r.south); push!(yt, R_th(T, r.c))
        end
        a.plot(x, y, "o", color=colH[H], ms=4)
        a.plot(x, yt, "-", color=colH[H], lw=1.0, label=@sprintf("H=%d m", H))
    end
    a.set_xscale("log"); a.set_xlabel("forcing period (d)"); a.set_ylabel("radiated fraction (W+S)")
    a.legend(fontsize=7.5, title="dots model, lines theory\n(flat bottom, local c1)"); a.grid(alpha=0.25); a.set_ylim(-0.02, 0.85)
    a.set_title("(a) Kelvin-like source: slope adds radiation at T≲400 d")
end
let a = ax[2]
    Tl = [30.0, 45, 60, 90, 120, 180, 270, 365, 540, 730, 1095, 1460]
    for H in Hs[2:end]
        x = Float64[]; y = Float64[]
        for T in Tl
            r, st = best(H, T, 1); r === nothing && continue
            push!(x, T); push!(y, (r.west + r.south) - R_th(T, r.c))
        end
        a.plot(x, y, "o-", color=colH[H], ms=4, label=@sprintf("H=%d m", H))
    end
    a.axhline(0, color="k", lw=0.6); a.set_xscale("log"); a.set_xlabel("forcing period (d)")
    a.set_ylabel("model − flat-bottom theory"); a.legend(fontsize=7.5); a.grid(alpha=0.25)
    a.set_title("(b) excess radiation relative to flat-bottom closed form")
end
let a = ax[3]
    for H in Hs[2:end]
        x = Float64[]; y = Float64[]; Tl = [30.0, 45, 60, 90]
        for T in Tl
            r, st = best(H, T, 2); r === nothing && continue
            push!(x, T); push!(y, r.west + r.south + (r.north > 0 ? 0 : 0))
        end
        a.plot(x, y, "s-", color=colH[H], ms=4, label=@sprintf("H=%d m, rank 2", H))
    end
    for H in (1500.0, 750.0)
        x = Float64[]; y = Float64[]
        for T in (30.0, 45, 60, 90)
            r, st = best(H, T, 1); r === nothing && continue
            push!(x, T); push!(y, r.west + r.south)
        end
        a.plot(x, y, "o--", color=colH[H], ms=3, lw=0.9, mfc="none", label=@sprintf("H=%d m, rank 1", H))
    end
    a.set_xlabel("forcing period (d)"); a.set_ylabel("radiated fraction (W+S, strong absorber)"); a.set_ylim(0, 1.3)
    a.legend(fontsize=7, ncol=2, loc="upper center"); a.grid(alpha=0.25)
    a.set_title("(c) rank-2 (shelf-like) modes leak, even at ξ≫1")
end
fig.tight_layout(); fig.savefig(joinpath(A["figdir"], "S3_shelf_depth.png"), dpi=200); close(fig)

# =========================== S4: conversion + robustness ===========================
fig, ax = subplots(1, 3, figsize=(13, 3.9))
function rerooted(d)
    isempty(A["outdir"]) && return d
    i = findlast("/output/", d); i === nothing && return d
    return joinpath(A["outdir"], d[last(i)+1:end])
end
let (a1, a2) = (ax[1], ax[2])
    cases = [(750.0, 60.0, a1), (750.0, 30.0, a1), (1500.0, 30.0, a2)]
    ls = Dict(60.0=>"-", 30.0=>"--")
    n = 0
    for (H, T, a) in cases
        r, st = best(H, T, 1); r === nothing && continue
        f = joinpath(rerooted(r.dir), "modal_flux.csv"); !isfile(f) && continue
        d = readdlm(f, ','; skipstart=2); n += 1
        P = r.PF > 0 ? r.PF : 1.0           # modal_flux is /F_inc -> divide by P/F_inc to get flux/P
        la = d[:,1]
        a.plot(la, d[:,7] ./ P, "-",  color="#1a9641", lw=1.4, ls=ls[T], label=@sprintf("Kelvin-like, T=%d d", T))
        a.plot(la, d[:,10] ./ P, "-", color="#d95f02", lw=1.4, ls=ls[T], label=@sprintf("shelf-like (rank 2), T=%d d", T))
        a.plot(la, d[:,5] ./ P, "-",  color="k", lw=1.0, ls=ls[T], label=@sprintf("total trapped, T=%d d", T))
        a.set_title(@sprintf("(%s) modal partition, H=%d m", a === a1 ? "a" : "b", H))
    end
    for a in (a1, a2)
        a.set_xlabel("latitude (deg N)"); a.set_ylabel("modal flux / injected power"); a.set_ylim(-0.02, 1.05)
        a.grid(alpha=0.25); a.legend(fontsize=6.5)
    end
    n == 0 && (a1.text(0.5, 0.5, "run dirs not found\n(--outdir)", transform=a1.transAxes, ha="center"))
end
let a = ax[3]
    for rank in (1, 2)
        x = Float64[]; y = Float64[]; lab = String[]
        for r in runs
            isstrong(r) || continue; r.rank == rank || continue
            key = (r.H, r.T, rank)
            if haskey(default_ws, key)
                push!(x, default_ws[key]); push!(y, r.west + r.south)
            else                                   # fallback: summary row (valid only if summary.csv was not substituted)
                d = filter(q -> q.H==r.H && q.T==r.T && q.rank==rank && isdef(q), runs)
                isempty(d) && continue
                push!(x, d[1].west + d[1].south); push!(y, r.west + r.south)
            end
        end
        a.plot(x, y, rank == 1 ? "o" : "s", ms=5, color=rank == 1 ? "#1a9641" : "#d95f02", label=@sprintf("rank %d", rank))
    end
    a.plot([0, 1], [0, 1], "k-", lw=0.7); a.set_xlim(0, 1); a.set_ylim(0, 1)
    a.set_xlabel("radiated fraction, default sponge (W+S)"); a.set_ylabel("radiated fraction, strong absorber (W+S)")
    a.legend(fontsize=8); a.grid(alpha=0.25); a.set_aspect("equal")
    a.set_title("(c) sponge robustness: default biased low at short T")
end
fig.tight_layout(); fig.savefig(joinpath(A["figdir"], "S4_conversion_robustness.png"), dpi=200); close(fig)

# =========================== S5: what kind of wave radiates (needs radiated_character.csv from diagnostics/radiated_character.jl) ===========================
if !isempty(A["rc"]) && isfile(A["rc"])
    rcd = readdlm(A["rc"], ','; skipstart=1)       # Hshelf,period_d,rank,Lx_km,west,south,north,bt_share_west,bc_share_west,check
    groups = Dict{Tuple{Float64,Float64,Int},Vector{Tuple{Float64,Float64,Float64}}}()   # (H,T,rank) -> [(Lx, west, bt_share)]
    for r in eachrow(rcd)
        key = (Float64(r[1]), Float64(r[2]), Int(r[3]))
        push!(get!(groups, key, Tuple{Float64,Float64,Float64}[]), (Float64(r[4]), Float64(r[5]), Float64(r[8])))
    end
    function pick(H, T, rank)       # prefer strong absorber (Lx 2600); average duplicates (dy40/dy20 repeats)
        v = get(groups, (H, T, rank), nothing); v === nothing && return nothing
        st = filter(x -> x[1] == 2600, v); u = isempty(st) ? filter(x -> x[1] == 1400, v) : st
        isempty(u) && return nothing
        return (mean(x[2] for x in u), mean(x[3] for x in u))
    end
    Tl = sort(unique([k[2] for k in keys(groups)]))
    flat = filter(k -> k[1] == 4000.0 && k[3] == 1, collect(keys(groups)))
    fig, ax = subplots(1, 3, figsize=(13, 3.9))
    for (ip, rank) in enumerate((1, 2))
        a = ax[ip]
        for H in Hs
            x = Float64[]; bt = Float64[]; bc = Float64[]
            for T in Tl
                r = pick(H, T, rank); r === nothing && continue
                push!(x, T); push!(bt, r[1]*r[2]); push!(bc, r[1]*(1-r[2]))
            end
            isempty(x) && continue
            a.plot(x, bt, "-o", color=colH[H], ms=3.5, lw=1.3, label=@sprintf("H=%d m", H))
            a.plot(x, bc, "--", color=colH[H], lw=1.0)
        end
        a.set_xscale("log"); a.set_xlabel("forcing period (d)"); a.set_ylabel("power into west sponge / injected power")
        a.set_ylim(-0.02, 1.0); a.grid(alpha=0.25); ip == 1 && a.legend(fontsize=7, ncol=2, title="solid: barotropic, dashed: baroclinic")
        a.set_title(@sprintf("(%s) rank-%d (%s) source", ip == 1 ? "a" : "b", rank, rank == 1 ? "Kelvin-like" : "shelf-like"))
    end
    let a = ax[3]
        for rank in (1, 2)
            for H in Hs
                x = Float64[]; y = Float64[]
                for T in Tl; r = pick(H, T, rank); r === nothing && continue; push!(x, T); push!(y, r[2]); end
                isempty(x) && continue
                a.plot(x, y, rank == 1 ? "-o" : "--s", color=colH[H], ms=3, lw=1.0, label=rank == 1 && H == 750.0 ? "rank 1" : (rank == 2 && H == 750.0 ? "rank 2" : nothing))
            end
        end
        a.axhline(0.5, color="k", lw=0.5); a.set_xscale("log"); a.set_xlabel("forcing period (d)")
        a.set_ylabel("barotropic share of radiated power"); a.set_ylim(-0.02, 1.02); a.grid(alpha=0.25)
        a.set_title("(c) barotropic share (solid rank 1, dashed rank 2)")
    end
    fig.tight_layout(); fig.savefig(joinpath(A["figdir"], "S5_radiated_wave_character.png"), dpi=200); close(fig)
end
println("wrote figures to ", A["figdir"])
