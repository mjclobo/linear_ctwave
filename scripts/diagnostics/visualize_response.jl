# Visualise the linear response in x-y, x-z and x-t.   julia --project=. scripts/diagnostics/visualize_response.jl OUTDIR
# What is plotted: q is a complex phasor. The physical field at time t is Re[q exp(-i w t)]  (one forcing frequency).
#   h2 = lower-layer thickness perturbation = interface elevation (positive = interface raised)
#   h1+h2 = free-surface elevation;   (u_k, v_k) = layer velocities.  Amplitude is arbitrary (linear): fixed by the line source.
using CTWLinear, Printf, Statistics
include(joinpath(@__DIR__, "..", "..", "src", "plotting.jl"))
const LS = CTWLinear.LinSW
outdir = ARGS[1]; mkpath(outdir)

cases = [("flat365", (Hshelf=3000.0, rank=1, period_d=365.0, dy_km=40.0)),
         ("slope1_45d", (Hshelf=1200.0, rank=1, period_d=45.0, dy_km=40.0)),
         ("slope2_120d", (Hshelf=1200.0, rank=2, period_d=120.0, dy_km=40.0))]

function sections!(fig, axs, G, p, h, v, j, xlim, fac, vlim)
    x = G.xf ./ 1e3; xc = G.xc
    zb = -[LS.bottom(p, xx) for xx in G.xf]
    h2 = real.(h[2][:, j]); eta_int(i) = -p.H1 + fac*h2[i]
    zi = [-p.H1 + fac*0.5*((i>1 ? h2[i-1] : h2[1]) + (i<=G.Nx ? h2[min(i,G.Nx)] : h2[end])) for i in 1:G.Nx+1]
    vk = [0.5 .* (real.(v[k][:, max(j-1,1)]) .+ real.(v[k][:, min(j, G.Ny-1)])) for k in 1:2]
    X = repeat(x', 2, 1)
    for (k, (zlo, zhi)) in enumerate(((zi, zeros(G.Nx+1)), (zb, zi)))
        Z = vcat(zlo', zhi')
        m = axs.pcolormesh(X, Z, reshape(vk[k], 1, :), cmap="RdBu_r", vmin=-vlim, vmax=vlim, shading="flat")
        k == 2 && (global lastm = m)
    end
    axs.fill_between(x, zb, -3300, color="0.35"); axs.plot(x, zi, "k", lw=1.0)
    axs.set_xlim(xlim...); axs.set_ylim(-3300, 80)
    return lastm
end

for (name, kw) in cases
    cfg = RunConfig(; kw...); G, p = CTWLinear.build_grid_params(cfg); res = CTWLinear.run_forced(G, p, cfg)
    I = LS.Idx(G); u, v, h = LS.unpack(G, I, res.q); ω = res.ω; T = 2π/ω
    lat = cfg.phi_s .+ G.yc ./ LS.Rearth .* 180/π; xk = G.xc ./ 1e3
    xi = findall(x -> -1000 <= x <= 0, xk)
    snap(f, t) = real.(f .* exp(-im*ω*t))
    off = h[2][findall(x -> -1000 <= x <= -150, xk), :]; lim = 1.5*quantile(vec(abs.(off)), 0.98)
    # ---------------- maps: interface elevation at two phases + amplitude, and surface elevation
    fig, ax = subplots(1, 4, figsize=(17, 6), sharey=true)
    for (a, (t, ttl)) in zip(ax[1:2], ((0.0, "phase 0"), (T/4, "phase T/4")))
        m = a.pcolormesh(xk[xi], lat, snap(h[2], t)[xi, :]', cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
        a.set_title("interface elevation h2, " * ttl, fontsize=9); a.set_xlabel("x (km, coast at 0)")
    end
    m = ax[3].pcolormesh(xk[xi], lat, abs.(h[2])[xi, :]', cmap="viridis", vmin=0, vmax=lim, shading="auto"); ax[3].set_title("|h2| (envelope)", fontsize=9)
    sl = 1.5*quantile(vec(abs.(h[1][findall(x -> -1000 <= x <= -150, xk), :] .+ h[2][findall(x -> -1000 <= x <= -150, xk), :])), 0.98)
    ax[4].pcolormesh(xk[xi], lat, snap(h[1] .+ h[2], 0.0)[xi, :]', cmap="RdBu_r", vmin=-sl, vmax=sl, shading="auto"); ax[4].set_title("free-surface elevation h1+h2, phase 0", fontsize=9)
    for a in ax; a.set_xlabel("x (km, coast at 0)"); end
    ax[1].set_ylabel("latitude (deg N)")
    fig.suptitle("$name: linear response, arbitrary amplitude (colour saturated near the coast on purpose); period $(kw.period_d) d", fontsize=10)
    tight_layout(); savefig(joinpath(outdir, "fig_maps_$name.png"), dpi=130); close(fig)
    # ---------------- x-z sections at four latitudes: colour = alongshore velocity in each layer, line = interface (exaggerated)
    lats = [13.0, 20.0, 30.0, 42.0]; fig, axs = subplots(2, 4, figsize=(18, 7))
    for (c, la) in enumerate(lats)
        j = argmin(abs.(lat .- la))
        for (r, xl) in enumerate(((-250, 5), (-1000, 5)))
            xs = findall(x -> xl[1] <= x <= xl[2], G.xf./1e3)
            hh = h[2][:, j]; mx = maximum(abs.(hh[findall(x -> xl[1] <= x <= xl[2], xk)]))
            fac = 0.12*p.H1/mx
            vv = [abs.(v[k][findall(x -> xl[1] <= x <= xl[2], xk), max(j-1,1)]) for k in 1:2]
            vl = 0.9*maximum(vcat(vv...))
            mm = sections!(fig, axs[r, c], G, p, h, v, j, xl, fac, vl)
            axs[r, c].set_title(@sprintf("%.0fN  (interface x%.0f)", lat[j], fac), fontsize=8)
            colorbar(mm, ax=axs[r, c], fraction=0.04, label="alongshore v")
        end
    end
    axs[1,1].set_ylabel("z (m)"); axs[2,1].set_ylabel("z (m)")
    fig.suptitle("$name: x-z sections at phase 0. Colour: alongshore velocity v in each layer; black line: interface (exaggerated); grey: seafloor", fontsize=10)
    tight_layout(); savefig(joinpath(outdir, "fig_sections_$name.png"), dpi=120); close(fig)
    # ---------------- Hovmoeller at 25N and 36N
    fig, ax = subplots(1, 2, figsize=(12, 4.2), sharey=true)
    ts = range(0, 3T, length=121)
    for (a, la) in zip(ax, (25.0, 36.0))
        j = argmin(abs.(lat .- la)); Hm = [real(h[2][i, j]*exp(-im*ω*t)) for t in ts, i in xi]
        a.pcolormesh(xk[xi], collect(ts)./86400, Hm, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto"); a.set_title(@sprintf("interface elevation, %.1fN", lat[j]), fontsize=9); a.set_xlabel("x (km)")
    end
    ax[1].set_ylabel("t (days)"); tight_layout(); savefig(joinpath(outdir, "fig_hovmoller_$name.png"), dpi=120); close(fig)
    # ---------------- animation frames
    if name == "flat365"
        mkpath(joinpath(outdir, "frames"))
        for (n, t) in enumerate(range(0, T, length=25)[1:24])
            fig, a = subplots(figsize=(6, 6.4))
            a.pcolormesh(xk[xi], lat, snap(h[2], t)[xi, :]', cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
            a.set_title(@sprintf("interface elevation, t = %.0f d of %.0f d", t/86400, T/86400), fontsize=10); a.set_xlabel("x (km)"); a.set_ylabel("latitude")
            savefig(joinpath(outdir, "frames", @sprintf("f%02d.png", n)), dpi=70); close(fig)
        end
    end
    println("done $name"); flush(stdout)
end
