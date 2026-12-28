# Prototype figures (transmission collapse, eta snapshots). Reads /tmp logs from flux_profile.jl; edit paths before reuse.
using CTWLinear, PyPlot, Printf, DelimitedFiles
const LS = CTWLinear.LinSW
mkpath("/home/claude/out/proto")
# ---- Fig A: transmission collapse (flat bottom, T=365 d), from profile logs
fig, ax = subplots(1, 2, figsize=(11, 4))
for (y, col) in ((500, "C0"), (700, "C1"), (900, "C2"))
    M = readdlm("/tmp/prof_C_$y.log", Float64; comments=true, skipstart=2)
    lat, F = M[:,1], M[:,3]
    ax[1].plot(lat, F, color=col, label="source at $(round(10.14 + (y-700)/111.2, digits=1))°N (yint=$y km)")
    iref = argmin(abs.(lat .- 22.2)); k = lat .>= 22.2
    ax[2].plot(lat[k], F[k] ./ F[iref], color=col)
end
for a in ax; a.axvline(atand(2.0405*365*86400/(4π*LS.Rearth)), color="k", ls="--", lw=1); a.set_xlabel("latitude (°N)"); a.grid(alpha=.3); end
ax[1].set_ylabel("coastal-mode flux / nominal incident flux"); ax[1].legend(fontsize=8); ax[1].set_title("flat bottom, T = 365 d")
ax[2].set_ylabel("flux / flux at 22.2°N"); ax[2].set_title("transmission is independent of source latitude"); ax[2].set_xlim(22, 46)
tight_layout(); savefig("/home/claude/out/proto/fig_transmission_collapse.png", dpi=130); close(fig)
# ---- Fig B: snapshot maps of eta for three cases
cases = [(3000.0,1,365.0,"flat bottom, T=365 d"), (3000.0,1,180.0,"flat bottom, T=180 d"), (1200.0,2,120.0,"1200 m shelf, shelf wave, T=120 d")]
fig, ax = subplots(1, 3, figsize=(15, 5.2), sharey=true)
for (n, (Hs, rk, T, ttl)) in enumerate(cases)
    cfg = RunConfig(Hshelf=Hs, rank=rk, period_d=T, dy_km=40.0)
    G, p = build_grid_params(cfg); r = CTWLinear.run_forced(G, p, cfg)
    u, v, h = LS.unpack(G, LS.Idx(G), r.q)
    η = h[1] .+ h[2]
    A = abs.(η); off = G.xc .< -200e3
    amax = sort(vec(A[off, :]))[round(Int, 0.995*length(A[off, :]))]
    lat = cfg.phi_s .+ G.yc ./ LS.Rearth .* 180/π
    im = ax[n].pcolormesh(G.xc ./ 1e3, lat, real.(η)'; cmap="RdBu_r", vmin=-amax, vmax=amax, shading="nearest")
    ax[n].set_xlim(-1000, 0); ax[n].set_title("$ttl\nRe η snapshot (clipped at offshore 99.5th pct)", fontsize=9)
    ax[n].set_xlabel("cross-shore distance (km)"); ax[n].axhline(cfg.phi_s + r.y0/LS.Rearth*180/π, color="k", lw=.6, ls=":")
    n == 1 && ax[n].set_ylabel("latitude (°N)")
    @printf("%s: max|η| coast=%.3g offshore99.5=%.3g\n", ttl, maximum(A), amax)
end
tight_layout(); savefig("/home/claude/out/proto/fig_eta_snapshots.png", dpi=120); close(fig)
