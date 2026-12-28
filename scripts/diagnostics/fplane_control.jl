# Diagnostic: f-plane control (f frozen at the source latitude). Hardcoded cases at the bottom; edit as needed. Usage: julia --project=. scripts/diagnostics/fplane_control.jl
using CTWLinear, Printf
const LS = CTWLinear.LinSW
function run(Hs, rk, T, fplane)
    cfg = RunConfig(Hshelf=Hs, rank=rk, period_d=T, dy_km=40.0)
    G, p = build_grid_params(cfg)
    ω = 2π/(T*86400); jint = argmin(abs.(G.yf .- cfg.yint_km*1e3)); y0 = G.yf[jint]; f0 = LS.fvec(G, y0)
    km = LS.kelvin_mode(G, p, ω, f0; rank=rk)
    fc = fplane ? f0 : nothing
    rhs, _ = LS.tfsf_source(G, p, ω, km, y0; fconst=fc)
    total, parts = LS.sponge_profile(G; rmax=cfg.rmax, Lw=cfg.Lw_km*1e3, Ls=cfg.Ls_km*1e3, Ln=cfg.Ln_km*1e3)
    M, _, _ = LS.assemble(G, p, ω; rate=total, fconst=fc)
    q = LS.solve_forced(M, rhs)
    diss, _ = LS.energy_partition(G, p, q, collect(parts), (x,y)->0.0, zeros(ComplexF64, length(q)))
    d = diss; s = sum(d)
    @printf("H%-5.0f rk%d T%-4.0f %-8s c=%.4f  P/F=%.4f   W/S/N = %.4f %.4f %.4f\n", Hs, rk, T, fplane ? "f-plane" : "beta", km.c, 0.5*s/km.F, d[1]/s, d[2]/s, d[3]/s)
end
for (Hs, rk, T) in ((1200.0,2,45.0), (3000.0,1,180.0), (3000.0,1,365.0)); for fp in (true,false); run(Hs, rk, T, fp); end; end
