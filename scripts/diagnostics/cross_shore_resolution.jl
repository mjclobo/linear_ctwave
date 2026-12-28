# Diagnostic: cross-shore grid sensitivity. Usage: julia --project=. scripts/diagnostics/cross_shore_resolution.jl Hshelf rank T_days dx0_km ratio dxmax_km
using CTWLinear, Printf
const LS = CTWLinear.LinSW
function main(Hs, rk, T, dx0, ratio, dxmax)
    cfg = RunConfig(Hshelf=Hs, rank=rk, period_d=T, dy_km=40.0, dx0_km=dx0, ratio=ratio, dxmax_km=dxmax)
    G, p = build_grid_params(cfg); t0 = time(); r = CTWLinear.run_forced(G, p, cfg); ts = time()-t0
    Fyc, Fxc, _ = LS.flux_maps(G, p, r.q); P = 0.5*r.tot
    fa = argmin(abs.(G.xf .- (-300e3))); iu = fa-1; near = [i for i in 1:G.Nx if G.xc[i] > G.xf[fa]]
    Fy(jf) = sum(Fyc[i, jf]*G.dxc[i] for i in near)
    jint = argmin(abs.(G.yf .- r.y0)); js = jint+2
    res = Float64[]
    for jn in (js+4, js+8, js+12)
        wo = -sum(Fxc[iu, row]*G.dy for row in js+1:jn); push!(res, (Fy(js)-Fy(jn)-wo)/P)
    end
    d = r.diss; s = sum(d)
    @printf("H%-5.0f rk%d T%-4.0f dx0=%.1f ratio=%.2f dxmax=%.0f  Nx=%d  c=%.4f  P/F=%.4f  W/S/N=%.4f/%.4f/%.4f  box-budget resid/P (3 boxes) = %+.3f %+.3f %+.3f   [%.0f s]\n",
        Hs, rk, T, dx0, ratio, dxmax, G.Nx, r.km.c, r.Pin_over_Finc, d[1]/s, d[2]/s, d[3]/s, res[1], res[2], res[3], ts)
end
main(parse(Float64,ARGS[1]), parse(Int,ARGS[2]), parse(Float64,ARGS[3]), parse(Float64,ARGS[4]), parse(Float64,ARGS[5]), parse(Float64,ARGS[6]))
