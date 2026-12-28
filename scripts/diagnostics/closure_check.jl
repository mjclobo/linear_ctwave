# Diagnostic: closure check. Prints P/F, amplitude of the incident mode just south/north of the source, partition. Usage: julia --project=. scripts/diagnostics/closure_check.jl Hshelf rank T_days dy_km yint_km Ls_km
using CTWLinear, Printf
const LS = CTWLinear.LinSW
function main(Hs, rk, T, dy, yint, Ls)
    cfg = RunConfig(Hshelf=Hs, rank=rk, period_d=T, dy_km=dy, yint_km=yint, Ls_km=Ls)
    G, p = build_grid_params(cfg); r = CTWLinear.run_forced(G, p, cfg)
    I = LS.Idx(G); u, v, h = LS.unpack(G, I, r.q); km = r.km
    Hc = [fill(p.H1, G.Nx), [LS.H2of(p, x) for x in G.xc]]
    pvm(h1,h2) = ([p.g*(h1[i]+h2[i]) for i in 1:G.Nx], [p.g*(h1[i]+h2[i])+p.gp*h2[i] for i in 1:G.Nx])
    Sf(pa,va,pb,vb) = sum(sum(Hc[k][i]*G.dxc[i]*(conj(pa[k][i])*vb[k][i] + pb[k][i]*conj(va[k][i])) for i in 1:G.Nx) for k in 1:2)
    pm = pvm(km.h[1], km.h[2]); vm = (km.v[1], km.v[2]); Smm = real(Sf(pm,vm,pm,vm))
    jint = argmin(abs.(G.yf .- r.y0))
    amp(j) = begin
        pq = pvm([h[1][i,j] for i in 1:G.Nx], [h[2][i,j] for i in 1:G.Nx])
        vq = ([0.5*(v[1][i,j-1]+v[1][i,j]) for i in 1:G.Nx], [0.5*(v[2][i,j-1]+v[2][i,j]) for i in 1:G.Nx])
        Sf(pm,vm,pq,vq)/Smm / cis(km.l*(G.yc[j]-r.y0))
    end
    d = r.diss; s = sum(d); aS = amp(jint-3); aN = amp(jint+1)
    @printf("H%-5.0f rk%d T%-5.0f dy%-3.0f yint%-4.0f Ls%-4.0f c=%.4f | P/F=%.4f  a_south=%+.3f%+.3fi  c_north=%.3f | W/S/N = %.4f %.4f %.4f | dist(source-sponge edge)=%.0f km\n",
        Hs, rk, T, dy, yint, Ls, km.c, r.Pin_over_Finc, real(aS), imag(aS), real(aN), d[1]/s, d[2]/s, d[3]/s, r.y0/1e3 - Ls)
end
main(parse(Float64,ARGS[1]), parse(Int,ARGS[2]), parse(Float64,ARGS[3]), parse(Float64,ARGS[4]), parse(Float64,ARGS[5]), parse(Float64,ARGS[6]))
