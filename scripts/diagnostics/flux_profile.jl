# Diagnostic: coastal-mode flux vs latitude by projection on the local rank-th poleward trapped mode (and equatorward trapped modes). Usage: julia --project=. scripts/diagnostics/flux_profile.jl Hshelf rank T_days dy_km yint_km
using CTWLinear, Printf
const LS = CTWLinear.LinSW
function main(Hs, rk, T, dy, yint)
    cfg = RunConfig(Hshelf=Hs, rank=rk, period_d=T, dy_km=dy, yint_km=yint)
    G, p = build_grid_params(cfg); r = CTWLinear.run_forced(G, p, cfg)
    I = LS.Idx(G); u, v, h = LS.unpack(G, I, r.q); ω = r.ω
    Hc = [fill(p.H1, G.Nx), [LS.H2of(p, x) for x in G.xc]]
    pvm(h1,h2) = ([p.g*(h1[i]+h2[i]) for i in 1:G.Nx], [p.g*(h1[i]+h2[i])+p.gp*h2[i] for i in 1:G.Nx])
    Sf(pa,va,pb,vb) = sum(sum(Hc[k][i]*G.dxc[i]*(conj(pa[k][i])*vb[k][i] + pb[k][i]*conj(va[k][i])) for i in 1:G.Nx) for k in 1:2)
    jint = argmin(abs.(G.yf .- r.y0))
    println("# H$Hs rk$rk T$T dy$dy yint$yint  P/F=", round(r.Pin_over_Finc,digits=4), "   local-mode projection (rank-$rk poleward mode at each row's f), flux share = |c|^2 Smm/4 / F_inc")
    println("lat    c_local   F_fwd/Finc   F_bwd(l<0, trapped rank-1 or 2)/Finc")
    for j in 3:2:G.Ny-3
        G.yc[j] > G.yf[end]-4.2e5 && break
        f = LS.fvec(G, G.yc[j])
        modes, (ou, ov, oh) = LS.modes_at_omega(G, p, ω, f)
        ql = zeros(ComplexF64, 2*(G.Nx-1)+4*G.Nx)
        for k in 1:2
            for i in 1:G.Nx-1; ql[ou(k,i)] = u[k][i,j]; end
            for i in 1:G.Nx; ql[ov(k,i)] = 0.5*(v[k][i,j-1]+v[k][i,j]); ql[oh(k,i)] = h[k][i,j]; end
        end
        pq = pvm([ql[oh(1,i)] for i in 1:G.Nx],[ql[oh(2,i)] for i in 1:G.Nx]); vq = ([ql[ov(1,i)] for i in 1:G.Nx],[ql[ov(2,i)] for i in 1:G.Nx])
        # rank-th fastest poleward real-l mode with c<20 and trapped (>85% within 150 km)
        cand = []; candb = []
        for (l,m) in modes
            abs(imag(l)) < 1e-3*abs(real(l))+1e-12 || continue
            pm = pvm([m[oh(1,i)] for i in 1:G.Nx],[m[oh(2,i)] for i in 1:G.Nx]); vm = ([m[ov(1,i)] for i in 1:G.Nx],[m[ov(2,i)] for i in 1:G.Nx])
            Smm = real(Sf(pm,vm,pm,vm)); abs(Smm) > 1e-12 || continue
            c = ω/abs(real(l)); c < 20 || continue
            e = [sum(Hc[k][i]*abs2(vm[k][i]) for k in 1:2) + p.g*abs2(m[oh(1,i)]+m[oh(2,i)]) + p.gp*abs2(m[oh(2,i)]) for i in 1:G.Nx] .* G.dxc
            sum(e[G.xc .> -150e3])/sum(e) > 0.85 || continue
            F = abs2(Sf(pm,vm,pq,vq)/Smm)*Smm/4
            (real(l) > 0 ? push! : push!)(real(l) > 0 ? cand : candb, (c, F, Smm))
        end
        sort!(cand, by=x->-x[1]); sort!(candb, by=x->-x[1])
        Ff = length(cand) >= rk ? cand[rk][2] : NaN; cf = length(cand) >= rk ? cand[rk][1] : NaN
        Fb = sum(x[2] for x in candb[1:min(rk, length(candb))]; init=0.0)
        @printf("%5.1f  %7.4f   %8.4f   %8.4f\n", G.phi0+G.yc[j]/LS.Rearth*180/pi, cf, Ff/r.km.F, Fb/r.km.F)
    end
end
main(parse(Float64,ARGS[1]), parse(Int,ARGS[2]), parse(Float64,ARGS[3]), parse(Float64,ARGS[4]), parse(Float64,ARGS[5]))
