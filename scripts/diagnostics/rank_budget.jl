# Diagnostic: flux per rank-ordered local coastal mode with Kelvin overlap, plus nearshore zonal-flux box budget. Usage: julia --project=. scripts/diagnostics/rank_budget.jl Hshelf rank T_days box_edge_km
using CTWLinear, Printf
const LS = CTWLinear.LinSW
function main(Hs, rk, T, xedge_km)
    cfg = RunConfig(Hshelf=Hs, rank=rk, period_d=T, dy_km=40.0)
    G, p = build_grid_params(cfg); r = CTWLinear.run_forced(G, p, cfg); ω = r.ω
    I = LS.Idx(G); u, v, h = LS.unpack(G, I, r.q)
    Hc = [fill(p.H1, G.Nx), [LS.H2of(p, x) for x in G.xc]]
    c1 = CTWLinear.baroclinic_speed(p); H2d = p.Hdeep - p.H1
    pvm(h1,h2) = ([p.g*(h1[i]+h2[i]) for i in 1:G.Nx], [p.g*(h1[i]+h2[i])+p.gp*h2[i] for i in 1:G.Nx])
    Sf(pa,va,pb,vb) = sum(sum(Hc[k][i]*G.dxc[i]*(conj(pa[k][i])*vb[k][i] + pb[k][i]*conj(va[k][i])) for i in 1:G.Nx) for k in 1:2)
    P = 0.5*r.tot
    @printf("# H%.0f rk%d T%.0f dy40: P/F=%.4f ; fluxes divided by injected power P\n", Hs, rk, T, r.Pin_over_Finc)
    println("lat    |  rank1: c   flux  Kelv-overlap | rank2: c   flux  overlap | rank3: c  flux overlap | sum_trapped_pol  trapped_eq")
    jint = argmin(abs.(G.yf .- r.y0))
    for j in jint+3:3:G.Ny-3
        G.yc[j] > G.yf[end]-4.2e5 && break
        f = LS.fvec(G, G.yc[j]); Ld1 = c1/f
        vref = ([exp(x/Ld1) for x in G.xc], [-(p.H1/H2d)*exp(x/Ld1) for x in G.xc])
        modes, (ou, ov, oh) = LS.modes_at_omega(G, p, ω, f)
        ql = zeros(ComplexF64, 2*(G.Nx-1)+4*G.Nx)
        for k in 1:2
            for i in 1:G.Nx-1; ql[ou(k,i)] = u[k][i,j]; end
            for i in 1:G.Nx; ql[ov(k,i)] = 0.5*(v[k][i,j-1]+v[k][i,j]); ql[oh(k,i)] = h[k][i,j]; end
        end
        pq = pvm([ql[oh(1,i)] for i in 1:G.Nx],[ql[oh(2,i)] for i in 1:G.Nx]); vq = ([ql[ov(1,i)] for i in 1:G.Nx],[ql[ov(2,i)] for i in 1:G.Nx])
        pol = Tuple{Float64,Float64,Float64}[]; Feq = 0.0
        for (l,m) in modes
            abs(imag(l)) < 1e-3*abs(real(l))+1e-12 || continue
            pm = pvm([m[oh(1,i)] for i in 1:G.Nx],[m[oh(2,i)] for i in 1:G.Nx]); vm = ([m[ov(1,i)] for i in 1:G.Nx],[m[ov(2,i)] for i in 1:G.Nx])
            Smm = real(Sf(pm,vm,pm,vm)); abs(Smm) > 1e-12 || continue
            e = [sum(Hc[k][i]*abs2(vm[k][i]) for k in 1:2) + p.g*abs2(m[oh(1,i)]+m[oh(2,i)]) + p.gp*abs2(m[oh(2,i)]) for i in 1:G.Nx] .* G.dxc
            sum(e[G.xc .> -150e3])/sum(e) > 0.85 || continue
            F = abs2(Sf(pm,vm,pq,vq)/Smm)*Smm/4
            if real(l) < 0; Feq += F; continue; end
            num = abs2(sum(sum(G.dxc .* conj.(vref[k]) .* vm[k]) for k in 1:2))
            den = sum(sum(G.dxc .* abs2.(vref[k])) for k in 1:2) * sum(sum(G.dxc .* abs2.(vm[k])) for k in 1:2)
            push!(pol, (ω/real(l), F, num/den))
        end
        sort!(pol, by=x->-x[1])
        g(n) = n <= length(pol) ? pol[n] : (NaN, 0.0, NaN)
        @printf("%5.1f  | %6.3f %6.3f %5.2f | %6.3f %6.3f %5.2f | %6.3f %6.3f %5.2f | %6.3f  %6.3f\n", G.phi0+G.yc[j]/LS.Rearth*180/pi,
            g(1)[1], g(1)[2]/P, g(1)[3], g(2)[1], g(2)[2]/P, g(2)[3], g(3)[1], g(3)[2]/P, g(3)[3], sum(x[2] for x in pol; init=0.0)/P, Feq/P)
    end
    # ---- direct zonal-flux budget in a lossless nearshore box, with careful indexing
    Fyc, Fxc, _ = LS.flux_maps(G, p, r.q)
    for xe in xedge_km
        fa = argmin(abs.(G.xf .- (-xe*1e3))); iu = fa - 1
        near = [i for i in 1:G.Nx if G.xc[i] > G.xf[fa]]
        Fy(jf) = sum(Fyc[i, jf]*G.dxc[i] for i in near)       # v-face jf
        println("# zonal budget, box x > $(round(G.xf[fa]/1e3)) km:  rows between v-faces js and jn;  resid = Fy(js)-Fy(jn)+sum Fx_west*dy  (should be ~0)")
        @printf("  lat_s -> lat_n | Fy(js)/P  Fy(jn)/P  westward_out/P  resid/P\n")
        js = jint + 2
        for jn in js+3:4:G.Ny-4
            G.yf[jn+1] > G.yf[end]-4.2e5 && break
            wo = -sum(Fxc[iu, row]*G.dy for row in js+1:jn)
            @printf("  %5.1f -> %5.1f | %7.3f %7.3f %9.3f %9.3f\n", G.phi0+G.yf[js+1]/LS.Rearth*180/pi, G.phi0+G.yf[jn+1]/LS.Rearth*180/pi, Fy(js)/P, Fy(jn)/P, wo/P, (Fy(js)-Fy(jn)-wo)/P)
        end
    end
end
main(parse(Float64,ARGS[1]), parse(Int,ARGS[2]), parse(Float64,ARGS[3]), [parse(Float64,a) for a in ARGS[4:end]])
