# Coherent version of bt_match.jl: project the simulated near-coast field onto the local coastal modes with COMPLEX amplitudes (reciprocity form,
# same as driver.coastal_modal_fluxes) and compare  eta_bt_pred(x_off) = | sum_n c_n eta_n(x_off) |^2  with the simulated |eta_bt|^2.
#   julia --project=. scripts/diagnostics/bt_match_coherent.jl RUNDIR [RUNDIR ...]
using CTWLinear, TOML, Printf
import CTWLinear: LinSW
const Rr = 6.371e6
for d in ARGS
    P = TOML.parsefile(joinpath(d, "params.toml"))
    cfg = RunConfig(Hshelf=P["Hshelf"], rank=P["rank"], period_d=P["period_d"], Lx_km=P["Lx_km"], dy_km=P["dy_km"], dxmax_km=P["dxmax_km"], Lw_km=P["Lw_km"], rw=P["rw"])
    G, p = CTWLinear.build_grid_params(cfg); I = LinSW.Idx(G)
    q = ComplexF64.(reinterpret(ComplexF32, read(joinpath(d, "q.bin")))); u, v, h = LinSW.unpack(G, I, q)
    ω = 2π/(cfg.period_d*86400); H2d = p.Hdeep - p.H1
    Hc = [fill(p.H1, G.Nx), [LinSW.H2of(p, x) for x in G.xc]]
    pv(m, ou, ov, oh) = ([p.g*(m[oh(1,i)]+m[oh(2,i)]) for i in 1:G.Nx], [p.g*(m[oh(1,i)]+m[oh(2,i)]) + p.gp*m[oh(2,i)] for i in 1:G.Nx]),
                        ([m[ov(1,i)] for i in 1:G.Nx], [m[ov(2,i)] for i in 1:G.Nx])
    Sf(pa,va,pb,vb) = sum(sum(Hc[k][i]*G.dxc[i]*(conj(pa[k][i])*vb[k][i] + pb[k][i]*conj(va[k][i])) for i in 1:G.Nx) for k in 1:2)
    ηbt(hh1, hh2) = hh1 + hh2 + (H2d/p.Hdeep)*p.gp*hh2/p.g
    @printf("%s\n   lat  | sim|eta_bt|^2 @-120km   coherent pred   incoh pred | sim @-400km   coherent pred   incoh pred   (mode amplitudes |c|^2 Smm/4 by rank: )\n", d)
    for lat in (15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0)
        j = argmin(abs.(G.phi0 .+ G.yc ./ Rr .* 180/pi .- lat)); f = LinSW.fvec(G, G.yc[j])
        modes, (ou, ov, oh) = LinSW.modes_at_omega(G, p, ω, f)
        ql = zeros(ComplexF64, 2*(G.Nx-1)+4*G.Nx)
        for k in 1:2
            for i in 1:G.Nx-1; ql[ou(k,i)] = u[k][i,j]; end
            for i in 1:G.Nx; ql[ov(k,i)] = 0.5*(v[k][i,j-1]+v[k][i,j]); ql[oh(k,i)] = h[k][i,j]; end
        end
        pq, vq = pv(ql, ou, ov, oh)
        sel = Tuple{Float64,ComplexF64,Float64,Vector{ComplexF64}}[]   # (phase speed, amplitude, flux, eta_bt profile)
        for (l, m) in modes
            (abs(imag(l)) < 1e-3*abs(real(l))+1e-12 && real(l) > 0) || continue
            pm, vm = pv(m, ou, ov, oh)
            e = [sum(Hc[k][i]*abs2(vm[k][i]) for k in 1:2) + p.g*abs2(m[oh(1,i)]+m[oh(2,i)]) + p.gp*abs2(m[oh(2,i)]) for i in 1:G.Nx] .* G.dxc
            sum(e[G.xc .> -150e3])/sum(e) > 0.85 || continue
            Smm = real(Sf(pm,vm,pm,vm)); c = Sf(pm,vm,pq,vq)/Smm
            prof = [ηbt(m[oh(1,i)], m[oh(2,i)]) for i in 1:G.Nx]
            push!(sel, (ω/real(l), c, abs2(c)*Smm/4, prof))
        end
        sort!(sel; by = x -> -x[1]); sel = sel[1:min(3, length(sel))]
        out = String[]
        for xoff in (-120e3, -400e3)
            i = argmin(abs.(G.xc .- xoff))
            sim = abs2(ηbt(h[1][i,j], h[2][i,j]))
            coh = abs2(sum(s[2]*s[4][i] for s in sel)); inc = sum(abs2(s[2]*s[4][i]) for s in sel)
            push!(out, @sprintf("%12.3e %12.3e %12.3e", sim, coh, inc))
        end
        @printf("  %5.1f | %s | %s | F_n: %s\n", lat, out[1], out[2], join([@sprintf("%.3g", s[3]) for s in sel], " "))
    end
end
