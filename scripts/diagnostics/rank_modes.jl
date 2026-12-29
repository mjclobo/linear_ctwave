# List every real-l poleward coastal mode at the forcing frequency: phase speed, modal flux sign, group velocity (finite difference
# in omega, matched by mode shape), plus which rank kelvin_mode would pick. Purpose: check that rank-r modes are genuine one-way
# (cg>0, F>0) modes before forcing them. Usage: julia --project=. scripts/diagnostics/rank_modes.jl Hshelf period_d [Hdeep dxmax]
using CTWLinear, Printf, LinearAlgebra
const L = CTWLinear.LinSW
Hs = parse(Float64, ARGS[1]); T = parse(Float64, ARGS[2])
Hd = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 4000.0
dxm = length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : 12.0
cfg = RunConfig(Hshelf=Hs, Hdeep=Hd, period_d=T, dy_km=40.0, dxmax_km=dxm, damping="v2")
G, p = build_grid_params(cfg)
y0 = G.yf[argmin(abs.(G.yf .- cfg.yint_km*1e3))]; f0 = L.fvec(G, y0)
ω = 2π/(T*86400)
function cands(ω)
    modes, (ou, ov, oh) = L.modes_at_omega(G, p, ω, f0)
    Nx = G.Nx; H = [fill(p.H1, Nx), [L.H2of(p, x) for x in G.xc]]
    out = []
    for (l, q) in modes
        abs(imag(l)) < 1e-3*abs(real(l)) + 1e-12 || continue
        real(l) > 0 || continue
        c = ω/real(l); c < 20.0 || continue
        hh = [q[[oh(k,i) for i in 1:Nx]] for k in 1:2]; vh = [q[[ov(k,i) for i in 1:Nx]] for k in 1:2]
        pr = [p.g .* (hh[1] .+ hh[2]), p.g .* (hh[1] .+ hh[2]) .+ p.gp .* hh[2]]
        s = maximum(abs.(hh[1])) + maximum(abs.(hh[2]))
        F = sum(sum(0.5 .* real.(conj.(pr[k]) .* H[k] .* vh[k]) .* G.dxc) for k in 1:2) / s^2
        push!(out, (c=c, l=real(l), F=F, h=vcat(hh[1], hh[2]) ./ s))
    end
    sort(out, by = m -> -m.c)
end
m0 = cands(ω); mp = cands(ω*1.002); mm = cands(ω*0.998)
function match(m, cand)
    ov = [abs(dot(m.h, x.h))/(norm(m.h)*norm(x.h)) for x in cand]
    i = argmax(ov); (cand[i], ov[i])
end
@printf("H_shelf %.0f  T %.0f d  omega %.3e  f0 %.3e  c1 %.3f\n", Hs, T, ω, f0, baroclinic_speed(p))
@printf("%4s %9s %12s %12s %12s %10s %6s\n", "rank", "c (m/s)", "l (1/m)", "F_modal", "cg (m/s)", "cg/c", "match")
for (r, m) in enumerate(m0)
    a, oa = match(m, mp); b, ob = match(m, mm)
    cg = (ω*1.002 - ω*0.998) / (a.l - b.l)
    @printf("%4d %9.4f %12.4e %12.4e %12.4e %10.3f %6.3f\n", r, m.c, m.l, m.F, cg, cg/m.c, min(oa, ob))
end
