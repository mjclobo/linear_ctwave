# Does a per-mode loss law  dF_tot/dphi = -sum_n kappa_n F_n  close the trapped-flux budget on a slope?
#   julia --project=. scripts/diagnostics/loss_closure.jl RANK1_RUNDIR RANK2_RUNDIR [RANK1_RUNDIR RANK2_RUNDIR ...]
# kappa_1 : flat-bottom closed form cot(phi) sqrt(1-4 xi^2) with the LOCAL Kelvin-like speed c1(phi) from modal_flux.csv
# kappa_2 : measured in the rank-2-source run (where F2 dominates): (-dFtot/dphi - kappa_1 F1)/F2
# test    : predict Ftot(phi) of the rank-1-source run from its own F1,F2 profile and kappa_2 taken from the rank-2 run.
using DelimitedFiles, Printf, TOML
const Om = 7.2921e-5; const R = 6.371e6
kap1(T, lat, c) = (ph = deg2rad(lat); xi = (2pi/(T*86400))*R*tan(ph)/c; (pi/180)/tan(ph)*sqrt(max(0.0, 1 - 4xi^2)))
function load(d)
    m = readdlm(joinpath(d, "modal_flux.csv"), ','; skipstart=2)
    r = TOML.parsefile(joinpath(d, "result.toml"))
    T = parse(Float64, match(r"T(\d+)d$", d).captures[1])
    return (lat=m[:,1], Ftot=m[:,5], c1=m[:,6], F1=m[:,7], c2=m[:,9], F2=m[:,10], F3=m[:,13], T=T, P=r["partition"]["power_over_incident"])
end
function kappa2(a)
    n = length(a.lat); lm = Float64[]; k2 = Float64[]; F2m = Float64[]
    for i in 1:n-1
        dF = -(a.Ftot[i+1]-a.Ftot[i])/(a.lat[i+1]-a.lat[i])
        F1m = 0.5*(a.F1[i]+a.F1[i+1]); F2_ = 0.5*(a.F2[i]+a.F2[i+1]); cm = 0.5*(a.c1[i]+a.c1[i+1]); la = 0.5*(a.lat[i]+a.lat[i+1])
        push!(lm, la); push!(F2m, F2_); push!(k2, (dF - kap1(a.T, la, cm)*F1m)/max(F2_, 1e-9))
    end
    return lm, k2, F2m
end
function interp(x, y, xq)
    xq <= x[1] && return y[1]; xq >= x[end] && return y[end]
    i = searchsortedlast(x, xq); w = (xq-x[i])/(x[i+1]-x[i]); return (1-w)*y[i] + w*y[i+1]
end
args = ARGS
for q in 1:2:length(args)-1
    a = load(args[q]); b = load(args[q+1])
    lm, k2b, F2b = kappa2(b)                       # from the rank-2-source run
    ok = F2b .> 0.4                                # only where rank 2 dominates (well-conditioned)
    kb = sum(k2b[ok])/max(count(ok), 1)            # a single mean value as the simplest closure
    la, k2a, F2a = kappa2(a)                       # implied kappa_2 in the rank-1 run (where F2 not small)
    println("=== $(args[q])  T=$(a.T) d")
    @printf("kappa_2 from rank-2 run (mean, F2>0.4, n=%d): %.4f /deg  [range %.4f..%.4f]\n", count(ok), kb, minimum(k2b[ok]), maximum(k2b[ok]))
    okA = F2a .> 0.15
    @printf("implied kappa_2 in rank-1 run (F2>0.15, n=%d): %.4f /deg  [range %.4f..%.4f]\n", count(okA), sum(k2a[okA])/max(count(okA),1), minimum(k2a[okA]), maximum(k2a[okA]))
    # prediction: integrate with (i) constant kb, (ii) kappa_2(lat) from the rank-2 run
    Fp1 = copy(a.Ftot); Fp2 = copy(a.Ftot)
    for i in 1:length(a.lat)-1
        dl = a.lat[i+1]-a.lat[i]; F1m = 0.5*(a.F1[i]+a.F1[i+1]); F2m = 0.5*(a.F2[i]+a.F2[i+1]); cm = 0.5*(a.c1[i]+a.c1[i+1]); lmid = 0.5*(a.lat[i]+a.lat[i+1])
        k1 = kap1(a.T, lmid, cm)
        Fp1[i+1] = Fp1[i] - (k1*F1m + kb*F2m)*dl
        Fp2[i+1] = Fp2[i] - (k1*F1m + max(interp(lm, k2b, lmid), 0)*F2m)*dl
    end
    # restart from the observed first section so only the loss law is tested
    Fp1 = [a.Ftot[1]]; Fp2 = [a.Ftot[1]]
    for i in 1:length(a.lat)-1
        dl = a.lat[i+1]-a.lat[i]; F1m = 0.5*(a.F1[i]+a.F1[i+1]); F2m = 0.5*(a.F2[i]+a.F2[i+1]); cm = 0.5*(a.c1[i]+a.c1[i+1]); lmid = 0.5*(a.lat[i]+a.lat[i+1])
        k1 = kap1(a.T, lmid, cm)
        push!(Fp1, Fp1[end] - (k1*F1m + kb*F2m)*dl)
        push!(Fp2, Fp2[end] - (k1*F1m + max(interp(lm, k2b, lmid), 0)*F2m)*dl)
    end
    @printf("trapped flux/F_inc at last section: observed %.3f | pred (const kappa_2) %.3f | pred (kappa_2(lat)) %.3f | first %.3f\n",
            a.Ftot[end], Fp1[end], Fp2[end], a.Ftot[1])
    @printf("radiated by last section (obs / const / lat-dep): %.3f / %.3f / %.3f   (flat-bottom-only prediction would give %.3f)\n",
            1-a.Ftot[end]/a.Ftot[1], 1-Fp1[end]/a.Ftot[1], 1-Fp2[end]/a.Ftot[1], 0.0)
end
