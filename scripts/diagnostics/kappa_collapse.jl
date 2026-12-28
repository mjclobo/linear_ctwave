# Does the radiative loss rate of the trapped flux collapse onto one curve of xi = omega*R*tan(phi)/c1 for the flat bottom?
#   julia --project=. scripts/diagnostics/kappa_collapse.jl OUTDIR [dy=20 dxmax=12]   (runs with Hshelf == Hdeep, rank 1, damping v2)
using CTWLinear, DelimitedFiles, Printf
include(joinpath(@__DIR__, "..", "..", "src", "plotting.jl"))
outdir = ARGS[1]; dy = length(ARGS) > 1 ? parse(Float64, ARGS[2]) : 20.0; dxmax = length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 12.0
RE = 6.371e6
runs = [r for r in CTWLinear.collect_runs(outdir) if get(r["params"],"damping","legacy") == "v2" && r["params"]["Hshelf"] == r["params"]["Hdeep"] &&
        r["params"]["rank"] == 1 && r["params"]["dy_km"] == dy && r["params"]["dxmax_km"] == dxmax && get(r["params"],"yint_km",700.0) == 700.0]
sort!(runs; by = r -> r["params"]["period_d"])
fig, ax = subplots(1, 2, figsize=(11, 4))
open(joinpath(outdir, "figures", "kappa_collapse.csv"), "w") do io
    println(io, "period_d,lat_deg,xi,F_over_P,kappa_per_deg,K_per_xi")
    for r in runs
        T = r["params"]["period_d"]; ω = 2π/(T*86400); c = r["mode"]["c1_internal_kelvin_ms"]
        M = readdlm(joinpath(r["dir"], "modal_flux.csv"), ','; comments=true, skipstart=2); P = r["partition"]["power_over_incident"]
        lat = M[:,1]; F = M[:,5] ./ P; ξ = ω*RE*tand.(lat)/c
        K = fill(NaN, length(lat)); κ = fill(NaN, length(lat))
        for i in 2:length(lat)-1
            (F[i-1] > 0.03 && F[i+1] > 0.03) || continue
            κ[i] = -(log(F[i+1]) - log(F[i-1])) / (lat[i+1]-lat[i-1]); K[i] = -(log(F[i+1]) - log(F[i-1])) / (ξ[i+1]-ξ[i-1])
            @printf(io, "%g,%.3f,%.4f,%.4f,%.4f,%.4f\n", T, lat[i], ξ[i], F[i], κ[i], K[i])
        end
        ok = findall(.!isnan.(K)); isempty(ok) && continue
        ax[1].plot(ξ[ok], K[ok], label=@sprintf("%g d", T)); ax[2].plot(ξ[ok], log.(F[ok]), label=@sprintf("%g d", T))
    end
end
ax[1].set_xlabel("xi = omega R tan(phi) / c1"); ax[1].set_ylabel("K = -dlnF/dxi"); ax[1].set_xlim(0, 2.5); ax[1].legend(fontsize=7)
ax[2].set_xlabel("xi"); ax[2].set_ylabel("ln(F_trapped/P)"); ax[2].set_xlim(0, 2.5)
tight_layout(); savefig(joinpath(outdir, "figures", "fig_kappa_collapse.png"), dpi=130)
println("wrote ", joinpath(outdir, "figures", "fig_kappa_collapse.png"))
