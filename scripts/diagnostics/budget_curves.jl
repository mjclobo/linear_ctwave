# usage: julia budget_curves.jl OUT.png RUNDIR1 [RUNDIR2 ...]   (each RUNDIR holds modal_flux.csv + zonal_flux.csv)
# Compares coastal-deficit R(lat)=1-F_trapped/P with cumulative west+south sponge arrival.
using DelimitedFiles, PyPlot
out = ARGS[1]; dirs = ARGS[2:end]
fig, axs = subplots(1, length(dirs), figsize=(4.2*length(dirs), 3.6), squeeze=false)
for (a, d) in zip(axs, dirs)
    M = readdlm(joinpath(d, "modal_flux.csv"), ',', Float64; comments=true, skipstart=2)
    pf = parse(Float64, match(r"power_over_incident\s*=\s*([-0-9.eE+]+)", read(joinpath(d, "result.toml"), String))[1])
    Z = readdlm(joinpath(d, "zonal_flux.csv"), ',', Float64; comments=true, skipstart=2)
    a.plot(M[:,1], 1 .- M[:,5] ./ pf, label="1 - F_trapped/P")
    a.plot(Z[:,1], Z[:,5], label="cum. W+S sponge arrival")
    a.set_title(basename(dirname(d)) * "\n" * basename(d), fontsize=6); a.set_xlabel("latitude (deg N)"); a.set_ylabel("fraction of P"); a.legend(fontsize=6)
end
tight_layout(); savefig(out, dpi=150)
