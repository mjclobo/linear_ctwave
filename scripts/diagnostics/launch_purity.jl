# Launch-purity and closure check for a finished run (reads result.toml + modal_flux.csv; no solve needed).
#   julia --project=. scripts/diagnostics/launch_purity.jl RUNDIR [RUNDIR ...]
# Prints: P/F_inc (injected power / nominal mode flux), trapped flux / P at the first section, the loss rate of the trapped flux
# over the first nfit sections, and its extrapolation back to the source latitude. If the injected power all enters the forced
# mode, the extrapolated F_trapped/P at the source is ~1 even when P/F_inc != 1 (e.g. a leaky slow shelf wave launched with
# amplitude sqrt(P/F_inc) < 1). A value far from 1 means power goes somewhere else near the source (wrong mode, reflection).
using TOML, Printf
function read_modal(path)
    L = [l for l in eachline(path) if !startswith(l, "#") && !isempty(strip(l))]
    h = split(L[1], ","); rows = [parse.(Float64, split(l, ",")) for l in L[2:end]]
    return h, reduce(hcat, rows)'
end
nfit = 4
for d in ARGS
    r = TOML.parsefile(joinpath(d, "result.toml")); PF = r["partition"]["power_over_incident"]; y0 = r["mode"]["forcing_lat_deg"]
    h, M = read_modal(joinpath(d, "modal_flux.csv"))
    lat = M[:, findfirst(==("lat_deg"), h)]; Ft = M[:, findfirst(==("trapped_poleward"), h)] ./ PF
    n = min(nfit, length(lat)); A = [ones(n) lat[1:n]]; c = A \ log.(Ft[1:n])
    p = r["partition"]
    @printf("%s\n  P/F_inc %.3f | west %.3f south %.3f north %.3f | F_tr/P: first %.3f (%.1fN) last %.3f | loss %.3f/deg | extrapolated to source %.3f\n",
            d, PF, p["west"], p["south"], p["north"], Ft[1], lat[1], Ft[end], -c[2], exp(c[1] + c[2]*y0))
end
