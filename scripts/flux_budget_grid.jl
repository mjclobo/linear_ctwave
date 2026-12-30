# Along-coast flux budget (rank-1 source) as a grid: rows = shelf depth, columns = forcing period.   Needs only modal_flux.csv + result.toml (no q.bin).
#   julia --project=. scripts/flux_budget_grid.jl --root=$CTW_OUTDIR --out=FILE.png [--H=750,1500,3250] [--T=45,120,365] [--rank=1]
# Stack (fractions of injected power): rank-1 mode, rank-2 mode, other trapped, cumulative radiated.  Dashed: Kelvin-overlap=0.5 (conversion latitude);
# dotted cyan: critical latitude xi=0.5 for the rank-1 speed at the source.  Strong-absorber runs (Lx 2600) are preferred where they exist; dy20 only.
using DelimitedFiles, TOML, Printf, PyPlot
const Rr = 6.371e6
opt = Dict("root"=>".", "out"=>"flux_budget_grid.png", "H"=>"750,1500,3250", "T"=>"45,120,365", "rank"=>"1")
for a in ARGS; m = match(r"^--(\w+)=(.*)$", a); m === nothing || (opt[m.captures[1]] = m.captures[2]); end
Hs = parse.(Int, split(opt["H"], ",")); Ts = parse.(Int, split(opt["T"], ",")); rank = parse(Int, opt["rank"])
cand = Dict{Tuple{Int,Int},Vector{String}}()
for (root, _, files) in walkdir(opt["root"])
    "modal_flux.csv" in files || continue
    m = match(r"slope_Hshelf(\d+)_.*mode(\d)_dy20km_Lx(\d+)km.*/T(\d+)d$", root); m === nothing && continue
    parse(Int, m.captures[2]) == rank || continue
    push!(get!(cand, (parse(Int, m.captures[1]), parse(Int, m.captures[4])), String[]), root)
end
function pick(H, T)
    v = get(cand, (H, T), String[]); isempty(v) && return nothing
    st = filter(d -> occursin("Lx2600km", d), v); !isempty(st) && return first(st)
    df = filter(d -> occursin("Lx1400km", d), v); return isempty(df) ? first(v) : first(df)
end
rc("font"; size=8.5)
fig, ax = subplots(length(Hs), length(Ts), figsize=(3.9length(Ts), 2.6length(Hs)), squeeze=false, sharex=true, sharey=true, constrained_layout=true)
for (i, H) in enumerate(Hs), (j, T) in enumerate(Ts)
    a = ax[i, j]; d = pick(H, T)
    if d === nothing; a.text(0.5, 0.5, "no run", transform=a.transAxes, ha="center", color="0.5"); println("missing: H=$H T=$T"); continue; end
    R = TOML.parsefile(joinpath(d, "result.toml")); poi = R["partition"]["power_over_incident"]
    m = readdlm(joinpath(d, "modal_flux.csv"), ','; skipstart=2); la = m[:, 1]
    Ft = m[:, 5] ./ poi; F1 = m[:, 7] ./ poi; F2 = m[:, 10] ./ poi
    a.stackplot(la, F1, F2, max.(Ft .- F1 .- F2, 0), max.(1 .- Ft, 0); colors=["#1a9641", "#d95f02", "#999999", "#2c7bb6"], labels=["rank-1 mode", "rank-2 mode", "other trapped", "radiated (cum.)"])
    ω = 2π/(T*86400); φc = rad2deg(atan(m[1, 6]/(2*Rr*ω)))
    k = findfirst(x -> !isnan(x) && x < 0.5, m[:, 8]); k === nothing || a.axvline(la[k], color="k", ls="--", lw=0.9)
    (φc > la[1] && φc < la[end]) && a.axvline(φc, color="c", ls=":", lw=1.1)
    a.set_xlim(la[1], la[end]); a.set_ylim(0, 1.0)
    i == 1 && a.set_title(@sprintf("T = %d d", T), fontsize=9)
    j == 1 && a.set_ylabel(@sprintf("H = %d m\nflux / injected power", H))
    i == length(Hs) && a.set_xlabel("latitude (deg N)")
    i == 1 && j == 1 && a.legend(fontsize=6.5, loc="lower left")
end
savefig(opt["out"], dpi=190); println("wrote ", opt["out"])
