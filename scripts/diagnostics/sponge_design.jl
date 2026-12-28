# Sponge / damping design experiments.   julia --project=. scripts/diagnostics/sponge_design.jl OUTDIR Hshelf rank period_d [dy_km]
# Each design = rates: west sponge (rW, width Lw), north/south sponges (rNS near the coast, rNSoff offshore, switch at Xc),
# uniform interior drag rint (applied to all variables, like the sponges).  Writes one CSV row per design and saves the
# interface field near the coast (x > -700 km) so runs can be compared against a reference with a much larger/weaker sponge.
using CTWLinear, Printf, LinearAlgebra, SparseArrays, Serialization
const LS = CTWLinear.LinSW
include(joinpath(@__DIR__, "positions_lib.jl"))

designs = Dict(
  "base" => (rW=3e-5, Lw=400.0, Lx=1400.0, rNS=3e-5, rNSoff=3e-5, Xc=300.0, rint=0.0),
  "D1"   => (rW=1e-6, Lw=400.0, Lx=1400.0, rNS=3e-5, rNSoff=1e-6, Xc=300.0, rint=0.0),
  "D1b"  => (rW=3e-7, Lw=400.0, Lx=1400.0, rNS=3e-5, rNSoff=3e-7, Xc=300.0, rint=0.0),
  "D2"   => (rW=1e-6, Lw=800.0, Lx=1800.0, rNS=3e-5, rNSoff=1e-6, Xc=300.0, rint=0.0),
  "D3"   => (rW=1e-6, Lw=400.0, Lx=1400.0, rNS=3e-5, rNSoff=1e-6, Xc=300.0, rint=1e-8),
  "D4"   => (rW=1e-6, Lw=400.0, Lx=1400.0, rNS=3e-5, rNSoff=1e-6, Xc=300.0, rint=3e-8),
  "D5"   => (rW=1e-7, Lw=400.0, Lx=1400.0, rNS=3e-5, rNSoff=1e-7, Xc=300.0, rint=3e-8),
  "REF"  => (rW=3e-7, Lw=1200.0, Lx=2600.0, rNS=3e-5, rNSoff=3e-7, Xc=300.0, rint=0.0))
order = ["base", "D1", "D1b", "D2", "D3", "D4", "D5", "REF"]

function rates(G, d)
    xw = G.xf[1]; yn = G.yf[end]; Ls = 4e5; Ln = 4e5; Lw = d.Lw*1e3; Xc = d.Xc*1e3
    sw(x) = (d.rNSoff/d.rNS) + (1 - d.rNSoff/d.rNS)*0.5*(1 + tanh((x + Xc)/(Xc/4)))
    (west = (x,y) -> d.rW*LS.ramp(Lw-(x-xw), Lw),
     south = (x,y) -> d.rNS*sw(x)*LS.ramp(Ls-y, Ls),
     north = (x,y) -> d.rNS*sw(x)*LS.ramp(Ln-(yn-y), Ln),
     interior = (x,y) -> d.rint)
end

outdir = ARGS[1]; mkpath(outdir)
Hs = parse(Float64, ARGS[2]); rk = parse(Int, ARGS[3]); T = parse(Float64, ARGS[4]); dy = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 40.0
tag = @sprintf("H%.0f_r%d_T%.0f", Hs, rk, T) * (haskey(ENV, "YINT") ? "_y" * ENV["YINT"] : "")
csv = joinpath(outdir, "designs_$tag.csv")
if !isfile(csv) open(csv, "w") do io; println(io, "design,P_over_F,west,south,north,interior,offshore_of_300km,coastal_strip,R_last46N,short_note"); end end
for name in (haskey(ENV,"DESIGNS") ? split(ENV["DESIGNS"],",") : order)
    d = designs[name]
    cfg = RunConfig(Hshelf=Hs, rank=rk, period_d=T, dy_km=dy, Lx_km=d.Lx, yint_km=parse(Float64, get(ENV, "YINT", "700")))
    G, p = CTWLinear.build_grid_params(cfg)
    ω = 2π/(T*86400); jint = argmin(abs.(G.yf .- cfg.yint_km*1e3)); y0 = G.yf[jint]
    km = LS.kelvin_mode(G, p, ω, LS.fvec(G, y0); rank=rk); rhs, _ = LS.tfsf_source(G, p, ω, km, y0)
    rt = rates(G, d); total(x,y) = rt.west(x,y)+rt.south(x,y)+rt.north(x,y)+rt.interior(x,y)
    M, _, _ = LS.assemble(G, p, ω; rate=total); q = LS.solve_forced(M, rhs)
    diss, _ = LS.energy_partition(G, p, q, collect(rt), (x,y)->0.0, zeros(ComplexF64, length(q)))
    tot = sum(diss); P = 0.5*tot
    xp, yp = positions(G); W = LS.energy_weights(G, p); Wq = W*q
    dloc = 0.5 .* real.(conj.(q) .* (total.(xp, yp) .* Wq))
    off = xp .< -300e3
    lat = cfg.phi_s .+ G.yc ./ LS.Rearth .* 180/pi
    jl = argmin(abs.(lat .- 46.0)); Mm = CTWLinear.coastal_modal_fluxes(G, p, ω, q, [jl])
    Rlast = 1 - Mm[1,5]/P
    @printf("%-5s P/F %.4f  W %.4f S %.4f N %.4f I %.4f | off300 %.4f coast %.4f | R46 %.4f\n", name, P/km.F, diss[1]/tot, diss[2]/tot, diss[3]/tot, diss[4]/tot, sum(dloc[off])/P, sum(dloc[.!off])/P, Rlast)
    open(csv, "a") do io; @printf(io, "%s,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,\n", name, P/km.F, diss[1]/tot, diss[2]/tot, diss[3]/tot, diss[4]/tot, sum(dloc[off])/P, sum(dloc[.!off])/P, Rlast); end
    # save h2 (interface elevation) for x > -700 km, indexed from the coast end so grids of different Lx align
    I = LS.Idx(G); _, _, h = LS.unpack(G, I, q); nx = findlast(x -> x < -700e3, G.xc)
    ncols = G.Nx - nx; serialize(joinpath(outdir, "h2_$(tag)_$(name).jls"), (xc = G.xc[nx+1:end], h2 = h[2][nx+1:end, :], lat = lat))
    flush(stdout)
end
