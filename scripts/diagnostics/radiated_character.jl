# What kind of wave arrives in the west sponge?  Exact barotropic/baroclinic split of the power absorbed in the WEST sponge (offshore, flat deep ocean,
# so the flat-bottom vertical modes are exact there) for every run directory that has q.bin.   Appends CSV rows to --out.
#   julia --project=. scripts/diagnostics/radiated_character.jl --out=radiated_character.csv RUNDIR [RUNDIR ...]
# Columns: Hshelf, period_d, rank, Lx_km, west, south, north (fractions of P, from result.toml), bt_share_west, bc_share_west
using CTWLinear, TOML, Printf, LinearAlgebra
import CTWLinear: LinSW
args = collect(ARGS); out = "radiated_character.csv"
for a in copy(args); m = match(r"^--out=(.*)$", a); m === nothing && continue; global out = m.captures[1]; deleteat!(args, findfirst(==(a), args)); end
new = !isfile(out); io = open(out, "a"); new && println(io, "Hshelf,period_d,rank,Lx_km,west,south,north,bt_share_west,bc_share_west,check_total_vs_partition")
for d in args
    isfile(joinpath(d, "q.bin")) || (println("skip (no q.bin): ", d); continue)
    P = TOML.parsefile(joinpath(d, "params.toml")); R = TOML.parsefile(joinpath(d, "result.toml"))
    cfg = RunConfig(Hshelf=P["Hshelf"], rank=P["rank"], period_d=P["period_d"], Lx_km=P["Lx_km"], dy_km=P["dy_km"], dxmax_km=P["dxmax_km"], Lw_km=P["Lw_km"], rw=P["rw"])
    G, p = CTWLinear.build_grid_params(cfg); I = LinSW.Idx(G)
    q = ComplexF64.(reinterpret(ComplexF32, read(joinpath(d, "q.bin")))); u, v, h = LinSW.unpack(G, I, q)
    _, parts = CTWLinear.damping_parts(G, cfg); rw_(x, y) = parts[1](x, y)
    Pm = [p.g p.g; p.g p.g+p.gp]; Dm = Diagonal([p.H1, p.Hdeep - p.H1])
    E = eigen(Symmetric(Pm)); Ph = E.vectors * Diagonal(sqrt.(E.values)) * E.vectors'
    S = svd(sqrt.(Dm) * Ph)
    D = zeros(2)                                                      # time-mean power absorbed, by vertical mode (1 = barotropic = largest singular value)
    for j in 1:G.Ny, i in 1:G.Nx-1                                    # u points
        r = rw_(G.xf[i+1], G.yc[j]); r == 0 && continue
        um = S.U' * (sqrt.(Dm) * [u[1][i,j], u[2][i,j]])
        for m in 1:2; D[m] += 0.5*r*abs2(um[m])*G.dxu[i]*G.dy; end
    end
    for j in 1:G.Ny-1, i in 1:G.Nx                                    # v points
        r = rw_(G.xc[i], G.yf[j+1]); r == 0 && continue
        vm = S.U' * (sqrt.(Dm) * [v[1][i,j], v[2][i,j]])
        for m in 1:2; D[m] += 0.5*r*abs2(vm[m])*G.dxc[i]*G.dy; end
    end
    for j in 1:G.Ny, i in 1:G.Nx                                      # h points (potential energy)
        r = rw_(G.xc[i], G.yc[j]); r == 0 && continue
        hm = S.V' * (Ph * [h[1][i,j], h[2][i,j]])
        for m in 1:2; D[m] += 0.5*r*abs2(hm[m])*G.dxc[i]*G.dy; end
    end
    # validation against the exact partition: total absorbed west power from LinSW.energy_partition (time-mean = 0.5*diss)
    diss, _ = LinSW.energy_partition(G, p, q, (rw_,), (x,y)->0.0, zeros(ComplexF64, length(q)))
    chk = sum(D) / (0.5*diss[1])
    bt = D[1]/sum(D)
    @printf("%s  west=%.3f  bt_share=%.4f  (check total/partition = %.3f)\n", basename(dirname(dirname(d)))[1:min(end,30)]*" "*basename(d), R["partition"]["west"], bt, chk)
    @printf(io, "%g,%g,%d,%g,%g,%g,%g,%g,%g,%g\n", P["Hshelf"], P["period_d"], P["rank"], P["Lx_km"], R["partition"]["west"], R["partition"]["south"], R["partition"]["north"], bt, 1-bt, chk)
end
close(io)
