# Wave-based zonal energy flux of the radiated Rossby waves, independent of the sponge budget.
#   julia --project=. scripts/diagnostics/wave_flux_check.jl Hshelf rank period_d [outfile.csv] [--rmax=..] [--Lw=..] [--Lx=..]
# Method (all offshore of the slope, x < -250 km where the bottom is flat):
#  1. split the field into barotropic / baroclinic vertical modes (eigenmodes of D*P, D=diag(H1,H2), P = pressure matrix);
#  2. low-pass each modal field in x with a Gaussian (sigma 40 km): removes the short, eastward-group-velocity Rossby root
#     (reflection from the sponge) and keeps the long, westward-group-velocity root; undo the known Gaussian attenuation;
#  3. local wavenumbers (k,l) from the phase gradient of the filtered modal pressure, group velocity c_g from the
#     beta-plane dispersion relation  w = -beta k/(k^2+l^2+kd^2),  kd = f/c_mode;
#  4. westward flux through a cut at x=xc, row by row:  F_row = -c_gx * (energy of filtered field in window)/(window length)
#     (energy = 1/4 Re q' W q, same quadratic form that defines the sponge dissipation);
#  5. compare sum over rows with the exact sponge absorption west of the cut, and test independence of cut position.
using CTWLinear, Printf, SparseArrays, LinearAlgebra, DelimitedFiles
const LS = CTWLinear.LinSW
include(joinpath(@__DIR__, "positions_lib.jl"))

function modal_split(G, p, q, xflat)
    I = LS.Idx(G); xp, yp = positions(G)
    H = [p.H1, p.Hdeep - p.H1]
    P = [p.g p.g; p.g p.g+p.gp]; D = Diagonal(H)
    F = eigen(D*P); lam = real.(F.values); ord = sortperm(lam, rev=true)    # 1 = barotropic, 2 = baroclinic
    lam = lam[ord]; A = real.(F.vectors[:, ord]); Pi = P*A
    nrm = [sum(H .* Pi[:,m].^2) for m in 1:2]
    qm = [zeros(ComplexF64, I.N), zeros(ComplexF64, I.N)]
    off = xp .< xflat
    for j in 1:G.Ny
        for i in 1:G.Nx-1                                   # u, then v, share the same velocity projection
            r1 = LS.iu(I,1,i,j); r2 = LS.iu(I,2,i,j)
            for m in 1:2; c = sum(H .* Pi[:,m] .* [q[r1], q[r2]])/nrm[m]; off[r1] && (qm[m][r1] = Pi[1,m]*c; qm[m][r2] = Pi[2,m]*c); end
        end
    end
    for j in 1:G.Ny-1, i in 1:G.Nx
        r1 = LS.iv(I,1,i,j); r2 = LS.iv(I,2,i,j)
        for m in 1:2; c = sum(H .* Pi[:,m] .* [q[r1], q[r2]])/nrm[m]; off[r1] && (qm[m][r1] = Pi[1,m]*c; qm[m][r2] = Pi[2,m]*c); end
    end
    for j in 1:G.Ny, i in 1:G.Nx
        r1 = LS.ih(I,1,i,j); r2 = LS.ih(I,2,i,j); pr = P*[q[r1], q[r2]]
        for m in 1:2; c = sum(H .* Pi[:,m] .* pr)/nrm[m]; off[r1] && (qm[m][r1] = A[1,m]*c; qm[m][r2] = A[2,m]*c); end
    end
    return qm, sqrt.(lam), xp, yp, I
end

# Gaussian low-pass in x on each row of each unknown block (nonuniform grid, normalised weights)
function lowpass_x(G, I, v, sigma)
    out = zeros(ComplexF64, I.N)
    function filt!(rows, xs)
        n = length(xs); dx = zeros(n)
        dx[1] = xs[2]-xs[1]; dx[end] = xs[end]-xs[end-1]; for i in 2:n-1; dx[i] = 0.5*(xs[i+1]-xs[i-1]); end
        for a in 1:n
            w = exp.(-(xs .- xs[a]).^2 ./ (2sigma^2)) .* dx
            out[rows[a]] = sum(w .* v[rows]) / sum(w)
        end
    end
    for k in 1:2
        for j in 1:G.Ny; filt!([LS.iu(I,k,i,j) for i in 1:G.Nx-1], G.xf[2:end-0][1:G.Nx-1]); end
        for j in 1:G.Ny-1; filt!([LS.iv(I,k,i,j) for i in 1:G.Nx], G.xc); end
        for j in 1:G.Ny; filt!([LS.ih(I,k,i,j) for i in 1:G.Nx], G.xc); end
    end
    return out
end

function wave_flux(G, p, ω, q, res, cuts; halfwin=150e3, sigma=40e3, xflat=-250e3, kdisp=false)
    W = LS.energy_weights(G, p)
    qm, cm, xp, yp, I = modal_split(G, p, q, xflat)
    offm = xp .< xflat; qo = q .* offm; Etot = 0.25*real(dot(qo, W*qo)); Esum = sum(0.25*real(dot(qm[m], W*qm[m])) for m in 1:2)
    β(j) = 2*7.2921e-5*cos((G.phi0*pi/180 + G.yc[j]/LS.Rearth))/LS.Rearth
    rowof(y) = clamp(searchsortedlast(G.yf, y), 1, G.Ny)
    rows = rowof.(yp)
    result = Dict{Tuple{Int,Float64},Vector{Float64}}()       # (mode, xc) -> per-row westward flux (W, same units as P)
    diag = Dict{Tuple{Int,Float64},NamedTuple}()
    for m in 1:2
        qf = lowpass_x(G, I, qm[m], sigma)
        Wq = W*qf; e = 0.25 .* real.(conj.(qf) .* Wq)             # energy per unknown
        # modal pressure psi at cell centres (h-unknown of layer 1 carries a_1*psi; use layer-1 h of the filtered field)
        psi = reshape(qf[2I.nu+2I.nv+1:2I.nu+2I.nv+I.nh], G.Nx, G.Ny)
        for xc in cuts
            win = (xp .> xc-halfwin) .& (xp .< xc+halfwin)
            Frow = zeros(G.Ny); kk = fill(NaN, G.Ny); ll = fill(NaN, G.Ny); wres = fill(NaN, G.Ny)
            ic = findall(x -> xc-halfwin < x < xc+halfwin, G.xc)
            for j in 2:G.Ny-1
                ps = psi[ic, j]; w = abs2.(ps); sum(w) < 1e-30 && continue
                dpx = [(psi[i+1,j]-psi[i-1,j])/(G.xc[i+1]-G.xc[i-1]) for i in ic]
                dpy = [(psi[i,j+1]-psi[i,j-1])/(G.yc[j+1]-G.yc[j-1]) for i in ic]
                k = sum(imag.(conj.(ps).*dpx))/sum(w); l = sum(imag.(conj.(ps).*dpy))/sum(w)
                f = LS.fvec(G, G.yc[j]); kd2 = (f/cm[m])^2; K2 = k^2+l^2+kd2; b = β(j)
                if kdisp      # k from the long-root dispersion relation with the measured l (consistent with omega by construction)
                    disc = (b/ω)^2 - 4*(l^2+kd2); disc < 0 && continue
                    k = (-b/ω + sqrt(disc))/2; K2 = k^2+l^2+kd2
                end
                cgx = b*(k^2-l^2-kd2)/K2^2
                att = exp(-(k*sigma)^2)                               # Gaussian amplitude^2 attenuation of this wavenumber
                Ewin = sum(e[win .& (rows .== j)]) / att
                Frow[j] = -cgx * Ewin / (2*halfwin)
                kk[j] = k; ll[j] = l; wres[j] = (-b*k/K2)/ω
            end
            result[(m,xc)] = Frow; diag[(m,xc)] = (k=kk, l=ll, wratio=wres)
        end
    end
    return result, diag, (Etot=Etot, Esum=Esum)
end

if abspath(PROGRAM_FILE) == @__FILE__
    args = filter(a -> !startswith(a, "--"), ARGS); kw = Dict(split(a[3:end], "=") for a in ARGS if startswith(a, "--"))
    Hs = parse(Float64, args[1]); rk = parse(Int, args[2]); T = parse(Float64, args[3])
    cfgkw = Dict{Symbol,Any}(:Hshelf=>Hs, :rank=>rk, :period_d=>T, :dy_km=>parse(Float64, get(kw,"dy","40")))
    haskey(kw,"rmax") && (cfgkw[:rmax] = parse(Float64, kw["rmax"]))
    haskey(kw,"Lw") && (cfgkw[:Lw_km] = parse(Float64, kw["Lw"]))
    haskey(kw,"Lx") && (cfgkw[:Lx_km] = parse(Float64, kw["Lx"]))
    cfg = RunConfig(; cfgkw...)
    G, p = CTWLinear.build_grid_params(cfg); res = CTWLinear.run_forced(G, p, cfg); q = res.q; P = 0.5*res.tot
    cuts = [-400e3, -600e3, -800e3]
    kd = haskey(kw, "kdisp")
    result, diag, en = wave_flux(G, p, res.ω, q, res, cuts; kdisp=kd)
    @printf("# H%.0f rank%d T%.0f d  | modal energy split check: E(q)=%.5g, sum modes=%.5g\n", Hs, rk, T, en.Etot, en.Esum)
    # exact sponge absorption west of each cut
    total, parts = LS.sponge_profile(G; rmax=cfg.rmax, Lw=cfg.Lw_km*1e3, Ls=cfg.Ls_km*1e3, Ln=cfg.Ln_km*1e3)
    W = LS.energy_weights(G, p); xp, yp = positions(G); Wq = W*q
    dis(f, mask) = sum(0.5 .* real.(conj.(q[mask]) .* (f.(xp[mask], yp[mask]) .* Wq[mask])))
    println("cut_km | baroclinic F/P | barotropic F/P | sum F/P | sponge W+S+N west of cut /P (exact) | ratio")
    for xc in cuts
        mask = xp .< xc
        sp = (dis(parts[1], mask) + dis(parts[2], mask) + dis(parts[3], mask))/P
        fc = sum(result[(2,xc)])/P; ft = sum(result[(1,xc)])/P
        @printf("%7.0f | %8.4f | %8.4f | %8.4f | %8.4f | %6.3f\n", xc/1e3, fc, ft, fc+ft, sp, (fc+ft)/sp)
    end
    # row-resolved cumulative from the south, middle cut
    xc = cuts[2]; lat = cfg.phi_s .+ G.yc ./ LS.Rearth .* 180/pi
    fr = result[(1,xc)] .+ result[(2,xc)]; cum = cumsum(fr)./P
    if length(args) >= 4
        open(args[4], "w") do io
            println(io, "lat,Fbc_over_P,Fbt_over_P,cum_total_over_P,k_bc,l_bc,wratio_bc")
            for j in 1:G.Ny; @printf(io, "%.3f,%.6e,%.6e,%.6f,%.4e,%.4e,%.4f\n", lat[j], result[(2,xc)][j]/P, result[(1,xc)][j]/P, cum[j], diag[(2,xc)].k[j], diag[(2,xc)].l[j], diag[(2,xc)].wratio[j]); end
        end
    end
end
