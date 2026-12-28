"""
LinSW.jl -- frequency-domain linear two-layer shallow-water solver, meridional eastern coast,
variable Coriolis f(y) (no QG), Arakawa C-grid, sparse direct solve.

Coordinates: x eastward, coast at x=0, ocean x<0 (eastern boundary). y northward.
Time dependence exp(-i*omega*t).  Layers k=1 (upper), 2 (lower).  Perturbations (u_k,v_k,h_k).
  -i w u_k - f v_k = -dx p_k - r u_k + nudging
  -i w v_k + f u_k = -dy p_k - r v_k + nudging
  -i w h_k + dx(H_k u_k) + dy(H_k v_k) = -sigma h_k + nudging
  p_1 = g (h1+h2),  p_2 = g (h1+h2) + gp h2
Linear energy flux (time mean): F = 1/2 Re sum_k conj(p_k) H_k (u_k,v_k).
"""
module LinSW

using SparseArrays, LinearAlgebra

export incident_vector, theta_vector, tfsf_source, modal_flux_section, energy_weights, energy_partition, flux_maps, Params, Grid, make_grid, assemble, solve_forced, kelvin_mode, fluxes, fvec, sponge_profile

const Ω = 7.292e-5
const Rearth = 6.371e6

Base.@kwdef struct Params
    g::Float64   = 9.81
    gp::Float64  = 0.01          # reduced gravity
    H1::Float64  = 500.0         # upper layer thickness (constant over shelf)
    Hdeep::Float64 = 3000.0      # total depth offshore
    Hshelf::Float64 = 3000.0     # total depth at the coast (== Hdeep: flat bottom)
    xs::Float64  = -50e3         # slope centre (m)
    Ws::Float64  = 25e3          # tanh width (m)
end

# bottom depth and layer-2 thickness
# slope rises toward the coast: depth = Hshelf at the coast side, Hdeep offshore
function bottom(p::Params, x)
    s = 0.5*(1 - tanh((x - p.xs)/p.Ws))          # ->1 offshore (x<<xs), ->0 toward coast
    return p.Hshelf + (p.Hdeep - p.Hshelf)*s
end
H2of(p::Params, x) = bottom(p, x) - p.H1

struct Grid
    Nx::Int; Ny::Int
    xf::Vector{Float64}; xc::Vector{Float64}; dxc::Vector{Float64}; dxu::Vector{Float64}
    yf::Vector{Float64}; yc::Vector{Float64}; dy::Float64
    phi0::Float64                      # latitude (deg) at y=0
end

"""Stretched x grid (fine at coast), uniform y grid."""
function make_grid(; Lx=2.0e6, dx0=3e3, ratio=1.04, dxmax=20e3, phi_s=12.0, phi_n=52.0, dy=20e3)
    dxs = Float64[]; tot = 0.0; d = dx0
    while tot < Lx
        push!(dxs, d); tot += d; d = min(d*ratio, dxmax)
    end
    Nx = length(dxs)
    # faces from the coast (x=0) going offshore, then reverse
    xf_off = [0.0; -cumsum(dxs)]
    xf = reverse(xf_off)                       # xf[1] = -Lx', xf[end] = 0
    xc = 0.5 .* (xf[1:end-1] .+ xf[2:end])
    dxc = diff(xf)
    dxu = diff(xc)
    Ly = (phi_n - phi_s) * pi/180 * Rearth
    Ny = round(Int, Ly/dy); dy = Ly/Ny
    yf = collect(0:Ny) .* dy; yc = 0.5 .* (yf[1:end-1] .+ yf[2:end])
    return Grid(Nx, Ny, xf, xc, dxc, dxu, yf, yc, dy, phi_s)
end

fvec(G::Grid, y) = 2Ω * sin(G.phi0*pi/180 + y/Rearth)

# smooth quadratic ramp, 1 inside the sponge edge, 0 outside
ramp(d, L) = d <= 0 ? 0.0 : (d >= L ? 1.0 : (d/L)^2)

"""Sponge rates: returns functions of (x,y)."""
function sponge_profile(G::Grid; rmax=3e-5, Lw=5e5, Ls=5e5, Ln=5e5)
    xw = G.xf[1]; yn = G.yf[end]
    rw(x, y) = rmax * ramp(Lw - (x - xw), Lw)
    rs(x, y) = rmax * ramp(Ls - y, Ls)
    rn(x, y) = rmax * ramp(Ln - (yn - y), Ln)
    total(x, y) = rw(x,y) + rs(x,y) + rn(x,y)          # additive, so the energy partition is exact
    return total, (west=rw, south=rs, north=rn)
end

"""Sponge design v2: west sponge (rate rw, width Lw); north/south sponges whose rate is rns inside the coastal strip
x > -Xc and rnsoff farther offshore (smooth tanh switch). Same (total, (west,south,north)) interface as sponge_profile."""
function sponge_profile_v2(G::Grid; rw=1e-6, Lw=4e5, rns=3e-5, rnsoff=1e-6, Xc=3e5, Ls=4e5, Ln=4e5)
    xw = G.xf[1]; yn = G.yf[end]
    sw(x) = (rnsoff/rns) + (1 - rnsoff/rns) * 0.5 * (1 + tanh((x + Xc)/(Xc/4)))
    rwf(x, y) = rw * ramp(Lw - (x - xw), Lw)
    rsf(x, y) = rns * sw(x) * ramp(Ls - y, Ls)
    rnf(x, y) = rns * sw(x) * ramp(Ln - (yn - y), Ln)
    total(x, y) = rwf(x,y) + rsf(x,y) + rnf(x,y)
    return total, (west=rwf, south=rsf, north=rnf)
end

# unknown indexing: blocks u1,u2 (Nx-1,Ny), v1,v2 (Nx,Ny-1), h1,h2 (Nx,Ny)
struct Idx
    nu::Int; nv::Int; nh::Int; N::Int; Nx::Int; Ny::Int
end
Idx(G::Grid) = (nu = (G.Nx-1)*G.Ny; nv = G.Nx*(G.Ny-1); nh = G.Nx*G.Ny;
                Idx(nu, nv, nh, 2nu+2nv+2nh, G.Nx, G.Ny))
iu(I::Idx, k, i, j) = (k-1)*I.nu + (j-1)*(I.Nx-1) + i               # i=1..Nx-1 (face i+1)
iv(I::Idx, k, i, j) = 2I.nu + (k-1)*I.nv + (j-1)*I.Nx + i            # j=1..Ny-1 (face j+1)
ih(I::Idx, k, i, j) = 2I.nu + 2I.nv + (k-1)*I.nh + (j-1)*I.Nx + i

"""
Assemble M q = rhs with M = -i w + L + D (damping/nudging), rhs = D_nudge * q_inc.
rate(x,y): sponge rate (momentum and h).  gam(x,y): nudging rate toward qinc.
qinc: function (var::Symbol,k,x,y)->complex, or nothing.
"""
function assemble(G::Grid, p::Params, ω; rate=(x,y)->0.0, gam=(x,y)->0.0, qinc=nothing,
                  fconst=nothing)
    Nx, Ny = G.Nx, G.Ny; I = Idx(G); N = I.N
    Is = Int[]; Js = Int[]; Vs = ComplexF64[]
    rhs = zeros(ComplexF64, N)
    add!(r, c, v) = (push!(Is, r); push!(Js, c); push!(Vs, v))
    fy(y) = fconst === nothing ? fvec(G, y) : fconst
    H = [ [H1 for H1 in fill(p.H1, Nx)], [H2of(p, x) for x in G.xc] ]          # at centres
    Hu = [ fill(p.H1, Nx+1), [H2of(p, x) for x in G.xf] ]                         # at faces
    g, gp = p.g, p.gp
    # pressure coefficient: p_k = a_k1 h1 + a_k2 h2
    pc = ((g, g), (g, g+gp))   # pc[k][m]
    function nud!(row, var, k, x, y, gm)
        if gm > 0
            add!(row, row, gm)
            if qinc !== nothing
                rhs[row] += gm * qinc(var, k, x, y)
            end
        end
    end
    # ---- u equations (face i+1, centre j)
    for k in 1:2, j in 1:Ny, i in 1:Nx-1
        row = iu(I,k,i,j); fa = i+1                       # face index
        x = G.xf[fa]; y = G.yc[j]
        r = rate(x, y); gm = gam(x, y)
        add!(row, row, -im*ω + r)
        f = fy(y)
        # -f * vbar ; v cells fa-1 and fa, faces j and j+1 (valid if 2<=face<=Ny)
        wu = Hu[k][fa]*G.dxu[fa-1]
        for ci in (fa-1, fa), jf in (j, j+1)
            if 2 <= jf <= Ny
                wv = H[k][ci]*G.dxc[ci]
                add!(row, iv(I,k,ci,jf-1), -f*0.25*sqrt(wv/wu))   # skew pair with v-eq => exact energy conservation
            end
        end
        # +dp/dx = (p(fa)-p(fa-1))/dxu[fa-1]
        for m in 1:2
            add!(row, ih(I,m,fa,j),  pc[k][m]/G.dxu[fa-1])
            add!(row, ih(I,m,fa-1,j), -pc[k][m]/G.dxu[fa-1])
        end
        nud!(row, :u, k, x, y, gm)
    end
    # ---- v equations (centre i, face j+1)
    for k in 1:2, j in 1:Ny-1, i in 1:Nx
        row = iv(I,k,i,j); jf = j+1
        x = G.xc[i]; y = G.yf[jf]
        r = rate(x, y); gm = gam(x, y)
        add!(row, row, -im*ω + r)
        f = fy(y)
        # +f*ubar ; u at faces i and i+1, cells jf-1 and jf
        wv = H[k][i]*G.dxc[i]
        for fa in (i, i+1), jc in (jf-1, jf)
            if 2 <= fa <= Nx
                wu = Hu[k][fa]*G.dxu[fa-1]
                add!(row, iu(I,k,fa-1,jc), fy(G.yc[jc])*0.25*sqrt(wu/wv))
            end
        end
        for m in 1:2
            add!(row, ih(I,m,i,jf),   pc[k][m]/G.dy)
            add!(row, ih(I,m,i,jf-1), -pc[k][m]/G.dy)
        end
        nud!(row, :v, k, x, y, gm)
    end
    # ---- h equations (centre i,j)
    for k in 1:2, j in 1:Ny, i in 1:Nx
        row = ih(I,k,i,j)
        x = G.xc[i]; y = G.yc[j]
        r = rate(x, y); gm = gam(x, y)
        add!(row, row, -im*ω + r)
        # x flux divergence: faces i and i+1
        if i+1 <= Nx; add!(row, iu(I,k,i,j),  Hu[k][i+1]/G.dxc[i]); end
        if i >= 2;    add!(row, iu(I,k,i-1,j), -Hu[k][i]/G.dxc[i]); end
        # y flux divergence: faces j and j+1
        if j+1 <= Ny; add!(row, iv(I,k,i,j),   H[k][i]/G.dy); end
        if j >= 2;    add!(row, iv(I,k,i,j-1), -H[k][i]/G.dy); end
        nud!(row, :h, k, x, y, gm)
    end
    M = sparse(Is, Js, Vs, N, N)
    return M, rhs, I
end

function solve_forced(M, rhs)
    F = lu(M)
    return F \ rhs
end

"""Unpack solution vector into arrays u[k] (Nx-1,Ny), v[k] (Nx,Ny-1), h[k] (Nx,Ny)."""
function unpack(G::Grid, I::Idx, q)
    u = [reshape(q[(k-1)*I.nu+1:k*I.nu], G.Nx-1, G.Ny) for k in 1:2]
    v = [reshape(q[2I.nu+(k-1)*I.nv+1:2I.nu+k*I.nv], G.Nx, G.Ny-1) for k in 1:2]
    h = [reshape(q[2I.nu+2I.nv+(k-1)*I.nh+1:2I.nu+2I.nv+k*I.nh], G.Nx, G.Ny) for k in 1:2]
    return u, v, h
end

"""
Time-mean energy fluxes (W/m^3 units: p*H*u integrated).  Returns
 Fy[j] : poleward flux through v-face j+1 (j=1..Ny-1), integrated over x   (per unit density)
 Fx[i] : eastward flux through u-face i+1, integrated over y within [ya,yb]
"""
function fluxes(G::Grid, p::Params, q; ya=0.0, yb=Inf)
    I = Idx(G); u, v, h = unpack(G, I, q)
    Nx, Ny = G.Nx, G.Ny
    g, gp = p.g, p.gp
    pr = [ g .* (h[1] .+ h[2]), g .* (h[1] .+ h[2]) .+ gp .* h[2] ]       # pressure at centres
    H = [fill(p.H1, Nx), [H2of(p, x) for x in G.xc]]
    Hu = [fill(p.H1, Nx+1), [H2of(p, x) for x in G.xf]]
    Fy = zeros(Ny-1)
    for j in 1:Ny-1, k in 1:2
        pe = 0.5 .* (pr[k][:, j] .+ pr[k][:, j+1])
        Fy[j] += sum(0.5 .* real.(conj.(pe) .* H[k] .* v[k][:, j]) .* G.dxc)
    end
    Fx = zeros(Nx-1)
    jr = findall(y -> ya <= y <= yb, G.yc)
    for i in 1:Nx-1, k in 1:2
        fa = i+1
        pe = 0.5 .* (pr[k][fa-1, jr] .+ pr[k][fa, jr])
        Fx[i] += sum(0.5 .* real.(conj.(pe) .* Hu[k][fa] .* u[k][i, jr])) * G.dy
    end
    return Fy, Fx, (u, v, h)
end


"""Diagonal-block energy weights W (real symmetric sparse): E = 1/2 q' W q (per unit density)."""
function energy_weights(G::Grid, p::Params)
    I = Idx(G); Nx, Ny = G.Nx, G.Ny; N = I.N
    H  = [fill(p.H1, Nx), [H2of(p, x) for x in G.xc]]
    Hu = [fill(p.H1, Nx+1), [H2of(p, x) for x in G.xf]]
    Is=Int[]; Js=Int[]; Vs=Float64[]
    for k in 1:2
        for j in 1:Ny, i in 1:Nx-1; r=iu(I,k,i,j); push!(Is,r); push!(Js,r); push!(Vs, Hu[k][i+1]*G.dxu[i]*G.dy); end
        for j in 1:Ny-1, i in 1:Nx; r=iv(I,k,i,j); push!(Is,r); push!(Js,r); push!(Vs, H[k][i]*G.dxc[i]*G.dy); end
    end
    for j in 1:Ny, i in 1:Nx
        a = G.dxc[i]*G.dy
        for m in 1:2, n in 1:2
            P = (m==1&&n==1) ? p.g : (m==2&&n==2) ? p.g+p.gp : p.g
            push!(Is, ih(I,m,i,j)); push!(Js, ih(I,n,i,j)); push!(Vs, P*a)
        end
    end
    return sparse(Is, Js, Vs, N, N)
end

"""
Exact discrete energy partition of a forced solution.  `regions` = NamedTuple of rate functions (x,y)->rate
(sponges, non-overlapping weights), `gam` = nudging rate function.  Returns power dissipated in each region
and the net power supplied by nudging; the two agree to solver precision (discrete energy theorem).
"""
function energy_partition(G::Grid, p::Params, q, regions, gam, qinc_vec)
    I = Idx(G); W = energy_weights(G, p)
    function rates(rf)                                     # rate at every unknown
        r = zeros(I.N)
        for k in 1:2
            for j in 1:G.Ny, i in 1:G.Nx-1; r[iu(I,k,i,j)] = rf(G.xf[i+1], G.yc[j]); end
            for j in 1:G.Ny-1, i in 1:G.Nx; r[iv(I,k,i,j)] = rf(G.xc[i], G.yf[j+1]); end
            for j in 1:G.Ny, i in 1:G.Nx;   r[ih(I,k,i,j)] = rf(G.xc[i], G.yc[j]); end
        end
        return r
    end
    Wq = W*q
    diss = map(rf -> real(dot(q, rates(rf) .* Wq)), regions)
    rn = rates(gam)
    # nudging term: gam*(q - qinc); power in = -Re q' W gam (q-qinc)
    pin = -real(dot(q, W*(rn .* (q .- qinc_vec))))
    return diss, pin
end

"""Modal decomposition of the offshore (eastward) energy flux through the u-face nearest x=xsec, for y in [ya,yb].
Exact: flat-bottom vertical modes from the SVD of B = D^(1/2) P^(1/2); returns (Fx_modes sorted by speed descending, speeds)."""
function modal_flux_section(G::Grid, p::Params, q, xsec; ya=0.0, yb=Inf)
    I = Idx(G); u, v, h = unpack(G, I, q)
    P = [p.g p.g; p.g p.g+p.gp]; Dm = Diagonal([p.H1, p.Hdeep - p.H1])
    E = eigen(Symmetric(P)); Ph = E.vectors * Diagonal(sqrt.(E.values)) * E.vectors'
    B = sqrt.(Dm) * Ph
    S = svd(B)                     # B = U Σ V'
    jr = findall(y -> ya <= y <= yb, G.yc)
    fa = argmin(abs.(G.xf[2:end-1] .- xsec)) + 1          # face index
    out = zeros(2)
    for j in jr
        ut = sqrt.(Dm) * [u[1][fa-1, j], u[2][fa-1, j]]
        ht = Ph * [0.5*(h[1][fa-1,j]+h[1][fa,j]), 0.5*(h[2][fa-1,j]+h[2][fa,j])]
        um = S.U' * ut; hm = S.V' * ht
        for m in 1:2; out[m] += 0.5*real(S.S[m]*conj(hm[m])*um[m]) * G.dy; end
    end
    return out, S.S
end

"""Incident-mode vector over the whole grid: km (from kelvin_mode) with phase exp(i l (y-y0))."""
function incident_vector(G::Grid, km, y0)
    I = Idx(G); q = zeros(ComplexF64, I.N)
    for k in 1:2
        for j in 1:G.Ny, i in 1:G.Nx-1; q[iu(I,k,i,j)] = km.u[k][i]*cis(km.l*(G.yc[j]-y0)); end
        for j in 1:G.Ny-1, i in 1:G.Nx; q[iv(I,k,i,j)] = km.v[k][i]*cis(km.l*(G.yf[j+1]-y0)); end
        for j in 1:G.Ny, i in 1:G.Nx;   q[ih(I,k,i,j)] = km.h[k][i]*cis(km.l*(G.yc[j]-y0)); end
    end
    return q
end

"""1 for unknowns north of the interface y0 (a v-face coordinate), else 0."""
function theta_vector(G::Grid, y0)
    I = Idx(G); t = zeros(I.N)
    for k in 1:2
        for j in 1:G.Ny, i in 1:G.Nx-1; t[iu(I,k,i,j)] = G.yc[j] >= y0 ? 1.0 : 0.0; end
        for j in 1:G.Ny-1, i in 1:G.Nx; t[iv(I,k,i,j)] = G.yf[j+1] >= y0 ? 1.0 : 0.0; end
        for j in 1:G.Ny, i in 1:G.Nx;   t[ih(I,k,i,j)] = G.yc[j] >= y0 ? 1.0 : 0.0; end
    end
    return t
end

"""
One-way line source (total/scattered-field commutator): rhs = [M0, Theta] q_inc, nonzero only on rows next to y0.
If q_inc is an exact solution, Theta*q_inc solves M0 q = rhs exactly: the wave appears north of y0 only, with unit-amplitude
modal flux km.F, and there is no nudging anywhere.  Returns (rhs, qinc_vec).
"""
function tfsf_source(G::Grid, p::Params, ω, km, y0; fconst=nothing)
    M0, _, _ = assemble(G, p, ω; rate=(x,y)->0.0, fconst=fconst)
    qv = incident_vector(G, km, y0); th = theta_vector(G, y0)
    return M0*(th .* qv) .- th .* (M0*qv), qv
end

"""Local time-mean flux maps. Fyc[i,jv] (poleward, at v-face j+1, centre i; integrated flux per unit x, i.e. p*H*v),
Fxc[iu,j] (eastward, at u-face i+1, centre j)."""
function flux_maps(G::Grid, p::Params, q)
    I = Idx(G); u, v, h = unpack(G, I, q)
    Nx, Ny = G.Nx, G.Ny; g, gp = p.g, p.gp
    pr = [ g .* (h[1] .+ h[2]), g .* (h[1] .+ h[2]) .+ gp .* h[2] ]
    H = [fill(p.H1, Nx), [H2of(p, x) for x in G.xc]]
    Hu = [fill(p.H1, Nx+1), [H2of(p, x) for x in G.xf]]
    Fyc = zeros(Nx, Ny-1); Fxc = zeros(Nx-1, Ny)
    for k in 1:2
        for j in 1:Ny-1, i in 1:Nx
            Fyc[i,j] += 0.5*real(conj(0.5*(pr[k][i,j]+pr[k][i,j+1]))*H[k][i]*v[k][i,j])
        end
        for j in 1:Ny, i in 1:Nx-1
            Fxc[i,j] += 0.5*real(conj(0.5*(pr[k][i,j]+pr[k][i+1,j]))*Hu[k][i+1]*u[k][i,j])
        end
    end
    return Fyc, Fxc, (u, v, h, pr)
end

"""
Fixed-frequency coast-trapped modes on the cross-shore grid at latitude with Coriolis f:
solve (A + i l B) q = 0 for real alongshore wavenumber l.  Returns list of (l, q) with Re l>0.
"""
function modes_at_omega(G::Grid, p::Params, ω, f)
    Nx = G.Nx; nu = Nx-1; nv = Nx; nh = Nx
    N = 2nu + 2nv + 2nh
    ou(k,i) = (k-1)*nu + i
    ov(k,i) = 2nu + (k-1)*nv + i
    oh(k,i) = 2nu + 2nv + (k-1)*nh + i
    A = zeros(ComplexF64, N, N); B = zeros(ComplexF64, N, N)
    H = [fill(p.H1, Nx), [H2of(p, x) for x in G.xc]]
    Hu = [fill(p.H1, Nx+1), [H2of(p, x) for x in G.xf]]
    g, gp = p.g, p.gp
    pc = ((g, g), (g, g+gp))
    for k in 1:2
        for i in 1:Nx-1                                   # u at face i+1
            r = ou(k,i); fa = i+1
            A[r,r] += -im*ω
            wu = Hu[k][fa]*G.dxu[fa-1]
            A[r, ov(k,fa-1)] += -f*0.5*sqrt(H[k][fa-1]*G.dxc[fa-1]/wu); A[r, ov(k,fa)] += -f*0.5*sqrt(H[k][fa]*G.dxc[fa]/wu)
            for m in 1:2
                A[r, oh(m,fa)] += pc[k][m]/G.dxu[fa-1]
                A[r, oh(m,fa-1)] += -pc[k][m]/G.dxu[fa-1]
            end
        end
        for i in 1:Nx                                      # v at centre i
            r = ov(k,i)
            A[r,r] += -im*ω
            wv = H[k][i]*G.dxc[i]
            if i >= 2;    A[r, ou(k,i-1)] += f*0.5*sqrt(Hu[k][i]*G.dxu[i-1]/wv); end
            if i <= Nx-1; A[r, ou(k,i)]   += f*0.5*sqrt(Hu[k][i+1]*G.dxu[i]/wv); end
            for m in 1:2
                B[r, oh(m,i)] += pc[k][m]                 # (i l) * p
            end
        end
        for i in 1:Nx                                      # h at centre i
            r = oh(k,i)
            A[r,r] += -im*ω
            if i+1 <= Nx; A[r, ou(k,i)]   += Hu[k][i+1]/G.dxc[i]; end
            if i >= 2;    A[r, ou(k,i-1)] += -Hu[k][i]/G.dxc[i]; end
            B[r, ov(k,i)] += H[k][i]
        end
    end
    # A q + (i l) B q = 0  ->  A q = lam (-B) q, lam = i l
    E = eigen(A, -B)
    out = Tuple{ComplexF64, Vector{ComplexF64}}[]
    for (lam, vec) in zip(E.values, eachcol(E.vectors))
        (isfinite(lam) && abs(lam) < 1e-2) || continue
        l = -im*lam
        push!(out, (l, collect(vec)))
    end
    return out, (ou, ov, oh)
end

"""
Pick the poleward-propagating real-l mode whose phase speed w/l is closest to ctarget.
Returns (l, uhat[k][i], vhat[k][i], hhat[k][i], c, Fmode) with Fmode the modal poleward flux (per unit amplitude^2).
"""
function kelvin_mode(G::Grid, p::Params, ω, f; ctarget=2.0, rank=0)
    modes, (ou, ov, oh) = modes_at_omega(G, p, ω, f)
    best = nothing; bd = Inf
    cand = Tuple{Float64,ComplexF64,Vector{ComplexF64}}[]
    for (l, q) in modes
        abs(imag(l)) < 1e-3*abs(real(l)) + 1e-12 || continue
        real(l) > 0 || continue
        c = ω/real(l)
        push!(cand, (c, real(l), q))
        d = abs(log(c/ctarget))
        if d < bd; bd = d; best = (real(l), q, c); end
    end
    if rank > 0     # rank-th fastest coastal mode below 20 m/s (excludes the barotropic Kelvin wave)
        cs = sort([cd for cd in cand if cd[1] < 20.0], by = cd -> -cd[1])
        length(cs) >= rank || error("MODE_NOT_FOUND: only $(length(cs)) coastal mode(s) with c < 20 m/s at this frequency; rank $rank requested")
        cd = cs[rank]; best = (real(cd[2]), cd[3], cd[1])
    end
    best === nothing && error("no real-l mode found")
    l, q, c = best
    Nx = G.Nx
    uh = [q[[ou(k,i) for i in 1:Nx-1]] for k in 1:2]
    vh = [q[[ov(k,i) for i in 1:Nx]] for k in 1:2]
    hh = [q[[oh(k,i) for i in 1:Nx]] for k in 1:2]
    # normalise: max |h1+h2|=1 (surface displacement scale not needed) -> use max over interface+surface
    s = maximum(abs.(hh[1])) + maximum(abs.(hh[2]))
    for k in 1:2; uh[k] ./= s; vh[k] ./= s; hh[k] ./= s; end
    # modal flux
    g, gp = p.g, p.gp
    H = [fill(p.H1, Nx), [H2of(p, x) for x in G.xc]]
    pr = [g .* (hh[1] .+ hh[2]), g .* (hh[1] .+ hh[2]) .+ gp .* hh[2]]
    F = sum(sum(0.5 .* real.(conj.(pr[k]) .* H[k] .* vh[k]) .* G.dxc) for k in 1:2)
    return (l=l, u=uh, v=vh, h=hh, c=c, F=F)
end

end # module
