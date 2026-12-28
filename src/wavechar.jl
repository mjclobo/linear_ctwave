# Character of the radiated (offshore) waves: vertical-mode split, long-root filtering, local wavenumbers, group velocity,
# and the wave-based zonal energy flux c_gx*E.  Valid only offshore of the slope (flat bottom) and, for the flux, where the
# filtered field is locally a single plane wave (see the dispersion residual column `wr_*`: ~1 means consistent with omega).

"""Position (x,y) of every unknown."""
function unknown_positions(G)
    I = LinSW.Idx(G); xp = zeros(I.N); yp = zeros(I.N)
    for k in 1:2
        for j in 1:G.Ny, i in 1:G.Nx-1; r = LinSW.iu(I,k,i,j); xp[r] = G.xf[i+1]; yp[r] = G.yc[j]; end
        for j in 1:G.Ny-1, i in 1:G.Nx; r = LinSW.iv(I,k,i,j); xp[r] = G.xc[i];   yp[r] = G.yf[j+1]; end
        for j in 1:G.Ny, i in 1:G.Nx;   r = LinSW.ih(I,k,i,j); xp[r] = G.xc[i];   yp[r] = G.yc[j]; end
    end
    return xp, yp
end

"""Split q into barotropic (m=1) and baroclinic (m=2) vertical modes in the flat-bottom region x < xflat (zero elsewhere).
Returns ([q_bt, q_bc], [c_bt, c_bc])."""
function vertical_mode_split(G, p, q, xflat)
    I = LinSW.Idx(G); xp, _ = unknown_positions(G)
    H = [p.H1, p.Hdeep - p.H1]
    P = [p.g p.g; p.g p.g+p.gp]
    F = eigen(Diagonal(H)*P); lam = real.(F.values); ord = sortperm(lam, rev=true)
    lam = lam[ord]; A = real.(F.vectors[:, ord]); Pi = P*A
    nrm = [sum(H .* Pi[:,m].^2) for m in 1:2]
    qm = [zeros(ComplexF64, I.N), zeros(ComplexF64, I.N)]
    function proj!(r1, r2, Wvec, Hm, fromP)
        x = xp[r1]; x < xflat || return
        a, b = q[r1], q[r2]
        if fromP; a, b = P*[a, b]; end
        for m in 1:2
            c = (H[1]*Pi[1,m]*a + H[2]*Pi[2,m]*b)/nrm[m]
            qm[m][r1] = Hm[1,m]*c; qm[m][r2] = Hm[2,m]*c
        end
    end
    for j in 1:G.Ny, i in 1:G.Nx-1; proj!(LinSW.iu(I,1,i,j), LinSW.iu(I,2,i,j), nothing, Pi, false); end
    for j in 1:G.Ny-1, i in 1:G.Nx; proj!(LinSW.iv(I,1,i,j), LinSW.iv(I,2,i,j), nothing, Pi, false); end
    for j in 1:G.Ny, i in 1:G.Nx;   proj!(LinSW.ih(I,1,i,j), LinSW.ih(I,2,i,j), nothing, A, true); end
    return qm, sqrt.(lam)
end

"""Gaussian low-pass in x (std `sigma`) on every row of every unknown block (non-uniform grid, normalised weights)."""
function lowpass_x(G, v, sigma)
    I = LinSW.Idx(G); out = zeros(ComplexF64, I.N)
    function matrix(xs)
        n = length(xs); dx = zeros(n); dx[1] = xs[2]-xs[1]; dx[end] = xs[end]-xs[end-1]
        for i in 2:n-1; dx[i] = 0.5*(xs[i+1]-xs[i-1]); end
        Fm = [exp(-(xs[a]-xs[b])^2/(2sigma^2))*dx[b] for a in 1:n, b in 1:n]
        return Fm ./ sum(Fm, dims=2)
    end
    Fu = matrix(G.xf[2:G.Nx]); Fc = matrix(G.xc)
    for k in 1:2
        for j in 1:G.Ny
            r = [LinSW.iu(I,k,i,j) for i in 1:G.Nx-1]; out[r] = Fu * v[r]
            r = [LinSW.ih(I,k,i,j) for i in 1:G.Nx];   out[r] = Fc * v[r]
        end
        for j in 1:G.Ny-1
            r = [LinSW.iv(I,k,i,j) for i in 1:G.Nx];   out[r] = Fc * v[r]
        end
    end
    return out
end

"""Wave character of the radiated field at cuts x = -cut_km (window +-halfwin_km). Returns a Matrix with columns
 cut_km, lat, Ebc, Ebt, [k, l, wr, cgx, cgy, F, Fd] for baroclinic then [k, l, wr, cgx, cgy, F] for barotropic.
 E* = energy per unit x of the filtered modal field (window mean) times 1 m/s / P ; F* = westward flux / P (from phase-gradient k),
 Fd = same with k from the long-root dispersion relation using the measured l. wr = omega_dispersion(k,l)/omega."""
function wave_character(G, p, ω, q, P; cuts_km=(300.0, 500.0, 700.0), halfwin_km=150.0, sigma_km=40.0, xflat_km=-250.0)
    W = LinSW.energy_weights(G, p); xp, yp = unknown_positions(G)
    qm, cm = vertical_mode_split(G, p, q, xflat_km*1e3)
    I = LinSW.Idx(G); hw = halfwin_km*1e3; σ = sigma_km*1e3
    βof(j) = 2*7.2921e-5*cos(G.phi0*pi/180 + G.yc[j]/LinSW.Rearth)/LinSW.Rearth
    rows = [clamp(searchsortedlast(G.yf, y), 1, G.Ny) for y in yp]
    lat = G.phi0 .+ G.yc ./ LinSW.Rearth .* 180/pi
    out = Vector{Vector{Float64}}()
    filt = [lowpass_x(G, qm[m], σ) for m in 1:2]
    for xc_km in cuts_km
        xc = -xc_km*1e3; win = (xp .> xc-hw) .& (xp .< xc+hw); ic = findall(x -> xc-hw < x < xc+hw, G.xc)
        res = [zeros(G.Ny, 9) for _ in 1:2]; E = zeros(G.Ny, 2)
        for m in 1:2
            qf = filt[m]; e = 0.25 .* real.(conj.(qf) .* (W*qf))
            psi = reshape(qf[2I.nu+2I.nv+1:2I.nu+2I.nv+I.nh], G.Nx, G.Ny)
            for j in 2:G.Ny-1
                ps = psi[ic, j]; w = abs2.(ps); sum(w) < 1e-30 && continue
                dpx = [(psi[i+1,j]-psi[i-1,j])/(G.xc[i+1]-G.xc[i-1]) for i in ic]
                dpy = [(psi[i,j+1]-psi[i,j-1])/(G.yc[j+1]-G.yc[j-1]) for i in ic]
                k = sum(imag.(conj.(ps).*dpx))/sum(w); l = sum(imag.(conj.(ps).*dpy))/sum(w)
                f = LinSW.fvec(G, G.yc[j]); kd2 = (f/cm[m])^2; b = βof(j)
                K2 = k^2+l^2+kd2; cgx = b*(k^2-l^2-kd2)/K2^2; cgy = 2*b*k*l/K2^2
                att = exp(-(k*σ)^2)
                Ewin = sum(e[win .& (rows .== j)]) / att / (2hw)
                E[j,m] = Ewin / P
                Fd = NaN
                disc = (b/ω)^2 - 4*(l^2+kd2)
                if disc >= 0
                    kk = (-b/ω + sqrt(disc))/2; K2d = kk^2+l^2+kd2
                    Fd = -b*(kk^2-l^2-kd2)/K2d^2 * sum(e[win .& (rows .== j)]) / exp(-(kk*σ)^2) / (2hw) / P
                end
                res[m][j,:] = [k, l, (-b*k/K2)/ω, cgx, cgy, -cgx*Ewin/P, Fd, 0.0, 0.0]
            end
        end
        for j in 1:G.Ny
            push!(out, [xc_km, lat[j], E[j,2], E[j,1], res[2][j,1:7]..., res[1][j,1:6]...])
        end
    end
    return permutedims(reduce(hcat, out))
end

const WAVECHAR_HEADER = "cut_km,lat_deg,E_bc,E_bt,k_bc,l_bc,wr_bc,cgx_bc,cgy_bc,F_bc,Fd_bc,k_bt,l_bt,wr_bt,cgx_bt,cgy_bt,F_bt"
