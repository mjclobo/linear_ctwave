using CTWLinear
const LS = CTWLinear.LinSW
"""positions of all unknowns"""
function positions(G)
    I = LS.Idx(G); xp = zeros(I.N); yp = zeros(I.N)
    for k in 1:2
        for j in 1:G.Ny, i in 1:G.Nx-1; r = LS.iu(I,k,i,j); xp[r] = G.xf[i+1]; yp[r] = G.yc[j]; end
        for j in 1:G.Ny-1, i in 1:G.Nx; r = LS.iv(I,k,i,j); xp[r] = G.xc[i];   yp[r] = G.yf[j+1]; end
        for j in 1:G.Ny, i in 1:G.Nx;   r = LS.ih(I,k,i,j); xp[r] = G.xc[i];   yp[r] = G.yc[j]; end
    end
    return xp, yp
end

