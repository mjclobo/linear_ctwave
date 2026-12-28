# Diagnostic: WKB rays from the interior Rossby dispersion relation over the |eta| field of the 2D solution (flat bottom). Output path is hardcoded; edit.
using CTWLinear, PyPlot, Printf
const LS = CTWLinear.LinSW
const Ω = 7.2921e-5; const R = LS.Rearth
function rays(T, c1, lats0; tmax_yr=6)
    ω = 2π/(T*86400)
    β(y) = 2Ω*cos(y)/R; f(y) = 2Ω*sin(y); kd2(y) = (f(y)/c1)^2          # y = latitude (rad)
    ωf(k,l,y) = -β(y)*k/(k^2 + l^2 + kd2(y))
    out = []
    for φ0 in lats0
        y = deg2rad(φ0); l = ω/c1                                          # alongshore wavenumber of the coastal Kelvin wave (l = ω/c1)
        K0 = β(y)/ω; disc = K0^2 - 4*(l^2 + kd2(y)); disc <= 0 && continue
        k = (-K0 + sqrt(disc))/2                                          # long (westward-group-velocity) root
        x = 0.0; ys = Float64[]; xs = Float64[]; dt = 3600.0*24
        for n in 1:round(Int, tmax_yr*365)
            push!(xs, x); push!(ys, rad2deg(y))
            h = 1e-6; hk = 1e-12
            dωdk = (ωf(k+hk,l,y) - ωf(k-hk,l,y))/(2hk); dωdl = (ωf(k,l+hk,y) - ωf(k,l-hk,y))/(2hk); dωdy = (ωf(k,l,y+h) - ωf(k,l,y-h))/(2h)
            x += dωdk*dt; y += (dωdl/R)*dt; l += -(dωdy/R)*dt             # dl/dt = -(1/R) dω/dφ
            x < -1.4e6 && break
        end
        push!(out, (φ0=φ0, x=xs./1e3, lat=ys, k=k, l0=ω/c1))
    end
    return out
end
c1 = CTWLinear.baroclinic_speed(LS.Params(g=9.81, gp=0.01, H1=500.0, Hdeep=3000.0, Hshelf=3000.0))
@printf("c1=%.4f\n", c1)
# theory numbers at 25N, T=365
let T=365.0, y=deg2rad(25), ω=2π/(T*86400), β=2Ω*cos(y)/R, kd=2Ω*sin(y)/c1, l=ω/c1
    K0=β/ω; k=(-K0+sqrt(K0^2-4*(l^2+kd^2)))/2; K2=k^2+l^2+kd^2
    @printf("25N T=365: k=%.3e (lambda_x=%.0f km), phase speed %.2f cm/s, cgx=%.2f cm/s, cgy=%.4f cm/s\n", k, 2π/abs(k)/1e3, ω/abs(k)*100, β*(k^2-l^2-kd^2)/K2^2*100, 2β*k*l/K2^2*100)
end
fig, ax = subplots(1, 2, figsize=(12, 5), sharey=true)
for (n, (T, lats0)) in enumerate(((180.0, [11, 14, 17, 20]), (365.0, [12, 18, 24, 30, 36])))
    cfg = RunConfig(Hshelf=3000.0, rank=1, period_d=T, dy_km=40.0)
    G, p = build_grid_params(cfg); r = CTWLinear.run_forced(G, p, cfg)
    u, v, h = LS.unpack(G, LS.Idx(G), r.q); η = h[1] .+ h[2]
    lat = cfg.phi_s .+ G.yc ./ R .* 180/π
    A = abs.(η); A[G.xc .> -100e3, :] .= NaN                                    # hide the coastal Kelvin signal
    a = ax[n]; im = a.pcolormesh(G.xc./1e3, lat, log10.(A'), cmap="magma", vmin=log10(maximum(filter(!isnan, A))) - 1.8, shading="nearest")
    for rr in rays(T, c1, lats0)
        a.plot(rr.x, rr.lat, "c-", lw=1.8); a.plot(rr.x[1], rr.lat[1], "co", ms=4)
    end
    a.set_xlim(-1000, 0); a.set_ylim(4, 48); a.set_title("flat bottom, T = $(Int(T)) d: |η| (log10) and WKB rays", fontsize=10)
    a.set_xlabel("cross-shore distance (km)"); n == 1 && a.set_ylabel("latitude (°N)")
end
# the rays were integrated with x measured westward (negative); plot in the same sign convention as the map (coast at 0, ocean at x<0)
tight_layout(); savefig("/home/claude/out/proto/fig_rays_vs_field.png", dpi=125)
