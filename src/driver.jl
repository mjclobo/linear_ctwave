# One forced solve + exact energy partition + modal projection of the coastal flux.

function build_grid_params(cfg::RunConfig)
    p = LinSW.Params(g=cfg.g, gp=cfg.gp, H1=cfg.H1, Hdeep=cfg.Hdeep, Hshelf=cfg.Hshelf,
                     xs=cfg.xs_km*1e3, Ws=cfg.Ws_km*1e3)
    G = LinSW.make_grid(Lx=cfg.Lx_km*1e3, dx0=cfg.dx0_km*1e3, ratio=cfg.ratio, dxmax=cfg.dxmax_km*1e3,
                        phi_s=cfg.phi_s, phi_n=cfg.phi_n, dy=cfg.dy_km*1e3)
    return G, p
end

"""Internal-Kelvin (first baroclinic) wave speed of the flat-bottom two-layer system."""
function baroclinic_speed(p::LinSW.Params)
    P = [p.g p.g; p.g p.g+p.gp]; D = Diagonal([p.H1, p.Hdeep-p.H1])
    return sqrt(sort(real(eigvals(D*P)))[1])
end

"""One-way line-source (total/scattered-field) forced solve; returns the field and the sponge-power partition."""
function run_forced(G, p, cfg::RunConfig)
    ω = 2π/(cfg.period_d*86400)
    jint = argmin(abs.(G.yf .- cfg.yint_km*1e3)); y0 = G.yf[jint]
    f0 = LinSW.fvec(G, y0)
    km = LinSW.kelvin_mode(G, p, ω, f0; rank=cfg.rank)
    rhs, _ = LinSW.tfsf_source(G, p, ω, km, y0)
    total, parts = LinSW.sponge_profile(G; rmax=cfg.rmax, Lw=cfg.Lw_km*1e3, Ls=cfg.Ls_km*1e3, Ln=cfg.Ln_km*1e3)
    M, _, _ = LinSW.assemble(G, p, ω; rate=total)
    q = LinSW.solve_forced(M, rhs)
    diss, _ = LinSW.energy_partition(G, p, q, collect(parts), (x,y)->0.0, zeros(ComplexF64, length(q)))
    tot = sum(diss)
    # diss ordering follows `parts` = (west, south, north)
    return (q=q, km=km, ω=ω, y0=y0, diss=diss, tot=tot, Pin_over_Finc=0.5*tot/km.F)   # 0.5: time-mean power
end

"""Project the near-coast field onto local coastal modes (fixed omega) with the energy-flux (reciprocity) form.
Rows: latitude, Kelvin-like flux, other poleward coastal flux, equatorward flux (fluxes in W/m, unnormalised)."""
function coastal_modal_fluxes(G, p, ω, q, jlist)
    I = LinSW.Idx(G); u, v, h = LinSW.unpack(G, I, q)
    Hc = [fill(p.H1, G.Nx), [LinSW.H2of(p, x) for x in G.xc]]
    c1 = baroclinic_speed(p); H2d = p.Hdeep - p.H1
    pv(m, ou, ov, oh) = ([p.g*(m[oh(1,i)]+m[oh(2,i)]) for i in 1:G.Nx], [p.g*(m[oh(1,i)]+m[oh(2,i)]) + p.gp*m[oh(2,i)] for i in 1:G.Nx]),
                        ([m[ov(1,i)] for i in 1:G.Nx], [m[ov(2,i)] for i in 1:G.Nx])
    Sf(pa,va,pb,vb) = sum(sum(Hc[k][i]*G.dxc[i]*(conj(pa[k][i])*vb[k][i] + pb[k][i]*conj(va[k][i])) for i in 1:G.Nx) for k in 1:2)
    out = zeros(length(jlist), 4)
    for (n, j) in enumerate(jlist)
        f = LinSW.fvec(G, G.yc[j]); Ld1 = c1/f
        vref = ([exp(x/Ld1) for x in G.xc], [-(p.H1/H2d)*exp(x/Ld1) for x in G.xc])
        modes, (ou, ov, oh) = LinSW.modes_at_omega(G, p, ω, f)
        ql = zeros(ComplexF64, 2*(G.Nx-1)+4*G.Nx)
        for k in 1:2
            for i in 1:G.Nx-1; ql[ou(k,i)] = u[k][i,j]; end
            for i in 1:G.Nx; ql[ov(k,i)] = 0.5*(v[k][i,j-1]+v[k][i,j]); ql[oh(k,i)] = h[k][i,j]; end
        end
        pq, vq = pv(ql, ou, ov, oh)
        cm = Tuple{Float64,Float64,Float64}[]
        for (l, m) in modes
            abs(imag(l)) < 1e-3*abs(real(l))+1e-12 || continue
            pm, vm = pv(m, ou, ov, oh)
            e = [sum(Hc[k][i]*abs2(vm[k][i]) for k in 1:2) + p.g*abs2(m[oh(1,i)]+m[oh(2,i)]) + p.gp*abs2(m[oh(2,i)]) for i in 1:G.Nx] .* G.dxc
            sum(e[G.xc .> -150e3])/sum(e) > 0.85 || continue      # coastally trapped
            Smm = real(Sf(pm,vm,pm,vm)); c = Sf(pm,vm,pq,vq)/Smm
            num = abs2(sum(sum(G.dxc .* conj.(vref[k]) .* vm[k]) for k in 1:2))
            den = sum(sum(G.dxc .* abs2.(vref[k])) for k in 1:2) * sum(sum(G.dxc .* abs2.(vm[k])) for k in 1:2)
            push!(cm, (real(l), abs2(c)*Smm/4, num/den))           # (l, flux, overlap with flat-bottom Kelvin structure)
        end
        pol = [x for x in cm if x[1] > 0]
        ik = isempty(pol) ? 0 : argmax([x[3] for x in pol])
        Fk = ik == 0 ? 0.0 : pol[ik][2]; Fs = sum([x[2] for (n2,x) in enumerate(pol) if n2 != ik]; init=0.0)
        Fe = sum([x[2] for x in cm if x[1] < 0]; init=0.0)
        out[n,:] = [G.phi0 + G.yc[j]/LinSW.Rearth*180/pi, Fk, Fs, Fe]
    end
    return out
end

function git_info()
    repo = dirname(@__DIR__)
    try
        c = readchomp(pipeline(`git -C $repo rev-parse --short HEAD`; stderr=devnull))
        d = !isempty(readchomp(pipeline(`git -C $repo status --porcelain`; stderr=devnull)))
        return d ? c * "-dirty" : c
    catch
        return "unknown"
    end
end

function write_toml(path, d)
    tmp = path * ".tmp"; open(tmp, "w") do io; TOML.print(io, d); end; mv(tmp, path; force=true)
end

"""Run one case and write params.toml, result.toml, modal_flux.csv (and q.bin if save_q) into `dir`. Returns the in-memory results for plotting."""
function run_case(cfg::RunConfig, dir::AbstractString; save_q::Bool=false)
    mkpath(dir)
    write_toml(joinpath(dir, "params.toml"), cfg_dict(cfg))
    t0 = time()
    G, p = build_grid_params(cfg)
    r = run_forced(G, p, cfg)
    t_solve = time() - t0
    stride = max(1, round(Int, cfg.lat_stride_km/cfg.dy_km))
    jlist = [j for j in 2:stride:G.Ny-2 if G.yc[j] > r.y0+1e5 && G.yc[j] < G.yf[end]-cfg.Ln_km*1e3]
    M = isempty(jlist) ? zeros(0, 4) : coastal_modal_fluxes(G, p, r.ω, r.q, jlist)
    M[:, 2:4] ./= r.km.F
    t_all = time() - t0
    open(joinpath(dir, "modal_flux.csv"), "w") do io
        println(io, "# modal energy flux / incident flux, from a projection onto local coastal modes at each latitude")
        println(io, "lat_deg,kelvin_like,other_poleward,equatorward")
        for i in 1:size(M, 1); @printf(io, "%.4f,%.6f,%.6f,%.6f\n", M[i,1], M[i,2], M[i,3], M[i,4]); end
    end
    if save_q; open(joinpath(dir, "q.bin"), "w") do io; write(io, r.q); end; end
    res = Dict{String,Any}(
        "params" => cfg_dict(cfg),
        "grid" => Dict("Nx" => G.Nx, "Ny" => G.Ny, "dy_km_actual" => G.dy/1e3, "n_unknowns" => length(r.q)),
        "mode" => Dict("c_ms" => r.km.c, "omega" => r.ω, "F_incident" => r.km.F,
                       "forcing_y_km" => r.y0/1e3, "forcing_lat_deg" => G.phi0 + r.y0/LinSW.Rearth*180/pi,
                       "c1_internal_kelvin_ms" => baroclinic_speed(p)),
        "partition" => Dict("west" => r.diss[1]/r.tot, "south" => r.diss[2]/r.tot, "north" => r.diss[3]/r.tot,
                            "power_over_incident" => r.Pin_over_Finc),
        "modal" => Dict("n_sections" => length(jlist),
                        "total_flux_first_section" => isempty(jlist) ? NaN : sum(M[1,2:3]),
                        "total_flux_last_section"  => isempty(jlist) ? NaN : sum(M[end,2:3])),
        "meta" => Dict("solve_seconds" => t_solve, "total_seconds" => t_all, "peak_rss_MB" => Sys.maxrss()/2^20,
                       "julia" => string(VERSION), "host" => gethostname(), "git" => git_info(),
                       "finished" => string(Dates.now()), "blas_threads" => BLAS.get_num_threads()),
    )
    write_toml(joinpath(dir, "result.toml"), res)    # written last: its presence marks a completed run
    return (G=G, p=p, r=r, M=M, jlist=jlist, res=res)
end
