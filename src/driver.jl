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

"""Damping layers selected by cfg.damping: returns (total_rate(x,y), (west,south,north) rate functions)."""
function damping_parts(G, cfg::RunConfig)
    if cfg.damping == "legacy"
        return LinSW.sponge_profile(G; rmax=cfg.rmax, Lw=cfg.Lw_km*1e3, Ls=cfg.Ls_km*1e3, Ln=cfg.Ln_km*1e3)
    elseif cfg.damping == "v2"
        return LinSW.sponge_profile_v2(G; rw=cfg.rw, Lw=cfg.Lw_km*1e3, rns=cfg.rns, rnsoff=cfg.rnsoff, Xc=cfg.xc_km*1e3,
                                       Ls=cfg.Ls_km*1e3, Ln=cfg.Ln_km*1e3)
    else
        error("unknown damping design '$(cfg.damping)' (use legacy or v2)")
    end
end

"""One-way line-source (total/scattered-field) forced solve; returns the field and the sponge-power partition."""
function run_forced(G, p, cfg::RunConfig)
    ω = 2π/(cfg.period_d*86400)
    jint = argmin(abs.(G.yf .- cfg.yint_km*1e3)); y0 = G.yf[jint]
    f0 = LinSW.fvec(G, y0)
    km = LinSW.kelvin_mode(G, p, ω, f0; rank=cfg.rank)
    rhs, _ = LinSW.tfsf_source(G, p, ω, km, y0)
    total, parts = damping_parts(G, cfg)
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
    out = zeros(length(jlist), 14)   # lat,Fk,Fs,Fe,F_trapped_pol, then (c,F,overlap) for rank 1..3 (rank = phase speed order)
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
        cm = Tuple{Float64,Float64,Float64,Float64}[]
        for (l, m) in modes
            abs(imag(l)) < 1e-3*abs(real(l))+1e-12 || continue
            pm, vm = pv(m, ou, ov, oh)
            e = [sum(Hc[k][i]*abs2(vm[k][i]) for k in 1:2) + p.g*abs2(m[oh(1,i)]+m[oh(2,i)]) + p.gp*abs2(m[oh(2,i)]) for i in 1:G.Nx] .* G.dxc
            sum(e[G.xc .> -150e3])/sum(e) > 0.85 || continue      # coastally trapped
            Smm = real(Sf(pm,vm,pm,vm)); c = Sf(pm,vm,pq,vq)/Smm
            num = abs2(sum(sum(G.dxc .* conj.(vref[k]) .* vm[k]) for k in 1:2))
            den = sum(sum(G.dxc .* abs2.(vref[k])) for k in 1:2) * sum(sum(G.dxc .* abs2.(vm[k])) for k in 1:2)
            push!(cm, (real(l), abs2(c)*Smm/4, num/den, ω/abs(real(l))))   # (l, flux, overlap with flat-bottom Kelvin structure, phase speed)
        end
        pol = [x for x in cm if x[1] > 0]
        ik = isempty(pol) ? 0 : argmax([x[3] for x in pol])
        Fk = ik == 0 ? 0.0 : pol[ik][2]; Fs = sum([x[2] for (n2,x) in enumerate(pol) if n2 != ik]; init=0.0)
        Fe = sum([x[2] for x in cm if x[1] < 0]; init=0.0)
        ps = sort(pol; by = x -> -x[4])                       # poleward trapped modes ordered by phase speed (fastest first)
        rk(m) = m <= length(ps) ? (ps[m][4], ps[m][2], ps[m][3]) : (NaN, 0.0, NaN)
        Ftp = sum([x[2] for x in pol]; init=0.0)
        out[n,:] = [G.phi0 + G.yc[j]/LinSW.Rearth*180/pi, Fk, Fs, Fe, Ftp, rk(1)..., rk(2)..., rk(3)...]
    end
    return out
end


"""Power absorbed in each sponge per grid row (cell-row index of the unknown's position), / injected power P.
Dissipation is an exact positive-definite quadratic form, so this is a flux-definition-free measure of where radiated energy arrives:
in a lossless interior the energy absorbed in the west sponge at a given latitude has crossed every offshore line first
(arrival latitude = emission latitude + beam drift; use ray tracing to map between them)."""
function sponge_arrival_by_latitude(G, p, q, cfg, P)
    _, parts = damping_parts(G, cfg)
    I = LinSW.Idx(G); Wq = LinSW.energy_weights(G, p) * q
    PW = zeros(G.Ny); PS = zeros(G.Ny); PN = zeros(G.Ny)
    row(y) = clamp(searchsortedlast(G.yf, y), 1, G.Ny)
    function acc!(r, x, y)
        d = 0.5*real(conj(q[r])*Wq[r]); j = row(y)
        PW[j] += d*parts[1](x, y); PS[j] += d*parts[2](x, y); PN[j] += d*parts[3](x, y)
    end
    for k in 1:2
        for j in 1:G.Ny, i in 1:G.Nx-1; acc!(LinSW.iu(I,k,i,j), G.xf[i+1], G.yc[j]); end
        for j in 1:G.Ny-1, i in 1:G.Nx; acc!(LinSW.iv(I,k,i,j), G.xc[i], G.yf[j+1]); end
        for j in 1:G.Ny, i in 1:G.Nx;   acc!(LinSW.ih(I,k,i,j), G.xc[i], G.yc[j]); end
    end
    return (west=PW ./ P, south=PS ./ P, north=PN ./ P)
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

"""Run one case and write params.toml, result.toml, modal_flux.csv, zonal_flux.csv, wave_character.csv (and q.bin, ComplexF32, if save_q) into `dir`. Returns the in-memory results for plotting."""
function run_case(cfg::RunConfig, dir::AbstractString; save_q::Bool=true)
    mkpath(dir)
    write_toml(joinpath(dir, "params.toml"), cfg_dict(cfg))
    t0 = time()
    G, p = build_grid_params(cfg)
    r = run_forced(G, p, cfg)
    t_solve = time() - t0
    stride = max(1, round(Int, cfg.lat_stride_km/cfg.dy_km))
    jlist = [j for j in 2:stride:G.Ny-2 if G.yc[j] > r.y0+1e5 && G.yc[j] < G.yf[end]-cfg.Ln_km*1e3]
    M = isempty(jlist) ? zeros(0, 14) : coastal_modal_fluxes(G, p, r.ω, r.q, jlist)
    for c in (2, 3, 4, 5, 7, 10, 13); M[:, c] ./= r.km.F; end          # flux columns: / nominal incident flux
    P = 0.5*r.tot
    sa = sponge_arrival_by_latitude(G, p, r.q, cfg, P)
    wc = wave_character(G, p, r.ω, r.q, P)
    t_all = time() - t0
    open(joinpath(dir, "wave_character.csv"), "w") do io
        println(io, "# radiated-wave character at offshore cuts; E_* = energy per unit x * (1 m/s) / P, F_* = westward flux / P, wr = dispersion residual (1 = consistent); bc = baroclinic, bt = barotropic vertical mode; see src/wavechar.jl")
        println(io, WAVECHAR_HEADER)
        for i in 1:size(wc, 1); println(io, join([@sprintf("%.6g", wc[i,c]) for c in 1:size(wc,2)], ",")); end
    end
    open(joinpath(dir, "modal_flux.csv"), "w") do io
        println(io, "# modal energy flux / nominal incident flux F_inc (divide by power_over_incident in result.toml to get flux / injected power); projection onto local trapped modes; rank = phase-speed order, ov = overlap with flat-bottom Kelvin structure")
        println(io, "lat_deg,kelvin_like,other_poleward,equatorward,trapped_poleward,c1_ms,F1,ov1,c2_ms,F2,ov2,c3_ms,F3,ov3")
        for i in 1:size(M, 1); println(io, join([@sprintf("%.6f", M[i,c]) for c in 1:14], ",")); end
    end
    cumWS = cumsum(sa.west .+ sa.south)
    open(joinpath(dir, "zonal_flux.csv"), "w") do io
        println(io, "# power absorbed per grid row in each sponge / injected power P (exact; west sponge = radiated energy arriving at the west edge, by arrival latitude); cum_west_south = running sum from the south")
        println(io, "lat_deg,west_sponge,south_sponge,north_sponge,cum_west_south")
        for j in 1:G.Ny; @printf(io, "%.4f,%.6e,%.6e,%.6e,%.6f\n", G.phi0 + G.yc[j]/LinSW.Rearth*180/pi, sa.west[j], sa.south[j], sa.north[j], cumWS[j]); end
    end
    if save_q; open(joinpath(dir, "q.bin"), "w") do io; write(io, ComplexF32.(r.q)); end; end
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
                        "total_flux_last_section"  => isempty(jlist) ? NaN : sum(M[end,2:3]),
                        "radiated_fraction_last_section" => isempty(jlist) ? NaN : 1 - M[end,5]/r.Pin_over_Finc),
        "budget" => Dict("west_plus_south_over_P" => sum(sa.west) + sum(sa.south),
                         "north_sponge_total_over_P" => sum(sa.north),
                         "north_sponge_trapped_part_over_P" => isempty(jlist) ? NaN : M[end,5]/r.Pin_over_Finc,
                         "north_sponge_radiated_part_over_P" => isempty(jlist) ? NaN : sum(sa.north) - M[end,5]/r.Pin_over_Finc,
                         "radiated_minus_west_south_last_section" => isempty(jlist) ? NaN : (1 - M[end,5]/r.Pin_over_Finc) - (sum(sa.west) + sum(sa.south)),
                         "max_abs_gap_R_vs_cumWS" => isempty(jlist) ? NaN : maximum(abs.([(1 - M[n,5]/r.Pin_over_Finc) - cumWS[clamp(searchsortedlast(G.yc, G.yc[1] + (M[n,1]-G.phi0)*pi/180*LinSW.Rearth - G.yc[1]), 1, G.Ny)] for n in 1:size(M,1)])),
                         "note" => "R(phi)=1-F_trapped/P (coastal-flux deficit) vs cumulative west+south sponge arrival; their difference is radiation absorbed in the north sponge plus beam drift"),
        "meta" => Dict("solve_seconds" => t_solve, "total_seconds" => t_all, "peak_rss_MB" => Sys.maxrss()/2^20,
                       "julia" => string(VERSION), "host" => gethostname(), "git" => git_info(),
                       "finished" => string(Dates.now()), "blas_threads" => BLAS.get_num_threads()),
    )
    write_toml(joinpath(dir, "result.toml"), res)    # written last: its presence marks a completed run
    return (G=G, p=p, r=r, M=M, jlist=jlist, res=res)
end
