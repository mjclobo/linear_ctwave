# Run configuration, command-line parsing, and automatic output-directory naming.
# User-facing units: lengths in km unless the name says otherwise, depths in m, periods in days.

Base.@kwdef struct RunConfig
    # --- physics (two-layer shallow water, eastern boundary at x = 0, ocean x < 0)
    g::Float64      = 9.81      # gravity (m/s^2)
    gp::Float64     = 0.01      # reduced gravity at the interface (m/s^2)
    H1::Float64     = 500.0     # upper-layer thickness (m)
    Hdeep::Float64  = 3000.0    # total depth offshore (m)
    Hshelf::Float64 = 3000.0    # total depth at the coast (m); == Hdeep means flat bottom
    xs_km::Float64  = -50.0     # slope centre (km, negative = offshore of the coast)
    Ws_km::Float64  = 25.0      # tanh slope half-width (km)
    # --- forcing
    period_d::Float64 = 365.0   # forcing period (days)
    rank::Int         = 1       # which coastal mode to force: 1 = fastest poleward mode, 2 = next, ...
    yint_km::Float64  = 700.0   # alongshore position of the line source (km from the southern edge)
    # --- grid
    dy_km::Float64    = 40.0    # alongshore grid spacing
    Lx_km::Float64    = 1400.0  # offshore domain width
    dx0_km::Float64   = 3.0     # cross-shore spacing at the coast
    ratio::Float64    = 1.04    # cross-shore stretching ratio
    dxmax_km::Float64 = 30.0    # maximum cross-shore spacing
    phi_s::Float64    = 4.0     # southern edge latitude (deg N)
    phi_n::Float64    = 52.0    # northern edge latitude (deg N)
    # --- sponges (west, south, north), additive quadratic ramps
    rmax::Float64     = 3e-5    # peak damping rate (1/s)  [damping="legacy": all three sponges]
    Lw_km::Float64    = 400.0
    Ls_km::Float64    = 400.0
    Ln_km::Float64    = 400.0
    # --- damping layer design. "legacy" = one rate rmax everywhere (kept for the reference test);
    #     "v2" = weak/wide west sponge (rw) + north/south sponges that are strong near the coast (rns, x > -xc_km)
    #            and weak offshore (rnsoff); see docs/paper_A_plan.md, "redesigned damping layers"
    damping::String   = "legacy"
    rw::Float64       = 1e-6    # v2: peak west-sponge rate (1/s)
    rns::Float64      = 3e-5    # v2: peak N/S sponge rate in the coastal strip (1/s)
    rnsoff::Float64   = 1e-6    # v2: peak N/S sponge rate offshore of the strip (1/s)
    xc_km::Float64    = 300.0   # v2: width of the coastal strip (km)
    # --- diagnostics
    lat_stride_km::Float64 = 120.0   # alongshore spacing of the sections used for the modal-flux projection
end

const DEFAULTS = RunConfig()
const CONTROL_DEFAULTS = Dict{String,Any}("outdir" => "", "overwrite" => false, "no-plots" => false,
                                          "save-q" => true, "dry-run" => false)

"""Parse `--key=value` arguments into a RunConfig plus control options (outdir, overwrite, no-plots, save-q, dry-run)."""
function parse_cli(args)
    kw = Dict{Symbol,Any}(); ctl = copy(CONTROL_DEFAULTS)
    names = Set(fieldnames(RunConfig))
    for a in args
        startswith(a, "--") || error("argument '$a' must look like --key=value")
        s = a[3:end]
        k, v = occursin('=', s) ? Tuple(split(s, '='; limit=2)) : (s, "true")
        if haskey(ctl, k)
            ctl[k] = ctl[k] isa Bool ? parse(Bool, v) : String(v)
        elseif Symbol(k) in names
            T = fieldtype(RunConfig, Symbol(k)); kw[Symbol(k)] = T === String ? String(v) : parse(T, v)
        else
            error("unknown option --$k. Config options: " * join(sort(string.(collect(names))), ", ") *
                  ". Control options: " * join(sort(collect(keys(ctl))), ", "))
        end
    end
    if isempty(ctl["outdir"]); ctl["outdir"] = get(ENV, "CTW_OUTDIR", ""); end
    return RunConfig(; kw...), ctl
end

cfg_dict(cfg::RunConfig) = Dict{String,Any}(string(k) => getfield(cfg, k) for k in fieldnames(RunConfig))

# ---- naming ---------------------------------------------------------------
function fmt(x)
    x isa Integer && return string(x)
    isinteger(x) && abs(x) < 1e9 && return string(Int(x))
    return replace(@sprintf("%g", x), "+" => "")
end
nondefault(cfg, k) = getfield(cfg, k) != getfield(DEFAULTS, k)

"""Level 1: physical set-up, e.g. `slope_Hshelf1200_xs-50_Ws25_Hdeep3000_Hup500` or `flat_Hdeep3000_Hup500`."""
function physics_name(cfg::RunConfig)
    toks = cfg.Hshelf == cfg.Hdeep ? ["flat"] :
           ["slope", "Hshelf$(fmt(cfg.Hshelf))", "xs$(fmt(cfg.xs_km))", "Ws$(fmt(cfg.Ws_km))"]
    push!(toks, "Hdeep$(fmt(cfg.Hdeep))", "Hup$(fmt(cfg.H1))")
    nondefault(cfg, :g)  && push!(toks, "g$(fmt(cfg.g))")
    nondefault(cfg, :gp) && push!(toks, "gp$(fmt(cfg.gp))")
    return join(toks, "_")
end

"""Level 2: forced mode and numerics. Always lists mode, dy, Lx, latitude range, sponge widths; other settings only if non-default."""
function numerics_name(cfg::RunConfig; with_mode::Bool=true)
    toks = String[]
    with_mode && push!(toks, "mode$(cfg.rank)")
    push!(toks, "dy$(fmt(cfg.dy_km))km", "Lx$(fmt(cfg.Lx_km))km", "phi$(fmt(cfg.phi_s))-$(fmt(cfg.phi_n))",
          "sponge$(fmt(cfg.Lw_km))-$(fmt(cfg.Ls_km))-$(fmt(cfg.Ln_km))km")
    cfg.damping != "legacy" && push!(toks, "damp$(cfg.damping)")
    for (k, tag) in ((:rmax, "rmax"), (:yint_km, "yint"), (:dx0_km, "dx0"), (:ratio, "ratio"),
                     (:dxmax_km, "dxmax"), (:lat_stride_km, "latstride"),
                     (:rw, "rw"), (:rns, "rns"), (:rnsoff, "rnsoff"), (:xc_km, "xc"))
        nondefault(cfg, k) && push!(toks, "$tag$(fmt(getfield(cfg, k)))")
    end
    return join(toks, "_")
end

period_name(cfg::RunConfig) = "T" * lpad(fmt(cfg.period_d), 4, '0') * "d"

"""Full run directory: <outdir>/<physics>/<numerics>/T<period>d"""
rundir(cfg::RunConfig, outdir) = joinpath(outdir, physics_name(cfg), numerics_name(cfg), period_name(cfg))
