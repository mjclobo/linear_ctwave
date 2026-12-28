"""
CTWLinear -- frequency-domain linear two-layer shallow-water solver for coastal-trapped waves on an eastern
boundary with variable Coriolis parameter f(y) (no quasi-geostrophic approximation).
The quiescent problem only: no mean flow, no time stepping, no nonlinear terms.
"""
module CTWLinear

using LinearAlgebra, Printf, TOML, Dates, DelimitedFiles
include("LinSW.jl")
using .LinSW

include("config.jl")
include("wavechar.jl")
include("driver.jl")
include("collect.jl")

export RunConfig, parse_cli, rundir, physics_name, numerics_name, period_name,
       build_grid_params, run_case, collect_runs, matches, write_summary_csv, baroclinic_speed, damping_parts, wave_character, LinSW

end
