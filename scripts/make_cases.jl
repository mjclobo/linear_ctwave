# Write a cases file for a Slurm array: one line of run_case.jl arguments per case.
#
# Named production jobs (the publication-prep sweep; see docs/RUNNING.md):
#   julia --project=. scripts/make_cases.jl --job=main_H3250 --out=cases.txt
#   jobs: main_H4000 main_H3250 main_H2250 main_H1500 main_H750 conv_dxmax8 conv_dy10 damping_study source_lat long_period short_strong
# Generic mode (legacy behaviour):
#   julia --project=. scripts/make_cases.jl --out=cases.txt --cases="3000:1,1200:2" --periods="45,365" --dy_km=20
# Every other --option is passed through unchanged to each run.

const PERIODS = ["365", "180", "120", "90", "60", "45", "30", "270", "540", "730"]     # heaviest/most informative first
const COMMON  = ["--Hdeep=4000", "--damping=v2"]
const MAIN    = ["--dy_km=20", "--dxmax_km=12"]
const CS8 = [("4000",1,"365"), ("4000",1,"120"), ("2250",1,"365"), ("2250",2,"120"),
             ("1500",1,"180"), ("1500",1,"45"), ("1500",2,"365"), ("750",1,"90")]

line(Hs, rk, T, extra...) = join(["--Hshelf=$Hs", "--rank=$rk", "--period_d=$T", COMMON..., extra...], " ")

function job_cases(job)
    L = String[]
    if startswith(job, "main_H")
        Hs = job[7:end]
        for rk in (Hs == "4000" ? (1,) : (1, 2)), T in PERIODS
            push!(L, line(Hs, rk, T, MAIN...))
        end
    elseif job == "conv_dxmax8"
        for (Hs, rk, T) in CS8; push!(L, line(Hs, rk, T, "--dy_km=20", "--dxmax_km=8")); end
    elseif job == "conv_dy10"
        for (Hs, rk, T) in CS8; push!(L, line(Hs, rk, T, "--dy_km=10", "--dxmax_km=12")); end
    elseif job == "damping_study"
        variants = [String[], ["--rw=3e-7"], ["--rw=3e-6"], ["--rnsoff=1e-5"], ["--Lw_km=800", "--Lx_km=1800"],
                    ["--Lw_km=1200", "--Lx_km=2600", "--rw=3e-7"], ["--damping=legacy"]]
        for v in variants, T in ("45", "90", "365"), (Hs, rk) in (("4000",1), ("2250",2), ("1500",1))
            ex = ["--dy_km=40", "--dxmax_km=30", v...]
            l = line(Hs, rk, T, ex...)
            push!(L, "--damping=legacy" in v ? replace(l, " --damping=v2" => "") : l)
        end
    elseif job == "source_lat"
        for y in ("500", "900"), (Hs, rk, T) in (("4000",1,"365"), ("4000",1,"180"), ("1500",1,"365"), ("1500",1,"120"), ("1500",2,"120"))
            push!(L, line(Hs, rk, T, MAIN..., "--yint_km=$y"))
        end
    elseif job == "long_period"
        for T in ("1095", "1460"), (Hs, rk) in (("4000",1), ("1500",1), ("1500",2)); push!(L, line(Hs, rk, T, MAIN...)); end
    elseif job == "short_strong"
        # rank-2 modes at T <= 60 d (and rank-1 spot checks) with a west absorber that is optically thick for barotropic Rossby
        # waves (r*Lw/|cg| ~ 4 for cg ~ 0.8 m/s); the default west sponge is biased at these periods (docs/paper_A_plan.md, rank-2 section)
        strong = ["--Lw_km=1200", "--Lx_km=2600", "--rw=3e-6"]
        for (Hs, rk, T) in (("3250",2,"60"), ("2250",2,"60"), ("2250",2,"45"), ("2250",2,"30"), ("1500",2,"60"), ("1500",2,"45"),
                            ("1500",2,"30"), ("750",2,"60"), ("750",2,"45"), ("750",2,"30"),
                            ("1500",1,"30"), ("750",1,"60"), ("750",1,"45"), ("750",1,"30"))
            push!(L, line(Hs, rk, T, MAIN..., strong...))
        end
        push!(L, line("750", 1, "30", MAIN..., "--Lw_km=1600", "--Lx_km=3000", "--rw=3e-6"))   # convergence of the strong absorber itself
    else
        error("unknown job '$job'")
    end
    return L
end

out = "cases.txt"; job = ""; cases = "3000:1,1200:1,1200:2"; periods = join(PERIODS, ","); extra = String[]
for a in ARGS
    m = match(r"^--(cases|periods|out|job)=(.*)$", a)
    if m === nothing; push!(extra, a)
    elseif m[1] == "cases"; global cases = m[2]
    elseif m[1] == "periods"; global periods = m[2]
    elseif m[1] == "job"; global job = m[2]
    else; global out = m[2]; end
end
L = if !isempty(job); job_cases(job)
else
    [join(["--Hshelf=$(strip(split(c, ":")[1]))", "--rank=$(strip(split(c, ":")[2]))", "--period_d=$(strip(T))", extra...], " ")
     for c in split(cases, ","), T in split(periods, ",")]
end
open(out, "w") do io; foreach(l -> println(io, l), vec(L)); end
println("wrote ", out, " (", length(L), " cases)")
