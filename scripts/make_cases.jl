# Write a cases file for a Slurm array: one line of run_case.jl arguments per case.
#   julia --project=. scripts/make_cases.jl --out=cases_dy20.txt --dy_km=20
# Default set: the 36 quiescent cases (flat/rank 1, 1200 m shelf/rank 1, 1200 m shelf/rank 2) x 12 periods.
# Extra options:
#   --cases="3000:1,1200:1,1200:2"   comma list of Hshelf:rank pairs
#   --periods="30,45,60,90,120,180,270,365,540,730,1095,1460"
# Every other --option is passed through unchanged to each run (e.g. --dy_km=20 --Lx_km=1800).
cases = "3000:1,1200:1,1200:2"; periods = "30,45,60,90,120,180,270,365,540,730,1095,1460"; out = "cases.txt"; extra = String[]
for a in ARGS
    m = match(r"^--(cases|periods|out)=(.*)$", a)
    if m === nothing; push!(extra, a)
    elseif m[1] == "cases"; global cases = m[2]
    elseif m[1] == "periods"; global periods = m[2]
    else; global out = m[2]; end
end
open(out, "w") do io
    for c in split(cases, ","), T in split(periods, ",")
        Hs, rk = split(c, ":")
        println(io, join(["--Hshelf=$(strip(Hs))", "--rank=$(strip(rk))", "--period_d=$(strip(T))", extra...], " "))
    end
end
println("wrote ", out, " (", countlines(out), " cases)")
