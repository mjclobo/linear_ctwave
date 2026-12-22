# Reproduce the sponge partitions of the original 40-km sweep (test/reference_dy40.csv, 4 decimals) for a few cases.
#   julia --project=. test/reference_check.jl           (~3-4 min)
using CTWLinear, Printf, DelimitedFiles
ref = readdlm(joinpath(@__DIR__, "reference_dy40.csv"), ',')
tagmap = Dict("flat" => (3000.0, 1), "slope1200_kelvin" => (1200.0, 1), "slope1200_shelf" => (1200.0, 2))
want = [("flat", 365), ("slope1200_shelf", 120), ("slope1200_kelvin", 365)]
tmp = mktempdir(); ok = true
for (tag, T) in want
    row = ref[findfirst(i -> ref[i,1] == tag && ref[i,2] == T, 1:size(ref,1)), :]
    Hs, rk = tagmap[tag]
    cfg = RunConfig(Hshelf=Hs, rank=rk, period_d=T, lat_stride_km=1500.0)   # few modal sections: partition test only
    res = run_case(cfg, rundir(cfg, tmp)).res
    got = (res["partition"]["south"], res["partition"]["west"], res["partition"]["north"])
    err = maximum(abs.(collect(got) .- Float64.(row[4:6])))
    global ok &= err < 1.5e-4
    @printf("%-18s T=%4d  c %.3f (ref %.3f)  south/west/north %.4f %.4f %.4f  ref %.4f %.4f %.4f  max|diff| %.1e %s\n",
            tag, T, res["mode"]["c_ms"], row[3], got..., row[4], row[5], row[6], err, err < 1.5e-4 ? "OK" : "FAIL")
end
ok || (println("reference check FAILED"); exit(1)); println("reference check passed")
