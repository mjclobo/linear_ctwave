# relative L2 difference of the interface field vs the REF design, offshore window and near-coast window
using Serialization, Printf, LinearAlgebra
dir = ARGS[1]
for tag in ("H3000_r1_T365", "H3000_r1_T180", "H1200_r2_T120", "H1200_r1_T45")
    ref = deserialize(joinpath(dir, "h2_$(tag)_REF.jls")); println("== $tag")
    for name in ("base", "D1", "D1b", "D2", "D3", "D4", "D5")
        f = joinpath(dir, "h2_$(tag)_$(name).jls"); isfile(f) || continue
        d = deserialize(f); @assert d.xc ≈ ref.xc
        ij = findall(x -> -600e3 <= x <= -300e3, ref.xc); jj = findall(l -> 12 <= l <= 46, ref.lat)
        ic = findall(x -> -300e3 <= x <= 0, ref.xc)
        a = vec(d.h2[ic, jj]); b = vec(ref.h2[ic, jj]); α = dot(a, b)/dot(a, a)      # complex scale: source sign/normalisation is arbitrary
        e(ii) = norm(α .* d.h2[ii, jj] .- ref.h2[ii, jj]) / norm(ref.h2[ii, jj])
        @printf("  %-5s  offshore(-600..-300 km): %6.3f   near-coast(-300..0): %6.3f   |alpha|=%.3f\n", name, e(ij), e(ic), abs(α))
    end
end
