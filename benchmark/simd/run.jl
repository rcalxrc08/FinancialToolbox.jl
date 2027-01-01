# Vectorized broadcasts on the CPU (stage 06, D-012) and the branch-free functions they use (stage 00): accuracy and
# timings of BranchFreeMath against Base and SpecialFunctions, then the broadcasts of blsprice, blkprice, blsimpv and
# blkimpv over 1000 strikes, with the branch-free element functions (the validity pass included) and with the scalar
# ones, and the width of each loop. Setup, once:
#   julia --project=benchmark/simd -e 'using Pkg; Pkg.instantiate()'
# then: julia -t1 --project=benchmark/simd benchmark/simd/run.jl   (a few minutes)
using FinancialToolbox, SpecialFunctions, BenchmarkTools, Printf, Random, InteractiveUtils
const B = FinancialToolbox.BranchFreeMath
setprecision(BigFloat, 256)
t(b) = minimum(b).time
# the widest vector type in the LLVM code of f: the width of the vectorized loop, if any
function lanes(f, types)
    io = IOBuffer()
    code_llvm(io, f, types; debuginfo = :none)
    w = maximum((parse(Int, m[1]) for m in eachmatch(r"<(\d+) x (?:float|double)>", String(take!(io)))); init = 1)
    return w == 1 ? "scalar" : "SIMD×$w"
end
@noinline call1(f, x) = f(x)
function loop1(f, xs)
    s = zero(eltype(xs))
    for x in xs
        s += call1(f, x)
    end
    return s
end
bc1(f, ys, xs) = (ys .= f.(xs))
function worst_ulp(f, ref, xs)
    w = 0.0
    for x in xs
        r = ref(big(x))
        floatmin(typeof(x)) <= abs(r) <= floatmax(typeof(x)) || continue
        w = max(w, Float64(abs(big(f(x)) - r) / eps(typeof(x)(r))))
    end
    return w
end
logrange(T, a, b, n) = T.(exp.(range(log(a), log(b), length = n)))

println("Elementary functions: max ulp against BigFloat; per element, one call (random inputs, not inlined) and broadcast of 1000")
Random.seed!(1)
for T in (Float32, Float64)
    xs = randn(T, 1000) .* 2
    ps = exp.(randn(T, 1000) .* 3)
    ys = similar(xs)
    N = 100_001
    dom = Dict(:exp => T == Float32 ? collect(range(-103.0f0, 88.7f0, length = N)) : collect(range(-745.0, 709.7, length = N)), :log => T == Float32 ? logrange(T, 1e-45, 3e38, N) : logrange(T, 5e-324, 1.7e308, N), :erfc => T == Float32 ? collect(range(-6.0f0, 10.06f0, length = N)) : collect(range(-9.0, 27.3, length = N)), :erfcx => T == Float32 ? vcat(collect(range(-9.3f0, 10.0f0, length = N)), logrange(T, 10, 1e30, 10_001)) : vcat(collect(range(-26.5, 30.0, length = N)), logrange(T, 30, 1e300, 10_001)), :cbrt => logrange(T, 1e-30, 1e30, N))
    for (n, k, lib, ref, v) in ((:exp, B.exp, exp, exp, xs), (:log, B.log, log, log, ps), (:erfc, B.erfc, erfc, erfc, xs), (:erfcx, B.erfcx, erfcx, x -> exp(x * x) * erfc(x), xs), (:cbrt, B.cbrt, cbrt, cbrt, ps))
        for (who, f) in (("library", lib), ("branch-free", k))
            @printf("  %-8s %-6s %-12s %5.2f ulp   one call %5.2f ns   broadcast %5.2f ns  %s\n", T, n, who, worst_ulp(f, ref, dom[n]), t(@benchmark loop1($f, $v)) / 1000, t(@benchmark bc1($f, $ys, $v)) / 1000, lanes(bc1, (typeof(f), Vector{T}, Vector{T})))
        end
    end
end

println("\nComplex functions, sincos and atan (#143): broadcast of 1000, per element")
divide_base(z, w) = z / w
for T in (Float32, Float64)
    z, w = Complex{T}.(range(-20, 1; length = 1000), range(-300, 300; length = 1000)), Complex{T}.(range(3, 50; length = 1000), range(-7, 40; length = 1000))
    for (n, base, k, args) in ((:exp, exp, B.exp, (z,)), (:log, log, B.log, (z,)), (:sqrt, sqrt, B.sqrt, (z,)), (:divide, divide_base, B.divide, (z, w)), (:atan, atan, B.atan, reim(z)), (:sincos, sincos, B.sincos, (imag(z),)))
        out = k.(args...)
        times = map(f -> t(@benchmark $out .= $f.($args...)) / 1000, (base, k))
        @printf("  %-8s %-6s Base %6.2f ns   branch-free %6.2f ns\n", T, n, times...)
    end
end

# the broadcast of the scalar function (as before stage 06) and the broadcast as it is
scalar_broadcast!(out, f, args...) = (out .= Broadcast.broadcasted(Broadcast.combine_styles(args...), f, args...))
vectorized!(out, f, args...) = (out .= f.(args...))
element!(out, f, args...) = (out .= f.(args...))

println("\nBroadcasts over 1000 strikes, S0 = 10, K ∈ [5, 15], σ ∈ [0.1, 0.6], r = 0.02, T = 2, d = 0.01, calls; per option")
for T in (Float32, Float64)
    Random.seed!(2)
    n = 1000
    K = T.(5 .+ 10 .* rand(n))
    σ = T.(0.1 .+ 0.5 .* rand(n))
    S0, r, M, d = T(10), T(0.02), T(2), T(0.01)
    P = blsprice.(S0, K, r, M, σ, d)
    PB = blkprice.(S0, K, r, M, σ)
    out = similar(K)
    for (f, element, args) in ((blsprice, FinancialToolbox.blsprice_branch_free, (S0, K, r, M, σ, d)), (blkprice, FinancialToolbox.blkprice_branch_free, (S0, K, r, M, σ)), (blsimpv, FinancialToolbox.blsimpv_branch_free, (S0, K, r, M, P, d)), (blkimpv, FinancialToolbox.blkimpv_branch_free, (S0, K, r, M, PB)))
        a = copy(scalar_broadcast!(out, f, args...))
        b = copy(vectorized!(out, f, args...))
        t_scalar = t(@benchmark scalar_broadcast!($out, $f, $(args)...)) / n
        t_vectorized = t(@benchmark vectorized!($out, $f, $(args)...)) / n
        @printf("  %-8s %-9s scalar %7.2f ns, vectorized %7.2f ns (%.1f×, %s), largest relative difference %.1e\n", T, f, t_scalar, t_vectorized, t_scalar / t_vectorized, lanes(element!, map(typeof, (out, element, args...))), maximum(abs.(a .- b) ./ a))
    end
end
