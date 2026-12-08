# Vectorized broadcasts in Float32 and Float64 (#95, #96): the kernels of kernels.jl against Base and SpecialFunctions,
# then blsprice and blsimpv of the package against the variants of variants.jl. Setup, once:
#   julia --project=benchmark/simd -e 'using Pkg; Pkg.instantiate()'
# then: julia -t1 --project=benchmark/simd benchmark/simd/run.jl   (about 10 minutes, most of it compiling the variants)
include("variants.jl")
include("kernels.jl")
using FinancialToolbox, BenchmarkTools, Printf, Random, InteractiveUtils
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
        isfinite(r) && abs(r) <= floatmax(typeof(x)) || continue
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
    for (n, k, lib, ref, v) in ((:exp, k_exp, exp, exp, xs), (:log, k_log, log, log, ps), (:erfc, k_erfc, erfc, erfc, xs), (:erfcx, k_erfcx, erfcx, x -> exp(x * x) * erfc(x), xs), (:cbrt, k_cbrt, cbrt, cbrt, ps))
        for (who, f) in (("library", lib), ("kernel", k))
            @printf("  %-8s %-6s %-8s %5.2f ulp   one call %5.2f ns   broadcast %5.2f ns  %s\n", T, n, who, worst_ulp(f, ref, dom[n]), t(@benchmark loop1($f, $v)) / 1000, t(@benchmark bc1($f, $ys, $v)) / 1000, lanes(bc1, (typeof(f), Vector{T}, Vector{T})))
        end
    end
end

const BRANCHES = load_variant(:Branches; selects = false, checks = true)
const SELECTS = load_variant(:Selects; selects = true, checks = true)
const SELECTS_NOCHECK = load_variant(:SelectsNoCheck; selects = true, checks = false)
const VARIANTS = (("package", FinancialToolbox), ("kernels, branches", BRANCHES), ("kernels, selects", SELECTS), ("kernels, selects, no checks", SELECTS_NOCHECK))

@noinline price1(f, S0, K, r, T, σ, d) = f(S0, K, r, T, σ, d)
@noinline impv1(f, S0, K, r, T, P, d) = f(S0, K, r, T, P, d)
function loop6(g, f, S0, Ks, r, T, Xs, d)
    s = zero(S0)
    for i in eachindex(Ks)
        s += g(f, S0, Ks[i], r, T, Xs[i], d)
    end
    return s
end
bc6(f, out, S0, Ks, r, T, Xs, d) = (out .= f.(S0, Ks, r, T, Xs, d))

println("\nblsprice and blsimpv, calls, S0 = 10, K ∈ [5, 15], σ ∈ [0.1, 0.6], r = 0.02, T = 2, d = 0.01, run-time arguments; per option")
for T in (Float32, Float64)
    Random.seed!(2)
    n = 1000
    K = T.(5 .+ 10 .* rand(n))
    σ = T.(0.1 .+ 0.5 .* rand(n))
    S0, r, M, d = T(10), T(0.02), T(2), T(0.01)
    P = FinancialToolbox.blsprice.(S0, K, r, M, σ, d)
    out = similar(K)
    σ_ref = [Float64(FinancialToolbox.blsimpv(big(S0), big(K[i]), big(r), big(M), big(P[i]), big(d))) for i = 1:n] # the exact σ of the rounded prices
    for (name, mod) in VARIANTS
        fp, fi = mod.blsprice, mod.blsimpv
        price_err = maximum(abs.(fp.(S0, K, r, M, σ, d) .- P) ./ P)
        σ_err = maximum(abs.(fi.(S0, K, r, M, P, d) .- σ_ref) ./ σ_ref)
        @printf("  %-8s %-28s blsprice one call %6.2f ns, broadcast %6.2f ns %-7s | blsimpv one call %7.2f ns, broadcast %7.2f ns %-7s | rel. diff. price %.1e, rel. error σ %.1e\n", T, name, t(@benchmark loop6(price1, $fp, $S0, $K, $r, $M, $σ, $d)) / n, t(@benchmark bc6($fp, $out, $S0, $K, $r, $M, $σ, $d)) / n, lanes(bc6, (typeof(fp), Vector{T}, T, Vector{T}, T, T, Vector{T}, T)), t(@benchmark loop6(impv1, $fi, $S0, $K, $r, $M, $P, $d)) / n, t(@benchmark bc6($fi, $out, $S0, $K, $r, $M, $P, $d)) / n, lanes(bc6, (typeof(fi), Vector{T}, T, Vector{T}, T, T, Vector{T}, T)), price_err, σ_err)
    end
end
