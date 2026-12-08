# Float32 vs Float64: erfc, exp, log and blsprice, with the library functions and with the branch-free kernels of
# kernels.jl. Setup, once:
#   julia --project=benchmark/float32 -e 'using Pkg; Pkg.develop(path = "."); Pkg.instantiate()'
# then: julia -t1 --project=benchmark/float32 benchmark/float32/run.jl
using FinancialToolbox, SpecialFunctions, BenchmarkTools, Printf, Random, InteractiveUtils
include("kernels.jl")
setprecision(BigFloat, 200)
Random.seed!(1)
ulp(y, ref) = Float64(abs(big(y) - ref) / eps(Float32(ref)))
maxulp(f, ref, xs) = maximum(ulp(f(x), ref(big(x))) for x in xs)
t(b) = minimum(b).time
function lanes(f, types)
    io = IOBuffer()
    code_llvm(io, f, types; debuginfo = :none)
    m = match(r"<(\d+) x (float|double)>", String(take!(io)))
    return m === nothing ? "scalar" : "SIMD×$(m[1])"
end

println("Accuracy (Float32, max ulp against BigFloat)")
xe = vcat(collect(range(-6.0f0, 10.06f0, length = 400_001)), rand(Float32, 400_000) .* 16.06f0 .- 6.0f0)
xx = collect(range(-87.0f0, 88.0f0, length = 200_001))
xl = Float32.(exp.(range(-80, 80, length = 200_001)))
@printf("  erfc  SpecialFunctions %.2f   erfc_simd %.2f\n", maxulp(erfc, erfc, xe), maxulp(erfc_simd, erfc, xe))
@printf("  exp   Base %.2f   exp_simd %.2f\n", maxulp(exp, exp, xx), maxulp(exp_simd, exp, xx))
@printf("  log   Base %.2f   log_simd %.2f\n", maxulp(log, log, xl), maxulp(log_simd, log, xl))

println("\nElementary functions, per element of a 1000-element broadcast (one call: random inputs, not inlined)")
@noinline call(f, x) = f(x)
function loop(f, xs)
    s = zero(eltype(xs))
    for x in xs
        s += call(f, x)
    end
    return s
end
for T in (Float32, Float64)
    xs = randn(T, 1000) .* 2
    ps = exp.(randn(T, 1000))
    ys = similar(xs)
    fns = T == Float32 ? (("erfc", erfc, xs), ("erfc_simd", erfc_simd, xs), ("exp", exp, xs), ("exp_simd", exp_simd, xs), ("log", log, ps), ("log_simd", log_simd, ps)) : (("erfc", erfc, xs), ("exp", exp, xs), ("log", log, ps))
    for (n, f, v) in fns
        @printf("  %-8s %-10s one call %5.2f ns   broadcast %5.2f ns  %s\n", T, n, t(@benchmark loop($f, $v)) / 1000, t(@benchmark $ys .= $f.($v)) / 1000, lanes((y, x) -> (y .= f.(x)), (Vector{T}, Vector{T})))
    end
end

# The formula of blsprice (blprice_impl), without blcheck, with pluggable exp, log and erfc
@inline function price(ex, lg, ec, S0, K, r, T, σ, d)
    cv = ex(r * T)
    F = S0 * ex((r - d) * T)
    sst = σ * sqrt(T)
    d1 = lg(F / K) / sst + sst / 2
    @inline N(x) = ec(-x * FinancialToolbox.invsqrt2) / 2
    return muladd(F, N(d1), -K * N(d1 - sst)) / cv
end
@inline lib(S0, K, r, T, σ, d) = price(exp, log, erfc, S0, K, r, T, σ, d)
@inline simd(S0, K, r, T, σ, d) = price(exp_simd, log_simd, erfc_simd, S0, K, r, T, σ, d)
@inline simd_checked(S0, K, r, T, σ, d) = (FinancialToolbox.blcheck(S0, K, T, σ); simd(S0, K, r, T, σ, d))
# the same with a normcdf that is not inlined
@noinline normcdf_noinline(x) = erfc_simd(-x * FinancialToolbox.invsqrt2) / 2
@inline function simd_noinline(S0, K, r, T, σ, d)
    cv = exp_simd(r * T)
    F = S0 * exp_simd((r - d) * T)
    sst = σ * sqrt(T)
    d1 = log_simd(F / K) / sst + sst / 2
    return muladd(F, normcdf_noinline(d1), -K * normcdf_noinline(d1 - sst)) / cv
end

println("\nblsprice, call, S0 = 10, r = 0.02, T = 2, σ = 0.2, d = 0.01 (run-time arguments); per price")
@noinline one(f, S0, k, r, T, σ, d) = f(S0, k, r, T, σ, d)
function oneloop(f, Kr, a)
    s = zero(a[1])
    for k in Kr
        s += one(f, a[1], k, a[2], a[3], a[4], a[5])
    end
    return s
end
bc(f, P, K, S0, r, T, σ, d) = (P .= f.(S0, K, r, T, σ, d))
for Ty in (Float32, Float64)
    K = collect(range(Ty(5), Ty(15), length = 1000))
    Kr = Ty.(5 .+ 10 .* rand(1000))
    P = similar(K)
    a = Ty.((10, 0.02, 2, 0.2, 0.01))
    rows = Ty == Float32 ? ((blsprice, "blsprice (package)"), (lib, "no check, Base/SpecialFunctions"), (simd, "no check, kernels.jl"), (simd_checked, "blcheck, kernels.jl"), (simd_noinline, "kernels.jl, normcdf not inlined")) : ((blsprice, "blsprice (package)"), (lib, "no check, Base/SpecialFunctions"))
    for (f, n) in rows
        tb = t(@benchmark bc($f, $P, $K, $(a[1]), $(a[2]), $(a[3]), $(a[4]), $(a[5]))) / 1000
        ts = t(@benchmark oneloop($f, $Kr, $a)) / 1000
        @printf("  %-8s %-34s one call %5.2f ns   1000 strikes %5.2f ns  %s\n", Ty, n, ts, tb, lanes(bc, (typeof(f), Vector{Ty}, Vector{Ty}, Ty, Ty, Ty, Ty, Ty)))
    end
end
K = collect(range(5.0f0, 15.0f0, length = 1000))
ref = [blsprice(big(10.0), big(k), big(0.02), big(2.0), big(0.2), big(0.01)) for k in K]
for (f, n) in ((blsprice, "blsprice (package)"), (simd, "kernels.jl"))
    @printf("Float32 %-20s max relative error of the 1000 prices against BigFloat %.2e\n", n, Float64(maximum(abs(f(10.0f0, k, 0.02f0, 2.0f0, 0.2f0, 0.01f0) - r) / r for (k, r) in zip(K, ref))))
end
