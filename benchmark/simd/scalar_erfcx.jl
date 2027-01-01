# The scalar implied volatility with the erfcx of BranchFreeMath (D-015) and with that of SpecialFunctions: time of one blsimpv, and of one erfcx.
# julia -t1 --project=benchmark/simd benchmark/simd/scalar_erfcx.jl
using FinancialToolbox, SpecialFunctions, BenchmarkTools, Printf, Random
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 2.0
function sum_volatilities(K, r, T, price, d)
    s = zero(eltype(K))
    for i in eachindex(K)
        s += blsimpv(oftype(s, 100), K[i], r, T[i], price[i], d)
    end
    return s
end
sum_erfcx(f::F, x) where {F} = sum(f, x; init = zero(eltype(x)))
function measure(label)
    for P in (Float32, Float64)
        rng = Xoshiro(1); n = 2000
        K, T, σ = P.(60 .+ 80 .* rand(rng, n)), P.(0.1 .+ 2 .* rand(rng, n)), P.(0.1 .+ 0.5 .* rand(rng, n))
        r, d = P(0.02), P(0.01); price = blsprice.(P(100), K, r, T, σ, d)
        x = P.(3 .* rand(rng, n)); f = FinancialToolbox.erfcx
        kept = price .> 1000 * eps(P) * 100
        a = Base.invokelatest(() -> minimum(@benchmark sum_volatilities($(K[kept]), $r, $(T[kept]), $(price[kept]), $d)).time / count(kept))
        b = Base.invokelatest(() -> minimum(@benchmark sum_erfcx($f, $x)).time / n)
        @printf("%-8s %-18s blsimpv %7.1f ns   erfcx %6.1f ns\n", P, label, a, b); flush(stdout)
    end
end
println(Sys.ARCH, " ", Sys.CPU_NAME, ", Julia ", VERSION)
measure("branch-free")
@eval FinancialToolbox @inline erfcx(x::Union{Float32, Float64}) = SpecialFunctions.erfcx(x)
Base.invokelatest(measure, "SpecialFunctions")
