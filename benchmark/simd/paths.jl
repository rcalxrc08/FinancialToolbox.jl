# Which path of the broadcasts is faster on this processor (D-012, D-014): the vectorized one against the scalar one, the values and the Zygote gradients of 100 and
# 1000 options, for three smiles: near the money, wide, and of a short maturity with strikes far in the wings, where Let's Be Rational takes other branches.
# julia -t1 --project=benchmark/simd benchmark/simd/paths.jl
using FinancialToolbox, BenchmarkTools, Printf, Zygote
const FT = FinancialToolbox
FT.VECTORIZED_FLOAT64_SOLVER[] = true
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 0.5
nanoseconds(f, n) = minimum(@benchmark $f()).time / n
function both_paths(f, n)
    times = map((true, false)) do vectorized
        FT.VECTORIZED_BROADCASTS[] = vectorized
        nanoseconds(f, n)
    end
    FT.VECTORIZED_BROADCASTS[] = true
    return times
end
println(Sys.ARCH, " ", Sys.CPU_NAME, ", Julia ", VERSION)
println("ns per option, vectorized and scalar; the ratio is vectorized / scalar: below 1 the vectorized path is the faster")
for T in (Float32, Float64), n in (100, 1000), (smile, width, maturity) in (("near", 0.1, 1.0), ("wide", 0.5, 1.0), ("wings", 0.3, 0.05))
    S0, r, τ, d = T(100), T(0.02), T(maturity), T(0.01)
    K = collect(T, range(100 * (1 - width), 100 * (1 + width), length = n))
    σ = T.(0.2 .+ 0.1 .* (K ./ 100 .- 1) .^ 2)
    call = collect(K .>= 100)
    price = blsprice.(S0, K, r, τ, σ, d, call)
    # the prices that still determine a volatility in this type
    kept = price .> 1000 * eps(T) * 100
    K, σ, call, price = K[kept], σ[kept], call[kept], price[kept]
    m = length(K)
    cases = ("blsprice" => () -> blsprice.(S0, K, r, τ, σ, d, call), "blsimpv" => () -> blsimpv.(S0, K, r, τ, price, d, call),
        "blsprice, gradient" => () -> Zygote.gradient(s -> sum(blsprice.(S0, K, r, τ, s, d, call)), σ), "blsimpv, gradient" => () -> Zygote.gradient(p -> sum(blsimpv.(S0, K, r, τ, p, d, call)), price))
    for (name, f) in cases
        vectorized, scalar = both_paths(f, m)
        @printf("%-8s %5d %-6s %-20s %7.1f %7.1f  ratio %.2f\n", T, m, smile, name, vectorized, scalar, vectorized / scalar)
        flush(stdout)
    end
end
