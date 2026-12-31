# The normals under dual numbers on Float32 in Float64 (now) and in Float32 (FinancialMonteCarlo.jl#175), in turns in one process: two dual types,
# which differ in their tag only, one for each version.
using FinancialMonteCarlo, ForwardDiff
using ForwardDiff: Dual
const FMC = FinancialMonteCarlo
struct Now end
struct New end
FMC.get_rng_type(::Dual{New, Float32}) = 0.0f0
seed(::Type{Tag}, x::Vector{F}) where {Tag, F} = [Dual{Tag}(x[i], ntuple(j -> F(i == j), length(x))) for i in eachindex(x)]
const mc, few = MonteCarloConfiguration(10_000, 50), MonteCarloConfiguration(2_000, 10)
option(x) = EuropeanOption(one(ForwardDiff.value(x[1])), oftype(ForwardDiff.value(x[1]), 100))
const CASES = ("Black-Scholes, 2 inputs" => (x -> pricer(BlackScholesProcess(x[1]), Underlying(x[2]), ZeroRate(zero(x[1])), mc, option(x)), [0.2, 100.0]), "Heston, 7 inputs" => (x -> pricer(HestonProcess(x[1], x[2], x[3], x[4], x[5], x[6]), Underlying(x[7]), ZeroRate(zero(x[7])), mc, option(x)), [0.2, 0.2, 0.1, 1.5, -0.7, 0.04, 100.0]), "Kou, 6 inputs" => (x -> pricer(KouProcess(x[1], x[2], x[3], x[4], x[5]), Underlying(x[6]), ZeroRate(zero(x[6])), mc, option(x)), [0.2, 3.0, 0.5, 25.0, 30.0, 100.0]), "Variance Gamma, 4 inputs, 2000 x 10" => (x -> pricer(VarianceGammaProcess(x[1], x[2], x[3]), Underlying(x[4]), ZeroRate(zero(x[4])), few, option(x)), [0.2, -0.1, 0.2, 100.0]))
for (name, (f, x)) in CASES
    inputs = (seed(Now, x), seed(Now, Float32.(x)), seed(New, Float32.(x)))
    best = fill(Inf, 3)
    for _ = 1:150, k = 1:3
        best[k] = min(best[k], 1e3 * @elapsed f(inputs[k]))
    end
    println(rpad(name, 38), "Float64 ", round(best[1]; digits = 2), "  Float32 now ", round(best[2]; digits = 2), "  Float32 new ", round(best[3]; digits = 2), " ms | ratio ", round(best[2] / best[1]; digits = 2), " -> ", round(best[3] / best[1]; digits = 2))
end
