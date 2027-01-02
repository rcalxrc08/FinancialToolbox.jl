# Benchmark suite of FinancialToolbox: SUITE[group][function, input], which AirspeedVelocity.jl compares with master on every pull request, on x64 and
# arm64 (Benchmark.yml). A row for each path of the package: how a row is chosen is in benchmark/CONTEXT.md.
#   one by one           scalar calls, 1000 of them: one call is some nanoseconds, and the clock decided its time
#   one call             a derivative in every input, for each back-end
#   broadcast            the vectorized broadcasts, and their gradients
#   branch-free maths    the loops of FinancialFFT and FinancialMonteCarlo on BranchFreeMath
#   innermost_value      the score weights of VibratoMonteCarlo
using BenchmarkTools, FinancialToolbox, DualNumbers, Enzyme, ForwardDiff, Mooncake, ReverseDiff, Zygote
using FinancialToolbox.PrimalValues: innermost_value
const B = FinancialToolbox.BranchFreeMath
# half a second per benchmark, set before the suite is built: each benchmark copies the parameters when it is created
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 0.5

const SUITE = BenchmarkGroup()
const S0, K, r, T, σ, d = 100.0, 100.0, 0.01, 1.0, 0.2, 0.01
const strikes = collect(range(70.0, 140.0; length = 1000))
const prices = blsprice.(S0, strikes, r, T, σ, d)
# puts and calls deep in the money, where Let's Be Rational takes its other branches, and the prices are near their lower bound
const in_the_money = strikes .< S0
const prices_in_the_money = blsprice.(S0, strikes, r, T, σ, d, in_the_money)

# the calls one by one: F is a type parameter, or Julia compiles the loop for any function
sum_of_calls(f::F, S0, strikes, r, T, last, rest...) where {F} = sum(i -> f(S0, strikes[i], r, T, last, rest...), eachindex(strikes))
sum_of_volatilities(S0, strikes, r, T, prices, d) = sum(i -> blsimpv(S0, strikes[i], r, T, prices[i], d), eachindex(strikes))
for F in (Float64, Float32)
    for (name, f, rest) in (("blsprice", blsprice, ()), ("blsvega", blsvega, ()), ("blsdownout", blsdownout, (60.0,)))
        SUITE["one by one"]["$name, $F"] = @benchmarkable sum_of_calls($f, $(F(S0)), $(F.(strikes)), $(F(r)), $(F(T)), $(F(σ)), $(F(d)), $(F.(rest))...)
    end
    SUITE["one by one"]["blsimpv, $F"] = @benchmarkable sum_of_volatilities($(F(S0)), $(F.(strikes)), $(F(r)), $(F(T)), $(F.(prices)), $(F(d)))
end
SUITE["one by one"]["blsprice, DualNumbers"] = @benchmarkable sum_of_calls($blsprice, $(Dual(S0, 1.0)), $strikes, $r, $T, $σ, $d)
SUITE["one by one"]["blsimpv, DualNumbers"] = @benchmarkable sum_of_volatilities($(Dual(S0, 1.0)), $strikes, $r, $T, $prices, $d)

for (name, f, x) in (("blsprice", blsprice, [S0, K, r, T, σ, d]), ("blsimpv", blsimpv, [S0, K, r, T, blsprice(S0, K, r, T, σ, d), d]), ("blsdownout", blsdownout, [S0, K, r, T, σ, d, 90.0]))
    of_vector(x) = f(x...)
    of_inputs(x) = name == "blsdownout" ? f(x[1], x[2], x[3], x[4], x[5], x[6], x[7]) : f(x[1], x[2], x[3], x[4], x[5], x[6])
    SUITE["one call"]["$name, ForwardDiff"] = @benchmarkable ForwardDiff.gradient($of_inputs, $x)
    SUITE["one call"]["$name, Zygote"] = @benchmarkable Zygote.gradient($f, $(Tuple(x))...)
    SUITE["one call"]["$name, Mooncake"] = @benchmarkable Mooncake.value_and_gradient!!($(Mooncake.prepare_gradient_cache(f, x...)), $f, $(Tuple(x))...)
    SUITE["one call"]["$name, Enzyme"] = @benchmarkable Enzyme.gradient(Enzyme.Reverse, $(Enzyme.Const(of_inputs)), $x)
    SUITE["one call"]["$name, ReverseDiff"] = @benchmarkable ReverseDiff.gradient!($(similar(x)), $(ReverseDiff.compile(ReverseDiff.GradientTape(of_vector, x))), $x)
end

# The broadcasts of a calibration: the prices of 1000 options, their implied volatilities, and the gradients of the sums
for F in (Float64, Float32)
    market = (F(S0), F.(strikes), F(r), F(T))
    SUITE["broadcast"]["blsprice, $F"] = @benchmarkable blsprice.($(market)..., $(F(σ)), $(F(d)))
    SUITE["broadcast"]["blsimpv, $F"] = @benchmarkable blsimpv.($(market)..., $(F.(prices)), $(F(d)))
    SUITE["broadcast"]["blsimpv in the money, $F"] = @benchmarkable blsimpv.($(market)..., $(F.(prices_in_the_money)), $(F(d)), $(F(0.01)), $in_the_money)
end
sum_of_prices(σ) = sum(blsprice.(S0, strikes, r, T, σ, d))
sum_of_implied(prices) = sum(blsimpv.(S0, strikes, r, T, prices, d))
for (name, f, x) in (("blsprice", sum_of_prices, fill(σ, 1000)), ("blsimpv", sum_of_implied, prices))
    SUITE["broadcast"]["$name, Zygote"] = @benchmarkable Zygote.gradient($f, $x)
    SUITE["broadcast"]["$name, Mooncake"] = @benchmarkable Mooncake.value_and_gradient!!($(Mooncake.prepare_gradient_cache(f, x)), $f, $x)
    SUITE["broadcast"]["$name, Enzyme"] = @benchmarkable Enzyme.gradient(Enzyme.Reverse, $(Enzyme.Const(f)), $x)
    # the prices of a model with five parameters, as dual numbers
    SUITE["broadcast"]["$name, ForwardDiff numbers"] = @benchmarkable $f($([ForwardDiff.Dual{Nothing}(v, ntuple(j -> 0.1j, 5)...) for v in x]))
end

# BranchFreeMath, whose loops the exponents of the models and the paths of a simulation are made of
apply!(f::F, out, x) where {F} = (out .= f.(x); nothing)
for F in (Float64, Float32)
    x = F.(range(-3.0, 3.0; length = 1000))
    z = complex.(x, reverse(x) ./ 2)
    for (name, f, v) in (("exp", B.exp, x), ("log", B.log, abs.(x)), ("sincos", B.sincos, x), ("erfc", B.erfc, x), ("complex exp", B.exp, z), ("complex log", B.log, z), ("complex sqrt", B.sqrt, z))
        SUITE["branch-free maths"]["$name, $F"] = @benchmarkable apply!($f, $(f.(v)), $v)
    end
end

# The score weights of VibratoMonteCarlo, exp(x - innermost_value(x)) (value 1, derivative 1), summed over 1000 floats (D-016). A plain float must cost
# nothing, and the gradients take the zero derivative of innermost_value once per element.
score_weights(x) = sum(y -> exp(y - innermost_value(y)) * y, x)
let x = collect(range(-1.0, 1.0; length = 1000))
    SUITE["innermost_value"]["Float64"] = @benchmarkable score_weights($x)
    SUITE["innermost_value"]["Zygote"] = @benchmarkable Zygote.gradient($score_weights, $x)
    SUITE["innermost_value"]["Mooncake"] = @benchmarkable Mooncake.value_and_gradient!!($(Mooncake.prepare_gradient_cache(score_weights, x)), $score_weights, $x)
end
