# Benchmark suite of FinancialToolbox: SUITE[function][input], which AirspeedVelocity.jl compares with master on every pull
# request, on x64 and arm64 (Benchmark.yml).
using BenchmarkTools, FinancialToolbox, DualNumbers, Mooncake, ReverseDiff, Zygote
using FinancialToolbox.PrimalValues: innermost_value
# half a second per benchmark, set before the suite is built: each benchmark copies the parameters when it is created
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 0.5

const S0, K, r, T, σ, d = 100.0, 100.0, 0.01, 1.0, 0.2, 0.01

# Functions with their Float64 inputs
const BENCHMARKED_FUNCTIONS = (
    "blsprice" => (blsprice, (S0, K, r, T, σ, d)),
    "blsvega" => (blsvega, (S0, K, r, T, σ, d)),
    "blsimpv" => (blsimpv, (S0, K, r, T, blsprice(S0, K, r, T, σ, d), d)),
    # generic code over blsprice and blsbin, branch free: a branch on the flag made the Zygote gradient 20 times slower
    "blsdownout" => (blsdownout, (S0, K, r, T, σ, d, 90.0))
)

# Inputs: Float64, Float32 and Float16 values, the derivative with respect to S0 with DualNumbers, gradients with
# respect to all the inputs in reverse mode with Zygote, Mooncake and ReverseDiff (compiled tape)
function function_group(f, x)
    group = BenchmarkGroup()
    x32 = Float32.(x)
    x16 = Float16.(x)
    x_dual = (Dual(x[1], one(x[1])), Base.tail(x)...)
    mooncake_cache = Mooncake.prepare_gradient_cache(f, x...)
    x_vector = collect(x)
    reversediff_tape = ReverseDiff.compile(ReverseDiff.GradientTape(y -> f(y...), x_vector))
    reversediff_gradient = similar(x_vector)
    group["Float64"] = @benchmarkable $f($(x)...)
    group["Float32"] = @benchmarkable $f($(x32)...)
    group["Float16"] = @benchmarkable $f($(x16)...)
    group["DualNumbers ∂/∂S0"] = @benchmarkable $f($(x_dual)...)
    group["Zygote gradient"] = @benchmarkable Zygote.gradient($f, $(x)...)
    group["Mooncake gradient"] = @benchmarkable Mooncake.value_and_gradient!!($mooncake_cache, $f, $(x)...)
    group["ReverseDiff gradient"] = @benchmarkable ReverseDiff.gradient!($reversediff_gradient, $reversediff_tape, $x_vector)
    return group
end

# The scalar path of a vectorized broadcast: VECTORIZED_BROADCASTS off during the samples of the benchmarks named
# "<input>, scalar path", to compare with the row of "<input>" on the same runner. Where the vectorized path
# is slower than the scalar one (2 Float64 lanes on arm64, D-012), it should not be taken.
scalar_path!() = (FinancialToolbox.VECTORIZED_BROADCASTS[] = false; nothing)
vectorized_path!() = (FinancialToolbox.VECTORIZED_BROADCASTS[] = true; nothing)

# A smile of 1000 options, as in a calibration: the broadcast of blsimpv, and the gradients of the sum of the implied
# volatilities with respect to the prices (Zygote through the broadcast rule of the package); each on both paths
function smile_group()
    group = BenchmarkGroup()
    strikes = collect(range(70.0, 140.0, length = 1000))
    prices = blsprice.(S0, strikes, r, T, σ, d)
    strikes32, prices32 = Float32.(strikes), Float32.(prices)
    S032, r32, T32, d32 = Float32(S0), Float32(r), Float32(T), Float32(d)
    volatilities(p) = sum(blsimpv.(S0, strikes, r, T, p, d))
    mooncake_cache = Mooncake.prepare_gradient_cache(volatilities, prices)
    group["Float64"] = @benchmarkable blsimpv.($S0, $strikes, $r, $T, $prices, $d)
    group["Float32"] = @benchmarkable blsimpv.($S032, $strikes32, $r32, $T32, $prices32, $d32)
    group["Zygote gradient"] = @benchmarkable Zygote.gradient($volatilities, $prices)
    group["Mooncake gradient"] = @benchmarkable Mooncake.value_and_gradient!!($mooncake_cache, $volatilities, $prices)
    group["Float64, scalar path"] = @benchmarkable blsimpv.($S0, $strikes, $r, $T, $prices, $d) setup = scalar_path!() teardown = vectorized_path!()
    group["Float32, scalar path"] = @benchmarkable blsimpv.($S032, $strikes32, $r32, $T32, $prices32, $d32) setup = scalar_path!() teardown = vectorized_path!()
    group["Zygote gradient, scalar path"] = @benchmarkable Zygote.gradient($volatilities, $prices) setup = scalar_path!() teardown = vectorized_path!()
    group["Mooncake gradient, scalar path"] = @benchmarkable Mooncake.value_and_gradient!!($mooncake_cache, $volatilities, $prices) setup = scalar_path!() teardown = vectorized_path!()
    return group
end

# The broadcast of blsprice over 1000 strikes (stage 06, D-012), and the gradients of the sum of the prices with respect
# to the volatilities; each on both paths, as the smile above
function strip_group()
    group = BenchmarkGroup()
    strikes = collect(range(70.0, 140.0, length = 1000))
    volatilities = fill(σ, 1000)
    strikes32 = Float32.(strikes)
    S032, r32, T32, σ32, d32 = Float32(S0), Float32(r), Float32(T), Float32(σ), Float32(d)
    prices(v) = sum(blsprice.(S0, strikes, r, T, v, d))
    mooncake_cache = Mooncake.prepare_gradient_cache(prices, volatilities)
    group["Float64"] = @benchmarkable blsprice.($S0, $strikes, $r, $T, $σ, $d)
    group["Float32"] = @benchmarkable blsprice.($S032, $strikes32, $r32, $T32, $σ32, $d32)
    group["Zygote gradient"] = @benchmarkable Zygote.gradient($prices, $volatilities)
    group["Mooncake gradient"] = @benchmarkable Mooncake.value_and_gradient!!($mooncake_cache, $prices, $volatilities)
    group["Float64, scalar path"] = @benchmarkable blsprice.($S0, $strikes, $r, $T, $σ, $d) setup = scalar_path!() teardown = vectorized_path!()
    group["Float32, scalar path"] = @benchmarkable blsprice.($S032, $strikes32, $r32, $T32, $σ32, $d32) setup = scalar_path!() teardown = vectorized_path!()
    group["Zygote gradient, scalar path"] = @benchmarkable Zygote.gradient($prices, $volatilities) setup = scalar_path!() teardown = vectorized_path!()
    group["Mooncake gradient, scalar path"] = @benchmarkable Mooncake.value_and_gradient!!($mooncake_cache, $prices, $volatilities) setup = scalar_path!() teardown = vectorized_path!()
    return group
end

# The score weights of VibratoMonteCarlo, exp(x - innermost_value(x)) (value 1, derivative 1), summed over 1000 floats: the
# only benchmark of PrimalValues on floats (D-016). A plain float must cost nothing, and the gradients take the zero
# derivative of innermost_value once per element.
score_weights(x) = sum(y -> exp(y - innermost_value(y)) * y, x)
function primal_value_group()
    group = BenchmarkGroup()
    x = collect(range(-1.0, 1.0, length = 1000))
    mooncake_cache = Mooncake.prepare_gradient_cache(score_weights, x)
    group["Float64"] = @benchmarkable score_weights($x)
    group["Zygote gradient"] = @benchmarkable Zygote.gradient(score_weights, $x)
    group["Mooncake gradient"] = @benchmarkable Mooncake.value_and_gradient!!($mooncake_cache, score_weights, $x)
    return group
end

const SUITE = BenchmarkGroup()
for (name, (f, x)) in BENCHMARKED_FUNCTIONS
    SUITE[name] = function_group(f, x)
end
SUITE["blsimpv, smile of 1000 options"] = smile_group()
SUITE["blsprice, strip of 1000 strikes"] = strip_group()
SUITE["innermost_value, 1000 score weights"] = primal_value_group()
