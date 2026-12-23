```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Guide 06</span> Timed on the machine that builds this page</p>
```

# Performance

Time to compute the price and the implied volatility, and their gradients with respect to all the six inputs with
the AD backends the package is tested with (DualNumbers, HyperDualNumbers and TaylorDiff aside): forward mode with ForwardDiff, TaylorSeries (order one `TaylorN` in the
six inputs) and Enzyme (batched, the six tangents in one pass), reverse mode with Zygote, ReverseDiff (compiled tape), Mooncake and Enzyme. Caches, tapes and
configurations are prepared once, outside the timings, and every gradient is checked against ForwardDiff. The table is
generated when this documentation is built, on the machine that builds it.

```@raw html
<div class="fc-meta"><span>BenchmarkTools</span><span>gradients</span><span class="is-live">computed at build time</span></div>
</div>
```

```@eval
using FinancialToolbox, BenchmarkTools, Enzyme, ForwardDiff, Mooncake, ReverseDiff, TaylorSeries, Zygote, Printf, Markdown
S0 = 100.0; K = 100.0; r = 0.02; T = 1.2; σ = 0.2; d = 0.01
price = blsprice(S0, K, r, T, σ, d)
# TaylorN variables of order 1: the gradient is in the first order coefficients. A JetSpace of their own (TaylorSeries
# 0.23) leaves the global default space alone; set_variables before 0.23
taylorn_variables(names; order) = isdefined(TaylorSeries, :JetSpace) ? TaylorSeries.variables(TaylorSeries.JetSpace(; order = order, variables = names)) : TaylorSeries.set_variables(names; order = order)
dx = taylorn_variables("x1 x2 x3 x4 x5 x6", order = 1)
format_time(t) = t < 1e-6 ? @sprintf("%.0f ns", 1e9 * t) : t < 1e-3 ? @sprintf("%.2f μs", 1e6 * t) : @sprintf("%.2f ms", 1e3 * t)
format_ratio(x) = x < 10 ? @sprintf("%.1f×", x) : @sprintf("%.0f×", x)
# Each backend: a gradient with respect to the six inputs, prepared once (cache, tape, configuration) and timed
function gradients(f, args)
    x = collect(args)
    f_vector = x -> f(x...)
    forwarddiff_config = ForwardDiff.GradientConfig(f_vector, x, ForwardDiff.Chunk{6}())
    x_taylor = args .+ dx
    reversediff_tape = ReverseDiff.compile(ReverseDiff.GradientTape(f_vector, x))
    reversediff_out = similar(x)
    mooncake_cache = Mooncake.prepare_gradient_cache(f, args...)
    # batched forward mode: the six one-hot tangents in one pass
    enzyme_tangents = ntuple(i -> BatchDuplicated(args[i], ntuple(j -> Float64(i == j), 6)), 6)
    return [
        "ForwardDiff" => (() -> ForwardDiff.gradient(f_vector, x, forwarddiff_config), identity),
        "TaylorSeries" => (() -> f(x_taylor...), y -> [TaylorSeries.getcoeff(y, [i == j ? 1 : 0 for j = 1:6]) for i = 1:6]),
        "Enzyme forward" => (() -> Enzyme.autodiff(Enzyme.Forward, Const(f), enzyme_tangents...), y -> collect(values(y[1]))),
        "Zygote" => (() -> Zygote.gradient(f, args...), collect),
        "ReverseDiff" => (() -> ReverseDiff.gradient!(reversediff_out, reversediff_tape, x), identity),
        "Mooncake" => (() -> Mooncake.value_and_gradient!!(mooncake_cache, f, args...), y -> collect(y[2][2:end])),
        "Enzyme reverse" => (() -> Enzyme.autodiff(Enzyme.Reverse, Const(f), Active, Active.(args)...), y -> collect(y[1])),
    ]
end
function performance_row(f, args)
    t = @belapsed $f($(args)...)
    reference = ForwardDiff.gradient(x -> f(x...), collect(args))
    cells = String[format_time(t)]
    for (name, (run, to_vector)) in gradients(f, args)
        # every gradient agrees with ForwardDiff
        @assert isapprox(to_vector(run()), reference; rtol = 1e-8) name
        t_gradient = @belapsed $run()
        push!(cells, "$(format_time(t_gradient)) ($(format_ratio(t_gradient / t)))")
    end
    return cells
end
io = IOBuffer()
backends = first.(gradients(blsprice, (S0, K, r, T, σ, d)))
println(io, "| Function | Value | ", join(backends, " | "), " |")
println(io, "|:--|", repeat("--:|", length(backends) + 1))
for (name, f, args) in (("blsprice", blsprice, (S0, K, r, T, σ, d)), ("blsimpv", blsimpv, (S0, K, r, T, price, d)))
    println(io, "| `", name, "` | ", join(performance_row(f, args), " | "), " |")
end
println(io)
@printf(io, "Julia %s, %s, FinancialToolbox %s; minimum time over the BenchmarkTools samples, in brackets the ratio to the value.\n", VERSION, strip(Sys.cpu_info()[1].model), pkgversion(FinancialToolbox))
Markdown.parse(String(take!(io)))
```

The gradient of the implied volatility in reverse mode costs about as much as the implied volatility itself: the
solver is not differentiated, and the derivatives come from the closed form sensitivities at the solution (see
[Automatic differentiation](ad.md)).

## Vectorized broadcasts

A broadcast of [`blsprice`](@ref), [`blkprice`](@ref), [`blsimpv`](@ref) or [`blkimpv`](@ref) over vectors of `Float32`
or `Float64` on the CPU (numbers, and vectors of the same length; call flags as a `Vector{Bool}` or a `BitVector`) first
checks every element, then evaluates branch-free versions of the functions, which the compiler vectorizes: the elementary functions in pure Julia (`exp`, `log`, `erfc`, `erfcx`, `cbrt` of
`FinancialToolbox.BranchFreeMath`) and Let's Be Rational with one Householder step shared by every branch. Their results
differ from those of the scalar calls by a few ulps. A broadcast with an invalid element (or one at the border of the
domain, or NaN) falls back to the scalar functions and throws the same errors as before; so do the other number types,
the AD numbers but ForwardDiff's (its dual numbers of `Float32` or `Float64` vectorize too), GPU arrays and the
broadcasts over a matrix or a grid (`K` against `T'`), whose loops do not vectorize.
The gain depends on the width of the vectors of the processor: largest in `Float32`, small in `Float64` for the implied
volatility where LLVM uses 4 lanes. Time per option of a broadcast over 1000 strikes, with the scalar functions and as it is:

```@eval
using FinancialToolbox, BenchmarkTools, Printf, Markdown
# F and Vararg{Any, N}: Julia does not specialize on a function argument or on varargs that are only passed along
scalar_broadcast!(out, f::F, args::Vararg{Any, N}) where {F, N} = (out .= Broadcast.broadcasted(Broadcast.combine_styles(args...), f, args...))
vectorized!(out, f::F, args::Vararg{Any, N}) where {F, N} = (out .= f.(args...))
format_time(t) = @sprintf("%.1f ns", t)
io = IOBuffer()
println(io, "| Function | Type | Scalar functions | Vectorized | Speedup |")
println(io, "|:--|:--|--:|--:|--:|")
for f in (blsprice, blsimpv), Tp in (Float32, Float64)
    n = 1000
    K = Tp.(collect(range(70, 140, length = n)))
    σ = Tp.(collect(range(0.1, 0.5, length = n)))
    S0, r, T, d = Tp(100), Tp(0.02), Tp(1.2), Tp(0.01)
    args = f === blsprice ? (S0, K, r, T, σ, d) : (S0, K, r, T, blsprice.(S0, K, r, T, σ, d), d)
    out = similar(K)
    t_scalar = minimum(@benchmark scalar_broadcast!($out, $f, $(args)...)).time / n
    t_vectorized = minimum(@benchmark vectorized!($out, $f, $(args)...)).time / n
    @printf(io, "| `%s` | `%s` | %s | %s | %.1f× |\n", f, Tp, format_time(t_scalar), format_time(t_vectorized), t_scalar / t_vectorized)
end
println(io)
@printf(io, "Julia %s, %s, one thread; minimum time over the BenchmarkTools samples, the check of the elements included.\n", VERSION, strip(Sys.cpu_info()[1].model))
Markdown.parse(String(take!(io)))
```

Gradients of these broadcasts vectorize too with Zygote, Enzyme and Mooncake: their rules compute the values and the
partial derivatives in one vectorized pass, from 2.8 to 4.9 times faster than the scalar functions in `Float32` and from
1.2 to 2.7 times in `Float64` (1000 strikes, reverse and forward mode;
[`benchmark/simd/gradients.jl`](https://github.com/rcalxrc08/FinancialToolbox.jl/tree/master/benchmark/simd/gradients.jl)).
A broadcast that takes another broadcast as an argument, such as `blsprice.(S0, K, r, T, 2 .* σ, d)`, is differentiated
element by element; one fused into another broadcast, such as `blsimpv.(S0, K, r, T, P, d) .- σ_market`, is evaluated
first and keeps these rules.

On processors whose vectors hold two `Float64` values (128 bits, such as ARM), the vectorized `Float64` implied
volatility is slower than the scalar functions: 1.6× on a Neoverse N2, 1.1× on Apple Silicon, while the prices and the
`Float32` implied volatility are still faster there. So on arm64 `blsimpv` and `blkimpv` broadcasts computed in
`Float64` take the scalar functions; `FinancialToolbox.VECTORIZED_FLOAT64_SOLVER[] = true` gives them the vectorized
path. `FinancialToolbox.VECTORIZED_BROADCASTS[] = false` switches the vectorized path off for every broadcast; values
and gradients are then those of the scalar functions.

A broader suite, covering `blsprice`, `blsvega` and `blsimpv` in `Float64` and `Float32`, with DualNumbers and with
the gradients of Zygote and Mooncake, is in
[`benchmark`](https://github.com/rcalxrc08/FinancialToolbox.jl/tree/master/benchmark): every pull request compares it with
`master`, on x64 and arm64 ([AirspeedVelocity.jl](https://github.com/MilesCranmer/AirspeedVelocity.jl)).
