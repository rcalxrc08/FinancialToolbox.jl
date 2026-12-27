```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Guide</span> Every backend, every order</p>
```

# Automatic differentiation

Pricers and sensitivities are plain Julia code, differentiable by any AD engine capable of differentiating the `erfc`
function (rules for `erfc` are provided for TaylorSeries; TaylorDiff has its own). The implied volatility is never
differentiated through the numerical solver: its derivatives are defined analytically, as shown below.

```@raw html
</div>
```

| Support | Backends |
|:--|:--|
| ChainRulesCore `frule` and `rrule` | [Zygote.jl](https://github.com/FluxML/Zygote.jl), [ReverseDiff.jl](https://github.com/JuliaDiff/ReverseDiff.jl), [Mooncake.jl](https://github.com/chalk-lab/Mooncake.jl) (forward and reverse mode) |
| Native rules, in package extensions | [Enzyme.jl](https://github.com/EnzymeAD/Enzyme.jl) (forward, reverse and batched modes), [ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl), [DualNumbers.jl](https://github.com/JuliaDiff/DualNumbers.jl), [HyperDualNumbers.jl](https://github.com/JuliaDiff/HyperDualNumbers.jl), [Symbolics.jl](https://github.com/JuliaSymbolics/Symbolics.jl) |
| Taylor series of any order | [TaylorSeries.jl](https://github.com/JuliaDiff/TaylorSeries.jl) (`Taylor1`, `TaylorN` and nested), [TaylorDiff.jl](https://github.com/JuliaDiff/TaylorDiff.jl) |

If your AD package is not supported, please [open an issue](https://github.com/rcalxrc08/FinancialToolbox.jl/issues).

## Examples

The gradient of the implied volatility with respect to all the inputs, with ForwardDiff:

```@example ad
using FinancialToolbox, ForwardDiff
S = 100.0; K = 100.0; r = 0.02; T = 1.2; d = 0.01
price = blsprice(S, K, r, T, 0.2, d)
ForwardDiff.gradient(x -> blsimpv(x...), [S, K, r, T, price, d])
```

and in reverse mode, with Mooncake:

```@example ad
using Mooncake
cache = Mooncake.prepare_gradient_cache(blsimpv, S, K, r, T, price, d)
σ, (_, ∂S, ∂K, ∂r, ∂T, ∂price, ∂d) = Mooncake.value_and_gradient!!(cache, blsimpv, S, K, r, T, price, d)
```

The derivative with respect to the price is the inverse of the vega:

```@example ad
∂price ≈ 1 / blsvega(S, K, r, T, σ, d)
```

The Taylor expansion of the implied volatility as a function of the price, up to order 5, with TaylorSeries:

```@example ad
using TaylorSeries
blsimpv(S, K, r, T, price + Taylor1(5), d)
```

## Derivatives of the implied volatility

The rules of [`blsimpv`](@ref) and [`blkimpv`](@ref) do not differentiate the solver. With ``\nu`` the vega at the solution and ``f`` the price,

```math
\partial_V \sigma = \frac1\nu, \qquad \partial_\theta \sigma = -\frac{\partial_\theta f}{\nu},
```

in the price ``V`` and in any other input ``\theta``. [The inverse](implied_volatility_theory.md#First-derivatives) proves them, with the forward and reverse rules, the second derivative and the series of any order.
