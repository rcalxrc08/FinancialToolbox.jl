# Price barrier options

A barrier option is a European option that is lost (out) or starts to exist (in) when the spot touches a level. The functions take the arguments of [`blsprice`](@ref), then the barrier:

- [`blsdownout`](@ref): lost if the spot falls to the barrier
- [`blsdownin`](@ref): starts if the spot falls to the barrier
- [`blsupout`](@ref): lost if the spot rises to the barrier
- [`blsupin`](@ref): starts if the spot rises to the barrier

```@example barriers
using FinancialToolbox
S = 100.0; K = 100.0; r = 0.02; T = 1.0; σ = 0.2; d = 0.01
blsdownout(S, K, r, T, σ, d, 90.0), blsdownin(S, K, r, T, σ, d, 90.0)
```

Add `false` at the end for a put:

```@example barriers
blsupout(S, K, r, T, σ, d, 110.0, false)
```

The barrier is checked at every moment, and nothing is paid when the option is lost. If your contract is checked on fixed dates, the formula is too low for an “out” option. [FinancialMonteCarlo.jl](https://rcalxrc08.github.io/FinancialMonteCarlo.jl/manual/payoffs/#Barrier-options) simulates that contract.

## What the price looks like

An “in” and an “out” option with the same terms make a European option, since exactly one of them pays. At the barrier the “out” option is worth zero:

![Prices and deltas of barrier options by spot: a call with a barrier below, and a put with a barrier above](assets/figures/barriers-light.svg)![Prices and deltas of barrier options by spot: a call with a barrier below, and a put with a barrier above](assets/figures/barriers-dark.svg)

Near the barrier the delta of an “out” option is far from that of the European option, because a small move of the spot can end it.

## Greeks

There are no functions for them. Any package for differentiation gives all of them at once. Here are the derivatives in the spot, the strike, the rate, the maturity, the volatility, the dividend yield and the barrier:

```@example barriers
using ForwardDiff
ForwardDiff.gradient(x -> blsdownout(x...), [S, K, r, T, σ, d, 90.0])
```

These are derivatives of the formula, so they are exact. The derivative of a simulated barrier option is not.

[Barrier options by reflection](black_scholes.md#Barrier-options-by-reflection) has the formula, its proof, and a comparison with a simulation.
