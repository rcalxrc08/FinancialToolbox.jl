# [Differentiate a price or a volatility](@id ad)

Every function of the package can be differentiated in every number that it takes, barriers included. The derivatives are exact: those of the formulas, and not of a simulation or of the steps of a solver.

## Which package

- **A few inputs of one option**: ForwardDiff
- **The prices or the volatilities of many options, all at once**: Zygote, Mooncake or Enzyme in reverse mode. Their time does not grow with the number of inputs
- **Second derivatives**: ForwardDiff twice, or HyperDualNumbers
- **A Taylor series of any order**: TaylorSeries or TaylorDiff
- **Arrays on a GPU**: [Zygote or Mooncake](gpu.md#Derivatives)

ForwardDiff is the one to start with. DualNumbers and ReverseDiff work too, and Symbolics gives formulas. You do not need any setting: load the package next to FinancialToolbox.

![Time of a price and of an implied volatility, and of their gradients in six inputs with four packages](assets/figures/gradient-light.svg)![Time of a price and of an implied volatility, and of their gradients in six inputs with four packages](assets/figures/gradient-dark.svg)

```@example ad
Main.DocumentationFigures.timed_note()  # hide
```

The gradient of an implied volatility costs little more than the volatility itself, because the solver runs once and is not differentiated.

## ForwardDiff

```@example ad
using FinancialToolbox, ForwardDiff
S, K, r, T, d = 100.0, 100.0, 0.02, 1.2, 0.01
price = blsprice(S, K, r, T, 0.2, d)
ForwardDiff.gradient(x -> blsimpv(x...), [S, K, r, T, price, d])
```

A second derivative is the derivative of a derivative. This one is the gamma:

```@example ad
delta(s) = ForwardDiff.derivative(x -> blsprice(x, K, r, T, 0.2, d), s)
ForwardDiff.derivative(delta, S), blsgamma(S, K, r, T, 0.2, d)
```

## Zygote

Here it gives the derivative of the mean volatility of a smile in each of its prices:

```@example ad
using Zygote
strikes = [90.0, 100.0, 110.0]
prices = blsprice.(S, strikes, r, T, 0.2, d)
mean_volatility(p) = sum(blsimpv.(S, strikes, r, T, p, d)) / length(p)
Zygote.gradient(mean_volatility, prices)[1]
```

## Mooncake

```@example ad
using Mooncake
cache = Mooncake.prepare_gradient_cache(mean_volatility, prices)   # slow, once
volatility, (_, gradient) = Mooncake.value_and_gradient!!(cache, mean_volatility, prices)
gradient
```

The next call with the same `cache` writes over `gradient`. Use `copy(gradient)` to keep it.

## Enzyme

Give the arrays that do not change as arguments too, marked `Const`. Enzyme stops with an error if the function reads them from outside:

```@example ad
using Enzyme
function mean_volatility(p, strikes)
    return sum(blsimpv.(100.0, strikes, 0.02, 1.2, p, 0.01)) / length(p)
end
Enzyme.gradient(Enzyme.Reverse, mean_volatility, prices, Const(strikes))[1]
```

## TaylorSeries

The implied volatility as a polynomial in a move ``t`` of the price:

```@example ad
using TaylorSeries
blsimpv(S, K, r, T, price + Taylor1(3), d)
```

## Where the derivatives get large

The derivative of an implied volatility in the price is one divided by the vega. Far from the money the vega is close to zero, so the derivatives are right but very large: a small error of the quote is a large error of the volatility. Leave such quotes out of a calibration, or give them a small weight.

The functions on [dates](dates.md) have no derivative.

[Implied volatility: the inverse](implied_volatility_theory.md#First-derivatives) proves the formulas of the derivatives, for every order.
