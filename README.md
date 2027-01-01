# FinancialToolbox.jl <img src="etc/logo.png" width="40">

[![status](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://rcalxrc08.github.io/FinancialToolbox.jl/)
[![CI](https://github.com/rcalxrc08/FinancialToolbox.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/rcalxrc08/FinancialToolbox.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/rcalxrc08/FinancialToolbox.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/rcalxrc08/FinancialToolbox.jl?branch=master)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

FinancialToolbox.jl has the Black–Scholes formulas: prices, Greeks, barrier options and implied volatilities. The functions have the names and the arguments of the MATLAB Financial Toolbox. They work on one option or on a million, and you can differentiate all of them.

```julia
using FinancialToolbox

S, K, r, T, σ, d = 100.0, 110.0, 0.02, 1.0, 0.2, 0.01   # spot, strike, rate, years, volatility, dividend yield

price = blsprice(S, K, r, T, σ, d)        # a call; add `false` for a put
blsimpv(S, K, r, T, price, d)             # back to the volatility, 0.2
blsdelta(S, K, r, T, σ, d)
blsdownout(S, K, r, T, σ, d, 90.0)        # a call that is lost if the spot falls to 90

blsprice.(S, 80.0:120.0, r, T, σ, d)      # 41 strikes
```

## Install

You need Julia 1.10 or later:

```julia-repl
pkg> add FinancialToolbox
```

## The functions

- **Prices:** `blsprice` and `blsbin` (an option that pays 1), and `blkprice` for an option on a forward
- **Greeks:** `blsdelta`, `blsgamma`, `blsvega`, `blstheta`, `blsrho`, `blspsi`, `blslambda`, `blsvanna`
- **Implied volatilities:** `blsimpv` and `blkimpv`, with the method *Let's Be Rational* of Peter Jäckel, accurate for any strike and maturity
- **Barrier options:** `blsdownout`, `blsdownin`, `blsupout`, `blsupin`, checked at every moment
- **Dates:** `yearfrac`, `daysact`, `fromExcelNumberToDate`

## Derivatives, precision, GPUs

- Load ForwardDiff, Enzyme, Mooncake, Zygote or another package for differentiation, and use it on any of these functions. The derivatives of an implied volatility are exact, and do not go through the solver. [Differentiate a price or a volatility](https://rcalxrc08.github.io/FinancialToolbox.jl/ad/)
- `Float32`, `BigFloat` and complex inputs give results of their type
- With arrays of a GPU the same calls run there. [Use a GPU or Reactant](https://rcalxrc08.github.io/FinancialToolbox.jl/gpu/)

The [documentation](https://rcalxrc08.github.io/FinancialToolbox.jl/) has a guide for each task, and the [proofs](https://rcalxrc08.github.io/FinancialToolbox.jl/black_scholes/) of the formulas.

## Packages that build on it

[FinancialMonteCarlo.jl](https://github.com/rcalxrc08/FinancialMonteCarlo.jl) simulates other models and contracts, [FinancialFFT.jl](https://github.com/rcalxrc08/FinancialFFT.jl) has Fourier methods, and [FinancialCalibrator.jl](https://github.com/rcalxrc08/FinancialCalibrator.jl) fits models to implied volatilities.
