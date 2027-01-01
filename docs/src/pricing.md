# Compute prices and Greeks

Every function takes the spot, the strike, the rate, the time to maturity in years, the volatility and the dividend yield, in this order. Rates and volatilities are numbers for one year: 2% is `0.02`.

## European options

[`blsprice`](@ref) gives the price of a call. Add `false` for a put:

```@example pricing
using FinancialToolbox
S = 100.0; K = 100.0; r = 0.02; T = 1.2; σ = 0.2; d = 0.01
blsprice(S, K, r, T, σ, d), blsprice(S, K, r, T, σ, d, false)
```

The dividend yield can be left out, and is then zero. For many options, put a dot after the name. Each argument can be a number or an array:

```@example pricing
blsprice.(S, [90.0, 100.0, 110.0], r, T, σ, d, [false, true, true])
```

## Binary options

[`blsbin`](@ref) is the price of an option that pays 1 if it ends in the money:

```@example pricing
blsbin(S, K, r, T, σ, d), blsbin(S, K, r, T, σ, d, false)
```

## Options on a forward

In the Black model the underlying is a forward or a future, and there is no dividend. [`blkprice`](@ref) takes the forward in the place of the spot:

```@example pricing
F = S * exp((r - d) * T)
blkprice(F, K, r, T, σ)
```

This is the forward of the option above, so the price is the same.

## Greeks

They take the arguments of `blsprice`:

| The sensitivity | Function |
|:--|:--|
| to the spot, ``\Delta = \partial_S V`` | [`blsdelta`](@ref) |
| of the delta to the spot, ``\Gamma = \partial^2_S V`` | [`blsgamma`](@ref) |
| to the volatility, ``\mathcal{V} = \partial_\sigma V`` | [`blsvega`](@ref) |
| to the passing of time, ``\Theta = -\partial_T V`` | [`blstheta`](@ref) |
| to the rate, ``\rho = \partial_r V`` | [`blsrho`](@ref) |
| to the dividend yield, ``\psi = \partial_d V`` | [`blspsi`](@ref) |
| of the delta to the volatility, ``\partial_S \partial_\sigma V`` | [`blsvanna`](@ref) |
| to the spot, both in percent, ``\Delta\, S / V`` | [`blslambda`](@ref) |

All of them are for a change of one: divide the vega and the rho by 100 for one percentage point, and the theta by 365 for one day.

```@example pricing
(vega_of_one_point = blsvega(S, K, r, T, σ, d) / 100,
    theta_of_one_day = blstheta(S, K, r, T, σ, d) / 365)
```

![Price, delta, gamma and vega of a call and a put, by spot](assets/figures/greeks-light.svg)![Price, delta, gamma and vega of a call and a put, by spot](assets/figures/greeks-dark.svg)

For any other derivative, [differentiate the price](ad.md). The binary and the barrier options have no functions for their Greeks, and are differentiated in the same way.

## The formulas

With ``N`` the normal distribution function, [`normcdf`](@ref), the prices of a call and of a put are

```math
C = S e^{-d T} N(d_1) - K e^{-r T} N(d_2), \qquad
P = K e^{-r T} N(-d_2) - S e^{-d T} N(-d_1),
```

```math
d_1 = \frac{\ln\left(\frac{S}{K}\right) + \left(r - d + \frac{\sigma^2}{2}\right) T}{\sigma\sqrt{T}}, \qquad
d_2 = d_1 - \sigma\sqrt{T} .
```

These are the Greeks of a call, with ``\varphi`` the normal density, [`normpdf`](@ref). Symbolics.jl derives them from the price when this site is built, and each is compared with the function of the package:

```@eval
Main.DocumentationFormulas.call_greeks()
```

A put has the same gamma, vega and vanna, and its delta is ``\Delta_P = \Delta_C - e^{-d T}``. [The Black–Scholes formula](black_scholes.md) has the proofs, and the relations between the Greeks.
