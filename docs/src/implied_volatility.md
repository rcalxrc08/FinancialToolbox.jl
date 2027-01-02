# Compute implied volatilities

The implied volatility of an option is the volatility that gives its price in the Black–Scholes formula. [`blsimpv`](@ref) takes the arguments of [`blsprice`](@ref), with the price in the place of the volatility:

```@example impv
using FinancialToolbox
S = 100.0; K = 100.0; r = 0.02; T = 1.2; d = 0.01
blsimpv(S, K, r, T, 9.17, d)
```

Add `false` for a put:

```@example impv
blsimpv(S, K, r, T, 7.99, d, false)
```

For an option on a forward, use [`blkimpv`](@ref), which takes the forward and no dividend yield:

```@example impv
blkimpv(100.0, 102.0, r, T, 7.66)
```

## A whole smile

Put a dot after the name. Use the option out of the money at each strike: a put below the forward, a call above. Its price contains more digits of the volatility:

```@example impv
strikes = [80.0, 90.0, 110.0, 120.0]
is_call = strikes .> S * exp((r - d) * T)
quotes = [1.95, 4.20, 4.95, 2.45]
blsimpv.(S, strikes, r, T, quotes, d, is_call)
```

## Prices that have no volatility

The price of a call has an implied volatility when it is between two bounds, ``e^{-rT} (F - K)^+ < V < e^{-rT} F``, with ``F`` the forward ([proof](implied_volatility_theory.md#Existence)). Quotes outside of them exist, when they are old or wide:

`blsimpv` throws a `DomainError` for them. In a broadcast the error stops the whole call, so remove those quotes first. For calls:

```@example impv
call_strikes = [80.0, 90.0, 100.0]
call_quotes = [15.0, 13.1, 8.4]   # the first is too low
discounted_spot, discounted_strikes = S * exp(-d * T), call_strikes .* exp(-r * T)
has_volatility = max.(discounted_spot .- discounted_strikes, 0) .< call_quotes .< discounted_spot
blsimpv.(S, call_strikes[has_volatility], r, T, call_quotes[has_volatility], d)
```

A price that is at the lower bound but for rounding has a volatility of zero, without an error.

## How accurate it is

The result has all the digits that the price contains. The figure has the error for options out of the money, in units of the distance between two `Float64` numbers, for strikes up to 55 times away from the spot:

![Error of blsimpv, a few units of rounding for every strike and volatility](assets/figures/accuracy-light.svg)![Error of blsimpv, a few units of rounding for every strike and volatility](assets/figures/accuracy-dark.svg)

Two cases lose digits before the function is called, and no method can recover them: an option deep in the money, whose price is nearly all intrinsic value, and a very large volatility, where the price is close to its upper bound ([why](implied_volatility_theory.md#The-solver)).

With `BigFloat` the result has the digits of `BigFloat`:

```@example impv
price = blsprice(big(S), big(K), big(r), big(T), big"0.2", big(d))
Float64(blsimpv(big(S), big(K), big(r), big(T), price, big(d)) - big"0.2")
```

## Derivatives

The implied volatility can be [differentiated](ad.md) in every input. Complex inputs work too, and give the derivative by the complex step:

```@example impv
price, h = 9.17, 1e-20
σ = blsimpv(S, K, r, T, price, d)
imag(blsimpv(S, K, r, T, complex(price, h), d)) / h, 1 / blsvega(S, K, r, T, σ, d)
```

[Implied volatility: the inverse](implied_volatility_theory.md) explains the method, and shows what Newton's method does in the complex plane.
