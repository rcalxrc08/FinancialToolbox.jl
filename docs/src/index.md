```@raw html
<div class="fc-hero fc-hero-wide">
<div class="fc-hero-text">
```

# Black–Scholes prices and implied volatilities

```@raw html
<p class="fc-lede">FinancialToolbox.jl has the Black–Scholes formulas: prices, Greeks, barrier options and implied volatilities. The functions have the names and the arguments of the MATLAB Financial Toolbox. They work on one option or on a million, and you can differentiate all of them.</p>
<nav class="fc-cta" aria-label="Start here">
<a class="fc-btn fc-btn-primary" href="pricing/">Compute a price</a>
<a class="fc-btn" href="https://github.com/rcalxrc08/FinancialToolbox.jl">View the source on GitHub</a>
</nav>
</div>
<figure class="fc-pair-figure" style="margin: 2rem 0">
<img src="assets/figures/fractal-home-dark.svg" width="1400" height="561" style="border-radius: 12px" alt="A fractal: wide blue areas with small flowers in them, and at their border fans of green, amber and pink petals edged with lace.">
<img src="assets/figures/fractal-home-light.svg" width="1400" height="561" style="border-radius: 12px" alt="A fractal: wide blue areas with small flowers in them, and at their border fans of green, amber and pink petals edged with lace.">
<figcaption>Newton's method looks for an implied volatility, and each point of the complex plane is a place to start. From the blue ones it finds the volatility of the option, from the other colours a different solution, and from the empty areas nothing. <code>blsimpv</code> does not depend on a lucky start: for a real price it arrives in at most two steps. <a href="implied_volatility_theory/#In-the-complex-plane">More about this picture</a></figcaption>
</figure>
<div class="fc-pair">
<div class="fc-pair-code">
```

```@example home
using FinancialToolbox

# spot, rate, dividend yield
S, r, d = 100.0, 0.02, 0.01

# 61 strikes and 6 maturities, in years
K = 70.0:1.0:130.0
T = [1 / 12, 1 / 4, 1 / 2, 1, 2, 4]'

# call prices of a market that is calm or stormy
calm = blsprice.(S, K, r, T, 0.12, d)
stormy = blsprice.(S, K, r, T, 0.35, d)
prices = muladd.(0.7, calm, 0.3 .* stormy)

# the volatility that each price implies
volatilities = blsimpv.(S, K, r, T, prices, d)
size(volatilities)
```

```@raw html
</div>
<figure class="fc-pair-figure">
<img src="assets/figures/hero-dark.svg" width="960" height="720" alt="Six smiles of implied volatility against the strike, one for each maturity. The one at one month is the deepest, and they become flatter with the maturity.">
<img src="assets/figures/hero-light.svg" width="960" height="720" alt="Six smiles of implied volatility against the strike, one for each maturity. The one at one month is the deepest, and they become flatter with the maturity.">
<figcaption>Each line has the implied volatilities of one maturity. The volatility is 12% or 35%, and nobody knows which: so far strikes look more volatile than the ones near the spot, most of all when the maturity is short.</figcaption>
</figure>
</div>
</div>
```

The code on this page runs each time the site is built, and draws both pictures.

## Install

You need Julia 1.10 or later. Type `]` in the Julia prompt, then:

```julia-repl
pkg> add FinancialToolbox
```

## What it does

### Every price function takes the same arguments

The order is that of MATLAB: spot, strike, rate, time to maturity, volatility, dividend yield. A last argument `false` means a put:

```@example home
S, K, r, T, σ, d = 100.0, 110.0, 0.02, 1.0, 0.2, 0.01
[blsprice(S, K, r, T, σ, d), blsprice(S, K, r, T, σ, d, false)]   # call, put
```

The Greeks take the same arguments too:

```@example home
blsdelta(S, K, r, T, σ, d), blsvega(S, K, r, T, σ, d)
```

[Compute prices and Greeks](pricing.md) has the others, and the Black model for options on a forward.

### The implied volatility keeps all the digits

`blsimpv` takes the price in the place of the volatility. Its method is *Let's Be Rational* of Peter Jäckel, in the version of 2024. It is accurate also far from the spot, where the price is tiny. This is the relative error for calls with strikes up to ten times the spot:

```@example home
strikes = [100.0, 200.0, 500.0, 1000.0]
prices = blsprice.(S, strikes, r, T, 0.3, d)
errors = abs.(blsimpv.(S, strikes, r, T, prices, d) ./ 0.3 .- 1)
[prices errors]
```

[Compute implied volatilities](implied_volatility.md) says what limits the accuracy.

### You can differentiate everything

This is the gradient of an implied volatility in all its inputs: spot, strike, rate, maturity, price and dividend yield. It comes from a formula, not from the steps of the solver. In the price it is one divided by the vega:

```@example home
using ForwardDiff
price = blsprice(S, K, r, T, σ, d)
gradient = ForwardDiff.gradient(x -> blsimpv(x...), [S, K, r, T, price, d])
(in_the_price = gradient[5], from_the_vega = 1 / blsvega(S, K, r, T, σ, d))
```

Ten differentiation packages work. [Differentiate a price or a volatility](ad.md) helps you choose.

### The same call in another precision, or on a GPU

The type of the inputs decides the precision of the result:

```@example home
blsprice(100.0f0, 110.0f0, 0.02f0, 1.0f0, 0.2f0, 0.01f0), blsprice(big.((S, K, r, T, σ, d))...)
```

With strikes in a `CuArray`, a line like those above runs on the GPU: see [Use a GPU or Reactant](gpu.md).

## Is it for you?

It is, if you work with one of these:

- European and binary options in the Black–Scholes or the Black model
- quotes that you want as implied volatilities
- single barrier options that are checked at every moment
- years between dates, with the conventions of MATLAB

It is not the package for American options, for barriers checked on fixed dates, or for other models. [FinancialMonteCarlo.jl](https://rcalxrc08.github.io/FinancialMonteCarlo.jl/) simulates all of these, [FinancialFFT.jl](https://rcalxrc08.github.io/FinancialFFT.jl/) has Fourier methods, and [FinancialCalibrator.jl](https://rcalxrc08.github.io/FinancialCalibrator.jl/) fits a model to implied volatilities. They all use this package.

## Where to go next

- For a price, a delta or a vega: [Compute prices and Greeks](pricing.md)
- For quotes: [Compute implied volatilities](implied_volatility.md)
- For a million options: [Make it faster](performance.md)
- To know why it works: [The Black–Scholes formula](black_scholes.md)
