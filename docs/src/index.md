```@raw html
<div class="fc-hero">
<div class="fc-hero-text">
<p class="fc-eyebrow"><img src="assets/logo.png" alt="" width="28" height="28"> FinancialToolbox.jl</p>
```

# Black–Scholes Pricing, Greeks and Implied Volatility

```@raw html
<p class="fc-lede">Closed-form prices and sensitivities in the syntax of the Matlab Financial Toolbox, and an implied volatility accurate to machine precision: generic in the number type, so automatic differentiation, BigFloat and GPUs work out of the box.</p>
<nav class="fc-cta">
<a class="fc-btn fc-btn-primary" href="#Quick-start">Get Started <span aria-hidden="true">→</span></a>
<a class="fc-btn" href="https://github.com/rcalxrc08/FinancialToolbox.jl"><svg viewBox="0 0 16 16" aria-hidden="true"><path d="M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59.4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53-.49-2.69-.94-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82.72 1.21 1.87.87 2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 0 0 .67-.21 2.2.82.64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82.44 1.1.16 1.92.08 2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95.29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 .21.15.46.55.38A8.013 8.013 0 0016 8c0-4.42-3.58-8-8-8z"/></svg> View on GitHub</a>
</nav>
<pre class="fc-hero-code"><code><span class="k">price</span> = blsprice(S0, K, r, T, σ, d)
<span class="k">σ_imp</span> = blsimpv(S0, K, r, T, price, d)  <span class="c"># inverse</span>
<span class="k">Γ</span>     = blsgamma.(spots, K, r, T, σ, d)  <span class="c"># broadcast</span></code></pre>
</div>
<figure class="fc-hero-figure">
<img src="assets/figures/hero-fractal-dark.svg" alt="Basins of Newton's method for the complex implied volatility">
<img src="assets/figures/hero-fractal-light.svg" alt="Basins of Newton's method for the complex implied volatility">
<figcaption>Where Newton's method on the implied volatility goes, from each starting point in the complex plane: a fractal. <code>blsimpv</code> uses <i>Let's Be Rational</i>, which converges from everywhere in at most two steps. Computed when this site was built.</figcaption>
</figure>
</div>
```


```@example home
Main.DocumentationFigures.hero_stats()  # hide
```

## Quick start

```@raw html
<p class="fc-section-lede">Every output is computed when this site is built.</p>
```

```@raw html
<div class="fc-step"><span class="fc-step-n">1</span><div><h3>Install the package</h3><p>From the General registry.</p></div></div>
```

```julia
using Pkg
Pkg.add("FinancialToolbox")
```

```@raw html
<div class="fc-step"><span class="fc-step-n">2</span><div><h3>Price a call</h3><p>Spot, strike, rate, maturity, volatility, dividend.</p></div></div>
```

```@example quickstart
using FinancialToolbox
S0 = 100.0; K = 100.0; r = 0.02; T = 1.2; σ = 0.2; d = 0.01
price = blsprice(S0, K, r, T, σ, d)
```

```@raw html
<div class="fc-step"><span class="fc-step-n">3</span><div><h3>Back to the volatility</h3><p>The implied volatility of that price.</p></div></div>
```

```@example quickstart
blsimpv(S0, K, r, T, price, d)
```

```@raw html
<div class="fc-step"><span class="fc-step-n">4</span><div><h3>Puts and Greeks</h3><p>The last argument selects a put; the Greeks take the same arguments.</p></div></div>
```

```@example quickstart
blsprice(S0, K, r, T, σ, d, false), blsdelta(S0, K, r, T, σ, d, false), blsvega(S0, K, r, T, σ, d)
```

```@raw html
<div class="fc-step"><span class="fc-step-n">5</span><div><h3>Any precision</h3><p>Single and arbitrary precision, with the same functions.</p></div></div>
```

```@example quickstart
blsimpv(Float32.((S0, K, r, T, price, d))...), blsimpv(big.((S0, K, r, T, price, d))...)
```

## The mathematics in short

With the forward ``F = S e^{(r - d) T}``, the price of a European call is the discounted expectation of ``(S_T - K)^+`` under a lognormal law,

```math
C = e^{-rT} \left(F\, N(d_1) - K\, N(d_2)\right), \qquad
d_1 = \frac{\ln(F / K)}{\sigma \sqrt T} + \frac{\sigma \sqrt T}{2}, \quad d_2 = d_1 - \sigma \sqrt T .
```

The identity ``F \varphi(d_1) = K \varphi(d_2)`` cancels the derivatives of ``d_1`` and ``d_2``, so each Greek is one line. The implied volatility is the inverse in ``\sigma``. It exists for every price between the intrinsic value and the discounted
forward, and its derivatives come from the equation that defines it, not from the solver:

```math
\frac{\partial \sigma}{\partial V} = \frac{1}{\mathcal V}, \qquad \frac{\partial \sigma}{\partial \theta} = -\frac{\partial_\theta C}{\mathcal V}, \qquad \mathcal V = S e^{-dT} \varphi(d_1) \sqrt T .
```

[The Black–Scholes formula](black_scholes.md) and [Implied volatility: the inverse](implied_volatility_theory.md) have the proofs, the solver and the derivatives of higher order.

## Results

```@raw html
<p class="fc-section-lede">Computed with the package when this site is built.</p>
<div class="fc-tabs">
<input type="radio" name="fc-results" id="fc-results-1" checked><label for="fc-results-1">Greeks</label>
<input type="radio" name="fc-results" id="fc-results-2"><label for="fc-results-2">Accuracy</label>
<input type="radio" name="fc-results" id="fc-results-3"><label for="fc-results-3">Why not Newton</label>
<input type="radio" name="fc-results" id="fc-results-4"><label for="fc-results-4">Derivatives</label>
<div class="fc-tab-panels">
<figure class="fc-tab-panel"><img src="assets/figures/greeks-dark.svg" alt="Price and Greeks as functions of the spot"><img src="assets/figures/greeks-light.svg" alt="Price and Greeks as functions of the spot"><figcaption><b>Price and Greeks.</b> A call and a put as functions of the spot, K = 100, T = 1, σ = 20%.</figcaption></figure>
<figure class="fc-tab-panel"><img src="assets/figures/accuracy-dark.svg" alt="Error of blsimpv in Float64 against BigFloat"><img src="assets/figures/accuracy-light.svg" alt="Error of blsimpv in Float64 against BigFloat"><figcaption><b>Accuracy.</b> The implied volatility of Float64 prices against BigFloat, in units of eps(Float64), across moneyness and volatility.</figcaption></figure>
<figure class="fc-tab-panel"><img src="assets/figures/fractal-dark.svg" alt="Basins of Newton's method for the implied volatility"><img src="assets/figures/fractal-light.svg" alt="Basins of Newton's method for the implied volatility"><figcaption><b>Why not Newton.</b> The basins of Newton's method on the implied volatility: fractal, where Let's Be Rational converges from everywhere.</figcaption></figure>
<figure class="fc-tab-panel"><img src="assets/figures/impv_derivatives-dark.svg" alt="Derivatives of the implied volatility"><img src="assets/figures/impv_derivatives-light.svg" alt="Derivatives of the implied volatility"><figcaption><b>Derivatives of the implied volatility.</b> From the rules of blsimpv, see <a href="ad/">Automatic differentiation</a>.</figcaption></figure>
</div>
</div>
```

## What it does

- **Pricing**: [`blsprice`](@ref), [`blkprice`](@ref) and [`blsbin`](@ref), European and binary options in the Black–Scholes and Black models; [`blsdownout`](@ref), [`blsdownin`](@ref), [`blsupout`](@ref) and [`blsupin`](@ref), barrier
  options. The syntax is that of Matlab, so existing code ports line by line.
- **Greeks** in closed form: delta, gamma, vega, rho, theta, psi, lambda, vanna.
- **Implied volatility**: [`blsimpv`](@ref) and [`blkimpv`](@ref) on Jäckel's *Let's Be Rational*, to machine precision at any moneyness, in at most two steps.
- **Any number type**: `Float32` in single precision, `BigFloat` in full precision, complex numbers by analytic continuation.
- **Any AD backend**: ForwardDiff, ReverseDiff, Zygote, Mooncake, Enzyme, TaylorSeries, TaylorDiff, DualNumbers, HyperDualNumbers, and Symbolics.
- **On the GPU**: every function broadcasts over `CuArray`s in one kernel, and compiles with Reactant (XLA).
- **Dates**: `yearfrac`, `daysact` and the date numbers of Excel.

## How it fits together

```@raw html
<p class="fc-section-lede">The pricing functions go one way, the implied volatility the other; both are differentiable, so the Greeks of either come from any AD backend.</p>
<div class="fc-arch">
<ol class="fc-flow" style="--fc-steps: 6">
<li><span class="fc-node-k">01</span><b>Inputs</b><span>spot, strike, rate, maturity, volatility, dividend</span></li>
<li class="fc-core"><span class="fc-node-k">02</span><b>Black–Scholes formula</b><span><code>blsprice</code>, <code>blkprice</code>, <code>blsbin</code>, barriers</span></li>
<li><span class="fc-node-k">03</span><b>Price and Greeks</b><span><code>blsdelta</code>, <code>blsvega</code>, …</span></li>
<li><span class="fc-node-k">04</span><b>Market price</b><span>a quote, a model price</span></li>
<li class="fc-core"><span class="fc-node-k">05</span><b>Implied volatility</b><span><code>blsimpv</code>, <code>blkimpv</code><br>Let's Be Rational</span></li>
<li class="fc-out"><span class="fc-node-k">06</span><b>Derivatives</b><span>AD; ∂σ/∂price = 1 / vega</span></li>
</ol>
<div class="fc-backflow"><span>∂σ/∂p</span> = <span>1 / vega(σ)</span> <em>← the rule of blsimpv: the implicit function theorem at the solution, not the iterations of the solver</em></div>
</div>
```

## The ecosystem

FinancialToolbox.jl is the base of the other packages of rcalxrc08:
[FinancialMonteCarlo.jl](https://github.com/rcalxrc08/FinancialMonteCarlo.jl) and
[FinancialFFT.jl](https://github.com/rcalxrc08/FinancialFFT.jl) check their prices against it,
[FinancialClosedForms.jl](https://github.com/rcalxrc08/FinancialClosedForms.jl) prices smiles with its formulas,
[FinancialCalibrator.jl](https://github.com/rcalxrc08/FinancialCalibrator.jl) calibrates on its implied volatilities,
and [VibratoMonteCarlo.jl](https://github.com/rcalxrc08/VibratoMonteCarlo.jl) on its Greeks. More projects at
[rcalxrc08.github.io](https://rcalxrc08.github.io/).

```@raw html
<div class="fc-next">
<a href="pricing/"><b>Pricing and Greeks</b><span>The formulas, the Black model and binaries.</span></a>
<a href="implied_volatility/"><b>Implied volatility</b><span>Let's Be Rational, accuracy, complex numbers.</span></a>
<a href="black_scholes/"><b>The theory</b><span>The formula, its inverse, and the derivatives of both.</span></a>
<a href="api/"><b>API reference</b><span>Every exported function.</span></a>
</div>
```
