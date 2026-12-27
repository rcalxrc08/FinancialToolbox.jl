```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Theory</span> Where the formulas come from</p>
```

# The Black–Scholes formula

```@raw html
<p class="fc-page-lede">The price as an expectation, the identity that makes every Greek simple, the relations between the Greeks, and the normalized form that the implied volatility solver uses. Each relation is checked with the package when
this site is built.</p>
</div>
```

## The price

Under the risk-neutral measure the spot at the maturity is lognormal around the forward ``F = S e^{(r - d) T}``:

```math
S_T = F \exp\!\left(-\tfrac12 \sigma^2 T + \sigma \sqrt T\, Z\right), \qquad Z \sim \mathcal N(0, 1).
```

!!! theorem "Black and Scholes"
    With ``d_1 = \dfrac{\ln(F / K)}{\sigma \sqrt T} + \dfrac{\sigma \sqrt T}{2}`` and ``d_2 = d_1 - \sigma \sqrt T``, a European call costs

    ```math
    C = e^{-rT} \left(F\, N(d_1) - K\, N(d_2)\right),
    ```

    and a put ``P = e^{-rT} \left(K\, N(-d_2) - F\, N(-d_1)\right)``.

!!! details "Proof"
    The call pays where ``S_T > K``, that is ``Z > -d_2``. So

    ```math
    e^{rT} C = \mathbb E\!\left[S_T\, 1_{Z > -d_2}\right] - K\, \mathbb P(Z > -d_2).
    ```

    The second term is ``K N(d_2)``. In the first the density of ``Z`` and the exponential join in a square, ``-\tfrac12 z^2 + \sigma \sqrt T z - \tfrac12 \sigma^2 T = -\tfrac12 (z - \sigma \sqrt T)^2``:

    ```math
    \mathbb E\!\left[S_T\, 1_{Z > -d_2}\right] = F \int_{-d_2}^\infty \frac{e^{-(z - \sigma \sqrt T)^2 / 2}}{\sqrt{2\pi}}\, dz = F\, N(d_2 + \sigma \sqrt T) = F\, N(d_1).
    ```

    The put is the same integral over ``Z < -d_2``. The two probabilities have a meaning: ``N(d_2)`` is that of exercise, and ``N(d_1)`` that of exercise when the spot is the unit of account.

[`blsprice`](@ref) computes it, [`blkprice`](@ref) from the forward, and [`blsbin`](@ref) the binary option, ``e^{-rT} N(\pm d_2)``. ``N`` is evaluated by `erfc`, which keeps the relative accuracy in the tails.

## The identity behind the Greeks

!!! theorem "The densities at d₁ and d₂"
    With ``\varphi = N'`` the normal density, ``F\, \varphi(d_1) = K\, \varphi(d_2)``.

!!! details "Proof"
    ``\varphi(d_2) / \varphi(d_1) = e^{(d_1^2 - d_2^2) / 2}``, and ``\tfrac12 (d_1 - d_2)(d_1 + d_2) = \tfrac12\, \sigma \sqrt T \cdot \dfrac{2 \ln(F / K)}{\sigma \sqrt T} = \ln(F / K)``.

For any parameter ``\theta``, the terms with the derivatives of ``d_1`` and ``d_2`` are ``F \varphi(d_1)\, \partial_\theta d_1 - K \varphi(d_2)\, \partial_\theta d_2 = F \varphi(d_1)\, \partial_\theta (d_1 - d_2)``, with
``d_1 - d_2 = \sigma \sqrt T``. So they vanish for the spot, the strike, the rate and the dividend, which are differentiated as if ``d_1`` and ``d_2`` were constant, and leave one more term for the volatility and for the maturity:

```math
\Delta = e^{-dT} N(d_1), \qquad
\mathcal V = e^{-rT} F \varphi(d_1) \sqrt T = S e^{-dT} \varphi(d_1) \sqrt T .
```

[Pricing and Greeks](pricing.md#Greeks) has the complete list, derived by Symbolics.

## Relations between the Greeks

!!! theorem "Three relations"
    For a call or a put,

    ```math
    \Theta + (r - d)\, S\, \Delta + \tfrac12 \sigma^2 S^2\, \Gamma = r V, \qquad
    \mathcal V = \sigma\, T\, S^2\, \Gamma, \qquad
    V = S\, \Delta + K\, \partial_K V ,
    ```

    with ``\Theta = -\partial_T V`` as in [`blstheta`](@ref).

!!! details "Proof"
    *The equation of Black and Scholes.* ``e^{-rt} V(t, S_t)`` is a martingale, so the drift given by Itô's formula vanishes: ``\partial_t V + (r - d) S\, \partial_S V + \tfrac12 \sigma^2 S^2\, \partial_S^2 V - r V = 0``, with ``\partial_t = -\partial_T``.

    *Vega and gamma.* From the identity, ``\Gamma = e^{-dT} \varphi(d_1)\, \partial_S d_1 = \dfrac{e^{-dT} \varphi(d_1)}{S \sigma \sqrt T}``, and ``\mathcal V`` is that times ``\sigma T S^2``.

    *Homogeneity.* Multiplying ``S`` and ``K`` by ``\lambda`` multiplies the price by ``\lambda``; the derivative at ``\lambda = 1`` is Euler's relation.

```@example theory
using FinancialToolbox
S, K, r, T, σ, d = 100.0, 110.0, 0.02, 1.2, 0.2, 0.01
V, Δ, Γ = blsprice(S, K, r, T, σ, d), blsdelta(S, K, r, T, σ, d), blsgamma(S, K, r, T, σ, d)
(equation = blstheta(S, K, r, T, σ, d) + (r - d) * S * Δ + σ^2 * S^2 * Γ / 2 - r * V,
 vega = blsvega(S, K, r, T, σ, d) - σ * T * S^2 * Γ)
```

Two more relations need no model. The **put-call parity** ``C - P = e^{-rT} (F - K)`` holds because ``(S_T - K)^+ - (K - S_T)^+ = S_T - K``. The **symmetry** ``C(F, K) = P(K, F)`` holds because exchanging ``F`` and ``K`` exchanges ``d_1`` and ``-d_2``.

```@example theory
F = S * exp((r - d) * T)
blkprice(F, K, r, T, σ) - blkprice(K, F, r, T, σ, false)
```

## The normalized price

Six inputs are more than the formula has. Let ``x = \ln(F / K)`` and ``s = \sigma \sqrt T``. Then

```math
C = e^{-rT} \sqrt{F K}\; b(x, s), \qquad
b(x, s) = e^{x / 2}\, N\!\left(\frac{x}{s} + \frac s2\right) - e^{-x / 2}\, N\!\left(\frac{x}{s} - \frac s2\right),
```

a function of two numbers: the moneyness, and the standard deviation of the log-return. By the parity and the symmetry an option in the money reduces to one out of the money, so ``x \le 0`` is enough. The derivatives in ``s`` are elementary:

```math
b' = \frac{1}{\sqrt{2\pi}} \exp\!\left(-\frac{x^2}{2 s^2} - \frac{s^2}{8}\right), \qquad
\frac{b''}{b'} = \frac{x^2}{s^3} - \frac s4 , \qquad
\frac{b'''}{b'} = \left(\frac{b''}{b'}\right)^2 - \frac{3 x^2}{s^4} - \frac14 .
```

``b`` grows from ``0`` to ``e^{x / 2}``, convex up to ``s_c = \sqrt{2 |x|}``, where ``b'' = 0``, and concave after. [Implied volatility: the inverse](implied_volatility_theory.md) starts from here.
