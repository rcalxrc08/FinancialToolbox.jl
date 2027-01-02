# Implied volatility: the inverse

The implied volatility is defined by an equation. This page says when it exists, how the solver finds it, what limits its accuracy, and why it has derivatives of every order that do not involve the solver.

## Existence

!!! theorem "One volatility for each price inside the bounds"
    Let ``F = S e^{(r - d) T}``. The price of a call increases strictly with the volatility, from its intrinsic value to the discounted forward, so ``V = C_{bs}(\sigma)`` has a solution ``\sigma > 0``, and only one, exactly when

    ```math
    e^{-rT} (F - K)^+ < V < e^{-rT} F .
    ```

    For a put the bounds are ``e^{-rT} (K - F)^+`` and ``e^{-rT} K``.

!!! details "Proof"
    The derivative is the vega, ``S e^{-dT} \varphi(d_1) \sqrt T > 0``. As ``\sigma \to 0``, ``d_1`` and ``d_2`` tend to ``+\infty`` for ``F > K`` and to ``-\infty`` for ``F < K``, so the price tends to ``e^{-rT} (F - K)^+``. As ``\sigma \to \infty``,
    ``d_1 \to \infty`` and ``d_2 \to -\infty``, so it tends to ``e^{-rT} F``. The put follows from the put-call parity.

[`blsimpv`](@ref) throws a `DomainError` for a price outside of the bounds, and returns zero for one at the lower bound, up to rounding.

## The solver

`blsimpv` implements *Let's Be Rational* of [Jäckel](references.md#Implied-volatility), in his version of 2024. In the [normalized form](black_scholes.md#The-normalized-price) the equation is ``b(x, s) = \beta``, with ``x \le 0`` and
``\beta = V e^{rT} / \sqrt{F K}`` after an option in the money is replaced by the one out of the money. The implied volatility is ``s / \sqrt T``.

**The equation solved** depends on ``\beta``. Near its ends ``b`` is flat, and Newton's method on ``b(s) - \beta`` stalls or diverges. The solver uses, for small, middle and large prices, with ``b_{max} = e^{x / 2}``,

```math
g(s) = \frac{1}{\ln b(s)} - \frac{1}{\ln \beta}, \qquad
g(s) = b(s) - \beta, \qquad
g(s) = \ln \frac{b_{max} - \beta}{b_{max} - b(s)} ,
```

each of them close to linear where it is used.

**The first guess** comes from the inverse of ``b``, interpolated by rational cubics on four intervals of ``\beta``. The one in the middle is split at ``b(s_c)``, the price at the inflection ``s_c = \sqrt{2 |x|}``.

**The iteration** is Householder's of the third order. With ``\nu = -g / g'``, ``h_2 = g'' / g'`` and ``h_3 = g''' / g'``,

```math
s \leftarrow s + \nu\, \frac{1 + \tfrac12 h_2 \nu}{1 + \nu \left(h_2 + \tfrac16 h_3 \nu\right)} .
```

The error after a step is of the order of the fourth power of the error before it. The derivatives of ``b`` cost a few products once ``b'`` is known. From a guess with three correct digits, one step gives about twelve and two give all of them.

**The accuracy** has a limit that no solver removes. A price known to a relative error ``\varepsilon`` gives a volatility known to

```math
\frac{|\delta \sigma|}{\sigma} \approx \frac{V}{\sigma\, \mathcal V}\, \varepsilon .
```

Out of the money, for ``\sigma \sqrt T`` below ``\sqrt{2 |x|}``, the factor is below one: the price changes faster than the volatility, and the solver returns all the digits. It is large deep in the money, where the price is nearly all intrinsic
value, and for very large volatilities, where the price flattens at its upper bound: there the digits are lost in the price itself.
[How accurate it is](implied_volatility.md#How-accurate-it-is) measures it.

## First derivatives

The implied volatility ``\sigma(S, K, r, T, V, d)`` is defined by

```math
f(S, K, r, T, \sigma, d) = V ,
```

with ``f`` the price of the call or of the put.

!!! theorem "Derivatives of the implied volatility"
    With ``\nu = \partial_\sigma f`` the vega at the solution, and ``\theta`` any input other than the price,

    ```math
    \partial_V \sigma = \frac1\nu, \qquad \partial_\theta \sigma = -\frac{\partial_\theta f}{\nu} .
    ```

!!! details "Proof"
    ``f`` is smooth and ``\nu > 0``, so the implicit function theorem ([Dini's theorem](references.md#Implicit-function-theorem)) applies: ``\sigma`` is smooth, and differentiating ``f(\dots, \sigma(\dots), \dots) = V`` in ``V`` gives
    ``\nu\, \partial_V \sigma = 1``, in ``\theta`` gives ``\partial_\theta f + \nu\, \partial_\theta \sigma = 0``.

The same holds in the Black model. The rules of [`blsimpv`](@ref) and [`blkimpv`](@ref) for every AD backend are these formulas: in forward mode a tangent, in reverse mode the adjoint ``\bar\sigma`` of the output, become

```math
\dot\sigma = \frac{\dot V - \sum_\theta \partial_\theta f\, \dot\theta}{\nu}, \qquad\qquad
\bar V = \frac{\bar\sigma}{\nu}, \quad \bar\theta = -\frac{\partial_\theta f}{\nu}\, \bar\sigma .
```

The partial derivatives are the closed-form Greeks at the solution. A gradient costs little more than the implied volatility itself ([times](ad.md#Which-package)), and does not depend on how the solver converged.

The figure shows the derivatives for a call whose price corresponds to ``\sigma = 20\%``, as functions of the strike, one panel per input. All of them are proportional to the inverse of the vega, so they grow where the vega is small: deep in the
money for the spot, the strike, the rate, the dividend and the maturity, deep out of the money for the price. The implied volatility does not change when spot, strike and price are multiplied by the same factor, hence
``S\, \partial_S \sigma + K\, \partial_K \sigma + V\, \partial_V \sigma = 0``.

![Derivatives of the implied volatility of a call](assets/figures/impv_derivatives-light.svg)![Derivatives of the implied volatility of a call](assets/figures/impv_derivatives-dark.svg)

## Second derivatives

Differentiating ``\nu(\sigma)\, \partial_V \sigma = 1`` once more, with ``\partial_\sigma \nu = \nu\, d_1 d_2 / \sigma``,

```math
\partial_V^2 \sigma = -\frac{\partial_\sigma \nu}{\nu^3} = -\frac{d_1 d_2}{\sigma\, \nu^2} .
```

It changes sign where ``d_1 d_2`` does, close to the money. A backend that differentiates twice finds it through the rules above, here ForwardDiff:

```@example impv_theory
using FinancialToolbox, ForwardDiff
S, K, r, T, σ, d = 100.0, 120.0, 0.02, 1.2, 0.2, 0.01
V = blsprice(S, K, r, T, σ, d)
second = ForwardDiff.derivative(v -> ForwardDiff.derivative(w -> blsimpv(S, K, r, T, w, d), v), V)
d1 = log(S * exp((r - d) * T) / K) / (σ * sqrt(T)) + σ * sqrt(T) / 2
d2 = d1 - σ * sqrt(T)
(second, -d1 * d2 / (σ * blsvega(S, K, r, T, σ, d)^2))
```

## Taylor series of any order

For a truncated Taylor series in the inputs (TaylorSeries.jl, TaylorDiff.jl), ``\sigma`` is the solution of ``f(\sigma) = V`` in the algebra of truncated series.

!!! theorem "Newton's method is exact on truncated series"
    Let ``\sigma_0`` be the implied volatility of the constant terms, and

    ```math
    \sigma_{m+1} = \sigma_m + \frac{V - f(\sigma_m)}{\partial_\sigma f(\sigma_m)}
    ```

    in the algebra of series. Then ``\sigma_m`` has all the coefficients of ``\sigma`` below the order ``2^m``: ``\lceil \log_2(n + 1) \rceil`` steps give a series of order ``n``.

!!! details "Proof"
    Let ``e_m = \sigma_m - \sigma``, a series without terms below the order ``k``. Taylor's formula at ``\sigma_m`` gives ``V = f(\sigma) = f(\sigma_m) - \nu(\sigma_m)\, e_m + O(e_m^2)``. The constant term of ``\nu(\sigma_m)`` is the vega at ``\sigma_0``,
    not zero, so the division is defined and

    ```math
    e_{m+1} = e_m + \frac{V - f(\sigma_m)}{\nu(\sigma_m)} = O(e_m^2),
    ```

    a series without terms below the order ``2k``. It starts from ``k = 1``.

## In the complex plane

A complex price, or any complex input, has an implied volatility too: the analytic continuation of the real one, which the complex step ([Squire and Trapp](references.md#Automatic-differentiation)) needs. [`blsimpv`](@ref) finds it with Newton's
method,

```math
\sigma_{m+1} = \sigma_m + \frac{V - f(\sigma_m)}{\partial_\sigma f(\sigma_m)},
```

started from the implied volatility of the real parts. The start matters: the equation has infinitely many complex roots, and it decides which one the method finds. The figure runs the same iteration from every point ``\sigma_0`` of a square of the
complex plane and colours it by the root it reaches: blue for the real implied volatility, darker the more iterations it takes; points that do not converge in 100 iterations are gray. The boundaries between the basins are fractal, as the zoom on
the right shows. The starting point of `blsimpv`, on the real axis next to the solution, lies deep inside the basin of the real root.

The picture of the [home page](index.md) is a smaller window, ``[2.2, 3.3] \times [2.065, 2.505]``, with the same colour for every third root.

![Newton basins of the complex implied volatility](assets/figures/fractal-light.svg)![Newton basins of the complex implied volatility](assets/figures/fractal-dark.svg)
