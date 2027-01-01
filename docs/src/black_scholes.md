# The Black–Scholes formula

The price of an option is an expectation, and the formula is its value. This page proves it, then the identity that makes every Greek short, the relations between the Greeks, the formulas of the barrier options, and the form of the price that the implied volatility uses.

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

## Barrier options by reflection

The [barrier options](barriers.md) have no new formula: their prices are combinations of [`blsprice`](@ref) and [`blsbin`](@ref).

!!! theorem "Reflection principle"
    Let ``\tilde V(S)`` be the price of the European option that pays the same only where ``S_T`` ends on the side of the barrier where the option is alive. The knock-out is worth

    ```math
    V_{out}(S) = \tilde V(S) - \left(\frac{H}{S}\right)^{p} \tilde V\!\left(\frac{H^2}{S}\right), \qquad
    p = \frac{2 (r - d)}{\sigma^2} - 1 .
    ```

!!! details "Proof"
    The knock-out solves the equation of Black and Scholes on its side of the barrier, vanishes at ``S = H``, and pays the option at ``T``. The right side does the same:

    *It vanishes at the barrier:* at ``S = H`` the two terms are equal.

    *It has the right payoff:* at ``T``, when ``S`` is on the side where the option is alive, ``H^2 / S`` is on the other one, where ``\tilde V = 0``.

    *It solves the equation.* In ``y = \ln(S / H)`` the equation is ``\partial_\tau V = \tfrac12 \sigma^2\, \partial_y^2 V + \mu\, \partial_y V - r V``, with ``\mu = r - d - \tfrac12 \sigma^2`` and ``\tau`` the time to maturity. Let ``u(y)`` solve it and
    ``w(y) = e^{-p y}\, u(-y)``. Then ``\partial_y w = e^{-p y} (-p\, u - u')`` and ``\partial_y^2 w = e^{-p y} (p^2 u + 2 p\, u' + u'')``, with ``u`` and its derivatives at ``-y``, and

    ```math
    \tfrac12 \sigma^2\, \partial_y^2 w + \mu\, \partial_y w = e^{-p y} \left[\tfrac12 \sigma^2 u'' + (\sigma^2 p - \mu)\, u' + \left(\tfrac12 \sigma^2 p^2 - \mu p\right) u\right].
    ```

    For ``p = 2 \mu / \sigma^2``, which is ``2 (r - d) / \sigma^2 - 1``, the last coefficient is zero and the one of ``u'`` is ``\mu``: ``w`` solves the same equation. In the spot, ``w`` is ``(H / S)^p\, \tilde V(H^2 / S)``.

    The solution of the problem is unique among the functions that grow at most as a power of ``S``.

The knock-in is the European option minus the knock-out. Let ``A(z)`` be the price of ``(S_T - K) 1_{S_T > z}``, a call struck at ``z`` plus a binary paying ``z - K``. Let ``B(z)`` be the price of ``(K - S_T) 1_{S_T < z}``, a put struck at ``z`` plus a binary paying ``K - z``. Then ``\tilde V`` is

- ``A(\max(K, H))`` for a down-and-out call
- ``A(\max(K, H)) - A(H)`` for a down-and-out put
- ``B(\min(K, H)) - B(H)`` for an up-and-out call
- ``B(\min(K, H))`` for an up-and-out put

The price is smooth at ``K = H``, where the kink of the maximum is multiplied by ``\max(K, H) - K = 0``. A down-and-out put with ``K \le H`` and an up-and-out call with ``K \ge H`` are worth exactly zero, because the payoff needs the barrier to be crossed.

A simulation gives the same price. Between two points of a path the process is a Brownian bridge, and the probability that it touches the barrier is known, so the barrier is checked at every moment here too. These are the simulated price, its standard error and the formula:

```@example theory
using Random
S, K, r, T, σ, d = 100.0, 100.0, 0.02, 1.0, 0.2, 0.01
function down_and_out_monte_carlo(S, K, r, T, σ, d, H)
    steps, paths, rng = 100, 100_000, Xoshiro(0)
    dt = T / steps
    drift, vol, h = (r - d - σ^2 / 2) * dt, σ * sqrt(dt), log(H)
    total, total_squares = 0.0, 0.0
    for _ = 1:paths
        x, alive = log(S), 1.0
        for _ = 1:steps
            y = muladd(vol, randn(rng), x + drift)
            # probability that the bridge from x to y stays above the barrier
            alive *= y > h ? 1 - exp(-2 * (x - h) * (y - h) / vol^2) : 0.0
            x = y
        end
        payoff = alive * max(exp(x) - K, 0.0)
        total += payoff
        total_squares += abs2(payoff)
    end
    mean = total / paths
    return exp(-r * T) .* (mean, sqrt((total_squares / paths - abs2(mean)) / paths))
end
price, standard_error = down_and_out_monte_carlo(S, K, r, T, σ, d, 90.0)
price, standard_error, blsdownout(S, K, r, T, σ, d, 90.0)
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
