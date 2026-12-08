# Formulas of the documentation, generated with Symbolics at build time: the closed forms of the Greeks of a call are
# derived from the Black and Scholes formula, not typed, and each one is checked numerically against the function of the
# package that computes it (blsdelta, blsgamma, ...) before it is shown. Each function returns Markdown with display
# math, for an @eval block of the pages. The same approach as the formulas of VibratoMonteCarlo.jl and FinancialFFT.jl
# (docs/formulas.jl there).
using Symbolics, Latexify, Markdown, FinancialToolbox

display_math(lines) = Markdown.parse(join(("```math\n$l\n```" for l in lines), "\n\n"))

# The standard normal distribution and density as symbolic functions, N' = φ and φ'(x) = -x φ(x), and as the functions
# of the package for the numerical checks.
@register_symbolic N(x)
@register_symbolic φ(x)
Symbolics.@register_derivative N(x) 1 φ(x)
Symbolics.@register_derivative φ(x) 1 -x * φ(x)
N(x::Real) = normcdf(x)
φ(x::Real) = normpdf(x)

@variables S K r T σ d
@variables d_1 [latexwrapper = identity] d_2 [latexwrapper = identity]
const D1 = (log(S / K) + (r - d + σ^2 / 2) * T) / (σ * sqrt(T))
const D2 = D1 - σ * sqrt(T)
const call = S * exp(-d * T) * N(D1) - K * exp(-r * T) * N(D2)

# A derivative of the price, back in terms of d_1 and d_2: the densities at d_2 become densities at d_1 through
# K e^{-rT} φ(d_2) = S e^{-dT} φ(d_1), the identity that cancels the derivatives of d_1 and d_2 in every first order Greek.
function in_d1_d2(e)
    e = substitute(e, Dict(φ(D2) => S * exp(-d * T) * φ(D1) / (K * exp(-r * T))))
    return simplify(substitute(e, Dict(N(D2) => N(d_2), N(D1) => N(d_1), φ(D1) => φ(d_1))))
end
const point = Dict(S => 100.0, K => 95.0, r => 0.02, T => 1.2, σ => 0.25, d => 0.01)
function at_point(e)
    values = merge(point, Dict(d_1 => Symbolics.value(substitute(D1, point)), d_2 => Symbolics.value(substitute(D2, point))))
    return Core.eval(@__MODULE__, Symbolics.toexpr(substitute(e, values)))
end
function call_greeks()
    args = Tuple(point[v] for v in (S, K, r, T, σ, d))
    @assert at_point(call) ≈ blsprice(args...) rtol = 1e-13 "the symbolic price is blsprice"
    greeks = (("\\Delta = \\partial_S C", Differential(S)(call), blsdelta), ("\\Gamma = \\partial^2_S C", (Differential(S)^2)(call), blsgamma), ("\\mathcal{V} = \\partial_\\sigma C", Differential(σ)(call), blsvega), ("\\rho = \\partial_r C", Differential(r)(call), blsrho), ("\\psi = \\partial_d C", Differential(d)(call), blspsi), ("\\Theta = -\\partial_T C", -Differential(T)(call), blstheta), ("\\text{vanna} = \\partial_S \\partial_\\sigma C", Differential(S)(Differential(σ)(call)), blsvanna))
    lines = map(greeks) do (name, derivative, f)
        g = in_d1_d2(expand_derivatives(derivative))
        @assert at_point(g) ≈ f(args...) rtol = 1e-12 "$name differs from $(nameof(f))"
        "$name = " * latexify(g, env = :raw, mult_symbol = "")
    end
    return display_math(lines)
end
