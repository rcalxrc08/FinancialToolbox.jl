module FinancialToolboxReactantExt

using Reactant: Reactant, TracedRNumber
import FinancialToolbox: domain_value, call_put_sign, one_internal, minus_one_internal, blimpv_impl, blprice_impl, blvega_impl
using FinancialToolbox: BranchFreeMath, LetsBeRationalBranchFree, square

# Traced numbers have no value while Reactant traces a function: a check on them would be a branch on a traced value,
# which XLA cannot compile. They are not checked, like the symbolic values (the concrete arguments still are).
domain_value(::TracedRNumber) = nothing

# A traced call/put flag (one flag per strike, #93): the sign of the payoff is a select of the program. call_put_sign(::Bool)
# is the type check of the flag in every function; this is its only other method, so a flag of any other type is still a
# MethodError.
call_put_sign(FlagIsCall::TracedRNumber{Bool}) = ifelse(FlagIsCall, one_internal, minus_one_internal)

## Implied volatility: the branch-free Let's Be Rational of the vectorized broadcasts (D-012), traced

# blimpv dispatches on the promoted type: the domain checks are skipped (see domain_value). The solver has no branch: a
# branch on a traced condition is a conditional of the program, evaluated quote by quote in a broadcast, while selects
# are one array program that XLA vectorizes (D-019).
# Its derivatives come from the implicit function theorem, as in the rules of the other backends: Reactant's Enzyme
# differentiates the traced program, and the solver would be differentiated step by step. The solver runs on inputs
# whose derivatives are ignored; the result is σ + (r - r̄)/vega with r = price - blprice(σ) and r̄ its value without
# derivatives: the value is σ (r - r̄ = 0), the derivative dr/vega = -(∂blprice/∂θ)/vega + dprice/vega. 1/vega is 0
# where the vega is 0 (σ = 0, no derivative).
# σ and 1/vega are behind optimization barriers, which keep the solver apart from the reverse pass when XLA forms its
# kernels: without them the gradient of a calibration loss is cut into more, smaller kernels and is slower (D-019).
function blimpv_impl(::Type{<:TracedRNumber}, S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
    σ = kept_apart(LetsBeRationalBranchFree.blimpv(without_derivatives(S0), without_derivatives(K), without_derivatives(T), without_derivatives(price_d), FlagIsCall, n_iter_max))
    residual = price_d - blprice_impl(S0, K, T, σ, FlagIsCall)
    vega = without_derivatives(blvega_impl(S0, K, T, σ))
    inv_vega = kept_apart(ifelse(vega > 0, inv(vega), zero(vega)))
    return σ + (residual - without_derivatives(residual)) * inv_vega
end
without_derivatives(x::TracedRNumber) = Reactant.Ops.ignore_derivatives(x)
without_derivatives(x) = x
kept_apart(x::TracedRNumber) = only(Reactant.Ops.optimization_barrier(x))

const TracedFloat{T <: Union{Float32, Float64}} = TracedRNumber{T}

# The selects of the solver on a traced condition
LetsBeRationalBranchFree.lbr_if(cond::TracedRNumber{Bool}, a, b) = ifelse(cond, a(), b())
LetsBeRationalBranchFree.select_tuple(cond::TracedRNumber{Bool}, a, b) = map((u, v) -> ifelse(cond, u, v), a, b)
# Its steps, coefficients and constants for the type of the traced numbers, as for the numbers themselves. A coefficient
# already selected by a traced condition is a traced number.
LetsBeRationalBranchFree.householder_steps(::TracedFloat{T}) where {T} = LetsBeRationalBranchFree.householder_steps(zero(T))
LetsBeRationalBranchFree.uses_double_approximations(::TracedFloat) = true
LetsBeRationalBranchFree.typed_literal(::TracedFloat{T}, c) where {T} = T(c)
LetsBeRationalBranchFree.typed_literal(::TracedFloat{T}, c::TracedFloat{T}) where {T} = c
LetsBeRationalBranchFree.dbl_min(::TracedFloat{T}) where {T} = LetsBeRationalBranchFree.dbl_min(zero(T))
LetsBeRationalBranchFree.dbl_max(::TracedFloat{T}) where {T} = LetsBeRationalBranchFree.dbl_max(zero(T))
LetsBeRationalBranchFree.dbl_epsilon(::TracedFloat{T}) where {T} = LetsBeRationalBranchFree.dbl_epsilon(zero(T))

# erfc and erfcx of the solver from the polynomial of BranchFreeMath: XLA has no erfcx, and exp(x²)·erfc(x) overflows
# (EnzymeAD/Reactant.jl#3850). exp, log, sqrt and cbrt are XLA's. The corrections with fma of the methods for concrete
# numbers are left out: they need a fused fma, which XLA does not guarantee.
function BranchFreeMath.erfcx_nonnegative(a::TracedFloat{T}) where {T}
    k, limit = BranchFreeMath.erfcx_k(T), BranchFreeMath.erfcx_asymptotic(T)
    ac = min(a, limit)
    p = BranchFreeMath.horner((ac - k) / (ac + k), BranchFreeMath.erfcx_coefficients(T))
    return ifelse(a > limit, BranchFreeMath.inv_sqrtπ(T) / a, (1 + p) / muladd(2, ac, one(T)))
end
function BranchFreeMath.erfc_and_erfcx_nonnegative(x::TracedFloat)
    c = BranchFreeMath.erfcx_nonnegative(x)
    return c * exp(-square(x)), c
end
function BranchFreeMath.erfc_and_erfcx(x::TracedFloat)
    c = BranchFreeMath.erfcx_nonnegative(abs(x))
    e = exp(-square(x))
    return ifelse(x < 0, 2 - c * e, c * e), ifelse(x < 0, 2 / e - c, c)
end
BranchFreeMath.erfc(x::TracedFloat) = first(BranchFreeMath.erfc_and_erfcx(x))
BranchFreeMath.erfcx(x::TracedFloat) = last(BranchFreeMath.erfc_and_erfcx(x))

end
