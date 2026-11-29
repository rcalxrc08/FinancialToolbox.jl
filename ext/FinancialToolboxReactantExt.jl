module FinancialToolboxReactantExt

using Reactant: Reactant, TracedRNumber
import FinancialToolbox: domain_value, call_put_sign, one_internal, minus_one_internal, blimpv_impl, blimpv_lets_be_rational, blprice_impl, blvega_impl, lbr_if, householder_iterations, typed_literal, uses_double_approximations, dbl_min, dbl_max, dbl_epsilon

# Traced numbers have no value while Reactant traces a function: a check on them would be a branch on a traced value,
# which XLA cannot compile. They are not checked, like the symbolic values (the concrete arguments still are).
domain_value(::TracedRNumber) = nothing

# A traced call/put flag (one flag per strike, #93): the sign of the payoff is a select of the program. call_put_sign(::Bool)
# is the type check of the flag in every function; this is its only other method, so a flag of any other type is still a
# MethodError.
call_put_sign(FlagIsCall::TracedRNumber{Bool}) = ifelse(FlagIsCall, one_internal, minus_one_internal)

## Implied volatility: Let's Be Rational, with its branches and iterations traced

# blimpv dispatches on the promoted type: the domain checks are skipped (see domain_value), the solver is the same.
# Its derivatives come from the implicit function theorem, as in the rules of the other backends: Reactant's Enzyme
# differentiates the traced program, and the program of the solver differentiated (every Householder step, every branch)
# took more than 25 minutes and 7 GB to compile. The solver runs on inputs whose derivatives are ignored; the result is
# σ + (r - r̄)/vega with r = price - blprice(σ) and r̄ its value without derivatives: the value is σ (r - r̄ = 0), the
# derivative dr/vega = -(∂blprice/∂θ)/vega + dprice/vega. 1/vega is 0 where the vega is 0 (σ = 0, no derivative).
function blimpv_impl(::Type{<:TracedRNumber}, S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
    σ = blimpv_lets_be_rational(without_derivatives(S0), without_derivatives(K), without_derivatives(T), without_derivatives(price_d), FlagIsCall, xtol, n_iter_max)
    residual = price_d - blprice_impl(S0, K, T, σ, FlagIsCall)
    vega = without_derivatives(blvega_impl(S0, K, T, σ))
    inv_vega = ifelse(vega > 0, inv(vega), zero(vega))
    return σ + (residual - without_derivatives(residual)) * inv_vega
end
without_derivatives(x::TracedRNumber) = Reactant.Ops.ignore_derivatives(x)
without_derivatives(x) = x

# A branch on a traced condition is a conditional of the program (stablehlo.if): each element evaluates its branch only.
@inline function lbr_if(cond::TracedRNumber{Bool}, a, b)
    Reactant.@trace if cond
        value = a()
    else
        value = b()
    end
    return value
end

# The Householder iterations run N times: a traced condition cannot end a loop. Once converged (the step below tol·s),
# s is kept, so the result is the one of the iterations that stop.
function householder_iterations(step, s::TracedRNumber, N, tol)
    N <= 0 && return s
    ds = step(s)
    s += ds
    converged = !(abs(ds) > tol * s)
    for _ = 2:N
        Reactant.@trace if converged
            s_next = s + zero(s)
            converged_next = converged
        else
            ds_next = step(s)
            s_next = s + ds_next
            converged_next = !(abs(ds_next) > tol * s_next)
        end
        s = s_next
        converged = converged_next
    end
    return s
end

# Traced Float32 and Float64 numbers use the rational approximations tuned for Float64, as the numbers themselves do
const TracedFloat = TracedRNumber{<:Union{Float32, Float64}}
uses_double_approximations(::TracedFloat) = true
typed_literal(::TracedRNumber{T}, c) where {T <: Union{Float32, Float64}} = T(c)
# the constants of the type of the traced numbers
dbl_min(::TracedRNumber{T}) where {T} = dbl_min(zero(T))
dbl_max(::TracedRNumber{T}) where {T} = dbl_max(zero(T))
dbl_epsilon(::TracedRNumber{T}) where {T} = dbl_epsilon(zero(T))

end
