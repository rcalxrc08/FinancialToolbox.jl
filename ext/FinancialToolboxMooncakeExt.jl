module FinancialToolboxMooncakeExt

using FinancialToolbox
using FinancialToolbox: blimpv, blprice_diff_impl, blvega_impl, BranchFreeMath
using Mooncake
using FinancialToolbox: branch_free_broadcast, accumulate_cotangents!, broadcast_values_and_tangents, n_inputs, has_derivative
using Mooncake: @from_chainrules, @zero_adjoint, @is_primitive, DefaultCtx, CoDual, Dual, NoRData, NoTangent, primal, tangent, fdata, zero_tangent, zero_rdata

# frule!! and rrule!! are derived from the ChainRulesCore rules of blimpv
@from_chainrules DefaultCtx Tuple{typeof(FinancialToolbox.blimpv), Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Bool, Base.IEEEFloat, Int}

# Domain checks and the sign of the option: no derivatives. Mooncake does not read the @non_differentiable of
# ChainRulesCore, and differentiating through them made the gradient of blsdownout twice as slow (4.2 μs, 1.9 μs)
@zero_adjoint DefaultCtx Tuple{typeof(FinancialToolbox.check_positive), Any, String}
# a value without its derivatives (PrimalValues, #81), in forward and reverse mode: @zero_adjoint declared the reverse
# mode only, and Mooncake's forward mode then differentiated through the identity (VibratoMonteCarlo's FFT-density test)
Mooncake.@zero_derivative Mooncake.MinimalCtx Tuple{typeof(FinancialToolbox.PrimalValues.primal_value), Any}
# innermost_value has its rule one level below, on detached_value. DifferentiationInterface's Hessians differentiate the
# reverse rule (Mooncake's own, prepare_hessian_cache, do not): with a rule here, the identity of a float was already inlined there and the derivative went through, without an
# error. A call that is never inlined keeps its rule at every order. Not so for primal_value, which removes one level
# only: its second order is that of nested dual numbers.
Mooncake.@mooncake_overlay FinancialToolbox.PrimalValues.differentiates_floats(::typeof(FinancialToolbox.PrimalValues.innermost_value)) = true
Mooncake.@zero_derivative Mooncake.MinimalCtx Tuple{typeof(FinancialToolbox.PrimalValues.detached_value), Base.IEEEFloat}
@zero_adjoint DefaultCtx Tuple{typeof(FinancialToolbox.blcheck), Any, Any, Any}
@zero_adjoint DefaultCtx Tuple{typeof(FinancialToolbox.blcheck), Any, Any, Any, Any}
@zero_adjoint DefaultCtx Tuple{typeof(FinancialToolbox.call_put_sign), Bool}

# Same for the Black formula, whose derivatives are known in closed form
@from_chainrules DefaultCtx Tuple{typeof(FinancialToolbox.blprice_impl), Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Bool}

# The vectorized broadcasts (D-012): the branch-free versions of blimpv and of the Black formula have the rules of the
# scalar ones, the elementary functions of BranchFreeMath their exact derivatives, and the choice of the branch-free
# element function is a Bool of the values
@from_chainrules DefaultCtx Tuple{typeof(FinancialToolbox.blimpv_branch_free), Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Bool, Base.IEEEFloat, Int}
@from_chainrules DefaultCtx Tuple{typeof(FinancialToolbox.blprice_impl_branch_free), Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Bool}
for f in (BranchFreeMath.exp, BranchFreeMath.log, BranchFreeMath.sqrt, BranchFreeMath.cbrt, BranchFreeMath.erfc, BranchFreeMath.erfcx)
    @eval @from_chainrules DefaultCtx Tuple{typeof($f), Union{Float32, Float64}}
end
@zero_adjoint DefaultCtx Tuple{typeof(FinancialToolbox.use_branch_free), Any, Any, Any}
# A whole vectorized broadcast (stage 06): native rules, instead of a rule per element without SIMD. The reverse rule
# writes the cotangents of the array arguments into Mooncake's own (fdata), in the single pass of the pullback, and
# returns those of the numbers; the ChainRules rrule returned new arrays that Mooncake then added (#99: 2.01× the memory
# of master). An array argument of another type than Array (a view, whose fdata is its parent's) takes the ChainRules
# rules through Mooncake's wrappers.
const WholeBroadcastFunction = Union{FinancialToolbox.ElementFunction, FinancialToolbox.BranchFreeElementFunction}
@is_primitive DefaultCtx Tuple{typeof(branch_free_broadcast), WholeBroadcastFunction, Vararg}
plain_arguments(args) = all(x -> !(primal(x) isa AbstractArray) || primal(x) isa Array, args)
function Mooncake.rrule!!(bc::CoDual{typeof(branch_free_broadcast)}, f::CoDual{<:WholeBroadcastFunction}, args::Vararg{CoDual, N}) where {N}
    plain_arguments(args) || return Mooncake.rrule_wrapper(bc, f, args...)
    e, xs = primal(f), map(primal, args)
    values = branch_free_broadcast(e, xs...)
    dvalues = fdata(zero_tangent(values))
    function branch_free_broadcast_pullback!!(::NoRData)
        dxs = ntuple(i -> xs[i] isa AbstractArray && has_derivative(xs[i]) ? tangent(args[i]) : nothing, Val(n_inputs(e)))
        sums = accumulate_cotangents!(dxs, Val(true), e, dvalues, values, xs)
        dargs = ntuple(i -> i <= n_inputs(e) && xs[i] isa Number && has_derivative(xs[i]) ? convert(typeof(xs[i]), sums[i]) : zero_rdata(xs[i]), Val(N))
        return NoRData(), zero_rdata(e), dargs...
    end
    return CoDual(values, dvalues), branch_free_broadcast_pullback!!
end
# Forward mode: the values and the tangent in one pass (Mooncake splits chunked tangents into single directions)
lane(::NoTangent) = false
lane(dx) = dx
function Mooncake.frule!!(bc::Dual{typeof(branch_free_broadcast)}, f::Dual{<:WholeBroadcastFunction}, args::Vararg{Dual, N}) where {N}
    plain_arguments(args) || return Mooncake.frule_wrapper(bc, f, args...)
    e = primal(f)
    values, (dvalues,) = broadcast_values_and_tangents(e, (ntuple(i -> lane(tangent(args[i])), Val(n_inputs(e))),), map(primal, args))
    return Dual(values, dvalues)
end

# Inside GPU broadcasts Mooncake does not use the rules above: it evaluates the broadcast function on its own forward
# mode dual numbers (Nfwd.NDual, a subtype of AbstractFloat, defined from Mooncake 0.5.x on). Without this method they
# would run through the Let's Be Rational solver, which does not compile for the GPU with them. As for ForwardDiff:
# σ is solved on the values, and σ + (price - blprice(σ)) / vega carries its derivatives (implicit function theorem).
@static if isdefined(Mooncake, :Nfwd) && isdefined(Mooncake.Nfwd, :NDual)
    const NDual = Mooncake.Nfwd.NDual
    FinancialToolbox.PrimalValues.primal_value(x::NDual) = x.value
    # named arguments, not args...: with a splat Julia 1.10 infers Any for nested dual numbers (FinancialCalibrator.jl#100)
    FinancialToolbox.blimpv_impl(::Type{<:NDual}, S0, K, T, price, FlagIsCall, xtol, n_iter_max) = FinancialToolbox.blimpv_first_order(S0, K, T, price, FlagIsCall, xtol, n_iter_max)
    FinancialToolbox.blimpv_of_values(::Type{<:NDual}, S0, K, T, price, FlagIsCall, xtol, n_iter_max) = FinancialToolbox.blimpv_first_order(S0, K, T, price, FlagIsCall, xtol, n_iter_max)
end

end
