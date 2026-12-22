module FinancialToolboxEnzymeCoreExt

using FinancialToolbox: use_branch_free, branch_free_broadcast, broadcast_values_and_tangents, accumulate_lane_cotangents!, n_inputs, has_derivative, blimpv, blimpv_branch_free, blimpv_sensitivities, blprice_impl_branch_free, blprice_and_deltas, blprice_and_sensitivities, BranchFreeMath, PrimalValues
using EnzymeCore: Annotation, Const, Active, Duplicated, BatchDuplicated, within_autodiff
using EnzymeCore.EnzymeRules: EnzymeRules, FwdConfig, RevConfig, AugmentedReturn, needs_primal, needs_shadow, width, overwritten

const FloatArg = Annotation{<:Base.IEEEFloat}
# blimpv and its branch-free version (vectorized broadcasts): the same arguments, the same rules, value included (the
# scalar solver: a rule runs one element at a time, without SIMD, where the branch-free solver costs about 3× the scalar one)
const Blimpv = Union{typeof(blimpv), typeof(blimpv_branch_free)}

# Tangent(s) of an argument: zero for Const, a scalar for width 1, a tuple for batched forward mode
tangents(x::Const, ::Val{1}) = zero(x.val)
tangents(x::Const, ::Val{N}) where {N} = ntuple(_ -> zero(x.val), Val(N))
tangents(x::Annotation, ::Val) = x.dval

function EnzymeRules.forward(config::FwdConfig, func::Const{<:Blimpv}, ::Type{<:Annotation}, S0::FloatArg, K::FloatArg, T::FloatArg, Price::FloatArg, FlagIsCall::Annotation{Bool}, xtol::FloatArg, n_iter_max::Annotation{Int})
    σ = blimpv(S0.val, K.val, T.val, Price.val, FlagIsCall.val, xtol.val, n_iter_max.val)
    needs_shadow(config) || return needs_primal(config) ? σ : nothing
    N = Val(width(config))
    der_S0, der_K, der_T, der_price = blimpv_sensitivities(S0.val, K.val, T.val, σ, FlagIsCall.val)
    dσ = map((dS0, dK, dT, dP) -> muladd(dS0, der_S0, muladd(dK, der_K, muladd(dT, der_T, dP * der_price))), tangents(S0, N), tangents(K, N), tangents(T, N), tangents(Price, N))
    needs_primal(config) || return dσ
    return width(config) == 1 ? Duplicated(σ, dσ) : BatchDuplicated(σ, dσ)
end

function EnzymeRules.augmented_primal(config::RevConfig, func::Const{<:Blimpv}, ::Type{<:Active}, S0::FloatArg, K::FloatArg, T::FloatArg, Price::FloatArg, FlagIsCall::Annotation{Bool}, xtol::FloatArg, n_iter_max::Annotation{Int})
    σ = blimpv(S0.val, K.val, T.val, Price.val, FlagIsCall.val, xtol.val, n_iter_max.val)
    return AugmentedReturn(needs_primal(config) ? σ : nothing, nothing, σ)
end

# In batched reverse mode dret is a tuple of Active cotangents, and each adjoint is returned as a tuple
cotangents(dret::Active) = dret.val
cotangents(dret::NTuple{N, Active}) where {N} = map(d -> d.val, dret)

function EnzymeRules.reverse(::RevConfig, func::Const{<:Blimpv}, dret::Union{Active, NTuple{N, Active} where {N}}, σ, S0::FloatArg, K::FloatArg, T::FloatArg, Price::FloatArg, FlagIsCall::Annotation{Bool}, xtol::FloatArg, n_iter_max::Annotation{Int})
    der_S0, der_K, der_T, der_price = blimpv_sensitivities(S0.val, K.val, T.val, σ, FlagIsCall.val)
    dσ = cotangents(dret)
    adjoint(x, der) = x isa Active ? map(d -> d * der, dσ) : nothing
    return (adjoint(S0, der_S0), adjoint(K, der_K), adjoint(T, der_T), adjoint(Price, der_price), nothing, adjoint(xtol, zero(xtol.val)), nothing)
end

# The choice of the vectorized broadcast (a Bool of the values): the primal function, compiled as it is (Enzyme would
# otherwise compile the check of the elements again, with the elementary functions below out of line, not vectorized)
EnzymeRules.inactive(::typeof(use_branch_free), args...) = nothing
# a value without its derivatives (PrimalValues, #81)
EnzymeRules.inactive(::typeof(PrimalValues.primal_value), args...) = nothing
EnzymeRules.inactive(::typeof(PrimalValues.innermost_value), args...) = nothing
# On Julia 1.10 and 1.11 the call of a plain float is inlined before Enzyme sees it, and these rules do not apply
# (inactive_noinl does not help either): in the code that Enzyme compiles a float goes through a call that stays.
PrimalValues.differentiates_floats(::Union{typeof(PrimalValues.primal_value), typeof(PrimalValues.innermost_value)}) = within_autodiff()
EnzymeRules.inactive(::typeof(PrimalValues.detached_value), args...) = nothing

# The elementary functions of BranchFreeMath, with their exact derivatives (Enzyme would otherwise differentiate the
# polynomial approximations and the bit manipulations)
const BranchFreeFunction = Union{typeof(BranchFreeMath.exp), typeof(BranchFreeMath.log), typeof(BranchFreeMath.sqrt), typeof(BranchFreeMath.cbrt), typeof(BranchFreeMath.erfc), typeof(BranchFreeMath.erfcx)}
const Float32or64Arg = Annotation{<:Union{Float32, Float64}}

function EnzymeRules.forward(config::FwdConfig, func::Const{<:BranchFreeFunction}, ::Type{<:Annotation}, x::Float32or64Arg)
    Ω = func.val(x.val)
    needs_shadow(config) || return needs_primal(config) ? Ω : nothing
    derivative = BranchFreeMath.derivative(func.val, x.val, Ω)
    dΩ = map(dx -> dx * derivative, tangents(x, Val(width(config))))
    needs_primal(config) || return dΩ
    return width(config) == 1 ? Duplicated(Ω, dΩ) : BatchDuplicated(Ω, dΩ)
end

function EnzymeRules.augmented_primal(config::RevConfig, func::Const{<:BranchFreeFunction}, ::Type{<:Active}, x::Float32or64Arg)
    Ω = func.val(x.val)
    return AugmentedReturn(needs_primal(config) ? Ω : nothing, nothing, Ω)
end

function EnzymeRules.reverse(::RevConfig, func::Const{<:BranchFreeFunction}, dret::Union{Active, NTuple{N, Active} where {N}}, Ω, x::Float32or64Arg)
    derivative = BranchFreeMath.derivative(func.val, x.val, Ω)
    return (x isa Active ? map(d -> d * derivative, cotangents(dret)) : nothing,)
end

# The Black price of the vectorized broadcasts: the closed form partials, value included, one scalar evaluation (Enzyme
# would otherwise differentiate the branch-free elementary functions one call at a time)
const BlpriceBranchFree = typeof(blprice_impl_branch_free)
# the price and its partials, those with respect to T and σ (an exp) only when one of them is differentiated (a constant
# annotation is known at compile time)
function price_and_partials(S0, K, T::Const, σ::Const, FlagIsCall)
    Price, der_S0, der_K, _, _ = blprice_and_deltas(S0.val, K.val, T.val, σ.val, FlagIsCall.val)
    return Price, der_S0, der_K, zero(Price), zero(Price)
end
price_and_partials(S0, K, T, σ, FlagIsCall) = blprice_and_sensitivities(S0.val, K.val, T.val, σ.val, FlagIsCall.val)

function EnzymeRules.forward(config::FwdConfig, ::Const{BlpriceBranchFree}, ::Type{<:Annotation}, S0::FloatArg, K::FloatArg, T::FloatArg, σ::FloatArg, FlagIsCall::Annotation{Bool})
    Price, der_S0, der_K, der_T, der_σ = price_and_partials(S0, K, T, σ, FlagIsCall)
    needs_shadow(config) || return needs_primal(config) ? Price : nothing
    N = Val(width(config))
    dPrice = map((dS0, dK, dT, dσ) -> muladd(dS0, der_S0, muladd(dK, der_K, muladd(dT, der_T, dσ * der_σ))), tangents(S0, N), tangents(K, N), tangents(T, N), tangents(σ, N))
    needs_primal(config) || return dPrice
    return width(config) == 1 ? Duplicated(Price, dPrice) : BatchDuplicated(Price, dPrice)
end

function EnzymeRules.augmented_primal(config::RevConfig, ::Const{BlpriceBranchFree}, ::Type{<:Active}, S0::FloatArg, K::FloatArg, T::FloatArg, σ::FloatArg, FlagIsCall::Annotation{Bool})
    Price, partials... = price_and_partials(S0, K, T, σ, FlagIsCall)
    return AugmentedReturn(needs_primal(config) ? Price : nothing, nothing, partials)
end

function EnzymeRules.reverse(::RevConfig, ::Const{BlpriceBranchFree}, dret::Union{Active, NTuple{N, Active} where {N}}, partials, S0::FloatArg, K::FloatArg, T::FloatArg, σ::FloatArg, FlagIsCall::Annotation{Bool})
    dPrice = cotangents(dret)
    adjoint(x, der) = x isa Active ? map(d -> d * der, dPrice) : nothing
    return (adjoint(S0, partials[1]), adjoint(K, partials[2]), adjoint(T, partials[3]), adjoint(σ, partials[4]), nothing)
end

# A constant result (constant arguments, as `exp(r * T)` in a broadcast over strikes): the value and no derivatives
const RuledFunction = Union{Blimpv, BranchFreeFunction, BlpriceBranchFree}
primal_function(::typeof(blimpv_branch_free)) = blimpv
primal_function(f) = f
zero_adjoint(x::Active, ::Val{1}) = zero(x.val)
zero_adjoint(x::Active, ::Val{N}) where {N} = ntuple(_ -> zero(x.val), Val(N))
zero_adjoint(_, ::Val) = nothing

function EnzymeRules.augmented_primal(config::RevConfig, func::Const{<:RuledFunction}, ::Type{<:Const}, args::Annotation...)
    Ω = primal_function(func.val)(map(arg -> arg.val, args)...)
    return AugmentedReturn(needs_primal(config) ? Ω : nothing, nothing, nothing)
end

EnzymeRules.reverse(config::RevConfig, ::Const{<:RuledFunction}, ::Type{<:Const}, tape, args::Annotation...) = map(arg -> zero_adjoint(arg, Val(width(config))), args)

# A whole vectorized broadcast (stage 06): the values, then the (co)tangents times the partials, computed again in one
# pass over the elements, for every lane of a batch; no partial is stored (#99)
lane(x::Const, ::Val, _) = false
lane(x, ::Val{1}, _) = x.dval
lane(x, ::Val, b) = x.dval[b]
differentiated(x, i, f) = i <= n_inputs(f) && !(x isa Const) && has_derivative(x.val)
# Enzyme compiles a rule and the functions it calls with its own pipeline, where the single passes do not vectorize
# (forward mode 7× slower, reverse mode 2×, on a smile of 1000 options): they are called through a dynamic dispatch,
# compiled by Julia, and their result is typed again
natively(f::F, args::Vararg{Any, N}) where {F, N} = Base.inferencebarrier(f)(args...)::Base.promote_op(f, map(typeof, args)...)

function EnzymeRules.forward(config::FwdConfig, ::Const{typeof(branch_free_broadcast)}, ::Type{<:Annotation}, f::Const, args::Annotation...)
    argument_values = map(arg -> arg.val, args)
    needs_shadow(config) || return needs_primal(config) ? branch_free_broadcast(f.val, argument_values...) : nothing
    W = Val(width(config))
    inputs = ntuple(i -> args[i], Val(n_inputs(f.val)))
    lanes = ntuple(b -> map((x, i) -> differentiated(x, i, f.val) ? lane(x, W, b) : false, inputs, ntuple(identity, Val(length(inputs)))), W)
    values, shadows = natively(broadcast_values_and_tangents, f.val, lanes, argument_values)
    shadow = width(config) == 1 ? only(shadows) : shadows
    needs_primal(config) || return shadow
    return width(config) == 1 ? Duplicated(values, shadow) : BatchDuplicated(values, shadow)
end

# The tape: the values and the arguments, from which the reverse pass computes the partials again. The values are copied
# when they are returned (the caller may change them in place), and so is an array that Enzyme may overwrite before the
# reverse pass (overwritten(config): the function, f, then the arguments).
function EnzymeRules.augmented_primal(config::RevConfig, ::Const{typeof(branch_free_broadcast)}, ::Type{<:Annotation}, f::Const, args::Annotation...)
    values = branch_free_broadcast(f.val, map(arg -> arg.val, args)...)
    shadow = needs_shadow(config) ? (width(config) == 1 ? zero(values) : ntuple(_ -> zero(values), Val(width(config)))) : nothing
    shadow === nothing && return AugmentedReturn(needs_primal(config) ? values : nothing, nothing, nothing)
    kept_arguments = map((arg, o) -> o && arg.val isa AbstractArray ? copy(arg.val) : arg.val, args, Base.tail(Base.tail(overwritten(config))))
    tape = (needs_primal(config) ? copy(values) : values, kept_arguments, shadow)
    return AugmentedReturn(needs_primal(config) ? values : nothing, shadow, tape)
end

function EnzymeRules.reverse(config::RevConfig, ::Const{typeof(branch_free_broadcast)}, ::Type{<:Annotation}, tape, f::Const, args::Annotation...)
    tape === nothing && return (nothing, map(_ -> nothing, args)...)
    values, argument_values, shadow = tape
    W = width(config)
    dys = W == 1 ? (shadow,) : shadow
    inputs = ntuple(i -> args[i], Val(n_inputs(f.val)))
    indices = ntuple(identity, Val(length(inputs)))
    # per lane, the shadows of the differentiated arrays accumulate their cotangents; the sums are those of the numbers.
    # All the lanes in one pass, the partials computed once per element (one pass per lane, each computing them again
    # and called through its own dynamic dispatch, took a reverse Jacobian of a smile of 11 options 2.1× the time, #101)
    dxss = ntuple(Val(W)) do b
        return map((x, i) -> differentiated(x, i, f.val) && !(x isa Active) ? (W == 1 ? x.dval : x.dval[b]) : nothing, inputs, indices)
    end
    sums = natively(accumulate_lane_cotangents!, dxss, Val(true), f.val, dys, values, argument_values)
    adjoints = map(indices) do i
        x = inputs[i]
        x isa Active && differentiated(x, i, f.val) || return nothing
        adjoint = map(s -> convert(typeof(x.val), s[i]), sums)
        return W == 1 ? only(adjoint) : adjoint
    end
    foreach(dy -> fill!(dy, zero(eltype(dy))), dys)
    return (nothing, adjoints..., ntuple(_ -> nothing, Val(length(args) - length(inputs)))...)
end

end
