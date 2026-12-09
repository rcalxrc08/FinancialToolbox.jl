module FinancialToolboxEnzymeCoreExt

using FinancialToolbox: use_branch_free, blimpv, blimpv_branch_free, blimpv_sensitivities, blprice_impl_branch_free, blprice_and_deltas, blprice_and_sensitivities, BranchFreeMath
using EnzymeCore: Annotation, Const, Active, Duplicated, BatchDuplicated
using EnzymeCore.EnzymeRules: EnzymeRules, FwdConfig, RevConfig, AugmentedReturn, needs_primal, needs_shadow, width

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

end
