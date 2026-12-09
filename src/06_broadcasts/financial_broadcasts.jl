# Vectorized broadcasts of blsprice, blkprice, blsimpv and blkimpv (#95, D-012). A broadcast of one of them over numbers
# and arrays of Float32 and Float64 (with Bool flags, integers allowed) on the CPU checks every element first, with the
# branch-free functions; when every element is well inside the domain it evaluates the branch-free element functions
# below, which inline, never throw and vectorize. Otherwise (an element outside or at the border of the domain, NaN,
# other number types, GPU arrays, AD numbers) it is the broadcast of the scalar function, whose errors are thrown as
# before. The results differ from those of the scalar calls by a few ulps.

## Element functions: the scalar formulas with BranchFreeMath and the branch-free solver, no check

@inline function blsprice_branch_free(S0, K, r, T, σ, d, FlagIsCall = true)
    cv = BranchFreeMath.exp(r * T)
    cv2 = BranchFreeMath.exp((r - d) * T)
    return blprice_impl_branch_free(S0 * cv2, K, T, σ, FlagIsCall) / cv
end
@inline blkprice_branch_free(F0, K, r, T, σ, FlagIsCall = true) = blprice_impl_branch_free(F0, K, T, σ, FlagIsCall) / BranchFreeMath.exp(r * T)
@inline function blsimpv_branch_free(S0, K, r, T, Price, d, FlagIsCall = true, xtol::Real = default_xtol(100 * eps(Float64), S0, K, r, T, Price, d), n_iter_max::Integer = 4)
    cv = BranchFreeMath.exp(r * T)
    cv2 = BranchFreeMath.exp(-d * T)
    return blimpv_branch_free(S0 * cv * cv2, K, T, Price * cv, FlagIsCall, xtol, n_iter_max)
end
@inline function blkimpv_branch_free(F0, K, r, T, Price, FlagIsCall = true, xtol::Real = default_xtol(1e-14, F0, K, r, T, Price), n_iter_max::Integer = 4)
    return blimpv_branch_free(F0, K, T, Price * BranchFreeMath.exp(r * T), FlagIsCall, xtol, n_iter_max)
end

## Checks of the element functions: those of the scalar ones, with a margin

# x > 0 and, for floating point numbers, normal and finite: the scalar functions, within ulps of the branch-free ones,
# then see a positive number too. NaN, ±Inf and subnormal numbers take the scalar broadcast.
clearly_positive(x::AbstractFloat) = (x >= floatmin(x)) & (x <= floatmax(x))
clearly_positive(x::Real) = x > 0
# the price below its bound (the spot or forward price for a call, the strike for a put) by more than the rounding
# errors of the discount factors, which may differ from those of the scalar functions by an ulp
clearly_below(price, bound) = price < bound * (1 - 16 * eps(typeof(price)))
is_flag(::Bool) = true
is_flag(_) = false

@inline function blprice_valid(F, K, T, σ, cv, FlagIsCall)
    return is_flag(FlagIsCall) & clearly_positive(F) & clearly_positive(K) & clearly_positive(T) & clearly_positive(σ) & clearly_positive(cv)
end
@inline blsprice_valid(S0, K, r, T, σ, d, FlagIsCall = true) = blprice_valid(S0 * BranchFreeMath.exp((r - d) * T), K, T, σ, BranchFreeMath.exp(r * T), FlagIsCall)
@inline blkprice_valid(F0, K, r, T, σ, FlagIsCall = true) = blprice_valid(F0, K, T, σ, BranchFreeMath.exp(r * T), FlagIsCall)
# the checks of blimpv_impl; a flag, xtol or n_iter_max of another type is the MethodError of the scalar call
@inline function blimpv_valid(S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
    is_flag(FlagIsCall) && xtol isa Real && n_iter_max isa Integer || return false
    valid = clearly_positive(S0) & clearly_positive(K) & clearly_positive(T) & clearly_positive(price_d) & (xtol > 0) & (n_iter_max > 0)
    return valid & clearly_below(price_d, ifelse(FlagIsCall, S0, K))
end
@inline function blsimpv_valid(S0, K, r, T, Price, d, FlagIsCall = true, xtol = 1, n_iter_max = 4)
    cv = BranchFreeMath.exp(r * T)
    cv2 = BranchFreeMath.exp(-d * T)
    return blimpv_valid(S0 * cv * cv2, K, T, Price * cv, FlagIsCall, xtol, n_iter_max)
end
@inline blkimpv_valid(F0, K, r, T, Price, FlagIsCall = true, xtol = 1, n_iter_max = 4) = blimpv_valid(F0, K, T, Price * BranchFreeMath.exp(r * T), FlagIsCall, xtol, n_iter_max)

## The broadcasts

const BranchFreeNumber = Union{Float32, Float64, Bool, Base.BitInteger}
branch_free_argument(::BranchFreeNumber) = true
branch_free_argument(::AbstractArray{<:BranchFreeNumber}) = true
branch_free_argument(bc::Broadcast.Broadcasted) = Broadcast.combine_eltypes(bc.f, bc.args) <: BranchFreeNumber
branch_free_argument(_) = false

# Whether a broadcast takes the branch-free element function: CPU arrays (DefaultArrayStyle) of the numbers above, every
# element valid (one vectorized pass). Not differentiable: a Bool of the values.
function use_branch_free(style, valid, args)
    style isa Broadcast.DefaultArrayStyle && all(branch_free_argument, args) || return false
    return mapreduce(identity, &, Broadcast.instantiate(Broadcast.broadcasted(style, valid, args...)); init = true)
end
ChainRulesCore.@non_differentiable use_branch_free(::Any, ::Any, ::Any)

# Base.broadcasted(f, arg1, arg2, args...) for these functions (the most specific of the generic methods of Base); the
# arguments as Base takes them (broadcastable)
for (f, f_branch_free, f_valid) in ((:blsprice, :blsprice_branch_free, :blsprice_valid), (:blkprice, :blkprice_branch_free, :blkprice_valid), (:blsimpv, :blsimpv_branch_free, :blsimpv_valid), (:blkimpv, :blkimpv_branch_free, :blkimpv_valid))
    @eval function Broadcast.broadcasted(::typeof($f), arg1, arg2, args...)
        args′ = map(Broadcast.broadcastable, (arg1, arg2, args...))
        style = Broadcast.combine_styles(args′...)
        use_branch_free(style, $f_valid, args′) && return Broadcast.broadcasted(style, $f_branch_free, args′...)
        return Broadcast.broadcasted(style, $f, args′...)
    end
end
