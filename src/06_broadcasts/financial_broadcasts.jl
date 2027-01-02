# Vectorized broadcasts of blsprice, blkprice, blsimpv and blkimpv (#95, D-012). A broadcast of one of them over numbers
# and arrays of Float32 and Float64 (with Bool flags, integers allowed) on the CPU checks every element first, with the
# branch-free functions; when every element is well inside the domain it evaluates the branch-free element functions
# below, which inline, never throw and vectorize. Otherwise (an element outside or at the border of the domain, NaN,
# other number types, GPU arrays, AD numbers) it is the broadcast of the scalar function, whose errors are thrown as
# before. The results differ from those of the scalar calls by a few ulps. ForwardDiff's duals of Float32/Float64 take
# the branch-free functions through other_broadcast, in FinancialToolboxForwardDiffExt (#100).

## Element functions: the scalar formulas with BranchFreeMath and the branch-free solver, no check

@inline function blsprice_branch_free(S0, K, r, T, σ, d, FlagIsCall = true)
    cv = BranchFreeMath.exp(r * T)
    cv2 = BranchFreeMath.exp((r - d) * T)
    return blprice_impl_branch_free(S0 * cv2, K, T, σ, FlagIsCall) / cv
end
@inline blkprice_branch_free(F0, K, r, T, σ, FlagIsCall = true) = blprice_impl_branch_free(F0, K, T, σ, FlagIsCall) / BranchFreeMath.exp(r * T)
@inline function blsimpv_branch_free(S0, K, r, T, Price, d, FlagIsCall = true, xtol::Real = default_xtol(blsimpv, S0, K, r, T, Price, d), n_iter_max::Integer = 4)
    cv = BranchFreeMath.exp(r * T)
    cv2 = BranchFreeMath.exp(-d * T)
    return blimpv_branch_free(S0 * cv * cv2, K, T, Price * cv, FlagIsCall, xtol, n_iter_max)
end
@inline function blkimpv_branch_free(F0, K, r, T, Price, FlagIsCall = true, xtol::Real = default_xtol(blkimpv, F0, K, r, T, Price), n_iter_max::Integer = 4)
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
    upper = ifelse(FlagIsCall, S0, K)
    # half of the margin of the scalar check: a price between the two takes the scalar broadcast
    return valid & clearly_below(price_d, upper) & (excess_over_lower_bound(S0, K, price_d, FlagIsCall) >= -(price_rounding(price_d) / 2) * upper)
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

"""
    FinancialToolbox.VECTORIZED_BROADCASTS

Whether broadcasts of `blsprice`, `blkprice`, `blsimpv` and `blkimpv` may take the vectorized path: a `Ref{Bool}`,
`true` by default. With `FinancialToolbox.VECTORIZED_BROADCASTS[] = false` they broadcast the scalar functions, one
element at a time, as in version 0.8.3, and their gradients take the scalar partials. The benchmarks use it to time both
paths on one machine. It is read once per broadcast, not per element.
"""
const VECTORIZED_BROADCASTS = Ref(true)

"""
    FinancialToolbox.VECTORIZED_FLOAT64_SOLVER

Whether broadcasts of `blsimpv` and `blkimpv` computed in `Float64` may take the vectorized path: a `Ref{Bool}`,
`false` on arm64 (`Sys.ARCH === :aarch64`), `true` elsewhere. The vectorized solver of the implied volatility evaluates
both sides of every branch of Let's Be Rational, which vectors of 2 `Float64` lanes (128-bit NEON) do not repay: on a
smile of 1000 options it took 1.62× the time of the scalar path on a Neoverse N2 and 1.12× on Apple Silicon, and 0.62×
on an AMD EPYC with AVX2 (D-014). In `Float32` (4 lanes) and for the prices it is faster on every processor measured, so
they keep the vectorized path. Set it to `true` to time the vectorized solver in `Float64` on such a machine. It is read
once per broadcast, after `VECTORIZED_BROADCASTS`.
"""
const VECTORIZED_FLOAT64_SOLVER = Ref(Sys.ARCH !== :aarch64)

# Whether a broadcast takes the branch-free element function: a one-dimensional broadcast on the CPU
# (DefaultArrayStyle{1}) of the numbers above, every array (or nested broadcast) with the axes of the broadcast, every
# element valid (one vectorized pass), VECTORIZED_BROADCASTS on and, for an implied volatility in Float64,
# VECTORIZED_FLOAT64_SOLVER on. Only such a loop vectorizes: over a grid (two dimensions, or arguments broadcast along
# different dimensions) the loop stays scalar, where the branch-free functions cost 3× the scalar ones, and so does a
# broadcast of numbers only. Not differentiable: a Bool of the values.
function use_branch_free(style, valid::F, args) where {F}
    branch_free_types(style, args) && VECTORIZED_BROADCASTS[] || return false
    VECTORIZED_FLOAT64_SOLVER[] || !float64_solver(valid, args) || return false
    bc = Broadcast.instantiate(Broadcast.broadcasted(style, valid, args...))
    return all(x -> same_axes(bc, x), args) && all_valid(bc)
end
ChainRulesCore.@non_differentiable use_branch_free(::Any, ::Any, ::Any)
# the part known from the types (constant at compile time)
@inline branch_free_types(style, args) = style isa Broadcast.DefaultArrayStyle{1} && all(branch_free_argument, args)
same_axes(bc, x::Union{AbstractArray, Broadcast.Broadcasted}) = axes(x) == axes(bc)
same_axes(bc, x) = true
# Whether a broadcast solves for implied volatilities in Float64: the type its inputs promote to (not the flag, xtol or
# n_iter_max), integers alone included (they promote to Float64 in the formulas); known from the types
element_type(bc::Broadcast.Broadcasted) = Broadcast.combine_eltypes(bc.f, bc.args)
element_type(x) = eltype(x)
@inline inputs_in_float64(args, ::Val{N}) where {N} = float(promote_type(map(element_type, ntuple(i -> args[i], Val(min(N, length(args)))))...)) === Float64
@inline float64_solver(::typeof(blsimpv_valid), args) = inputs_in_float64(args, Val(6))
@inline float64_solver(::typeof(blkimpv_valid), args) = inputs_in_float64(args, Val(5))
@inline float64_solver(_, args) = false

# Whether every element of a one-dimensional broadcast of Bools is true, in one vectorized pass that does not allocate:
# by linear indices on arrays (a mapreduce over a Broadcasted does not vectorize: 15-19 ns an option instead of 2-5 on the
# 99 quotes of a surface), by indices on the arguments extruded once (as Base's copyto!) when one is a nested broadcast
@inline linear_element(x::AbstractArray, i) = @inbounds x[i]
@inline linear_element(x, i) = x
function all_valid(bc::Broadcast.Broadcasted)
    ok = true
    if any(x -> x isa Broadcast.Broadcasted, bc.args)
        extruded = Broadcast.preprocess(nothing, bc)
        @inbounds @simd for I in eachindex(extruded)
            ok &= extruded[I]
        end
    else
        @inbounds @simd for i in eachindex(bc)
            ok &= bc.f(map(x -> linear_element(x, i), bc.args)...)
        end
    end
    return ok
end

# The arguments of a broadcast as it takes them (broadcastable); a BitArray (call flags from a comparison, `K .>= F`) as
# an Array of Bool, whose loads vectorize: with a BitArray the loop stays scalar, where the branch-free functions cost 3×
# the scalar ones. A copy of a byte per element.
plain_argument(x::BitArray) = Array(x)
plain_argument(x) = Broadcast.broadcastable(x)
# All the arguments, by code generated from their types: Arrays, numbers and nested broadcasts as they are (broadcastable
# is the identity on them), without a call per argument. Enzyme over ForwardDiff compiled such a call apart, which then
# returned a constant array (strikes the caller holds as Const) into the tuple next to the active dual numbers: Enzyme
# could not tell their activity statically and asked for runtime activity.
@generated function plain_arguments(args::Tuple)
    exprs = map(1:fieldcount(args)) do k
        T = fieldtype(args, k)
        T <: Union{Array, Number, Broadcast.Broadcasted} ? :(args[$k]) : :(plain_argument(args[$k]))
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, exprs...))
end

# The element function of a broadcast whose types allow the branch-free one: the branch-free function when every element
# is valid (vectorized, decided once when the broadcast is built), otherwise the scalar one. One type for both choices,
# so that the type of the broadcast does not depend on the values: with a Union of two broadcasts there, Enzyme fails to
# compile a broadcast whose result feeds another one (IllegalTypeAnalysisException), which master differentiates. A call
# evaluates the chosen function, one element at a time (a lazy broadcast, `sum(Broadcast.instantiate(bc))`); copyto!,
# materialize and preprocess below run the loop of the chosen function itself, the vectorized one when it is branch-free.
struct ElementFunction{F, G}
    scalar::F
    branch_free::G
    vectorized::Bool
end
@inline (e::ElementFunction)(args::Vararg{Any, N}) where {N} = e.vectorized ? e.branch_free(args...) : e.scalar(args...)

# Base.broadcasted(f, arg1, arg2, args...) for these functions (the most specific of the generic methods of Base); the
# arguments as Base takes them, BitArrays as Arrays of Bool (plain_argument). Vararg{Any, N} forces the specialization on
# the arguments, which Julia may otherwise widen to Vararg{Any}: an untyped body, 7 μs instead of 0.5 on 99 quotes.
# @inline: the tuple of the arguments, constant and active arrays together, is not returned from a call of its own, where
# Enzyme on Julia 1.10 asks for runtime activity (EnzymeRuntimeActivityError with a BitVector of flags). Instantiated
# (its axes, not Nothing): Enzyme rewrites the materialize of a broadcast of concrete type with Nothing axes into a loop
# of its own, element by element (OverrideBCMaterialize), which would bypass materialize below and the rules of whole
# broadcasts; use_branch_free has checked the axes already.
for (f, f_branch_free, f_valid) in ((:blsprice, :blsprice_branch_free, :blsprice_valid), (:blkprice, :blkprice_branch_free, :blkprice_valid), (:blsimpv, :blsimpv_branch_free, :blsimpv_valid), (:blkimpv, :blkimpv_branch_free, :blkimpv_valid))
    @eval @inline function Broadcast.broadcasted(::typeof($f), arg1, arg2, args::Vararg{Any, N}) where {N}
        args′ = plain_arguments((arg1, arg2, args...))
        style = Broadcast.combine_styles(args′...)
        branch_free_types(style, args′) || return other_broadcast(style, $f, $f_branch_free, $f_valid, args′)
        return Broadcast.instantiate(Broadcast.broadcasted(style, ElementFunction($f, $f_branch_free, use_branch_free(style, $f_valid, args′)), args′...))
    end
end

# A broadcast of other types: the broadcast of the scalar function. An extension may vectorize those of its numbers
# (FinancialToolboxForwardDiffExt: the dual numbers of ForwardDiff, whose values and partials it computes with the
# branch-free element functions, #100), given the branch-free function and its check.
@inline other_broadcast(style, f::F, f_branch_free, f_valid, args) where {F} = Broadcast.broadcasted(style, f, args...)

# The loops of a broadcast of an ElementFunction, each of a concrete function and the same type of result whatever the
# choice: in place (copyto!, out .= f.(…), no allocation), allocating (materialize, below with the rules of whole
# broadcasts) and fused into another broadcast (preprocess, which Base's copyto! applies to each nested broadcast): there
# it is evaluated first, into an array (vectorized, a temporary of a number per element), which the outer loop reads.
const ElementFunctionBroadcast = Broadcast.Broadcasted{Broadcast.DefaultArrayStyle{1}, <:Any, <:ElementFunction}
with_function(bc::Broadcast.Broadcasted{Style}, f) where {Style} = Broadcast.Broadcasted{Style}(f, bc.args, bc.axes)
function Base.copyto!(dest::AbstractArray, bc::ElementFunctionBroadcast)
    bc.f.vectorized && return copyto!(dest, with_function(bc, bc.f.branch_free))
    return copyto!(dest, with_function(bc, bc.f.scalar))
end
Broadcast.preprocess(dest, bc::ElementFunctionBroadcast) = Broadcast.preprocess(dest, Broadcast.materialize(bc))

## Rules of whole broadcasts: values and partials in one vectorized pass

# value_and_partials of stage 05 with the branch-free functions, flattened as broadcast_value_and_partials: the value
# and the partial derivatives with respect to the inputs (not the flag, xtol, n_iter_max)
@inline function blsprice_value_and_partials_branch_free(S0, K, r, T, σ, d, FlagIsCall = true)
    inv_cv = BranchFreeMath.exp(-r * T)
    F = S0 * BranchFreeMath.exp((r - d) * T)
    B, ∂F, ∂K, ∂T, ∂σ = blprice_and_sensitivities_branch_free(F, K, T, σ, FlagIsCall)
    Price = B * inv_cv
    F∂F = F * ∂F * inv_cv
    return Price, F∂F / S0, ∂K * inv_cv, T * (F∂F - Price), muladd(-r, Price, muladd(r - d, F∂F, ∂T * inv_cv)), ∂σ * inv_cv, -T * F∂F
end
@inline function blkprice_value_and_partials_branch_free(F0, K, r, T, σ, FlagIsCall = true)
    inv_cv = BranchFreeMath.exp(-r * T)
    B, ∂F, ∂K, ∂T, ∂σ = blprice_and_sensitivities_branch_free(F0, K, T, σ, FlagIsCall)
    Price = B * inv_cv
    return Price, ∂F * inv_cv, ∂K * inv_cv, -T * Price, muladd(∂T, inv_cv, -r * Price), ∂σ * inv_cv
end
@inline function blsimpv_value_and_partials_branch_free(S0, K, r, T, Price, d, FlagIsCall = true, xtol::Real = default_xtol(blsimpv, S0, K, r, T, Price, d), n_iter_max::Integer = 4)
    cv = BranchFreeMath.exp(r * T)
    σ = blimpv_branch_free(S0 * cv * BranchFreeMath.exp(-d * T), K, T, Price * cv, FlagIsCall, xtol, n_iter_max)
    return (σ, blsimpv_partials_branch_free(σ, S0, K, r, T, Price, d, FlagIsCall)...)
end
@inline function blkimpv_value_and_partials_branch_free(F0, K, r, T, Price, FlagIsCall = true, xtol::Real = default_xtol(blkimpv, F0, K, r, T, Price), n_iter_max::Integer = 4)
    σ = blimpv_branch_free(F0, K, T, Price * BranchFreeMath.exp(r * T), FlagIsCall, xtol, n_iter_max)
    return (σ, blkimpv_partials_branch_free(σ, F0, K, r, T, Price, FlagIsCall)...)
end

# partials_at_value of stage 05 with the branch-free functions: the partials given the value, those of an implied
# volatility without the solve (the sensitivities of the Black formula at σ), those of a price computed again
@inline blsprice_partials_branch_free(Price, args::Vararg{Any, N}) where {N} = Base.tail(blsprice_value_and_partials_branch_free(args...))
@inline blkprice_partials_branch_free(Price, args::Vararg{Any, N}) where {N} = Base.tail(blkprice_value_and_partials_branch_free(args...))
@inline function blsimpv_partials_branch_free(σ, S0, K, r, T, Price, d, FlagIsCall = true, xtol::Real = 0, n_iter_max::Integer = 4)
    cv = BranchFreeMath.exp(r * T)
    F = S0 * cv * BranchFreeMath.exp(-d * T)
    adj_price = Price * cv
    ∂F, ∂K, ∂T, ∂price = blimpv_sensitivities_branch_free(F, K, T, σ, FlagIsCall)
    F∂F = F * ∂F
    P∂P = adj_price * ∂price
    return F∂F / S0, ∂K, T * (F∂F + P∂P), muladd(r - d, F∂F, muladd(r, P∂P, ∂T)), ∂price * cv, -T * F∂F
end
@inline function blkimpv_partials_branch_free(σ, F0, K, r, T, Price, FlagIsCall = true, xtol::Real = 0, n_iter_max::Integer = 4)
    cv = BranchFreeMath.exp(r * T)
    adj_price = Price * cv
    ∂F, ∂K, ∂T, ∂price = blimpv_sensitivities_branch_free(F0, K, T, σ, FlagIsCall)
    P∂P = adj_price * ∂price
    return ∂F, ∂K, T * P∂P, muladd(r, P∂P, ∂T), ∂price * cv
end

# broadcast_value_and_partials.(f, args...), which the broadcast rules of stage 05 (Zygote) evaluate: the branch-free
# version under the conditions of the broadcast of f, otherwise the scalar one, which throws the errors of f
for (f, f_vp, f_valid) in ((:blsprice, :blsprice_value_and_partials_branch_free, :blsprice_valid), (:blkprice, :blkprice_value_and_partials_branch_free, :blkprice_valid), (:blsimpv, :blsimpv_value_and_partials_branch_free, :blsimpv_valid), (:blkimpv, :blkimpv_value_and_partials_branch_free, :blkimpv_valid))
    @eval @inline function Broadcast.broadcasted(::typeof(broadcast_value_and_partials), ::typeof($f), arg1, args::Vararg{Any, N}) where {N}
        args′ = plain_arguments((arg1, args...))
        style = Broadcast.combine_styles(args′...)
        use_branch_free(style, $f_valid, args′) && return Broadcast.broadcasted(style, $f_vp, args′...)
        return Broadcast.broadcasted(style, broadcast_value_and_partials, Ref($f), args′...)
    end
end

# Enzyme and Mooncake differentiate a broadcast element by element, a rule per element, without SIMD. A broadcast of an
# ElementFunction over numbers and arrays, top-level or fused into another broadcast (preprocess), is materialized by
# branch_free_broadcast instead, whose rules (here and in the Enzyme extension) evaluate the values and the partials in
# one vectorized pass (broadcast_value_and_partials, the scalar ones for an invalid element) and multiply the partials
# by the (co)tangents.
const BranchFreeElementFunction = Union{typeof(blsprice_branch_free), typeof(blkprice_branch_free), typeof(blsimpv_branch_free), typeof(blkimpv_branch_free)}
const PlainArgument = Union{BranchFreeNumber, Array{<:BranchFreeNumber}}
# One call, whatever the choice: the branch on it inside a function with rules, which Enzyme never differentiates (a
# branch here, a rule on one side and a loop on the other, failed with Enzyme), the arguments, constant and active
# arrays together, never in a broadcast passed by reference (@inline; Enzyme asked for runtime activity there)
# A nested broadcast as an argument: element by element, through Base's materialize of the broadcast with Nothing axes,
# which Enzyme rewrites into its own loop (copy(bc) here asked for runtime activity)
@inline function Broadcast.materialize(bc::Broadcast.Broadcasted{Style, <:Tuple, <:ElementFunction}) where {Style <: Broadcast.DefaultArrayStyle{1}}
    bc.args isa Tuple{Vararg{PlainArgument}} && return branch_free_broadcast(bc.f, bc.args...)
    return Broadcast.materialize(Broadcast.Broadcasted{Style}(bc.f, bc.args))
end
branch_free_broadcast(f::F, args::Vararg{Any, N}) where {F, N} = copy(Broadcast.instantiate(Broadcast.broadcasted(Broadcast.combine_styles(args...), f, args...)))
# the broadcast of the function an ElementFunction chose; its rules are those below, whose values and partials
# (broadcast_value_and_partials) are under the same check: the scalar ones, and their errors, for an invalid element
function branch_free_broadcast(e::ElementFunction, args::Vararg{Any, N}) where {N}
    e.vectorized && return branch_free_broadcast(e.branch_free, args...)
    return branch_free_broadcast(e.scalar, args...)
end

n_inputs(::Union{typeof(blsprice_branch_free), typeof(blsimpv_branch_free)}) = 6
n_inputs(::Union{typeof(blkprice_branch_free), typeof(blkimpv_branch_free)}) = 5
n_inputs(e::ElementFunction) = n_inputs(e.branch_free)
# The rules below store no partial (#99): the forward pass computes the values, the broadcast itself; the pullback
# computes the partials at the values again, in one pass over the elements that writes the cotangents (an array per
# array argument, a sum per number); forward mode writes the values and the tangents in one pass. The partials of the
# path the broadcast took: branch-free when vectorized, otherwise those of the scalar functions (stage 05).
value_and_partials_branch_free(::typeof(blsprice_branch_free)) = blsprice_value_and_partials_branch_free
value_and_partials_branch_free(::typeof(blkprice_branch_free)) = blkprice_value_and_partials_branch_free
value_and_partials_branch_free(::typeof(blsimpv_branch_free)) = blsimpv_value_and_partials_branch_free
value_and_partials_branch_free(::typeof(blkimpv_branch_free)) = blkimpv_value_and_partials_branch_free
partials_branch_free(::typeof(blsprice_branch_free)) = blsprice_partials_branch_free
partials_branch_free(::typeof(blkprice_branch_free)) = blkprice_partials_branch_free
partials_branch_free(::typeof(blsimpv_branch_free)) = blsimpv_partials_branch_free
partials_branch_free(::typeof(blkimpv_branch_free)) = blkimpv_partials_branch_free
# the scalar ones as functions of the arguments of a broadcast
struct ScalarValueAndPartials{F} <: Function
    f::F
end
@inline (vp::ScalarValueAndPartials)(args::Vararg{Any, N}) where {N} = broadcast_value_and_partials(vp.f, args...)
struct ScalarPartials{F} <: Function
    f::F
end
@inline (p::ScalarPartials)(value, args::Vararg{Any, N}) where {N} = broadcast_partials(p.f, value, args...)

# the arguments with a derivative: floating point numbers and arrays of them
has_derivative(x) = eltype(x) <: AbstractFloat
# the tangent of a broadcast: Σᵢ ∂ᵢ dxᵢ, the zero tangents as `false` (a strong zero), of the type of the value when
# no argument is differentiated
@inline tangent_sum(result, dxs::Vararg{Any, N}) where {N} = +(zero(first(result)), ntuple(i -> dxs[i] * result[i+1], Val(N))...)
# the cotangent of an argument of a broadcast, summed over the dimensions it was broadcast along, of its type
of_type(x::Number, g) = convert(typeof(x), g)
of_type(x::AbstractArray, g) = eltype(g) === eltype(x) ? g : convert(Array{eltype(x)}, g)

# Whether the single passes apply: a one-dimensional broadcast, not empty, every array (arguments, tangents,
# cotangent) with its axes. Otherwise, with an argument broadcast along the vector (an array of length 1), the partials
# are computed as an array, summed for that argument.
single_pass(ax, arrays) = length(ax) == 1 && !isempty(only(ax)) && all(x -> !(x isa AbstractArray) || axes(x) == ax, arrays)
flatten_tuples(::Tuple{}) = ()
flatten_tuples(t::Tuple) = (first(t)..., flatten_tuples(Base.tail(t))...)
@inline write!(::Nothing, w, i, ::Val) = nothing
@inline write!(dx::AbstractArray, w, i, ::Val{false}) = (@inbounds dx[i] = w; nothing)
@inline write!(dx::AbstractArray, w, i, ::Val{true}) = (@inbounds dx[i] += w; nothing)

"""
    accumulate_cotangents!(dxs, add, f, Δ, values, args)

The cotangents of the first `n_inputs(f)` arguments of `branch_free_broadcast(f, args...)`, whose values are `values`,
for the cotangent `Δ` of the values: `Δ` times the partials at the values, computed again. For an argument whose entry
of `dxs` is an array, written into it (added to it if `add` is `Val(true)`); for the others, a sum over the elements,
returned in a tuple (zero for the arrays).
"""
accumulate_cotangents!(dxs, add::Val, f::F, Δ, values, args) where {F} = only(accumulate_lane_cotangents!((dxs,), add, f, (Δ,), values, args))

"""
    accumulate_lane_cotangents!(dxss, add, f, Δs, values, args)

`accumulate_cotangents!` for a batch of reverse passes (Enzyme's width): `Δs` a tuple of cotangents of the values, one
per lane, `dxss` a tuple of the `dxs` of each lane. The partials are computed once per element, for all the lanes (one
pass instead of one per lane, each computing them again). A tuple of the sums of each lane.
"""
function accumulate_lane_cotangents!(dxss, add::Val, e::ElementFunction, Δs, values, args)
    e.vectorized && return accumulate_lane_cotangents!(dxss, add, partials_branch_free(e.branch_free), Δs, values, args, Val(n_inputs(e)))
    return accumulate_lane_cotangents!(dxss, add, ScalarPartials(e.scalar), Δs, values, args, Val(n_inputs(e)))
end
accumulate_lane_cotangents!(dxss, add::Val, f::BranchFreeElementFunction, Δs, values, args) = accumulate_lane_cotangents!(dxss, add, partials_branch_free(f), Δs, values, args, Val(n_inputs(f)))
@inline function partials_at(partials::P, values, args, i) where {P}
    @inbounds value = values[i]
    return partials(value, map(x -> linear_element(x, i), args)...)
end
@inline function weighted(Δ, ps, i)
    @inbounds Δi = Δ[i]
    return map(p -> Δi * p, ps)
end
# The single pass: the partials of an element once, then for every lane a write per array argument and a sum per number
# (dxs[k] === nothing), one variable each (a tuple of sums carried by the loop kept it scalar on Julia 1.10, and so did a
# sum per array argument, or the other branch of accumulate_lane_cotangents! in the same function, on 1.13); the first
# element apart, so that the sums start with the type of the products.
@generated function cotangents_in_one_pass!(dxss::D, add::Val, partials::P, Δs::Tuple, values, args) where {D <: Tuple, P}
    W = fieldcount(D)
    is_number = [[fieldtype(fieldtype(D, b), k) === Nothing for k = 1:fieldcount(fieldtype(D, b))] for b = 1:W]
    s = [[Symbol(:s_, b, :_, k) for k in eachindex(is_number[b])] for b = 1:W]
    w1, w = [Symbol(:w1_, b) for b = 1:W], [Symbol(:w_, b) for b = 1:W]
    first_element, element = Expr[], Expr[]
    for b = 1:W
        push!(first_element, :($(w1[b]) = weighted(Δs[$b], p1, 1)))
        push!(element, :($(w[b]) = weighted(Δs[$b], p, i)))
        for k in eachindex(is_number[b])
            push!(first_element, is_number[b][k] ? :($(s[b][k]) = $(w1[b])[$k]) : :(write!(dxss[$b][$k], $(w1[b])[$k], 1, add)))
            push!(element, is_number[b][k] ? :($(s[b][k]) += $(w[b])[$k]) : :(write!(dxss[$b][$k], $(w[b])[$k], i, add)))
        end
    end
    sums = [Expr(:tuple, (is_number[b][k] ? s[b][k] : :(zero($(w1[b])[$k])) for k in eachindex(is_number[b]))...) for b = 1:W]
    return quote
        p1 = partials_at(partials, values, args, 1)
        $(first_element...)
        @inbounds @simd for i = 2:length(values)
            p = partials_at(partials, values, args, i)
            $(element...)
        end
        return ($(sums...),)
    end
end
function accumulate_lane_cotangents!(dxss, add::Val, partials::P, Δs, values, args, ::Val{N}) where {P, N}
    single_pass(axes(values), (Δs..., args...)) && return cotangents_in_one_pass!(dxss, add, partials, Δs, values, args)
    ps = Broadcast.broadcast(partials, values, args...)
    return map(dxss, Δs) do dxs, Δ
        weighted = Broadcast.broadcast((Δi, p) -> map(pk -> Δi * pk, p), Δ, ps)
        return ntuple(Val(N)) do k
            dx = dxs[k]
            dx === nothing || write_reduced!(dx, reduce_to_argument(args[k], getindex.(weighted, k)), add)
            return sum(getindex.(weighted, k))
        end
    end
end
write_reduced!(dx, g, ::Val{false}) = (dx .= g; nothing)
write_reduced!(dx, g, ::Val{true}) = (dx .+= g; nothing)

"""
    broadcast_values_and_tangents(f, lanes, args)

The values of `branch_free_broadcast(f, args...)` and, for each lane of `lanes` (a tuple of the tangents of the first
`n_inputs(f)` arguments: arrays, numbers, or `false` for none), the tangent Σₖ ∂ₖ dxₖ, in one pass.
"""
function broadcast_values_and_tangents(e::ElementFunction, lanes, args)
    e.vectorized && return values_and_tangents(value_and_partials_branch_free(e.branch_free), lanes, args)
    return values_and_tangents(ScalarValueAndPartials(e.scalar), lanes, args)
end
broadcast_values_and_tangents(f::BranchFreeElementFunction, lanes, args) = values_and_tangents(value_and_partials_branch_free(f), lanes, args)
# One pass for one lane (Mooncake, ChainRules, Enzyme's width 1). With more lanes (Enzyme's batched forward mode, a
# width of 2 to 16) the pass of the values, the partials and every tangent no longer vectorized: two passes instead, the
# values and the partials as tuples (vectorized), then the values and the tangents of every lane from them, in one loop
# (blsimpv over 99 options, 4 lanes: 93-105 μs in one pass, 42 μs in two; #106).
function values_and_tangents(vp::V, lanes::NTuple{W, Any}, args) where {V, W}
    ax = Broadcast.combine_axes(args...)
    if single_pass(ax, (args..., flatten_tuples(lanes)...))
        W == 1 || return values_and_tangents_from(Broadcast.broadcast(vp, args...), lanes, ax)
        first_result = vp(map(x -> linear_element(x, 1), args)...)
        values = similar(Array{typeof(first(first_result))}, ax)
        tangents = map(dxs -> similar(Array{typeof(tangent_sum(first_result, map(dx -> linear_element(dx, 1), dxs)...))}, ax), lanes)
        @inbounds @simd for i in eachindex(values)
            result = vp(map(x -> linear_element(x, i), args)...)
            values[i] = first(result)
            # @inbounds again: a closure is a function of its own, out of the reach of the loop's
            foreach((t, dxs) -> (@inbounds t[i] = tangent_sum(result, map(dx -> linear_element(dx, i), dxs)...)), tangents, lanes)
        end
        return values, tangents
    end
    results = Broadcast.broadcast(vp, args...)
    return first.(results), map(dxs -> tangent_sum.(results, dxs...), lanes)
end
# The values and the tangents of every lane from the values and partials of each element (a tuple)
function values_and_tangents_from(results, lanes, ax)
    first_result = @inbounds results[1]
    values = similar(Array{typeof(first(first_result))}, ax)
    tangents = map(dxs -> similar(Array{typeof(tangent_sum(first_result, map(dx -> linear_element(dx, 1), dxs)...))}, ax), lanes)
    @inbounds @simd for i in eachindex(values)
        result = results[i]
        values[i] = first(result)
        foreach((t, dxs) -> (@inbounds t[i] = tangent_sum(result, map(dx -> linear_element(dx, i), dxs)...)), tangents, lanes)
    end
    return values, tangents
end

function ChainRulesCore.rrule(::typeof(branch_free_broadcast), f::Union{BranchFreeElementFunction, ElementFunction}, args...)
    values = branch_free_broadcast(f, args...)
    function branch_free_broadcast_pullback(Δ)
        Δ = ChainRulesCore.unthunk(Δ)
        Δ isa ChainRulesCore.AbstractZero && return (ChainRulesCore.NoTangent(), ChainRulesCore.NoTangent(), map(_ -> ChainRulesCore.ZeroTangent(), args)...)
        inputs = ntuple(i -> args[i], Val(n_inputs(f)))
        dxs = map(x -> x isa AbstractArray && has_derivative(x) ? similar(x) : nothing, inputs)
        sums = accumulate_cotangents!(dxs, Val(false), f, Δ, values, args)
        dinputs = map((x, dx, s) -> !has_derivative(x) ? ChainRulesCore.NoTangent() : dx === nothing ? of_type(x, s) : dx, inputs, dxs, sums)
        return (ChainRulesCore.NoTangent(), ChainRulesCore.NoTangent(), dinputs..., ntuple(_ -> ChainRulesCore.NoTangent(), Val(length(args) - n_inputs(f)))...)
    end
    return values, branch_free_broadcast_pullback
end
tangent_or_false(::ChainRulesCore.AbstractZero) = false
tangent_or_false(dx) = dx
function ChainRulesCore.frule((_, _, dargs...)::Tuple, ::typeof(branch_free_broadcast), f::Union{BranchFreeElementFunction, ElementFunction}, args...)
    values, (tangent,) = broadcast_values_and_tangents(f, (ntuple(i -> tangent_or_false(dargs[i]), Val(n_inputs(f))),), args)
    return values, tangent
end
