module FinancialToolboxForwardDiffExt

using ForwardDiff
using ForwardDiff: Dual, value, partials
using MuladdMacro: @muladd
using FinancialToolbox: BranchFreeMath, PrimalValues, blimpv_first_order, use_branch_free, value_and_partials_branch_free, n_inputs, BranchFreeNumber, plain_argument
import FinancialToolbox: blimpv_impl, blimpv_of_values, other_broadcast

PrimalValues.primal_value(x::Dual) = value(x)
PrimalValues.lower_level(x::Dual) = value(x)
# named arguments, not args...: with a splat Julia 1.10 infers Any for nested dual numbers (FinancialCalibrator.jl#100)
blimpv_impl(::Type{<:ForwardDiff.Dual}, S0, K, T, price, FlagIsCall, xtol, n_iter_max) = blimpv_first_order(S0, K, T, price, FlagIsCall, xtol, n_iter_max)
blimpv_of_values(::Type{<:ForwardDiff.Dual}, S0, K, T, price, FlagIsCall, xtol, n_iter_max) = blimpv_first_order(S0, K, T, price, FlagIsCall, xtol, n_iter_max)

# Vectorized broadcasts of dual numbers (#100): a one-dimensional broadcast of blsprice, blkprice, blsimpv or blkimpv
# over numbers and Arrays of Float32/Float64 duals of one tag and one chunk, plain numbers and arrays mixed in, computes
# the values and the partials with the branch-free element functions in one vectorized pass, as the forward rules of
# whole broadcasts do (broadcast_values_and_tangents): the N partials of the duals are its N lanes. The values are
# checked as for plain numbers: with an invalid element, the broadcast of the scalar function on the duals, materialized
# too (one type whatever the values, an Array). Nested duals (a dual of duals: V is not Float32/Float64), several tags or
# chunks, other arrays: the lazy broadcast of the scalar function, as before (known from the types).
const PlainFloat = Union{Float32, Float64}

# The tag and the chunk of such a broadcast's duals, nothing for other arguments: known from their types, a constant
@generated function dual_signature(args::Tuple)
    tags, chunks, ok = Set{Any}(), Set{Int}(), true
    for A in args.parameters
        E = A <: Array ? eltype(A) : A <: AbstractArray ? Nothing : A
        if E <: Dual
            if isconcretetype(E) && E.parameters[2] <: PlainFloat
                push!(tags, E.parameters[1])
                push!(chunks, E.parameters[3])
            else
                ok = false
            end
        elseif !(E <: BranchFreeNumber)
            ok = false
        end
    end
    ok && length(tags) == 1 && length(chunks) == 1 || return nothing
    # as Val, the tag too: a tag may be any constant, for example a symbol, and not only a type
    return (Val(only(tags)), Val(only(chunks)))
end

# A broadcast fused into the call (`blsimpv.(S0, K, r, T, p .* x, d, K .>= S0)`) of duals or of the numbers above,
# evaluated first into an Array (flags as an Array of Bool); other nested broadcasts are left as they are (the eltype is
# inferred: the choice is known at compile time). Inlined, and by materialize, which Enzyme rewrites into a loop of its
# own: a nested broadcast holds a constant array next to a dual, and passed to a call it is stored in memory, where
# Enzyme over ForwardDiff asked for runtime activity (Julia 1.10, and 1.13.5 on CI; #108)
@inline function materialized(bc::Broadcast.Broadcasted)
    Broadcast.combine_eltypes(bc.f, bc.args) <: Union{Dual, BranchFreeNumber} || return bc
    return plain_argument(Broadcast.materialize(bc))
end
# the same over the arguments, by generated code: no call for the arguments that are not broadcasts (see values_of_all)
@generated function materialized_all(args::Tuple)
    exprs = [fieldtype(args, k) <: Broadcast.Broadcasted ? :(materialized(args[$k])) : :(args[$k]) for k = 1:fieldcount(args)]
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, exprs...))
end

# the values of an argument
values_of(x::Dual) = value(x)
values_of(x::Array{<:Dual}) = value.(x)
# The values of all the arguments, by code generated from their types: the plain arguments as they are, with no call.
# Enzyme over ForwardDiff compiled a call of an identity (values_of, materialized) apart, which returned a constant array
# (strikes held as Const) into the tuple next to the active values of the duals: Enzyme asked for runtime activity.
@generated function values_of_all(args::Tuple)
    exprs = map(1:fieldcount(args)) do k
        T = fieldtype(args, k)
        T <: Union{Dual, Array{<:Dual}} ? :(values_of(args[$k])) : :(args[$k])
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, exprs...))
end
# the partials of the i-th element of a dual argument
@inline partials_at(x::Dual, i) = partials(x)
@inline partials_at(x::Array{<:Dual}, i) = partials(@inbounds x[i])
# Σₖ ∂ₖ partials(xₖ) over the dual inputs, unrolled (a sum over all the inputs, with nothing for the plain ones, was not
# inferred: 750 μs for 1000 elements with a chunk of 12)
@generated function dual_partials(result, inputs::I, i) where {I <: Tuple}
    terms = [:(result[$(k+1)] * partials_at(inputs[$k], i)) for k = 1:fieldcount(I) if fieldtype(I, k) <: Union{Dual, Array{<:Dual}}]
    return foldl((a, b) -> :($a + $b), terms)
end

@inline function other_broadcast(style::Broadcast.DefaultArrayStyle{1}, f::F, f_branch_free::G, f_valid::H, args::Tuple) where {F, G, H}
    args′ = materialized_all(args)
    signature = dual_signature(args′)
    signature === nothing && return Broadcast.broadcasted(style, f, args...)
    values = values_of_all(args′)
    use_branch_free(style, f_valid, values) || return Broadcast.materialize(Broadcast.broadcasted(style, f, args′...))
    return dual_broadcast(signature..., f_branch_free, args′, values)
end

# Two passes: the values and the partials with respect to the inputs, vectorized (a tuple per element, as the
# broadcast rules of stage 05), then the duals, Σₖ ∂ₖ partials(xₖ) over the dual inputs. One pass with the N partials as
# lanes (broadcast_values_and_tangents) did not vectorize with a chunk of 12: 2× the scalar broadcast of the duals.
@inline function dual_broadcast(::Val{Tag}, ::Val{N}, f_branch_free::G, args, values) where {Tag, N, G}
    inputs = ntuple(i -> args[i], Val(n_inputs(f_branch_free)))
    results = Broadcast.materialize(Broadcast.broadcasted(Broadcast.combine_styles(values...), value_and_partials_branch_free(f_branch_free), values...))
    duals = similar(results, Dual{Tag, typeof(first(first(results))), N})
    @inbounds for i in eachindex(results)
        result = results[i]
        duals[i] = Dual{Tag}(first(result), dual_partials(result, inputs, i))
    end
    return duals
end

# The functions of the characteristic exponents (#143) on duals of Float32/Float64: the value and the derivative with the branch-free function,
# once, then the partials. Base's formulas on complex duals carry the partials through each step: 1.5 to 5.6 times slower in a broadcast with 3 partials (D-022).
# On the branch cut of log and sqrt they give the side of the plain numbers, where Base's look at the sign of the first partial.
@inline complex_dual(::Val{Tag}, Ω, re, im) where {Tag} = Complex(Dual{Tag}(real(Ω), re), Dual{Tag}(imag(Ω), im))
# the partials of d·z for a complex number d
@inline @muladd scaled_partials(d, re, im) = (real(d) * re - imag(d) * im, imag(d) * re + real(d) * im)
@inline complex_value(z) = Complex(value(real(z)), value(imag(z)))
for f in (:exp, :log, :sqrt)
    @eval begin
        @inline function BranchFreeMath.$f(x::Dual{Tag, V, N}) where {Tag, V <: PlainFloat, N}
            Ω = BranchFreeMath.$f(value(x))
            return Dual{Tag}(Ω, BranchFreeMath.derivative(BranchFreeMath.$f, value(x), Ω) * partials(x))
        end
        @inline function BranchFreeMath.$f(z::Complex{Dual{Tag, V, N}}) where {Tag, V <: PlainFloat, N}
            v = complex_value(z)
            Ω = BranchFreeMath.$f(v)
            return complex_dual(Val(Tag), Ω, scaled_partials(BranchFreeMath.derivative(BranchFreeMath.$f, v, Ω), partials(real(z)), partials(imag(z)))...)
        end
    end
end
# Ω = z/w: dΩ = (dz - Ω dw)/w
@inline function BranchFreeMath.divide(z::Complex{D}, w::Complex{D}) where {Tag, V <: PlainFloat, N, D <: Dual{Tag, V, N}}
    i = BranchFreeMath.divide(one(Complex{V}), complex_value(w))
    Ω = BranchFreeMath.divide(complex_value(z), complex_value(w))
    re, im = scaled_partials(Ω, partials(real(w)), partials(imag(w)))
    return complex_dual(Val(Tag), Ω, scaled_partials(i, partials(real(z)) - re, partials(imag(z)) - im)...)
end
@inline function BranchFreeMath.sincos(x::Dual{Tag, V, N}) where {Tag, V <: PlainFloat, N}
    s, c = BranchFreeMath.sincos(value(x))
    return Dual{Tag}(s, c * partials(x)), Dual{Tag}(c, -s * partials(x))
end

end
