function blimpv_impl(::Type{<:AbstractFloat}, S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
    check_implied_volatility(S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
    return blimpv_lets_be_rational(S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
end
# The domain checks of the implied volatility, a constant for differentiation (src/08_constants/constants.jl)
function check_implied_volatility(S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
    blcheck(S0, K, T)
    check_positive(xtol, "x tolerance must be positive")
    check_positive(n_iter_max, "maximum number of iterations must be positive")
    check_positive(price_d, "Price must be positive")
    # through domain_value, as the other checks: skipped for a traced flag (Reactant)
    upper = ifelse(FlagIsCall, S0, K)
    check_positive(upper - price_d, "Price must be below the spot price (call) or the strike price (put)")
    check_positive(excess_over_lower_bound(S0, K, price_d, FlagIsCall) + price_rounding(price_d) * upper, "Price must not be below the discounted value of the spot minus the strike (call) or of the strike minus the spot (put)")
    return
end
# The price minus its limit for a volatility of zero, F - K for a call and K - F for a put (negative out of the money, where any positive price is above it).
@inline excess_over_lower_bound(S0, K, price_d, FlagIsCall) = price_d - ifelse(FlagIsCall, S0 - K, K - S0)
# The rounding of a price, relative to the spot (call) or the strike (put): a price of blsprice for a small volatility is up to 3 eps below its own limit, and up
# to 6 eps with r T = 5. Within it the volatility is zero, without an error (D-023).
@inline price_rounding(price_d) = 16 * eps(typeof(price_d))
ChainRulesCore.@non_differentiable check_implied_volatility(::Any, ::Any, ::Any, ::Any, ::Any, ::Any, ::Any)

# Complex inputs: blprice(σ) = price has many complex roots σ. This returns the analytic continuation of the
# real implied volatility (the root used by the complex step approximation): Newton in the complex plane,
# σ ← σ + (price - blprice(σ)) / vega(σ), started from the implied volatility of the real parts.
# Newton converges quadratically, in one or two steps for complex step perturbations. In Float32 the rounding of the
# price can keep the steps above the tolerance (a cycle of a few ulps: a complex rate, #94): a step that no longer
# shrinks, within √eps, is that noise floor, and the iterate is returned.
function blimpv_impl(::Type{<:Complex}, S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
    σ = complex(blimpv(real(S0), real(K), real(T), real(price_d), FlagIsCall, xtol, n_iter_max))
    max_iter = 100
    # floor for a tolerance passed below the precision of the type (the defaults are already above it)
    R = real(typeof(σ))
    tol = max(xtol, 8 * eps(R))
    previous_step = R(Inf)
    for _ = 1:max_iter
        Δ = (price_d - blprice_impl(S0, K, T, σ, FlagIsCall)) / blvega_impl(S0, K, T, σ)
        σ += Δ
        step = abs(Δ)
        (step <= tol * abs(σ)) | ((step >= previous_step) & (step <= sqrt(eps(R)) * abs(σ))) && return σ
        previous_step = step
    end
    throw(DomainError(price_d, "Newton for the complex implied volatility did not converge in $max_iter iterations, the imaginary parts may be too large"))
end

# The first-order implied volatility of the forward-mode dual numbers (ForwardDiff, DualNumbers, Mooncake's NDual): σ is
# solved on the values, and σ + (price - blprice(σ)) / vega carries the first derivatives (implicit function theorem).
# Each extension declares its primal_value and lower_level, and points its blimpv_impl here (#81), and blimpv_of_values if they can be nested.
# "The values": the arguments without the outermost level of derivatives of the four together. An argument that does not
# have that level keeps the levels it has, nested in it: in the derivative in σ (inner) of a derivative in S0 (outer) the
# price has both and S0 the outer one only. primal_value of each argument took a level from S0 too, and vega lost its
# derivative in S0: a wrong mixed second derivative, without an error (D-017).
function blimpv_first_order(S0, K, T, price, FlagIsCall, xtol, n_iter_max)
    V = typeof(lower_level(zero(promote_type(typeof(S0), typeof(K), typeof(T), typeof(price)))))
    S0_v, K_v, T_v = value_in(V, S0), value_in(V, K), value_in(V, T)
    σ = blimpv_of_values(V, S0_v, K_v, T_v, value_in(V, price), FlagIsCall, xtol, n_iter_max)
    return σ + blprice_diff_impl(S0, K, T, σ, price, FlagIsCall) / blvega_impl(S0_v, K_v, T_v, σ)
end
# The implied volatility of the values, of common type V: blimpv, which has the rules of the AD backends. The extension for ForwardDiff
# sends its dual numbers (nested ones) straight to blimpv_first_order: through blimpv Julia 1.10 resolves the next level at run time only, which a GPU kernel cannot do
# (FinancialCalibrator.jl#100).
blimpv_of_values(::Type, S0, K, T, price, FlagIsCall, xtol, n_iter_max) = blimpv(S0, K, T, price, FlagIsCall, xtol, n_iter_max)
# x if its type is within V, else without its outermost level (known from the types). lower_level, not primal_value, which is a
# constant for Enzyme and Mooncake: σ and vega then lost the derivatives that these take, and the second derivative was
# wrong without an error (D-021).
value_in(::Type{V}, x) where {V} = promote_type(typeof(x), V) === V ? x : lower_level(x)

# Dispatch on the common type of the inputs: blimpv_impl(::Type{<:AbstractFloat}, ...) solves with Let's Be Rational,
# the other methods (complex numbers here, number types of the extensions) reduce to it.
function blimpv(S0::num1, K::num2, T::num4, Price::num5, FlagIsCall, xtol::Real, n_iter_max::Integer) where {num1, num2, num4, num5}
    call_put_sign(FlagIsCall) # the type check of the flag (Let's Be Rational only selects with it)
    return blimpv_impl(promote_type(num1, num2, num4, num5), S0, K, T, Price, FlagIsCall, xtol, n_iter_max)
end

# Default relative tolerance of the Newton iteration for complex inputs: that of the function (blsimpv or blkimpv) when the
# inputs are in Float64 or wider (BigFloat, ...), 8 ulps for Float32 and Float16 inputs, which cannot resolve steps of
# 1e-14. From the function and the types of the inputs only: no argument has a derivative (src/08_constants/constants.jl).
base_float_type(::Type{T}) where {T <: AbstractFloat} = T
base_float_type(::Type{Complex{T}}) where {T} = base_float_type(T)
base_float_type(::Type) = Float64
default_xtol_for(::Type{T}, f) where {T <: Union{Float16, Float32}} = 8 * eps(T)
default_xtol_for(::Type, f) = float64_xtol(f)
default_xtol(f::F, args...) where {F} = default_xtol_for(promote_type(map(x -> base_float_type(typeof(x)), args)...), f)
function blsimpv end
function blkimpv end
float64_xtol(::typeof(blsimpv)) = 100 * eps(Float64)
float64_xtol(::typeof(blkimpv)) = 1e-14
ChainRulesCore.@non_differentiable default_xtol(::Any...)

"""
    blsimpv(S0, K, r, T, Price, d, FlagIsCall = true, xtol = 100eps(Float64), n_iter_max = 4)

Implied volatility of a European option in the Black and Scholes model: the `σ` such that
`blsprice(S0, K, r, T, σ, d, FlagIsCall) == Price`.

It is computed with the 2024 version of Peter Jäckel's
[Let's Be Rational](http://www.jaeckel.org/LetsBeRational.pdf), accurate to the attainable machine precision for any
moneyness, maturity and volatility.

# Arguments
- `S0`: spot price of the underlying.
- `K`: strike price.
- `r`: continuously compounded zero rate.
- `T`: time to maturity, in years.
- `Price`: price of the option. Must be positive, below the discounted spot (call) or strike (put), and not below the
  price for a volatility of zero: otherwise no volatility gives it, and the result is a `DomainError`.
- `d`: continuously compounded dividend yield of the underlying.
- `FlagIsCall`: `true` for a call, `false` for a put.
- `xtol`: relative tolerance of the Newton iteration that computes the implied volatility of complex inputs: it stops
  when a step is smaller than `xtol` times the volatility. It is not used for real inputs, nor for dual numbers and
  Taylor series, whose implied volatility is computed from the one of their real values. Must be positive. The
  default is `100eps(Float64)`, or `8eps` of the element type when the inputs are in `Float32` or `Float16`, which
  cannot resolve smaller steps.
- `n_iter_max`: maximum number of Householder iterations of Let's Be Rational, for real inputs and for the real
  values of the other number types. Two are enough for any input in `Float64`; more refine the result for wider types
  such as `BigFloat`. Must be positive.

# Example
```jldoctest
julia> price = blsprice(10.0, 10.0, 0.01, 2.0, 0.2, 0.01);

julia> blsimpv(10.0, 10.0, 0.01, 2.0, price, 0.01)
0.20000000000000015
```

See also [`blkimpv`](@ref), [`blsprice`](@ref).
"""
function blsimpv(S0, K, r, T, Price, d, FlagIsCall = true, xtol::Real = default_xtol(blsimpv, S0, K, r, T, Price, d), n_iter_max::Integer = 4)
    cv = exp(r * T)
    cv2 = exp(-d * T)
    adj_S0 = S0 * cv * cv2
    adj_price = Price * cv
    σ = blimpv(adj_S0, K, T, adj_price, FlagIsCall, xtol, n_iter_max)
    return σ
end

"""
    blkimpv(F0, K, r, T, Price, FlagIsCall = true, xtol = 1e-14, n_iter_max = 4)

Implied volatility of a European option on a forward in the Black model: the `σ` such that
`blkprice(F0, K, r, T, σ, FlagIsCall) == Price`, computed as in [`blsimpv`](@ref).

# Arguments
- `F0`: forward price of the underlying.
- `K`: strike price.
- `r`: continuously compounded zero rate.
- `T`: time to maturity, in years.
- `Price`: price of the option, between the same bounds as in [`blsimpv`](@ref).
- `FlagIsCall`: `true` for a call, `false` for a put.
- `xtol`: relative tolerance of the Newton iteration for complex inputs, not used for the other number types (see
  [`blsimpv`](@ref)). Must be positive. The default is `1e-14`, or `8eps` of the element type when the inputs are in
  `Float32` or `Float16`.
- `n_iter_max`: maximum number of Householder iterations of Let's Be Rational (see [`blsimpv`](@ref)). Must be
  positive.

# Example
```jldoctest
julia> price = blkprice(10.0, 10.0, 0.01, 2.0, 0.2);

julia> blkimpv(10.0, 10.0, 0.01, 2.0, price)
0.1999999999999999
```

See also [`blsimpv`](@ref), [`blkprice`](@ref).
"""
function blkimpv(F0, K, r, T, Price, FlagIsCall = true, xtol::Real = default_xtol(blkimpv, F0, K, r, T, Price), n_iter_max::Integer = 4)
    adj_price = Price * exp(r * T)
    σ = blimpv(F0, K, T, adj_price, FlagIsCall, xtol, n_iter_max)
    return σ
end

import ChainRulesCore: rrule, frule, NoTangent

function blprice_diff_impl(S0, K, T, σ, price_d, FlagIsCall)
    return price_d - blprice_impl(S0, K, T, σ, FlagIsCall)
end

# Sensitivities of σ = blimpv(S0, K, T, price_d) via the implicit function theorem:
# dσ/dθ = -(∂P/∂θ) / vega, with closed-form partials of blprice_impl.
function blimpv_sensitivities(S0, K, T, σ, FlagIsCall)
    _, der_S0, der_K, _, vega = blprice_and_sensitivities(S0, K, T, σ, FlagIsCall)
    inv_vega = inv(vega)
    minus_inv_vega = -inv_vega
    return der_S0 * minus_inv_vega, der_K * minus_inv_vega, -σ / (two_internal * T), inv_vega
end

# Implied volatility of truncated Taylor polynomials (TaylorSeries and TaylorDiff extensions). σ(t) is only
# defined implicitly by blprice(σ(t)) = price(t), so its coefficients come from Newton on the whole series,
# σ ← σ + (price - blprice(σ)) / vega(σ), started from σ, the implied volatility of the constant terms.
# This is exact, not an approximation: the error of the start is O(t) and each step squares it, so after
# m steps it is O(t^(2^m)), beyond the truncation order once 2^m > order. Hence the fixed number of steps
# and no convergence check; only rounding and the accuracy of the constant term (xtol) remain.
# Solving one coefficient at a time with the constant vega is equivalent but needs `order` steps.
function blimpv_series_newton(σ, S0, K, T, price_d, FlagIsCall, order::Integer)
    for _ = 1:ceil(Int, log2(order+1))
        σ += (price_d - blprice_impl(S0, K, T, σ, FlagIsCall)) / blvega_impl(S0, K, T, σ)
    end
    return σ
end

# blimpv for the vectorized broadcasts of stage 06 (D-012): the branch-free Let's Be Rational of
# financial_lets_be_rational_branch_free.jl, with the same arguments and rules. No check: the broadcast checks every
# element first. xtol is not used (as for real inputs of blimpv).
@inline blimpv_branch_free(S0, K, T, price_d, FlagIsCall, xtol, n_iter_max) = LetsBeRationalBranchFree.blimpv(S0, K, T, price_d, FlagIsCall, n_iter_max)
# blimpv_sensitivities (below) with BranchFreeMath, for the rules of whole broadcasts (stage 06)
@inline function blimpv_sensitivities_branch_free(S0, K, T, σ, FlagIsCall)
    _, der_S0, der_K, _, vega = blprice_and_sensitivities_branch_free(S0, K, T, σ, FlagIsCall)
    inv_vega = inv(vega)
    return -der_S0 * inv_vega, -der_K * inv_vega, -σ / (two_internal * T), inv_vega
end

# The rules of blimpv_branch_free are those of blimpv, value included: a rule runs one element at a time, without SIMD,
# where the branch-free solver, which evaluates every branch, costs about 3× the scalar one (D-012)
for f in (:blimpv, :blimpv_branch_free)
    @eval function rrule(::typeof($f), S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
        σ = blimpv(S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
        function update_pullback(slice)
            der_S0, der_K, der_T, der_price = blimpv_sensitivities(S0, K, T, σ, FlagIsCall)
            return NoTangent(), slice * der_S0, slice * der_K, slice * der_T, slice * der_price, NoTangent(), NoTangent(), NoTangent()
        end
        return σ, update_pullback
    end

    @eval function frule((_, dS, dK, dT, dprice, _, _, _)::Tuple, ::typeof($f), S0, K, T, price_d, FlagIsCall::Bool, xtol, n_iter_max::Integer)
        σ = blimpv(S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
        der_S0, der_K, der_T, der_price = blimpv_sensitivities(S0, K, T, σ, FlagIsCall)
        return σ, muladd(dS, der_S0, muladd(dK, der_K, muladd(dT, der_T, dprice * der_price)))
    end
end
