# Let's Be Rational for vectorized broadcasts of Float32 and Float64 (#95, D-012): the source of
# financial_lets_be_rational.jl compiled a second time, in a module of its own, where
#   - every @lbr_branch is a select (both sides are evaluated): a branch per element stops the loop vectorizer;
#   - exp, log, sqrt, cbrt, erfc and erfcx are those of BranchFreeMath: no throw, no ccall;
#   - every function is @inline: a call left in the loop stops the vectorizer;
#   - householder_iterations unrolls its steps, a step kept only while the iteration has not converged;
# and the solver is restructured with one Householder step shared by every branch (shared_step): the branches differ in
# the objective of the iteration and in the initial guess, not in the special functions they need, so a step evaluates
# erfcx twice and log once whatever the branch, where selects over the reference solver would evaluate every branch.
# The initial guesses select the inputs of each piece first and evaluate it once: one map (lower or upper), one rational
# cubic interpolation, one inverse normal cdf, whose rational functions are merged by selecting their coefficients.
# No domain check here: the broadcasts of stage 06 call it only when every element passes the checks of blimpv.
module LetsBeRationalBranchFree

using ..BranchFreeMath: horner, exp, log, sqrt, cbrt, erfc, erfcx, erfc_and_erfcx, erfc_and_erfcx_nonnegative
using ..FinancialToolbox: square, cube
# erf in the constants (BigFloat), erfinv in the reference solver, which this module compiles but never calls
using SpecialFunctions: erf, erfinv

# both sides evaluated, then selected
@inline lbr_if(cond::Bool, a, b) = ifelse(cond, a(), b())
macro lbr_branch(cond, a, b)
    return esc(:($lbr_if($cond, @inline(() -> $a), @inline(() -> $b))))
end

# Householder steps, unrolled: one is enough in Float32 and two in Float64 for any input (test/core/broadcasts.jl), so
# n_iter_max can only lower them. A step is kept only while not converged (as the loop of householder_iterations).
householder_steps(::Float32) = Val(1)
householder_steps(::Float64) = Val(2)
@inline householder_iterations(step, s, N, tol) = unrolled_householder_iterations(step, s, N, tol, false, householder_steps(s))
@inline unrolled_householder_iterations(step, s, N, tol, converged, ::Val{0}) = s
@inline function unrolled_householder_iterations(step, s, N, tol, converged, ::Val{k}) where {k}
    ds = step(s)
    s_next = s + ds
    active = !converged & (N > 0)
    converged = converged | (active & !(abs(ds) > tol * s_next))
    return unrolled_householder_iterations(step, ifelse(active, s_next, s), N - 1, tol, converged, Val(k - 1))
end

# The source of the scalar solver with every function definition @inline (nested includes too)
function inline_definitions(ex)
    Meta.isexpr(ex, :call) && ex.args[1] === :include && return Expr(:call, :include, inline_definitions, ex.args[2:end]...)
    inner = ex
    while Meta.isexpr(inner, :macrocall)
        inner.args[1] === Symbol("@inline") && return ex
        inner = inner.args[end]
    end
    is_definition = Meta.isexpr(inner, :function) || (Meta.isexpr(inner, :(=)) && Meta.isexpr(inner.args[1], (:call, :where)))
    return is_definition ? Expr(:macrocall, Symbol("@inline"), nothing, ex) : ex
end
include(inline_definitions, "financial_lets_be_rational.jl")

## Pieces of the shared step

# Coefficient tuples in the type of x, padded with zeros to n coefficients, and a select between two of them: one
# rational function evaluated instead of two
@inline typed_tuple(x, p, ::Val{n}) where {n} = ntuple(i -> typed_literal(x, i <= length(p) ? p[i] : 0), Val(n))
@inline typed_tuple(x, p) = typed_tuple(x, p, Val(length(p)))
@inline select_tuple(c::Bool, a, b) = map((u, v) -> ifelse(c, u, v), a, b)

# Yprime(h) given erfcx(-h/√2): the two rational functions merged (the large-h one padded to the degrees of the middle one)
@inline @muladd function Yprime_given_erfcx(h, erfcx_minus_h_over_sqrt2)
    exact = 1 + h * sqrthalfπ * erfcx_minus_h_over_sqrt2
    large = h < -4
    v = ifelse(large, inv(square(h)), -h)
    p = select_tuple(large, typed_tuple(h, YPRIME_LARGE[1], Val(8)), typed_tuple(h, YPRIME_MIDDLE[1]))
    q = select_tuple(large, typed_tuple(h, YPRIME_LARGE[2], Val(8)), typed_tuple(h, YPRIME_MIDDLE[2]))
    R = rational_function(v, p, q)
    return ifelse(h <= -typed_literal(h, CODY_THRESHOLD), ifelse(large, v * (1 + v * R), R), exact)
end

# Φ⁻¹(p) given u = p - ½ and the tail probability min(p, 1 - p): the six rational functions of inverse_norm_cdf merged
# into one (the low ones padded to the degree of the midrange numerator), one log
@inline function inverse_norm_cdf_coefficients(x, k, n, mid, r)
    low = select_tuple(r < typed_literal(r, 2.05), typed_tuple(x, INVERSE_NORM_CDF_LOW_A[k], n), typed_tuple(x, INVERSE_NORM_CDF_LOW_B[k], n))
    low = select_tuple(r < typed_literal(r, 3.41), low, typed_tuple(x, INVERSE_NORM_CDF_LOW_C[k], n))
    low = select_tuple(r < typed_literal(r, 6.7), low, typed_tuple(x, INVERSE_NORM_CDF_LOW_D[k], n))
    low = select_tuple(r < typed_literal(r, 12.9), low, typed_tuple(x, INVERSE_NORM_CDF_LOW_E[k], n))
    return select_tuple(mid, typed_tuple(x, INVERSE_NORM_CDF_MIDRANGE[k], n), low)
end
@inline function inverse_norm_cdf_given_tail(u, tail)
    mid = abs(u) < Φ1_minus_half * one(u)
    r = sqrt(-log(tail))
    v = ifelse(mid, (Φ1_minus_half - abs(u)) * (Φ1_minus_half + abs(u)), r)
    R = rational_function(v, inverse_norm_cdf_coefficients(u, 1, Val(7), mid, r), inverse_norm_cdf_coefficients(u, 2, Val(6), mid, r))
    return ifelse(mid, u * R, ifelse(u > 0, -R, R))
end

# The control parameter of the rational cubic interpolation fitting the second derivative at the left side (left) or the
# right side, as convex_rational_cubic_control_parameter_to_fit_second_derivative_at_left_side/right_side
@inline @muladd function convex_rational_cubic_control_parameter(left, x_l, x_r, y_l, y_r, d_l, d_r, second_derivative, prefer_shape_preservation_over_smoothness)
    h = x_r - x_l
    numerator = h * second_derivative / 2 + d_r - d_l
    slope = (y_r - y_l) / h
    r = rational_cubic_control_parameter(numerator, ifelse(left, slope - d_l, d_r - slope))
    return max(r, minimum_rational_cubic_control_parameter(d_l, d_r, slope, prefer_shape_preservation_over_smoothness))
end
@inline pick(lowest, lower_middle, upper_middle, a, b, c, d) = ifelse(lowest, a, ifelse(lower_middle, b, ifelse(upper_middle, c, d)))

# small_t_expansion_of_scaled_normalised_black given Y'(h), the divisions by constants as products by their (rounded)
# reciprocals: a division is the costliest operation of a vectorized step
@inline @muladd function small_t_expansion_given_Yprime(h, t, a)
    h² = square(h)
    t² = square(t)
    B0 = 2 * a
    B1 = (-1 + a * (3 + h²)) * typed_literal(h, 1 / 3)
    B2 = (-7 - h² + a * (15 + h² * (10 + h²))) * typed_literal(h, 1 / 60)
    B3 = (-57 + (-18 - h²) * h² + a * (105 + h² * (105 + h² * (21 + h²)))) * typed_literal(h, 1 / 2520)
    B4 = (-561 + h² * (-285 + (-33 - h²) * h²) + a * (945 + h² * (1260 + h² * (378 + h² * (36 + h²))))) * typed_literal(h, 1 / 181440)
    B5 = (-6555 + h² * (-4680 + h² * (-840 + (-52 - h²) * h²)) + a * (10395 + h² * (17325 + h² * (6930 + h² * (990 + h² * (55 + h²)))))) * typed_literal(h, 1 / 19958400)
    B6 = (-89055 + h² * (-82845 + h² * (-20370 + h² * (-1926 + (-75 - h²) * h²))) + a * (135135 + h² * (270270 + h² * (135135 + h² * (25740 + h² * (2145 + h² * (78 + h²))))))) * typed_literal(h, 1 / 3113510400)
    return t * (B0 + t² * (B1 + t² * (B2 + t² * (B3 + t² * (B4 + t² * (B5 + B6 * t²))))))
end

# householder3_factor, householder4_factor, lowest_branch_h4 and complementary_branch_h4 with products by reciprocals
@inline householder3(n, h₂, h₃) = @muladd (1 + h₂ * n / 2) / (1 + n * (h₂ + h₃ * n * typed_literal(n, 1 / 6)))
@inline householder4(n, h₂, h₃, h₄) = @muladd (1 + n * (h₂ + n * h₃ * typed_literal(n, 1 / 6))) / (1 + n * (3 * h₂ / 2 + n * (square(h₂) / 4 + h₃ * typed_literal(n, 1 / 3) + n * h₄ * typed_literal(n, 1 / 24))))
@inline lowest_h4(inv_s, λ, otλ, μ, c, bpob, sq_bpob, bppob, b_h₂, b_h₃) = @muladd (b_h₂ * (b_h₃ - 1 // 2) - (b_h₂ - 2 * inv_s) * 2 * c) - bpob * (sq_bpob * (6 + λ * (22 + λ * (36 + λ * 24))) - bppob * (12 + 6 * μ)) - bppob * b_h₂ * 3 * otλ - b_h₃ * bpob * 4 * otλ
@inline complementary_h4(inv_s, c, gp, b_h₂, b_h₃) = @muladd (b_h₂ * (b_h₃ - 1 // 2) - (b_h₂ - 2 * inv_s) * 2 * c) + gp * (6 * gp * (gp + 2 * b_h₂) + 3 * square(b_h₂) + 4 * b_h₃)

## The shared step

# One Householder step of every branch, the branch selected per option: lowest (objective 1/ln b - 1/ln β, as
# lowest_branch_step), complementary (ln β̄ - ln b̄, complementary_branch_step), otherwise middle (b - β,
# middle_branch_step). One Householder factor of each order, its inputs selected first; outside b itself, divisions are
# products by reciprocals (1/s, 1/E).
@inline @muladd function shared_step(s, x, β, β_bar, b_max, ln_β, inv_ln_β, lowest, complementary)
    h = x / s
    inv_s = inv(s)
    t = s / 2
    h² = square(h)
    h²_plus_t² = h² + square(t)
    E = exp(-h²_plus_t² / 2) # √(2π)·b'
    inv_E = inv(E)
    q₁ = -(invsqrt2 * (h + t))
    q₂ = -(invsqrt2 * (h - t))
    region_I = is_region_I(x, s)
    region_II = !region_I & is_region_II(x, s)
    # the two erfcx of a step: at q₁ (region III), -q₁ = (t + h)/√2 (complementary) or -h/√2 (region II); at q₂ ≥ 0
    erfc_a, erfcx_a = erfc_and_erfcx(ifelse(complementary, -q₁, ifelse(region_II, -(invsqrt2 * h), q₁)))
    erfc_b, erfcx_b = erfc_and_erfcx_nonnegative(q₂)
    # region III with Cody's forms (normalised_black_with_optimal_use_of_codys_functions, scaled_normalised_black_region_III)
    threshold = typed_literal(q₁, CODY_THRESHOLD)
    two_b = ifelse(q₁ < threshold, ifelse(q₂ < threshold, b_max * erfc_a - erfc_b / b_max, b_max * erfc_a - E * erfcx_b), ifelse(q₂ < threshold, E * erfcx_a - erfc_b / b_max, E * (erfcx_a - erfcx_b)))
    b_III = max(two_b / 2, zero(two_b))
    bx_III = ifelse((q₁ >= threshold) & (q₂ >= threshold), max(sqrthalfπ * (erfcx_a - erfcx_b), zero(q₁)), b_III * sqrt2π * inv_E)
    # regions I and II
    asymptotic = asymptotic_expansion_of_scaled_normalised_black(h, t)
    small_t = small_t_expansion_given_Yprime(h, t, Yprime_given_erfcx(h, erfcx_a))
    bx = ifelse(region_I, asymptotic, ifelse(region_II, small_t, bx_III)) # b/b'
    b = ifelse(region_I | region_II, bx * (invsqrt2π * E), b_III)
    # complementary: b̄ = E·(erfcx((t+h)/√2) + erfcx((t-h)/√2))/2
    erfcx_sum = erfcx_a + erfcx_b
    gp = invsqrt2π * (2 / erfcx_sum) # b'/b̄
    b_bar = E * erfcx_sum / 2
    # one log: ln(b/b') (lowest) or ln(β̄/b̄) (complementary)
    L = log(ifelse(complementary, β_bar / b_bar, bx))
    x²_over_s³ = h² * inv_s
    b_h₂ = x²_over_s³ - s / 4
    c = 3 * (x²_over_s³ * inv_s)
    b_h₃ = square(b_h₂) - c - 1 // 4
    # lowest
    ln_b = L - (log2π + h²_plus_t²) / 2
    bpob = inv(bx)
    λ = inv(ln_b)
    otλ = 1 + 2 * λ
    sq_bpob = square(bpob)
    bppob = b_h₂ * bpob
    μ = 6 * λ * (1 + λ)
    # the Newton step and the ratios h₂, h₃, h₄ of the branch
    newton = ifelse(lowest, (ln_β - ln_b) * ln_b * inv_ln_β * bx, ifelse(complementary, -(L * erfcx_sum * sqrthalfπ), (β - b) * sqrt2π * inv_E))
    h₂ = ifelse(lowest, b_h₂ - bpob * otλ, ifelse(complementary, b_h₂ + gp, b_h₂))
    h₃ = ifelse(lowest, b_h₃ + sq_bpob * (2 + μ) - bppob * 3 * otλ, ifelse(complementary, b_h₃ + gp * (2 * gp + 3 * b_h₂), b_h₃))
    h₄ = ifelse(lowest, lowest_h4(inv_s, λ, otλ, μ, c, bpob, sq_bpob, bppob, b_h₂, b_h₃), complementary_h4(inv_s, c, gp, b_h₂, b_h₃))
    # Householder(4) for extreme moneyness (lowest: x < -190, complementary: x < -580)
    order_4 = ifelse(lowest, x < -190, complementary & (x < -580))
    return newton * ifelse(order_4, householder4(newton, h₂, h₃, h₄), householder3(newton, h₂, h₃))
end

# Normalised implied volatility for an out-of-the-money normalised price β (x ≤ 0), as lets_be_rational
@inline @muladd function lets_be_rational_shared_step(β, x, N)
    zero_typed = zero(β * x)
    one_typed = one(zero_typed)
    b_max = exp(x / 2)
    tol = cbrt(dbl_epsilon(zero_typed))
    sqrt_ax = sqrt(-x)
    s_c = sqrt2 * sqrt_ax
    ome = one_minus_erfcx(sqrt_ax)
    b_c = b_max * ome / 2
    s_l = s_c - ome * sqrthalfπ
    b_l = bl_over_bmax(s_c) * b_max
    s_u = s_c + sqrthalfπ * (2 - ome)
    b_u = bu_over_bmax(s_c) * b_max
    below_b_c = β < b_c
    lowest = below_b_c & (β < b_l)
    lower_middle = below_b_c & !(β < b_l)
    upper_middle = !below_b_c & (β <= b_u)
    highest = !below_b_c & !(β <= b_u)
    complementary = highest & (β > b_max / 2)
    atm = x == 0
    # the lower map at s_l (lowest) or the upper map at s_u (otherwise; used by the highest branch), with one erfc/erfcx
    # and two exp (compute_f_lower_map_and_first_two_derivatives, compute_f_upper_map_and_first_two_derivatives)
    s_m = ifelse(lowest, s_l, s_u)
    ax = abs(x)
    z_m = ax / (sqrt3 * s_m)
    y = square(z_m)
    s2 = square(s_m)
    w = square(x / s_m)
    erfc_m, erfcx_m = erfc_and_erfcx(ifelse(lowest, invsqrt2 * z_m, invsqrt2 * s_m / 2))
    A = exp(ifelse(lowest, -3 * y / 2, w / 2))
    B = exp(s2 / 8)
    f_l = π_over_12sqrt3 * ax * cube(erfcx_m) * A
    fp_l = π * y * square(erfcx_m) * B / 2
    fpp_l = π * y / (12 * s2 * s_m) * erfcx_m * (8 * (sqrt3 * s_m * ax) + (3 * s2 * (s2 - 8) - 8 * square(x)) * (sqrthalfπ * erfcx_m)) * (square(B) / A)
    f_u = erfc_m / 2
    fp_u = -A / 2
    fpp_u = sqrthalfπ * (square(A) * B) * w / s_m
    # one rational cubic interpolation: of f (lowest, highest) or of s (middle branches)
    inv_v_c = sqrt2π / b_max
    inv_v_m = inv_normalised_vega(x, ifelse(lower_middle, s_l, s_u))
    x_l = pick(lowest, lower_middle, upper_middle, zero_typed, b_l, b_c, b_u)
    x_r = pick(lowest, lower_middle, upper_middle, b_l, b_c, b_u, b_max)
    y_l = pick(lowest, lower_middle, upper_middle, zero_typed, s_l, s_c, f_u)
    y_r = pick(lowest, lower_middle, upper_middle, f_l, s_c, s_u, zero_typed)
    d_l = pick(lowest, lower_middle, upper_middle, one_typed, inv_v_m, inv_v_c, fp_u)
    d_r = pick(lowest, lower_middle, upper_middle, fp_l, inv_v_c, inv_v_m, -one_typed / 2)
    second_derivative = ifelse(lowest, fpp_l, ifelse(highest, fpp_u, zero_typed))
    r = convex_rational_cubic_control_parameter(!below_b_c, x_l, x_r, y_l, y_r, d_l, d_r, second_derivative, lowest | highest)
    interpolated = rational_cubic_interpolation(β, x_l, x_r, y_l, y_r, d_l, d_r, r)
    f_lowest = ifelse(!(interpolated > 0), lowest_quadratic_interpolation(β / b_l, f_l, b_l), interpolated)
    sqrt_dbl_max = sqrt(dbl_max(zero_typed))
    f_highest = ifelse((fpp_u > -sqrt_dbl_max) & (fpp_u < sqrt_dbl_max) & !(interpolated <= 0), interpolated, highest_quadratic_interpolation(β, b_u, b_max, f_u))
    # one inverse normal cdf: of the lower map (lowest), of the upper map (highest), at the money (erfinv)
    p = ifelse(atm, (1 + β) / 2, ifelse(lowest, sqrt3_over_cbrt2π * cbrt(f_lowest / ax), f_highest))
    u = ifelse(atm, β / 2, p - 1 // 2)
    z = inverse_norm_cdf_given_tail(u, ifelse(atm, (1 - β) / 2, ifelse(u > 0, 1 - p, p)))
    s_atm = 2 * z
    s = ifelse(lowest, abs(x / (sqrt3 * z)), ifelse(highest, -2 * z, interpolated))
    # the iterations
    β_bar = b_max - β
    ln_β = log(β)
    inv_ln_β = inv(ln_β)
    s = householder_iterations(@inline(s_k -> shared_step(s_k, x, β, β_bar, b_max, ln_β, inv_ln_β, lowest, complementary)), s, N, tol)
    return ifelse(β <= 0, zero_typed, ifelse(atm, s_atm, s))
end

# Implied volatility of an option on a forward (blimpv), as blimpv_lets_be_rational: F, K, T > 0 and
# 0 < price < (F for a call, K for a put) are the caller's checks.
@inline function blimpv(F, K, T, price, FlagIsCall, n_iter_max)
    F, K, T, price = promote(F, K, T, price)
    intrinsic = ifelse(FlagIsCall, F - K, K - F)
    β = ifelse(intrinsic > 0, price - intrinsic, price) / (sqrt(F) * sqrt(K))
    return lets_be_rational_shared_step(β, -abs(log(F / K)), n_iter_max) / sqrt(T)
end

end
