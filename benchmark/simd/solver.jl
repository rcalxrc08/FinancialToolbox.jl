# Let's Be Rational restructured for vectorized broadcasts (#95): one Householder step shared by every branch. Included by
# variants.jl (solver = true) into a variant module, after the package source, whose helpers it reuses (with selects for
# @lbr_branch). __STEPS__ is replaced by the number of unrolled steps.
#
# The branches of the solver differ in the objective of the iteration (1/ln b in the lowest branch, b in the middle
# ones, ln(b_max - b) in the complementary one) and in the initial guess, not in the special functions they need: a
# step evaluates erfcx at two points at most (region III of b: q₁ and q₂; the complementary b̄: -q₁ and q₂; the small-t
# expansion of region II: -h/√2 and nothing else) and one log (ln b in the lowest branch, ln(β̄/b̄) in the complementary
# one). So every step computes erfcx(|q|) and exp(-q²) twice, at points chosen per option, builds the erfc and erfcx of
# Cody's forms from them, and selects the objective; the initial guesses evaluate one inverse normal cdf, shared by the
# lowest and highest branches.

# erfc(q) and erfcx(q) from one erfcx(|q|) and one exp(-q²) (with the rounding error of q²)
@inline function erfc_and_erfcx(q::T) where {T}
    a = abs(q)
    c = erfcx_positive(a)
    s = a * a
    ex = exp_minus(s)
    e = fma(ex, fma(-a, a, s), ex)
    erfc_q = ifelse(q < 0, 2 - c * e, c * e)
    erfcx_q = ifelse(q < 0, 2 / e - c, c)
    return erfc_q, erfcx_q
end

# Yprime(h) with erfcx(-h/√2) given (the same three formulas)
@inline function Yprime_given_erfcx(h, erfcx_minus_h_over_sqrt2)
    exact = @muladd 1 + h * sqrthalfπ * erfcx_minus_h_over_sqrt2
    middle = rational_function(-h, (1.0000000000594317229, 6.1911449879694112749E-1, 2.2180844736576013957E-1, 4.5650900351352987865E-2, 5.545521007735379052E-3, 3.0717392274913902347E-4, 4.2766597835908713583E-8, -8.4592436406580605619E-10), (1, 1.8724286369589162071, 1.5685497236077651429, 7.6576489836589035112E-1, 2.3677701403094640361E-1, 4.6762548903194957675E-2, 5.5290453576936595892E-3, 3.0822020417927147113E-4))
    large = Yprime_for_large_h(inv(square(h)))
    return ifelse(h < -4, large, ifelse(h <= -typed_literal(h, CODY_THRESHOLD), middle, exact))
end

# small_t_expansion_of_scaled_normalised_black with Y'(h) given
@muladd function small_t_expansion_given_Yprime(h, t, a)
    h² = square(h)
    t² = square(t)
    B0 = 2 * a
    B1 = (-1 + a * (3 + h²)) / 3
    B2 = (-7 - h² + a * (15 + h² * (10 + h²))) / 60
    B3 = (-57 + (-18 - h²) * h² + a * (105 + h² * (105 + h² * (21 + h²)))) / 2520
    B4 = (-561 + h² * (-285 + (-33 - h²) * h²) + a * (945 + h² * (1260 + h² * (378 + h² * (36 + h²))))) / 181440
    B5 = (-6555 + h² * (-4680 + h² * (-840 + (-52 - h²) * h²)) + a * (10395 + h² * (17325 + h² * (6930 + h² * (990 + h² * (55 + h²)))))) / 19958400
    B6 = (-89055 + h² * (-82845 + h² * (-20370 + h² * (-1926 + (-75 - h²) * h²))) + a * (135135 + h² * (270270 + h² * (135135 + h² * (25740 + h² * (2145 + h² * (78 + h²))))))) / 3113510400
    return t * (B0 + t² * (B1 + t² * (B2 + t² * (B3 + t² * (B4 + t² * (B5 + B6 * t²))))))
end

# One Householder step of every branch, the branch selected per option: lowest (objective 1/ln b - 1/ln β),
# complementary (ln β̄ - ln b̄), otherwise middle (b - β)
@muladd function shared_step(s, x, β, β_bar, b_max, ln_β, inv_ln_β, lowest, complementary)
    h = x / s
    t = s / 2
    h² = square(h)
    h²_plus_t² = h² + square(t)
    E = exp(-h²_plus_t² / 2) # √(2π)·b'
    q₁ = -(invsqrt2 * (h + t))
    q₂ = -(invsqrt2 * (h - t))
    region_I = is_region_I(x, s)
    region_II = !region_I & is_region_II(x, s)
    # the two erfcx of the step: q₁ (region III), -q₁ = (t + h)/√2 (complementary), -h/√2 (region II); and q₂
    erfc_a, erfcx_a = erfc_and_erfcx(ifelse(complementary, -q₁, ifelse(region_II, -(invsqrt2 * h), q₁)))
    erfc_b, erfcx_b = erfc_and_erfcx(q₂)
    # region III, Cody's forms (normalised_black_with_optimal_use_of_codys_functions, scaled_normalised_black_region_III)
    threshold = typed_literal(q₁, CODY_THRESHOLD)
    two_b = ifelse(q₁ < threshold, ifelse(q₂ < threshold, b_max * erfc_a - erfc_b / b_max, b_max * erfc_a - E * erfcx_b), ifelse(q₂ < threshold, E * erfcx_a - erfc_b / b_max, E * (erfcx_a - erfcx_b)))
    b_III = max(two_b / 2, zero(two_b))
    bx_III = ifelse((q₁ >= threshold) & (q₂ >= threshold), max(sqrthalfπ * (erfcx_a - erfcx_b), zero(q₁)), b_III * sqrt2π / E)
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
    x²_over_s³ = h² / s
    b_h₂ = x²_over_s³ - s / 4
    c = 3 * (x²_over_s³ / s)
    b_h₃ = square(b_h₂) - c - 1 // 4
    # middle
    newton_m = (β - b) * sqrt2π / E
    step_m = newton_m * householder3_factor(newton_m, b_h₂, b_h₃)
    # lowest
    ln_b = L - (log2π + h²_plus_t²) / 2
    bpob = inv(bx)
    newton_l = (ln_β - ln_b) * ln_b * inv_ln_β * bx
    λ = inv(ln_b)
    otλ = 1 + 2 * λ
    h₂_l = b_h₂ - bpob * otλ
    sq_bpob = square(bpob)
    bppob = b_h₂ * bpob
    μ = 6 * λ * (1 + λ)
    h₃_l = b_h₃ + sq_bpob * (2 + μ) - bppob * 3 * otλ
    step_l = ifelse(x < -190, newton_l * householder4_factor(newton_l, h₂_l, h₃_l, lowest_branch_h4(s, λ, otλ, μ, c, bpob, sq_bpob, bppob, b_h₂, b_h₃)), newton_l * householder3_factor(newton_l, h₂_l, h₃_l))
    # complementary
    newton_c = -L / gp
    h₂_c = b_h₂ + gp
    h₃_c = b_h₃ + gp * (2 * gp + 3 * b_h₂)
    step_c = ifelse(x < -580, newton_c * householder4_factor(newton_c, h₂_c, h₃_c, complementary_branch_h4(s, c, gp, b_h₂, b_h₃)), newton_c * householder3_factor(newton_c, h₂_c, h₃_c))
    return ifelse(lowest, step_l, ifelse(complementary, step_c, step_m))
end

@muladd function lets_be_rational_shared_step(β, x, N)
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
    complementary = !below_b_c & !(β <= b_u) & (β > b_max / 2)
    # initial guesses. Lowest: rational cubic interpolation of the lower map, then its inverse
    f_l, fp_l, fpp_l = compute_f_lower_map_and_first_two_derivatives(x, s_l)
    r_ll = convex_rational_cubic_control_parameter_to_fit_second_derivative_at_right_side(zero_typed, b_l, zero_typed, f_l, one_typed, fp_l, fpp_l, true)
    f_lowest = rational_cubic_interpolation(β, zero_typed, b_l, zero_typed, f_l, one_typed, fp_l, r_ll)
    f_lowest = ifelse(!(f_lowest > 0), lowest_quadratic_interpolation(β / b_l, f_l, b_l), f_lowest)
    # highest: the same with the upper map
    f_u, fp_u, fpp_u = compute_f_upper_map_and_first_two_derivatives(x, s_u)
    sqrt_dbl_max = sqrt(dbl_max(zero_typed))
    f_highest = ifelse((fpp_u > -sqrt_dbl_max) & (fpp_u < sqrt_dbl_max), highest_interpolation(β, b_u, b_max, f_u, fp_u, fpp_u, zero_typed), -dbl_max(zero_typed))
    f_highest = ifelse(f_highest <= 0, highest_quadratic_interpolation(β, b_u, b_max, f_u), f_highest)
    # one inverse normal cdf for both maps (inverse_f_lower_map and inverse_f_upper_map)
    z = inverse_norm_cdf(ifelse(lowest, sqrt3_over_cbrt2π * cbrt(f_lowest / abs(x)), f_highest))
    s_lowest = abs(x / (sqrt3 * z))
    s_highest = -2 * z
    # middle branches: rational cubic interpolation of the inverse
    inv_v_c = sqrt2π / b_max
    inv_v_l = inv_normalised_vega(x, s_l)
    inv_v_u = inv_normalised_vega(x, s_u)
    r_lm = convex_rational_cubic_control_parameter_to_fit_second_derivative_at_right_side(b_l, b_c, s_l, s_c, inv_v_l, inv_v_c, zero_typed, false)
    s_lower_middle = rational_cubic_interpolation(β, b_l, b_c, s_l, s_c, inv_v_l, inv_v_c, r_lm)
    r_um = convex_rational_cubic_control_parameter_to_fit_second_derivative_at_left_side(b_c, b_u, s_c, s_u, inv_v_c, inv_v_u, zero_typed, false)
    s_upper_middle = rational_cubic_interpolation(β, b_c, b_u, s_c, s_u, inv_v_c, inv_v_u, r_um)
    s = ifelse(lowest, s_lowest, ifelse(lower_middle, s_lower_middle, ifelse(upper_middle, s_upper_middle, s_highest)))
    # iterations, unrolled: a step is kept only while not converged (householder_iterations)
    β_bar = b_max - β
    ln_β = log(β)
    inv_ln_β = inv(ln_β)
    converged = false
    Base.Cartesian.@nexprs __STEPS__ i -> begin
        ds = shared_step(s, x, β, β_bar, b_max, ln_β, inv_ln_β, lowest, complementary)
        s_next = s + ds
        active = !converged & (i <= N)
        converged = converged | (active & !(abs(ds) > tol * s_next))
        s = ifelse(active, s_next, s)
    end
    return ifelse(β <= 0, zero_typed, ifelse(x == 0, sqrt2 * (2 * erfinv(β)), s))
end

# Float32 and Float64 use it; other types keep lets_be_rational
@inline lets_be_rational(β::IEEE, x::IEEE, N) = lets_be_rational_shared_step(β, x, N)
