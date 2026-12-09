# Let's Be Rational restructured for vectorized broadcasts (#95): one Householder step shared by every branch. Included by
# variants.jl (solver = true) into a variant module, after the package source, whose helpers it reuses (with selects for
# @lbr_branch). __STEPS__ is replaced by the number of unrolled steps.
#
# The branches of the solver differ in the objective of the iteration (1/ln b in the lowest branch, b in the middle
# ones, ln(b_max - b) in the complementary one) and in the initial guess, not in the special functions they need: a
# step evaluates erfcx at two points at most (region III of b: q₁ and q₂; the complementary b̄: -q₁ and q₂; the small-t
# expansion of region II: -h/√2 and nothing else) and one log (ln b in the lowest branch, ln(β̄/b̄) in the complementary
# one). So every step computes erfcx(|q|) and exp(-q²) twice, at points chosen per option, builds the erfc and erfcx of
# Cody's forms from them, and selects the objective. The initial guesses select the inputs of each piece first and
# evaluate it once: one map (lower or upper), one rational cubic interpolation, one inverse normal cdf (lowest, highest,
# at the money), whose rational functions are merged by selecting their coefficients.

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

# Coefficient tuples in the type of x, and a select between two of them (one rational function evaluated instead of two)
@inline typed_tuple(x, p) = map(c -> typed_literal(x, c), p)
@inline select_tuple(c::Bool, a, b) = map((u, v) -> ifelse(c, u, v), a, b)
@inline ratio_of_polynomials(x, p, q) = evalpoly(x, p) / evalpoly(x, q)

# Yprime(h) with erfcx(-h/√2) given (the same three formulas; the two rational ones share one evaluation, the
# coefficients of Yprime_for_large_h padded with zeros to the degrees of the middle one)
const YPRIME_MIDDLE = ((1.0000000000594317229, 6.1911449879694112749E-1, 2.2180844736576013957E-1, 4.5650900351352987865E-2, 5.545521007735379052E-3, 3.0717392274913902347E-4, 4.2766597835908713583E-8, -8.4592436406580605619E-10), (1, 1.8724286369589162071, 1.5685497236077651429, 7.6576489836589035112E-1, 2.3677701403094640361E-1, 4.6762548903194957675E-2, 5.5290453576936595892E-3, 3.0822020417927147113E-4))
const YPRIME_LARGE = ((-2.9999999999994663866, -1.7556263323542206288E2, -3.4735035445495633334E3, -2.7805745693864308643E4, -8.3836021460741980839E4, -6.6818249032616849037E4, 0, 0), (1, 6.3520877744831739102E1, 1.4404389037604337538E3, 1.4562545638507033944E4, 6.6886794165651675684E4, 1.2569970380923908488E5, 6.9286518679803751694E4, 0))
@muladd function Yprime_given_erfcx(h, erfcx_minus_h_over_sqrt2)
    exact = 1 + h * sqrthalfπ * erfcx_minus_h_over_sqrt2
    large = h < -4
    v = ifelse(large, inv(square(h)), -h)
    R = ratio_of_polynomials(v, select_tuple(large, typed_tuple(h, YPRIME_LARGE[1]), typed_tuple(h, YPRIME_MIDDLE[1])), select_tuple(large, typed_tuple(h, YPRIME_LARGE[2]), typed_tuple(h, YPRIME_MIDDLE[2])))
    approximation = ifelse(large, v * (1 + v * R), R)
    return ifelse(h <= -typed_literal(h, CODY_THRESHOLD), approximation, exact)
end

# Φ⁻¹(p) given u = p - ½ and the tail probability min(p, 1 - p): inverse_norm_cdf with its six rational functions (the
# midrange one and the five of inverse_norm_cdf_for_low_probabilities) merged into one, the coefficients selected
# (the low ones padded with a zero to the degree of the midrange numerator), and one log
const INVERSE_NORM_CDF_MIDRANGE = ((2.92958954698308805, 5.0260572167303103E1, 3.01870541922933937E2, 7.4997781456657924E2, 6.90489242061408612E2, 1.34233243502653864E2, -7.58939881401259242), (1, 1.8918538074574598E1, 1.29404120448755281E2, 3.86821208540417453E2, 4.79123914509756757E2, 1.79227008508102628E2))
const INVERSE_NORM_CDF_LOW = (
    ((3.691562302945566191, 4.7170590600740689449E1, 6.5451292110261454609E1, -7.4594687726045926821E1, -8.3383894003636969722E1, -1.3054072340494093704E1, 0), (1, 2.0837211328697753726E1, 7.1813812182579255459E1, 5.9270122556046077717E1, 9.2216887978737432303, 1.8295174852053530579E-4)),
    ((3.2340179116317970288, 1.449177828689122096E1, 6.8397370256591532878E-1, -1.81254427791789183E1, -1.005916339568646151E1, -1.2013147879435525574E0, 0), (1, 8.8820931773304337525, 1.4656370665176799712E1, 7.1369811056109768745, 8.4884892199149255469E-1, 1.0957576098829595323E-5)),
    ((3.1252235780087584807, 9.9483724317036560676, -5.1633929115525534628, -1.1070534689309368061E1, -2.8699061335882526744, -1.5414319494013597492E-1, 0), (1, 7.076769154309171622, 8.1086341122361532407, 2.0307076064309043613, 1.0897972234131828901E-1, 1.3565983564441297634E-7)),
    ((2.6161264950897283681, 2.250881388987032271, -3.688196041019692267, -2.9644251353150605663, -4.7595169546783216436E-1, -1.612303318390145052E-2, 0), (1, 3.2517455169035921495, 2.1282030272153188194, 3.3663746405626400164E-1, 1.1400087282177594359E-2, 3.0848093570966787291E-9)),
    ((2.3226849047872302955, -4.2799650734502094297E-2, -2.5894451568465728432, -8.6385181219213758847E-1, -6.5127593753781672404E-2, -1.0566357727202585402E-3, 0), (1, 1.9361316119254412206, 6.1320841329197493341E-1, 4.6054974512474443189E-2, 7.471447992167225483E-4, 2.3135343206304887818E-11))
)
@inline function select_inverse_norm_cdf_coefficients(x, k, mid, r)
    c = INVERSE_NORM_CDF_LOW
    low = select_tuple(r < typed_literal(r, 2.05), typed_tuple(x, c[1][k]), typed_tuple(x, c[2][k]))
    low = select_tuple(r < typed_literal(r, 3.41), low, typed_tuple(x, c[3][k]))
    low = select_tuple(r < typed_literal(r, 6.7), low, typed_tuple(x, c[4][k]))
    low = select_tuple(r < typed_literal(r, 12.9), low, typed_tuple(x, c[5][k]))
    return select_tuple(mid, typed_tuple(x, INVERSE_NORM_CDF_MIDRANGE[k]), low)
end
@inline function inverse_norm_cdf_given_tail(u, tail)
    mid = abs(u) < Φ1_minus_half
    r = sqrt(-log(tail))
    v = ifelse(mid, (Φ1_minus_half - abs(u)) * (Φ1_minus_half + abs(u)), r)
    R = ratio_of_polynomials(v, select_inverse_norm_cdf_coefficients(u, 1, mid, r), select_inverse_norm_cdf_coefficients(u, 2, mid, r))
    return ifelse(mid, u * R, ifelse(u > 0, -R, R))
end

# The rational cubic interpolation of any branch: the right-side fit (lowest, lower middle) or the left-side one (upper
# middle, highest) of the control parameter, selected (convex_rational_cubic_control_parameter_to_fit_second_derivative_at_*)
@muladd function convex_rational_cubic_control_parameter(left, x_l, x_r, y_l, y_r, d_l, d_r, second_derivative, prefer_shape_preservation_over_smoothness)
    h = x_r - x_l
    numerator = h * second_derivative / 2 + d_r - d_l
    slope = (y_r - y_l) / h
    r = rational_cubic_control_parameter(numerator, ifelse(left, slope - d_l, d_r - slope))
    return max(r, minimum_rational_cubic_control_parameter(d_l, d_r, slope, prefer_shape_preservation_over_smoothness))
end
@inline pick(lowest, lower_middle, upper_middle, a, b, c, d) = ifelse(lowest, a, ifelse(lower_middle, b, ifelse(upper_middle, c, d)))

# small_t_expansion_of_scaled_normalised_black with Y'(h) given, the divisions by constants as products by their
# (rounded) reciprocals: a division by a constant stays a division, the costliest operation of a vectorized step
@muladd function small_t_expansion_given_Yprime(h, t, a)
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

# Householder factors of order 3 and 4 (householder3_factor, householder4_factor) and the h₄ of the lowest and
# complementary branches (lowest_branch_h4, complementary_branch_h4) with products by reciprocals: 1/6, 1/3, 1/24, 1/s
@inline householder3(n, h₂, h₃) = @muladd (1 + h₂ * n / 2) / (1 + n * (h₂ + h₃ * n * typed_literal(n, 1 / 6)))
@inline householder4(n, h₂, h₃, h₄) = @muladd (1 + n * (h₂ + n * h₃ * typed_literal(n, 1 / 6))) / (1 + n * (3 * h₂ / 2 + n * (square(h₂) / 4 + h₃ * typed_literal(n, 1 / 3) + n * h₄ * typed_literal(n, 1 / 24))))
@inline lowest_h4(inv_s, λ, otλ, μ, c, bpob, sq_bpob, bppob, b_h₂, b_h₃) = @muladd (b_h₂ * (b_h₃ - 1 // 2) - (b_h₂ - 2 * inv_s) * 2 * c) - bpob * (sq_bpob * (6 + λ * (22 + λ * (36 + λ * 24))) - bppob * (12 + 6 * μ)) - bppob * b_h₂ * 3 * otλ - b_h₃ * bpob * 4 * otλ
@inline complementary_h4(inv_s, c, gp, b_h₂, b_h₃) = @muladd (b_h₂ * (b_h₃ - 1 // 2) - (b_h₂ - 2 * inv_s) * 2 * c) + gp * (6 * gp * (gp + 2 * b_h₂) + 3 * square(b_h₂) + 4 * b_h₃)

# erfc(q) and erfcx(q) for q ≥ 0 (q₂ = (t - h)/√2 > 0): no 2/exp(-q²)
@inline function erfc_and_erfcx_nonnegative(q)
    c = erfcx_positive(q)
    s = q * q
    ex = exp_minus(s)
    return c * fma(ex, fma(-q, q, s), ex), c
end

# One Householder step of every branch, the branch selected per option: lowest (objective 1/ln b - 1/ln β),
# complementary (ln β̄ - ln b̄), otherwise middle (b - β). The branches share one Householder factor of each order, their
# inputs selected first; outside b itself, divisions are products by reciprocals (1/s, 1/E)
@muladd function shared_step(s, x, β, β_bar, b_max, ln_β, inv_ln_β, lowest, complementary)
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
    # the two erfcx of the step: q₁ (region III), -q₁ = (t + h)/√2 (complementary), -h/√2 (region II); and q₂ ≥ 0
    erfc_a, erfcx_a = erfc_and_erfcx(ifelse(complementary, -q₁, ifelse(region_II, -(invsqrt2 * h), q₁)))
    erfc_b, erfcx_b = erfc_and_erfcx_nonnegative(q₂)
    # region III, Cody's forms (normalised_black_with_optimal_use_of_codys_functions, scaled_normalised_black_region_III)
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
    # the Newton step and the ratios h₂, h₃, h₄ of the branch, then one Householder factor of each order
    newton = ifelse(lowest, (ln_β - ln_b) * ln_b * inv_ln_β * bx, ifelse(complementary, -(L * erfcx_sum * sqrthalfπ), (β - b) * sqrt2π * inv_E))
    h₂ = ifelse(lowest, b_h₂ - bpob * otλ, ifelse(complementary, b_h₂ + gp, b_h₂))
    h₃ = ifelse(lowest, b_h₃ + sq_bpob * (2 + μ) - bppob * 3 * otλ, ifelse(complementary, b_h₃ + gp * (2 * gp + 3 * b_h₂), b_h₃))
    h₄ = ifelse(lowest, lowest_h4(inv_s, λ, otλ, μ, c, bpob, sq_bpob, bppob, b_h₂, b_h₃), complementary_h4(inv_s, c, gp, b_h₂, b_h₃))
    # Householder(4) for extreme moneyness (lowest: x < -190, complementary: x < -580)
    order_4 = ifelse(lowest, x < -190, complementary & (x < -580))
    return newton * ifelse(order_4, householder4(newton, h₂, h₃, h₄), householder3(newton, h₂, h₃))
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
    highest = !below_b_c & !(β <= b_u)
    atm = x == 0
    # the lower map at s_l (lowest) or the upper map at s_u (otherwise: used by the highest branch), with one erfc/erfcx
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
    return ifelse(β <= 0, zero_typed, ifelse(atm, s_atm, s))
end

# Float32 and Float64 use it; other types keep lets_be_rational
@inline lets_be_rational(β::IEEE, x::IEEE, N) = lets_be_rational_shared_step(β, x, N)
