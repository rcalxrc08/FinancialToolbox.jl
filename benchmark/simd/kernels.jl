# Branch-free exp, log, erfc, erfcx, cbrt in pure Julia for Float32 and Float64 (#94, #95): an experiment, not part of
# the package. They inline, vectorize in broadcasts and compile in GPU kernels, where Base.exp/Base.log have branches that
# stop the loop vectorizer and SpecialFunctions.erfc/erfcx are ccalls. Every special case is a select: none of them
# throws, so that both sides of a select can be evaluated (the selects-only Let's Be Rational of solver.jl).
# Coefficients from fit.jl. fma, not muladd, where it carries an error-free correction (an unfused muladd drops it).

const IEEEFloat32or64 = Union{Float32, Float64}
# Horner's scheme inlined at every degree (Base.evalpoly is not inlined for the 25 coefficients of the Float64 erfcx)
@inline horner(x, p::Tuple{Any}) = p[1]
@inline horner(x, p::Tuple) = muladd(x, horner(x, Base.tail(p)), p[1])
inttype(::Type{Float32}) = Int32
inttype(::Type{Float64}) = Int64
mantissa_bits(::Type{Float32}) = Int32(23)
mantissa_bits(::Type{Float64}) = Int64(52)
exponent_bias(::Type{Float32}) = Int32(127)
exponent_bias(::Type{Float64}) = Int64(1023)
two_to_mantissa_bits(::Type{Float32}) = 8.388608f6
two_to_mantissa_bits(::Type{Float64}) = 4.503599627370496e15
# ln 2 = ln2_hi + ln2_lo, ln2_hi with enough trailing zeros that n·ln2_hi is exact (Cody–Waite)
ln2_hi(::Type{Float32}) = 0.693145751953125f0
ln2_lo(::Type{Float32}) = 1.4286068f-6
ln2_hi(::Type{Float64}) = 0.6931471803691238
ln2_lo(::Type{Float64}) = 1.9082149292705877e-10
# exp(x) is 0 below exp_min and Inf above exp_max; 2ⁿ is applied in two halves, so subnormal results are kept
exp_min(::Type{Float32}) = -104.0f0
exp_max(::Type{Float32}) = 89.0f0
exp_min(::Type{Float64}) = -746.0
exp_max(::Type{Float64}) = 710.0

# exp on [-ln2/2, ln2/2]: degree 6 (relative error 1.9e-9) and 11 (3.1e-18)
exp_coefficients(::Type{Float32}) = (1.0f0, 1.0f0, 0.4999999f0, 0.1666642f0, 0.041668225f0, 0.008374816f0, 0.0013836846f0)
exp_coefficients(::Type{Float64}) = (1.0, 1.0, 0.5000000000000018, 0.1666666666666617, 0.04166666666649277, 0.008333333333559272, 0.0013888888951224037, 0.0001984126943267626, 2.4801486521375963e-5, 2.755762253355922e-6, 2.763229329749704e-7, 2.4994304016107913e-8)
# log m = 2s + s·z·R(z): degree 2 (absolute error 1.9e-7) and 6 (3.1e-16)
log_coefficients(::Type{Float32}) = (0.66666687f0, 0.39988717f0, 0.29582047f0)
log_coefficients(::Type{Float64}) = (0.666666666666667, 0.39999999999898506, 0.2857142862637127, 0.22222211077397896, 0.18182892887251093, 0.1533160796381572, 0.14617736819453644)
# erfcx: (1 + 2a)·erfcx(a) - 1 as a polynomial in q = (a - k)/(a + k) on a ∈ [0, ∞)
ERFCX_K(::Type{Float32}) = 3.0f0
ERFCX_K(::Type{Float64}) = 3.0
# k = 3; degree 11 (absolute error 3.8e-9) and 24 (7.0e-18)
erfcx_coefficients(::Type{Float32}) = (0.25300807f0, -0.13562106f0, -0.047562197f0, 0.1296439f0, -0.11927494f0, 0.06831787f0, -0.023764601f0, 0.0024959154f0, 0.0018763214f0, -0.00072304823f0, -9.306682f-5, 7.6006385f-5)
erfcx_coefficients(::Type{Float64}) = (0.25300805826972966, -0.1356211061245812, -0.047562294353448845, 0.1296451587027621, -0.11927366341540438, 0.06830802734393537, -0.023770514916812865, 0.0025293918166309675, 0.0018886903413337858, -0.0007798322761719937, -0.00010515969759692092, 0.0001250993700570102, 4.949113442401622e-6, -2.010061708346611e-5, -7.306217351210482e-7, 3.4725035161788377e-6, 3.5542053387526934e-7, -6.167539297972865e-7, -1.4010709022304342e-7, 1.0194652358546699e-7, 4.081038882777831e-8, -1.3358234763941852e-8, -8.117824536786635e-9, 9.943322743866587e-10, 8.222406384377352e-10)
# beyond: erfcx(a) = 1/(a√π) to working precision (the next term is 1/(2a²)), and erfc underflows
erfcx_asymptotic(::Type{Float32}) = 8192.0f0
erfcx_asymptotic(::Type{Float64}) = 1.5e8
erfc_underflow(::Type{Float32}) = 10.0546875f0
erfc_underflow(::Type{Float64}) = 27.3

# exp(-s) (the argument of erfc and erfcx), any s: n = round(s·log2(e)), r = -s - n·ln 2
@inline function exp_minus(s::T) where {T <: IEEEFloat32or64}
    s = clamp(s, -exp_max(T), -exp_min(T))
    n = round(-s * T(1.4426950408889634))
    r = fma(n, -ln2_hi(T), -s)
    r = fma(n, -ln2_lo(T), r)
    p = horner(r, exp_coefficients(T))
    I = inttype(T)
    k = unsafe_trunc(I, n)
    k1 = k >> one(I)
    k2 = k - k1
    return p * reinterpret(T, (k1 + exponent_bias(T)) << mantissa_bits(T)) * reinterpret(T, (k2 + exponent_bias(T)) << mantissa_bits(T))
end
@inline k_exp(x::IEEEFloat32or64) = ifelse(isnan(x), x, exp_minus(-x))

# log(x): x = 2ᵏ·m, m ∈ [√½, √2), log m = 2s + s·z·R(z); subnormal x scaled first; 0 → -Inf, x < 0 → NaN, Inf → Inf
@inline function k_log(x::T) where {T <: IEEEFloat32or64}
    I = inttype(T)
    tiny = x < floatmin(T)
    xs = ifelse(tiny, x * two_to_mantissa_bits(T), x)
    i = reinterpret(I, xs)
    k = (i - reinterpret(I, T(0.7071067811865476))) >> mantissa_bits(T)
    m = reinterpret(T, i - (k << mantissa_bits(T)))
    s = (m - one(T)) / (m + one(T))
    z = s * s
    lm = fma(s * z, horner(z, log_coefficients(T)), 2 * s)
    kf = T(k - ifelse(tiny, mantissa_bits(T), zero(I)))
    y = fma(kf, ln2_hi(T), fma(kf, ln2_lo(T), lm))
    y = ifelse(x == 0, T(-Inf), y)
    y = ifelse(x == T(Inf), x, y)
    return ifelse((x < 0) | isnan(x), T(NaN), y)
end

# erfcx(a) for a ≥ 0 (finite): (1 + p(q))/(1 + 2a), q and the division corrected with fma
@inline function erfcx_positive(a::T) where {T <: IEEEFloat32or64}
    k = ERFCX_K(T)
    ac = min(a, erfcx_asymptotic(T))
    r = inv(ac + k)
    q = (ac - k) * r
    e = fma(q, -ac, fma(q + one(T), -k, ac)) # a - k - q·(a + k)
    q = fma(r, e, q)
    p = horner(q, erfcx_coefficients(T))
    # one division for both forms: 1/(1 + 2a), or 1/a in the asymptotic range (where y is not used)
    asymptotic = a > erfcx_asymptotic(T)
    r = inv(ifelse(asymptotic, a, fma(2, ac, one(T))))
    y = fma(p, r, r)
    e = fma(fma(y, -ac, T(0.5)), 2, p - y) # 1 + p - y·(1 + 2a)
    y = fma(e, r, y)
    return ifelse(asymptotic, T(0.5641895835477563) * r, y)
end

# erfcx(x) = exp(x²)·erfc(x); x < 0: 2·exp(x²) - erfcx(-x) (Inf when exp(x²) overflows)
@inline function k_erfcx(x::T) where {T <: IEEEFloat32or64}
    a = abs(x)
    y = erfcx_positive(a)
    s = a * a
    ex = exp_minus(-s)
    ex2 = fma(ex, fma(a, a, -s), ex) # exp(a²) = exp(s)·(1 + (a² - s))
    y = ifelse(x < 0, 2 * ex2 - y, y)
    return ifelse(isnan(x), x, y)
end

# erfc(x) = erfcx(|x|)·exp(-x²); x < 0: 2 - erfc(-x)
@inline function k_erfc(x::T) where {T <: IEEEFloat32or64}
    a = min(abs(x), erfc_underflow(T))
    y = erfcx_positive(a)
    s = a * a
    ex = exp_minus(s)
    y *= fma(ex, fma(-a, a, s), ex) # exp(-a²) = exp(-s)·(1 + (s - a²))
    y = ifelse(abs(x) >= erfc_underflow(T), zero(T), y)
    y = ifelse(x < 0, 2 - y, y)
    return ifelse(isnan(x), x, y)
end

# cbrt(x) = sign(x)·exp(log|x|/3), one Newton step
@inline function k_cbrt(x::T) where {T <: IEEEFloat32or64}
    a = abs(x)
    c = exp_minus(-k_log(a) / 3)
    c -= (c - a / (c * c)) / 3
    c = ifelse((a == 0) | (a == T(Inf)) | isnan(a), a, c)
    return copysign(c, x)
end
