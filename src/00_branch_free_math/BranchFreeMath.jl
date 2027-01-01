"""
    FinancialToolbox.BranchFreeMath

Branch-free `exp`, `log`, `sqrt`, `cbrt`, `erfc`, `erfcx`, `sincos` and `atan(y, x)` of `Float32` and `Float64`, and `exp`, `log`, `sqrt` and
`divide` of their complex numbers, in pure Julia (#94, #95, #96, #143).

Base's `exp` and `log` have branches (special cases, table lookups) and SpecialFunctions' `erfc` and `erfcx` are
`ccall`s: neither lets a broadcast vectorize. These inline, never branch nor throw (every special case is a select, so
both sides of a select can be evaluated), and compile in GPU kernels. Every other number type falls back to Base and
SpecialFunctions, so `BranchFreeMath.erfc(x)` is a drop-in replacement of `SpecialFunctions.erfc(x)`.

Accuracy against BigFloat, maximum error in ulp (Float32/Float64): `exp` 0.97/0.91, `log` 1.62/1.42, `erfc` 2.68/2.66,
`erfcx` 2.25/2.22, `cbrt` 0.72/0.73, `sincos` 1.48/1.46, `atan` 2.10/2.29; the complex functions within 2 `eps` of the modulus of the result
(`test/core/branch_free_math.jl`).

Use them in the loops and broadcasts of arrays: one call costs more than one of Base. The minimax coefficients come from Remez.jl
(`fit.jl` in this folder, rerun for the cheap fits by the tests).

The module is self-contained (it depends on ChainRulesCore for the derivative rules and on SpecialFunctions for the
fallbacks only), so that it can move to a package of its own or be replaced.
"""
module BranchFreeMath

using ChainRulesCore: ChainRulesCore
import SpecialFunctions

const IEEEFloat32or64 = Union{Float32, Float64}

## Constants. fma, not muladd, where it carries an error-free correction (an unfused muladd would drop it).

# Horner's scheme inlined at every degree: Base.evalpoly is not inlined for the 25 coefficients of the Float64 erfcx,
# and a call left in a loop keeps it scalar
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
log2_e(::Type{Float32}) = 1.442695f0
log2_e(::Type{Float64}) = 1.4426950408889634
two_over_sqrtπ(::Type{Float32}) = 1.1283792f0
two_over_sqrtπ(::Type{Float64}) = 1.1283791670955126
two_over_sqrtπ(::Type{T}) where {T} = convert(float(T), 1.1283791670955126) # dual numbers
inv_sqrtπ(::Type{Float32}) = 0.5641896f0
inv_sqrtπ(::Type{Float64}) = 0.5641895835477563
sqrt_half(::Type{Float32}) = 0.70710677f0
sqrt_half(::Type{Float64}) = 0.7071067811865476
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

# Minimax coefficients (fit.jl). exp on [-ln2/2, ln2/2]: degree 6 (relative error 1.9e-9) and 11 (3.1e-18)
exp_coefficients(::Type{Float32}) = (1.0f0, 1.0f0, 0.4999999f0, 0.1666642f0, 0.041668225f0, 0.008374816f0, 0.0013836846f0)
exp_coefficients(::Type{Float64}) = (1.0, 1.0, 0.5000000000000018, 0.1666666666666617, 0.04166666666649277, 0.008333333333559272, 0.0013888888951224037, 0.0001984126943267626, 2.4801486521375963e-5, 2.755762253355922e-6, 2.763229329749704e-7, 2.4994304016107913e-8)
# log m = 2s + s·z·R(z), s = (m - 1)/(m + 1), z = s²: R of degree 2 (absolute error 1.9e-7) and 6 (3.1e-16)
log_coefficients(::Type{Float32}) = (0.66666687f0, 0.39988717f0, 0.29582047f0)
log_coefficients(::Type{Float64}) = (0.666666666666667, 0.39999999999898506, 0.2857142862637127, 0.22222211077397896, 0.18182892887251093, 0.1533160796381572, 0.14617736819453644)
# erfcx on [0, ∞) (Shepherd & Laframboise, Math. Comp. 36, 1981): (1 + 2a)·erfcx(a) - 1 as a polynomial in
# q = (a - k)/(a + k), k = 3: degree 11 (absolute error 3.8e-9) and 24 (7.0e-18)
erfcx_k(::Type{Float32}) = 3.0f0
erfcx_k(::Type{Float64}) = 3.0
erfcx_coefficients(::Type{Float32}) = (0.25300807f0, -0.13562106f0, -0.047562197f0, 0.1296439f0, -0.11927494f0, 0.06831787f0, -0.023764601f0, 0.0024959154f0, 0.0018763214f0, -0.00072304823f0, -9.306682f-5, 7.6006385f-5)
erfcx_coefficients(::Type{Float64}) = (0.25300805826972966, -0.1356211061245812, -0.047562294353448845, 0.1296451587027621, -0.11927366341540438, 0.06830802734393537, -0.023770514916812865, 0.0025293918166309675, 0.0018886903413337858, -0.0007798322761719937, -0.00010515969759692092, 0.0001250993700570102, 4.949113442401622e-6, -2.010061708346611e-5, -7.306217351210482e-7, 3.4725035161788377e-6, 3.5542053387526934e-7, -6.167539297972865e-7, -1.4010709022304342e-7, 1.0194652358546699e-7, 4.081038882777831e-8, -1.3358234763941852e-8, -8.117824536786635e-9, 9.943322743866587e-10, 8.222406384377352e-10)
# beyond: erfcx(a) = 1/(a√π) to working precision (the next term is 1/(2a²)), and erfc underflows
erfcx_asymptotic(::Type{Float32}) = 8192.0f0
erfcx_asymptotic(::Type{Float64}) = 1.5e8
erfc_underflow(::Type{Float32}) = 10.0546875f0
erfc_underflow(::Type{Float64}) = 27.3

## Kernels

# exp(-s) for any finite s: n = round(-s·log2(e)), r = -s - n·ln 2 (Cody–Waite), exp(r)·2ⁿ with 2ⁿ in two halves
@inline function exp_minus(s::T) where {T <: IEEEFloat32or64}
    s = clamp(s, -exp_max(T), -exp_min(T))
    n = round(-s * log2_e(T))
    r = fma(n, -ln2_hi(T), -s)
    r = fma(n, -ln2_lo(T), r)
    p = horner(r, exp_coefficients(T))
    I = inttype(T)
    k = unsafe_trunc(I, n)
    k1 = k >> one(I)
    k2 = k - k1
    return p * reinterpret(T, (k1 + exponent_bias(T)) << mantissa_bits(T)) * reinterpret(T, (k2 + exponent_bias(T)) << mantissa_bits(T))
end

# erfcx(a) for a ≥ 0: (1 + p(q))/(1 + 2a), q and the division corrected with fma; 1/(a√π) in the asymptotic range,
# with the same division
@inline function erfcx_nonnegative(a::T) where {T <: IEEEFloat32or64}
    k = erfcx_k(T)
    ac = min(a, erfcx_asymptotic(T))
    r = inv(ac + k)
    q = (ac - k) * r
    e = fma(q, -ac, fma(q + one(T), -k, ac)) # a - k - q·(a + k)
    q = fma(r, e, q)
    p = horner(q, erfcx_coefficients(T))
    asymptotic = a > erfcx_asymptotic(T)
    r = inv(ifelse(asymptotic, a, fma(2, ac, one(T))))
    y = fma(p, r, r)
    e = fma(fma(y, -ac, inv(T(2))), 2, p - y) # 1 + p - y·(1 + 2a)
    y = fma(e, r, y)
    return ifelse(asymptotic, inv_sqrtπ(T) * r, y)
end

# exp(-a²) with the rounding error of a² (0, not NaN, once a² overflows)
@inline function exp_minus_square(a::T) where {T <: IEEEFloat32or64}
    s = a * a
    ex = exp_minus(s)
    return ifelse(s == T(Inf), zero(T), fma(ex, fma(-a, a, s), ex))
end

## The functions: a method for Float32 and Float64, Base or SpecialFunctions for every other type

"""
    BranchFreeMath.exp(x)

Exponential of `x`; branch-free for `Float32` and `Float64` (within 1 ulp, subnormal results included), `Base.exp`
otherwise.

# Arguments
- `x`: the exponent, of any number type.
"""
exp(x) = Base.exp(x)
@inline exp(x::IEEEFloat32or64) = ifelse(isnan(x), x, exp_minus(-x))

"""
    BranchFreeMath.log(x)

Natural logarithm of `x`; branch-free for `Float32` and `Float64` (within 1.7 ulp; `NaN` below zero, where `Base.log`
throws), `Base.log` otherwise.

# Arguments
- `x`: the argument, of any number type.
"""
log(x) = Base.log(x)
# x = 2ᵏ·m, m ∈ [√½, √2), log m = 2s + s·z·R(z); subnormal x scaled first; 0 → -Inf, x < 0 → NaN, Inf → Inf
@inline function log(x::T) where {T <: IEEEFloat32or64}
    I = inttype(T)
    tiny = x < floatmin(T)
    xs = ifelse(tiny, x * two_to_mantissa_bits(T), x)
    i = reinterpret(I, xs)
    k = (i - reinterpret(I, sqrt_half(T))) >> mantissa_bits(T)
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

"""
    BranchFreeMath.sqrt(x)

Square root of `x`; for `Float32` and `Float64` the hardware instruction (correctly rounded, `NaN` below zero, where
`Base.sqrt` throws), `Base.sqrt` otherwise.

# Arguments
- `x`: the argument, of any number type.
"""
sqrt(x) = Base.sqrt(x)
@inline sqrt(x::IEEEFloat32or64) = Core.Intrinsics.sqrt_llvm(x)

"""
    BranchFreeMath.cbrt(x)

Cube root of `x`; branch-free for `Float32` and `Float64` (within 0.8 ulp), `Base.cbrt` otherwise.

# Arguments
- `x`: the argument, of any number type.
"""
cbrt(x) = Base.cbrt(x)
# sign(x)·exp(log|x|/3), then one Newton step
@inline function cbrt(x::T) where {T <: IEEEFloat32or64}
    a = abs(x)
    c = exp_minus(-log(a) / 3)
    c -= (c - a / (c * c)) / 3
    c = ifelse((a == 0) | (a == T(Inf)) | isnan(a), a, c)
    return copysign(c, x)
end

"""
    BranchFreeMath.erfcx(x)

Scaled complementary error function `exp(x²)·erfc(x)`; branch-free for `Float32` and `Float64` (within 2.3 ulp),
`SpecialFunctions.erfcx` otherwise.

# Arguments
- `x`: the argument, of any number type.
"""
erfcx(x) = SpecialFunctions.erfcx(x)
# x < 0: 2·exp(x²) - erfcx(-x) (Inf when exp(x²) overflows)
@inline function erfcx(x::T) where {T <: IEEEFloat32or64}
    a = abs(x)
    y = erfcx_nonnegative(a)
    s = a * a
    ex = exp_minus(-s)
    ex2 = ifelse(ex == T(Inf), ex, fma(ex, fma(a, a, -s), ex)) # exp(a²) = exp(s)·(1 + (a² - s)), but Inf·0 is NaN
    y = ifelse(x < 0, 2 * ex2 - y, y)
    return ifelse(isnan(x), x, y)
end

"""
    BranchFreeMath.erfc(x)

Complementary error function; branch-free for `Float32` and `Float64` (within 2.7 ulp, subnormal results included),
`SpecialFunctions.erfc` otherwise.

# Arguments
- `x`: the argument, of any number type.
"""
erfc(x) = SpecialFunctions.erfc(x)
# erfcx(|x|)·exp(-x²); x < 0: 2 - erfc(-x)
@inline function erfc(x::T) where {T <: IEEEFloat32or64}
    a = min(abs(x), erfc_underflow(T))
    y = erfcx_nonnegative(a)
    s = a * a
    ex = exp_minus(s)
    y *= fma(ex, fma(-a, a, s), ex) # exp(-a²) = exp(-s)·(1 + (s - a²))
    y = ifelse(abs(x) >= erfc_underflow(T), zero(T), y)
    y = ifelse(x < 0, 2 - y, y)
    return ifelse(isnan(x), x, y)
end

"""
    BranchFreeMath.erfc_and_erfcx(x)

`(erfc(x), erfcx(x))` from one evaluation of the rational part and one exponential; branch-free for `Float32` and
`Float64`. The two `SpecialFunctions` values otherwise.

# Arguments
- `x`: the argument, of any number type.
"""
erfc_and_erfcx(x) = (erfc(x), erfcx(x))
@inline function erfc_and_erfcx(x::T) where {T <: IEEEFloat32or64}
    a = abs(x)
    c = erfcx_nonnegative(a)
    e = exp_minus_square(a) # exp(-x²)
    erfc_x = ifelse(x < 0, 2 - c * e, c * e)
    erfcx_x = ifelse(x < 0, 2 / e - c, c)
    return ifelse(isnan(x), x, erfc_x), ifelse(isnan(x), x, erfcx_x)
end

"""
    BranchFreeMath.erfc_and_erfcx_nonnegative(x)

`(erfc(x), erfcx(x))` for `x ≥ 0` (meaningless below), as [`BranchFreeMath.erfc_and_erfcx`](@ref) without the
reflection: no division by `exp(-x²)`.

# Arguments
- `x`: the argument, non-negative, of any number type.
"""
erfc_and_erfcx_nonnegative(x) = erfc_and_erfcx(x)
@inline function erfc_and_erfcx_nonnegative(x::T) where {T <: IEEEFloat32or64}
    c = erfcx_nonnegative(x)
    return c * exp_minus_square(x), c
end

## Derivatives: the exact ones (AD engines would otherwise differentiate the polynomial approximations and the bit
## manipulations). Enzyme and Mooncake rules are in the extensions. The reverse rules take any real number: the formulas hold for the dual numbers on which
## Zygote.hessian runs its reverse pass, and Zygote cannot differentiate the methods for dual numbers (#146).

derivative(::typeof(exp), x, Ω) = Ω
derivative(::typeof(log), x, Ω) = inv(x)
derivative(::typeof(sqrt), x, Ω) = inv(2 * Ω)
derivative(::typeof(cbrt), x, Ω) = Ω / (3 * x)
derivative(::typeof(erfc), x::T, Ω) where {T} = -two_over_sqrtπ(T) * exp(-x * x)
derivative(::typeof(erfcx), x::T, Ω) where {T} = muladd(2 * x, Ω, -two_over_sqrtπ(T))

for f in (:exp, :log, :sqrt, :cbrt, :erfc, :erfcx)
    @eval begin
        function ChainRulesCore.frule((_, Δx)::Tuple, ::typeof($f), x::IEEEFloat32or64)
            Ω = $f(x)
            return Ω, derivative($f, x, Ω) * Δx
        end
        function ChainRulesCore.rrule(::typeof($f), x::Real)
            Ω = $f(x)
            pullback(ΔΩ) = (ChainRulesCore.NoTangent(), derivative($f, x, Ω) * ChainRulesCore.unthunk(ΔΩ))
            return Ω, pullback
        end
    end
end

include("complex_functions.jl")

end
