# The functions of the characteristic exponents (#143): sincos, atan(y, x), and exp, log, sqrt and the division of complex numbers. Base's
# branch (the quadrant, the scaling against overflow, the special values) and compute Float32 in Float64, one number at a time.

const ComplexFloat32or64 = Complex{<:IEEEFloat32or64}

## Constants

# π/2 as a sum of three numbers of the type, each the rounding of what is left
half_pi(::Type{Float32}) = (1.5707964f0, -4.371139f-8, -1.7151245f-15)
half_pi(::Type{Float64}) = (1.5707963267948966, 6.123233995736766e-17, -1.4973849048591698e-33)
two_over_pi(::Type{Float32}) = 0.63661975f0
two_over_pi(::Type{Float64}) = 0.6366197723675814
# 1.5 · 2^(mantissa bits): added to a small number, it leaves its nearest integer in the last bits
integer_shift(::Type{Float32}) = 1.2582912f7
integer_shift(::Type{Float64}) = 6.755399441055744e15
# the largest |x| of sincos: above, the rounding of 2/π times x moves the nearest integer, and r leaves the interval of the polynomials
sincos_max(::Type{Float32}) = 1.0f6
sincos_max(::Type{Float64}) = 1.0e14
tan_pi_8(::Type{Float32}) = 0.41421357f0
tan_pi_8(::Type{Float64}) = 0.41421356237309503

# sin r = r + r·z·P(z) and cos r = 1 - z/2 + z²·Q(z), z = r², |r| <= π/4: degree 2 (absolute errors 2.0e-8, 2.0e-9) and 5 (2.0e-17, 1.3e-18)
sin_coefficients(::Type{Float32}) = (-0.16666664f0, 0.008332749f0, -0.00019588009f0)
sin_coefficients(::Type{Float64}) = (-0.16666666666666666, 0.00833333333333095, -0.00019841269836761008, 2.7557316103657516e-6, -2.5051132049739776e-8, 1.5918142570874202e-10)
cos_coefficients(::Type{Float32}) = (0.041666664f0, -0.0013888304f0, 2.454804f-5)
cos_coefficients(::Type{Float64}) = (0.041666666666666664, -0.0013888888888887398, 2.480158729876704e-5, -2.7557317272344167e-7, 2.087614638222748e-9, -1.1382639806406975e-11)
# atan t = t + t·z·P(z), z = t², |t| <= tan(π/8): degree 4 (absolute error 1.5e-8) and 10 (3.0e-17)
atan_coefficients(::Type{Float32}) = (-0.3333333f0, 0.19999559f0, -0.14264508f0, 0.10748857f0, -0.064668335f0)
atan_coefficients(::Type{Float64}) = (-0.3333333333333333, 0.19999999999995777, -0.14285714284715656, 0.11111111018911314, -0.09090904716302982, 0.07692186192201085, -0.06664551144130242, 0.058584739225801194, -0.05087058005349701, 0.03927572395012792, -0.019228206298947243)

## Scaling: a power of two that brings the larger of two magnitudes next to 1, from its exponent bits. No square of a scaled number overflows,
## and none loses digits that count.

exponent_mask(::Type{T}) where {T} = reinterpret(inttype(T), T(Inf))
# 2ᵏ, for k in the range of the normal numbers
@inline power_of_two(::Type{T}, k) where {T} = reinterpret(T, (k + exponent_bias(T)) << mantissa_bits(T))
# k with 2ᵏ <= a < 2ᵏ⁺¹, for a >= 0. The smallest exponent of a normal number for zero and the subnormal ones, and one less than that of the
# largest numbers, so that 2⁻ᵏ is normal too.
@inline function exponent_of(a::T) where {T <: IEEEFloat32or64}
    I = inttype(T)
    e = (reinterpret(I, a) & exponent_mask(T)) >> mantissa_bits(T)
    return clamp(e, one(I), exponent_bias(T) + exponent_bias(T) - one(I)) - exponent_bias(T)
end

## Real functions

"""
    BranchFreeMath.sincos(x)

`(sin(x), cos(x))`; branch-free for `Float32` and `Float64` (within 1.5 ulp) up to `|x|` of 1e6 and 1e14, `NaN` above,
`Base.sincos` for the other number types.

# Arguments
- `x`: the angle in radians, of any number type.
"""
sincos(x) = Base.sincos(x)
# x = n·π/2 + r: the first fma is exact, the other two add what the rounding of π/2 left out. The last two bits of n are the quadrant.
@inline function sincos(x::T) where {T <: IEEEFloat32or64}
    shifted = muladd(x, two_over_pi(T), integer_shift(T))
    q = reinterpret(inttype(T), shifted)
    n = shifted - integer_shift(T)
    p1, p2, p3 = half_pi(T)
    r = fma(-n, p3, fma(-n, p2, fma(-n, p1, x)))
    z = r * r
    s = fma(r * z, horner(z, sin_coefficients(T)), r)
    # 1 - z/2 with its rounding error
    h = z / 2
    w = one(T) - h
    c = w + fma(z * z, horner(z, cos_coefficients(T)), (one(T) - w) - h)
    odd = q & one(q) != zero(q)
    two = one(q) + one(q)
    sin_x, cos_x = ifelse(odd, c, s), ifelse(odd, s, c)
    sin_x = ifelse(q & two != zero(q), -sin_x, sin_x)
    cos_x = ifelse((q + one(q)) & two != zero(q), -cos_x, cos_x)
    valid = abs(x) <= sincos_max(T)
    return ifelse(valid, sin_x, T(NaN)), ifelse(valid, cos_x, T(NaN))
end

# The angle of the point (x, y) from the scaled magnitudes of its coordinates and their signs: atan of min/max, minus π/4 where it is above
# tan(π/8), then the multiple m of π/4 of its octant
@inline function scaled_angle(ax::T, ay::T, x_negative, y) where {T}
    hi, lo = max(ax, ay), min(ax, ay)
    above = lo > tan_pi_8(T) * hi
    t = ifelse(above, lo - hi, lo) / ifelse(above, lo + hi, ifelse(hi == 0, one(T), hi))
    z = t * t
    p = fma(t * z, horner(z, atan_coefficients(T)), t)
    m = ifelse(above, one(T), zero(T))
    swapped = ay > ax
    m, p = ifelse(swapped, 2 - m, m), ifelse(swapped, -p, p)
    m, p = ifelse(x_negative, 4 - m, m), ifelse(x_negative, -p, p)
    p1, p2, _ = half_pi(T)
    return copysign(fma(m, p1 / 2, fma(m, p2 / 2, p)), y)
end

"""
    BranchFreeMath.atan(y, x)

The angle of the point `(x, y)`, in `[-π, π]`; branch-free for two `Float32` or two `Float64` (within 2.3 ulp, for finite arguments),
`Base.atan` otherwise.

# Arguments
- `y`, `x`: the coordinates, of any number type.
"""
atan(y, x) = Base.atan(y, x)
@inline function atan(y::T, x::T) where {T <: IEEEFloat32or64}
    ax, ay = abs(x), abs(y)
    c = power_of_two(T, -exponent_of(max(ax, ay)))
    return ifelse(isnan(x) | isnan(y), T(NaN), scaled_angle(c * ax, c * ay, signbit(x), y))
end

## Complex functions, for finite arguments

@inline function exp(z::ComplexFloat32or64)
    r = exp(real(z))
    s, c = sincos(imag(z))
    return Complex(r * c, r * s)
end

# log|z| = (log(hi² + lo²))/2 with the kernel of the real logarithm. Next to the unit circle m - 1 = (hi - 1)(hi + 1) + lo², without the
# cancellation of hi² + lo² - 1.
@inline function log(z::Complex{T}) where {T <: IEEEFloat32or64}
    I = inttype(T)
    ax, ay = abs(real(z)), abs(imag(z))
    hi, lo = max(ax, ay), min(ax, ay)
    e = exponent_of(hi)
    c = power_of_two(T, -e)
    hi_c, lo_c = c * hi, c * lo
    square = fma(hi_c, hi_c, lo_c * lo_c)
    k = (reinterpret(I, square) - reinterpret(I, sqrt_half(T))) >> mantissa_bits(T)
    m = reinterpret(T, reinterpret(I, square) - (k << mantissa_bits(T)))
    k += e + e
    f = ifelse(k == zero(I), fma(hi - one(T), hi + one(T), lo * lo), m - one(T))
    s = f / (2 + f)
    w = s * s
    kf = T(k)
    log_square = fma(kf, ln2_hi(T), fma(kf, ln2_lo(T), fma(s * w, horner(w, log_coefficients(T)), 2 * s)))
    return Complex(ifelse(hi == 0, T(-Inf), log_square / 2), scaled_angle(c * ax, c * ay, signbit(real(z)), imag(z)))
end

# The root with the nonnegative real part: t = sqrt((|z| + |x|)/2) is the larger of its components, without cancellation
@inline function sqrt(z::Complex{T}) where {T <: IEEEFloat32or64}
    x, y = real(z), imag(z)
    ax, ay = abs(x), abs(y)
    half_e = exponent_of(max(ax, ay)) >> one(inttype(T))
    c = power_of_two(T, -half_e) # twice, c² may not be a normal number
    x_c, y_c = c * ax * c, c * ay * c
    t = sqrt((sqrt(fma(x_c, x_c, y_c * y_c)) + x_c) / 2)
    u = ifelse(t == 0, t, y_c / (2 * t))
    d = power_of_two(T, half_e)
    t, u = d * t, d * u
    right = !signbit(x)
    return Complex(ifelse(right, t, u), copysign(ifelse(right, u, t), y))
end

"""
    BranchFreeMath.divide(z, w)

`z / w`; for two complex numbers of `Float32` or `Float64` branch-free (within 2 `eps` of the modulus of the quotient, for finite arguments
whose product with a number of order one does not overflow; `NaN` for `w` zero), `Base./` otherwise.

# Arguments
- `z`, `w`: the dividend and the divisor, of any number type.
"""
divide(z, w) = z / w
@inline function divide(z::Complex{T}, w::Complex{T}) where {T <: IEEEFloat32or64}
    c = power_of_two(T, -exponent_of(max(abs(real(w)), abs(imag(w)))))
    a, b = c * real(w), c * imag(w)
    d = inv(fma(a, a, b * b))
    return Complex(muladd(real(z), a, imag(z) * b) * d * c, muladd(imag(z), a, -real(z) * b) * d * c)
end

## Derivatives (see those of the real functions): the exact ones. The complex functions are holomorphic, so the cotangent of the argument
## is that of the result times the conjugate of the derivative. The reverse rules take any real or complex number: the formulas hold for the dual numbers on
## which Zygote.hessian runs its reverse pass, and Zygote cannot differentiate the methods for dual numbers (#146).

# the two derivatives of the functions of two arguments
derivatives(::typeof(atan), y, x, Ω) = (d = inv(muladd(x, x, y * y)); (x * d, -y * d)) # dual numbers
function derivatives(::typeof(atan), y::T, x::T, Ω) where {T <: IEEEFloat32or64}
    c = power_of_two(T, -exponent_of(max(abs(x), abs(y))))
    a, b = c * x, c * y
    d = c / muladd(a, a, b * b)
    return a * d, -b * d
end
derivatives(::typeof(divide), z, w, Ω) = (i = divide(one(w), w); (i, -Ω * i))

for f in (:exp, :log, :sqrt)
    @eval begin
        function ChainRulesCore.frule((_, Δz)::Tuple, ::typeof($f), z::ComplexFloat32or64)
            Ω = $f(z)
            return Ω, derivative($f, z, Ω) * Δz
        end
        function ChainRulesCore.rrule(::typeof($f), z::Complex{<:Real})
            Ω = $f(z)
            pullback(ΔΩ) = (ChainRulesCore.NoTangent(), conj(derivative($f, z, Ω)) * ChainRulesCore.unthunk(ΔΩ))
            return Ω, pullback
        end
    end
end
for (f, number, reverse_number) in ((:atan, :IEEEFloat32or64, :Real), (:divide, :ComplexFloat32or64, :(Complex{<:Real})))
    @eval begin
        function ChainRulesCore.frule((_, Δy, Δx)::Tuple, ::typeof($f), y::T, x::T) where {T <: $number}
            Ω = $f(y, x)
            ∂y, ∂x = derivatives($f, y, x, Ω)
            return Ω, muladd(∂y, Δy, ∂x * Δx)
        end
        function ChainRulesCore.rrule(::typeof($f), y::T, x::T) where {T <: $reverse_number}
            Ω = $f(y, x)
            ∂y, ∂x = derivatives($f, y, x, Ω)
            pullback(ΔΩ_) = (ΔΩ = ChainRulesCore.unthunk(ΔΩ_); (ChainRulesCore.NoTangent(), conj(∂y) * ΔΩ, conj(∂x) * ΔΩ))
            return Ω, pullback
        end
    end
end
function ChainRulesCore.frule((_, Δx)::Tuple, ::typeof(sincos), x::T) where {T <: IEEEFloat32or64}
    s, c = sincos(x)
    return (s, c), ChainRulesCore.Tangent{Tuple{T, T}}(c * Δx, -s * Δx)
end
function ChainRulesCore.rrule(::typeof(sincos), x::Real)
    s, c = sincos(x)
    pullback(ΔΩ_) = (ΔΩ = ChainRulesCore.unthunk(ΔΩ_); (ChainRulesCore.NoTangent(), muladd(c, ΔΩ[1], -s * ΔΩ[2])))
    return (s, c), pullback
end
