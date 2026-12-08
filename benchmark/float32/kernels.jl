# Branch-free Float32 erfc, exp and log, pure Julia (#94 and the Float32 speed of blsprice). An experiment, not part of
# the package: they inline, vectorize in broadcasts and compile in GPU kernels, where SpecialFunctions.erfc is a ccall
# into openlibm and Base.exp/Base.log have branches that stop the loop vectorizer. Coefficients from fit.jl.
# fma, not muladd, where it is an error-free correction: an unfused muladd would drop the correction.

# exp(-s) for s ∈ [-89, 104]: s·log2(e) = n + f (Cody–Waite, ln 2 in two parts), exp on [-ln2/2, ln2/2] by a minimax
# polynomial of degree 6 (relative error 1.9e-9), 2ⁿ applied in two halves so that subnormal results are not flushed.
const EXP32_P = (1.0f0, 1.0f0, 0.4999999f0, 0.1666642f0, 0.041668225f0, 0.008374816f0, 0.0013836846f0)
@inline function exp_minus(s::Float32)
    n = round(-s * 1.442695f0)
    r = fma(n, -0.693145751953125f0, -s)
    r = fma(n, -1.4286068f-6, r)
    p = evalpoly(r, EXP32_P)
    k = unsafe_trunc(Int32, n)
    k1 = k >> Int32(1)
    k2 = k - k1
    return p * reinterpret(Float32, (k1 + Int32(127)) << Int32(23)) * reinterpret(Float32, (k2 + Int32(127)) << Int32(23))
end
# exp(x): 0 below -104, Inf above 89
@inline exp_simd(x::Float32) = exp_minus(-clamp(x, -104.0f0, 89.0f0))

# log(x) for positive normal x: x = 2ᵏ·m, m ∈ [√½, √2), log m = 2s + s·z·R(z) with s = (m-1)/(m+1), z = s²,
# R minimax of degree 2 (absolute error 1.9e-7, at most 3e-9 relative on log m).
const LOG32_R = (0.66666687f0, 0.39988717f0, 0.29582047f0)
@inline function log_simd(x::Float32)
    i = reinterpret(Int32, x)
    k = (i - reinterpret(Int32, 0.70710677f0)) >> Int32(23)
    m = reinterpret(Float32, i - (k << Int32(23)))
    s = (m - 1.0f0) / (m + 1.0f0)
    z = s * s
    lm = fma(s * z, evalpoly(z, LOG32_R), 2.0f0 * s)
    kf = Float32(k)
    return fma(kf, 0.693145751953125f0, fma(kf, 1.4286068f-6, lm))
end

# erfc(x): Shepherd & Laframboise, Math. Comp. 36 (1981): (1 + 2a)·exp(a²)·erfc(a), a = |x|, is smooth in
# q = (a - 2)/(a + 2) ∈ [-1, 1); minimax polynomial of degree 9 in q (absolute error 1.6e-8) on a ≤ 10.0546875, beyond
# which erfc underflows in Float32. q, the division by 1 + 2a and a² carry their rounding error through fma.
const ERFC32_P = (0.2769784f0, -0.092763975f0, -0.16603138f0, 0.16405523f0, -0.054204773f0, -0.008059431f0, 0.008633247f0, 0.0013133974f0, -0.0012316608f0, -0.0004013715f0)
@inline function erfc_simd(x::Float32)
    a = min(abs(x), 10.0546875f0)
    r = inv(a + 2.0f0)
    q = (a - 2.0f0) * r
    e = fma(q, -a, fma(q + 1.0f0, -2.0f0, a)) # a - 2 - q·(a + 2)
    q = fma(r, e, q)
    p = evalpoly(q, ERFC32_P)
    r = inv(fma(2.0f0, a, 1.0f0))
    y = fma(p, r, r) # (1 + p)/(1 + 2a)
    e = fma(fma(y, -a, 0.5f0), 2.0f0, p - y) # 1 + p - y·(1 + 2a)
    y = fma(e, r, y)
    s = a * a
    ex = exp_minus(s)
    y *= fma(ex, fma(-a, a, s), ex) # exp(-a²) = exp(-s)·(1 + (s - a²))
    y = ifelse(abs(x) >= 10.0546875f0, 0.0f0, y)
    y = ifelse(x < 0, 2.0f0 - y, y)
    return ifelse(isnan(x), x, y)
end
