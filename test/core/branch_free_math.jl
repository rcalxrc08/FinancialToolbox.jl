# BranchFreeMath: accuracy against BigFloat, special values, types, the derivative rules,
# the fallbacks of the other number types, and the minimax coefficients, refitted with Remez.jl (the cheap fits). Vectorization and allocations: core/vectorization.jl.
include(joinpath(@__DIR__, "..", "setup.jl"))
using SpecialFunctions, ChainRulesCore
const B = FinancialToolbox.BranchFreeMath

setprecision(BigFloat, 256)
# worst error in ulps against BigFloat, over the points whose value is normal in T
function worst_ulp(f, ref, xs)
    T = eltype(xs)
    w = 0.0
    for x in xs
        r = ref(big(x))
        floatmin(T) <= abs(r) <= floatmax(T) || continue
        w = max(w, Float64(abs(big(f(x)) - r) / eps(T(r))))
    end
    return w
end
logrange(T, a, b, n) = T.(exp.(range(log(a), log(b), length = n)))
domain(T, n) = (exp = T == Float32 ? collect(range(-103.0f0, 88.7f0, length = n)) : collect(range(-745.0, 709.7, length = n)), log = T == Float32 ? logrange(T, 1e-45, 3e38, n) : logrange(T, 5e-324, 1.7e308, n), erfc = T == Float32 ? collect(range(-6.0f0, 10.06f0, length = n)) : collect(range(-9.0, 27.3, length = n)), erfcx = T == Float32 ? vcat(collect(range(-9.3f0, 10.0f0, length = n)), logrange(T, 10, 1e30, n ÷ 10)) : vcat(collect(range(-26.5, 30.0, length = n)), logrange(T, 30, 1e300, n ÷ 10)), cbrt = vcat(logrange(T, 1e-30, 1e30, n), -logrange(T, 1e-30, 1e30, n ÷ 10)))
# the bounds of the docstrings, in ulps
const BOUNDS = (exp = 1.0, log = 1.7, erfc = 2.7, erfcx = 2.3, cbrt = 0.8)
const REFERENCES = (exp = exp, log = log, erfc = erfc, erfcx = x -> exp(x * x) * erfc(x), cbrt = cbrt)

@testset "Accuracy against BigFloat" begin
    for T in (Float32, Float64)
        dom = domain(T, 50_001)
        for name in keys(BOUNDS)
            w = worst_ulp(getfield(B, name), REFERENCES[name], dom[name])
            @test w <= BOUNDS[name] || error("$name in $T: $w ulp")
        end
        # sqrt is the hardware instruction
        xs = logrange(T, 1e-30, 1e30, 1001)
        @test B.sqrt.(xs) == sqrt.(xs)
        # erfc and erfcx from one evaluation: the same values as the two functions, up to the reflection of erfcx
        xs = collect(range(T(-5), T(5), length = 1001))
        both = B.erfc_and_erfcx.(xs)
        @test first.(both) ≈ B.erfc.(xs) rtol = 4 * eps(T)
        @test last.(both) ≈ B.erfcx.(xs) rtol = 4 * eps(T)
        xs = abs.(xs)
        @test B.erfc_and_erfcx_nonnegative.(xs) == B.erfc_and_erfcx.(xs)
    end
end

@testset "Special values" begin
    for T in (Float32, Float64)
        nan, inf = T(NaN), T(Inf)
        @test isnan(B.exp(nan)) && B.exp(inf) == inf && B.exp(-inf) == 0 && B.exp(zero(T)) == 1
        @test B.exp(T(1000)) == inf && B.exp(T(-1000)) == 0
        # subnormal results, within an ulp of the subnormal spacing
        x = T == Float32 ? -100.0f0 : -740.0
        @test abs(B.exp(x) - exp(x)) <= nextfloat(zero(T))
        @test B.log(zero(T)) == -inf && B.log(-zero(T)) == -inf && B.log(inf) == inf && B.log(one(T)) == 0
        @test isnan(B.log(-one(T))) && isnan(B.log(nan)) && isnan(B.log(-inf))
        @test B.log(nextfloat(zero(T))) ≈ log(nextfloat(zero(T))) rtol = 2 * eps(T)
        @test isnan(B.sqrt(-one(T)))
        @test B.cbrt(T(-8)) == -2 && B.cbrt(T(27)) == 3 && B.cbrt(zero(T)) === zero(T) && B.cbrt(-zero(T)) === -zero(T)
        @test B.cbrt(inf) == inf && B.cbrt(-inf) == -inf && isnan(B.cbrt(nan))
        @test B.erfc(inf) == 0 && B.erfc(-inf) == 2 && B.erfc(zero(T)) == 1 && B.erfc(T(30)) == 0 && isnan(B.erfc(nan))
        @test B.erfcx(inf) == 0 && B.erfcx(-inf) == inf && B.erfcx(zero(T)) == 1 && B.erfcx(T(-30)) == inf && isnan(B.erfcx(nan))
        @test B.erfcx(floatmax(T)) ≈ erfcx(floatmax(T)) rtol = 2 * eps(T)
        @test all(isnan, B.erfc_and_erfcx(nan))
        @test B.erfc_and_erfcx(inf) == (0, 0) && B.erfc_and_erfcx(-inf) == (2, inf) && B.erfc_and_erfcx_nonnegative(inf) == (0, 0)
    end
end

# The functions of two numbers and of complex numbers (#143): in eps of the modulus of the result, over moderate arguments, the whole range of the
# exponents (where the squares of Base's textbook formulas overflow) and the unit circle, where the logarithm cancels
@testset "Complex functions against BigFloat" begin
    # a result that is zero (the angle 0, the logarithm of 1) has to be exact
    relative(v, r) = v == r ? 0.0 : Float64(abs(big(v) - r) / abs(r)) / eps(real(typeof(v)))
    worst(f, ref, args...) = maximum(relative(f(a...), ref(big.(a)...)) for a in zip(args...))
    for T in (Float32, Float64)
        n = 4001
        angle = T.(range(-20, 20; length = n))
        sizes = (ones(T, n), 1 .+ T.(1e-5 .* sin.(1:n)), T.(exp2.(range(-3, 3; length = n))), T.(exp2.(range(log2(floatmin(T)) + 8, log2(floatmax(T)) - 2; length = n))))
        for size in sizes
            z = @. Complex{T}(size * cos(angle), size * sin(angle))
            @test worst(B.log, log, z) <= 2
            @test worst(B.sqrt, sqrt, z) <= 1.3
            @test worst((y, x) -> B.atan(y, x), atan, imag.(z), real.(z)) <= 4 # 2.3 ulp of the result
            w = circshift(z, 1000) # of a modulus that leaves the quotient in the range of the normal numbers
            kept = [floatmin(T) * 2^8 < abs(big(a) / big(b)) < floatmax(T) / 8 && abs(a) < floatmax(T) / 16 for (a, b) in zip(z, w)]
            @test worst(B.divide, /, z[kept], w[kept]) <= 2
        end
        @test worst(B.exp, exp, Complex{T}.(range(-30, 30; length = n), range(300, -300; length = n))) <= 1.4
        # up to the limit of sincos, and at the multiples of π/4, where the quadrant changes and one of the two is close to zero
        for x in (T.(range(-300, 300; length = n)), T.(B.sincos_max(T) .* range(-1, 1; length = n)), T.((1:n) .* (big(π) / 4)), prevfloat.(T.((1:n) .* (big(π) / 4))))
            @test worst_ulp(first ∘ B.sincos, sin, x) <= 1.5
            @test worst_ulp(last ∘ B.sincos, cos, x) <= 1.5
        end
    end
end

@testset "Complex functions, special values" begin
    for T in (Float32, Float64)
        nan, inf = T(NaN), T(Inf)
        # the signs of zero, the branch cuts, the largest and the smallest numbers: as Base
        numbers = T[0, -0.0, 1, -1, floatmax(T), -floatmax(T), nextfloat(zero(T)), floatmin(T)]
        same(a::Real, b::Real) = isapprox(a, b; rtol = 4 * eps(typeof(a))) && signbit(a) == signbit(b)
        same(a::Complex, b::Complex) = same(real(a), real(b)) && same(imag(a), imag(b))
        for x in numbers, y in numbers
            z = Complex(x, y)
            @test same(B.atan(y, x), atan(y, x))
            @test same(B.log(z), log(z))
            @test same(B.sqrt(z), sqrt(z))
        end
        @test isnan(B.atan(nan, one(T))) && isnan(B.atan(one(T), nan))
        @test B.sincos(zero(T)) == (0, 1)
        # NaN above the limit of the reduction, never a wrong number
        @test all(isnan, B.sincos(2 * B.sincos_max(T))) && all(isnan, B.sincos(-inf)) && all(isnan, B.sincos(nan))
        @test iszero(B.exp(Complex(-inf, one(T))))
        @test isnan(B.divide(one(Complex{T}), zero(Complex{T})))
    end
end

@testset "Types" begin
    for T in (Float32, Float64), f in (B.exp, B.log, B.sqrt, B.cbrt, B.erfc, B.erfcx)
        @test @inferred(f(T(0.5))) isa T
    end
    @test @inferred(B.erfc_and_erfcx(0.5f0)) isa Tuple{Float32, Float32}
    for T in (Float32, Float64)
        z = Complex{T}(0.5, 2)
        @test all(f -> @inferred(f(z)) isa Complex{T}, (B.exp, B.log, B.sqrt))
        @test @inferred(B.divide(z, z)) isa Complex{T} && @inferred(B.atan(T(1), T(2))) isa T && @inferred(B.sincos(T(1))) isa Tuple{T, T}
    end
    # allocations of a reduction: core/vectorization.jl (16 B with --check-bounds=yes, as Pkg.test runs)
end

@testset "Other number types" begin
    @test B.exp(big(1)) == exp(big(1))
    @test B.log(big(2)) == log(big(2))
    @test B.sqrt(big(2)) == sqrt(big(2))
    @test B.cbrt(big(2)) == cbrt(big(2))
    @test B.erfc(big(0.5)) == erfc(big(0.5))
    @test B.erfcx(big(0.5)) == erfcx(big(0.5))
    @test B.erfc_and_erfcx(big(0.5)) == B.erfc_and_erfcx_nonnegative(big(0.5)) == (erfc(big(0.5)), erfcx(big(0.5)))
    @test B.erfc(Float16(0.5)) === erfc(Float16(0.5))
    @test B.exp(1) === exp(1)
    @test_throws DomainError B.log(-1.0 + 0 * big(1))
    z = complex(big(0.5), big(2))
    @test B.exp(z) == exp(z) && B.log(z) == log(z) && B.sqrt(z) == sqrt(z) && B.divide(z, 2) == z / 2
    @test B.sincos(big(2)) == sincos(big(2)) && B.atan(big(1), 2) == atan(big(1), 2)
end

# The constants of the kernels, of the type of the argument, against BigFloat; called at run time (types in a Vector{Any}:
# the kernels fold them at compile time)
@testset "Constants" begin
    for T in Any[Float32, Float64]
        @test B.two_to_mantissa_bits(T) == T(2)^(precision(T) - 1)
        @test B.log2_e(T) == T(log2(big(ℯ)))
        @test B.two_over_sqrtπ(T) == T(2 / sqrt(big(π)))
        @test B.inv_sqrtπ(T) == T(1 / sqrt(big(π)))
        @test B.sqrt_half(T) == T(sqrt(big(1) / 2))
        # ln 2 = hi + lo, lo rounded once
        @test abs(big(B.ln2_hi(T)) + big(B.ln2_lo(T)) - log(big(2))) <= eps(B.ln2_lo(T))
        # exp overflows above exp_max and underflows to 0 below exp_min
        @test isinf(exp(B.exp_max(T))) && iszero(exp(B.exp_min(T)))
        @test all(c -> c(T) isa T, Any[B.ln2_hi, B.ln2_lo, B.exp_min, B.exp_max, B.erfcx_k, B.erfcx_asymptotic, B.erfc_underflow, B.sincos_max])
        @test B.two_over_pi(T) == T(2 / big(π)) && B.tan_pi_8(T) == T(sqrt(big(2)) - 1) && B.integer_shift(T) == 3 * T(2)^(precision(T) - 2)
        p1, p2, p3 = B.half_pi(T)
        @test p1 == T(big(π) / 2) && p2 == T(big(π) / 2 - p1) && p3 == T(big(π) / 2 - p1 - p2)
    end
end

# The include of the scalar solver in the branch-free module (stage 04): every function definition @inline, nested
# includes too; runs when the package is loaded, here on expressions
@testset "Inline definitions" begin
    inline_definitions = FinancialToolbox.LetsBeRationalBranchFree.inline_definitions
    is_inline(ex) = Meta.isexpr(ex, :macrocall) && ex.args[1] === Symbol("@inline")
    @test is_inline(inline_definitions(:(f(x) = x)))
    @test is_inline(inline_definitions(:(function f(x::T) where {T}
        return x
    end)))
    @test is_inline(inline_definitions(:(@noinline f(x) = x))) && inline_definitions(:(@inline f(x) = x)) == :(@inline f(x) = x)
    @test inline_definitions(:(x = 1)) == :(x = 1)
    @test inline_definitions(:(include("file.jl"))).args[2] === inline_definitions
end

# frule and rrule: the exact derivatives, against BigFloat
@testset "Derivative rules" begin
    derivatives = (exp = exp, log = inv, sqrt = x -> 1 / (2 * sqrt(x)), cbrt = x -> cbrt(x) / (3 * x), erfc = x -> -2 / sqrt(big(π)) * exp(-x * x), erfcx = x -> 2 * x * exp(x * x) * erfc(x) - 2 / sqrt(big(π)))
    for T in (Float32, Float64), (name, derivative) in pairs(derivatives), x in T.((0.3, 1.7, 4.2))
        f = getfield(B, name)
        Ω, dΩ = ChainRulesCore.frule((NoTangent(), T(2)), f, x)
        Ωr, pullback = ChainRulesCore.rrule(f, x)
        @test Ω === f(x) === Ωr
        # erfcx' = 2x·erfcx - 2/√π cancels: an absolute tolerance on terms of order one
        @test dΩ isa T && isapprox(dΩ, 2 * derivative(big(x)); rtol = 8 * eps(T), atol = 64 * eps(T))
        @test isapprox(pullback(one(T))[2], derivative(big(x)); rtol = 8 * eps(T), atol = 32 * eps(T))
    end
end

# The rules of the complex functions, of atan(y, x) and of sincos, along a direction of each argument against Base's in BigFloat; the cotangents
# by the identity of the two modes, Re(conj(ΔΩ) dΩ) = Σ Re(conj(x̄) dx)
@testset "Derivative rules, complex functions" begin
    step = big(1e-30)
    for T in (Float32, Float64), point in ((0.3, 1.7), (-1.2, 0.4), (-0.5, -2.1))
        z, w, dz, dw, ΔΩ = Complex{T}(point...), Complex{T}(0.8, -1.3), Complex{T}(0.7, 0.2), Complex{T}(-0.4, 1.1), Complex{T}(0.9, -0.6)
        cases = ((B.exp, exp, (z,), (dz,), ΔΩ), (B.log, log, (z,), (dz,), ΔΩ), (B.sqrt, sqrt, (z,), (dz,), ΔΩ), (B.divide, /, (z, w), (dz, dw), ΔΩ), (B.atan, atan, reim(z), reim(dz), T(0.9)), (B.sincos, sincos, (T(7 * point[1]),), (T(0.7),), (T(0.9), T(-0.6))))
        for (f, base, args, directions, cotangent) in cases
            Ω, dΩ = ChainRulesCore.frule((NoTangent(), directions...), f, args...)
            Ωr, pullback = ChainRulesCore.rrule(f, args...)
            @test Ω === f(args...) === Ωr
            exact = (base(map((x, d) -> big(x) + step * d, args, directions)...) .- base(map((x, d) -> big(x) - step * d, args, directions)...)) ./ 2step
            @test all(isapprox.(Tuple(dΩ), Tuple(exact); rtol = 16 * eps(T)))
            inner(a, b) = sum(map((x, y) -> real(conj(x) * y), Tuple(a), Tuple(b)))
            @test isapprox(inner(cotangent, dΩ), inner(pullback(cotangent)[2:end], directions); rtol = 32 * eps(T), atol = 32 * eps(T))
        end
    end
end

# The minimax coefficients of the module, refitted (the Float64 erfcx fit takes minutes: print_fits() in fit.jl)
@testset "Remez fits" begin
    include(joinpath(@__DIR__, "..", "..", "src", "00_branch_free_math", "fit.jl"))
    setprecision(BigFloat, 256) do
        for (fit, coefficients) in ((() -> fit_exp(FITS.exp[1]), B.exp_coefficients(Float32)), (() -> fit_log(FITS.log[1]), B.log_coefficients(Float32)), (() -> fit_log(FITS.log[2]), B.log_coefficients(Float64)), (() -> fit_sin(FITS.sin[1]), B.sin_coefficients(Float32)), (() -> fit_sin(FITS.sin[2]), B.sin_coefficients(Float64)), (() -> fit_cos(FITS.cos[1]), B.cos_coefficients(Float32)), (() -> fit_cos(FITS.cos[2]), B.cos_coefficients(Float64)), (() -> fit_atan(FITS.atan[1]), B.atan_coefficients(Float32)), (() -> fit_atan(FITS.atan[2]), B.atan_coefficients(Float64)), (() -> fit_erfcx(3, FITS.erfcx[1]), B.erfcx_coefficients(Float32)))
            p, _ = fit()
            T = eltype(coefficients)
            @test all(isapprox.(T.(p), coefficients; rtol = 2 * eps(T)))
        end
    end
end
