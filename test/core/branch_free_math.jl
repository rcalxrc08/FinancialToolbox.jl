# BranchFreeMath: accuracy against BigFloat, special values, types, allocations, vectorization, the derivative rules,
# the fallbacks of the other number types, and the minimax coefficients, refitted with Remez.jl (the cheap fits).
include(joinpath(@__DIR__, "..", "setup.jl"))
using SpecialFunctions, ChainRulesCore, InteractiveUtils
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

@testset "Types, allocations, vectorization" begin
    for T in (Float32, Float64), f in (B.exp, B.log, B.sqrt, B.cbrt, B.erfc, B.erfcx)
        @test @inferred(f(T(0.5))) isa T
    end
    @test @inferred(B.erfc_and_erfcx(0.5f0)) isa Tuple{Float32, Float32}
    sum_of(f, xs) = sum(f, xs)
    xs = rand(Float32, 100)
    sum_of(B.erfc, xs)
    @test (@allocated sum_of(B.erfc, xs)) == 0
    # a broadcast is a vectorized loop: vectors of Float32 or Float64 in the LLVM code (any SIMD width)
    bc!(f, ys, xs) = (ys .= f.(xs))
    for T in (Float32, Float64), f in (B.exp, B.log, B.cbrt, B.erfc, B.erfcx)
        io = IOBuffer()
        code_llvm(io, bc!, (typeof(f), Vector{T}, Vector{T}); debuginfo = :none)
        @test occursin(T == Float32 ? r"<\d+ x float>" : r"<\d+ x double>", String(take!(io)))
    end
end

@testset "Other number types" begin
    @test B.exp(big(1)) == exp(big(1))
    @test B.log(big(2)) == log(big(2))
    @test B.sqrt(big(2)) == sqrt(big(2))
    @test B.cbrt(big(2)) == cbrt(big(2))
    @test B.erfc(big(0.5)) == erfc(big(0.5))
    @test B.erfcx(big(0.5)) == erfcx(big(0.5))
    @test B.erfc(Float16(0.5)) === erfc(Float16(0.5))
    @test B.exp(1) === exp(1)
    @test_throws DomainError B.log(-1.0 + 0 * big(1))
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

# The minimax coefficients of the module, refitted (the Float64 erfcx fit takes minutes: print_fits() in fit.jl)
@testset "Remez fits" begin
    include(joinpath(@__DIR__, "..", "..", "src", "00_branch_free_math", "fit.jl"))
    setprecision(BigFloat, 256) do
        for (fit, coefficients) in ((() -> fit_exp(FITS.exp[1]), B.exp_coefficients(Float32)), (() -> fit_log(FITS.log[1]), B.log_coefficients(Float32)), (() -> fit_log(FITS.log[2]), B.log_coefficients(Float64)), (() -> fit_erfcx(3, FITS.erfcx[1]), B.erfcx_coefficients(Float32)))
            p, _ = fit()
            T = eltype(coefficients)
            @test all(isapprox.(T.(p), coefficients; rtol = 2 * eps(T)))
        end
    end
end
