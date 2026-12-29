# FinancialToolbox.PrimalValues (#81): the value of a number without its derivatives, one level and innermost, for the
# number types of the extensions; plain numbers are their own value and any other Real fails.
include(joinpath(@__DIR__, "..", "setup.jl"))
using ForwardDiff, DualNumbers, HyperDualNumbers, TaylorSeries, ReverseDiff, Zygote, Mooncake, Enzyme
using DifferentiationInterface: DifferentiationInterface, SecondOrder, AutoMooncake, AutoMooncakeForward
using FinancialToolbox.PrimalValues: primal_value, innermost_value

struct NoPrimalValue <: Real end

@testset "PrimalValues" begin
    @testset "plain numbers" for x in (1.5, 1.5f0, 3, 3 // 4, π, 1.0 + 2.0im)
        @test primal_value(x) === x
        @test innermost_value(x) === x
    end
    @testset "ForwardDiff, nested" begin
        d = ForwardDiff.Dual{Nothing}(1.5, 1.0)
        dd = ForwardDiff.Dual{Val{:outer}}(d, d)
        @test primal_value(d) === 1.5
        @test primal_value(dd) === d
        @test innermost_value(dd) === 1.5
        @test innermost_value(complex(dd, dd)) === complex(1.5, 1.5)
    end
    @testset "DualNumbers, HyperDualNumbers" begin
        @test primal_value(DualNumbers.Dual(2.0f0, 1.0f0)) === 2.0f0
        @test primal_value(Hyper(2.0, 1.0, 1.0, 0.0)) === 2.0
        fd(v) = ForwardDiff.Dual{Nothing}(v, 1.0)
        @test innermost_value(Hyper(fd(2.0), fd(1.0), fd(1.0), fd(0.0))) === 2.0
    end
    @testset "TaylorSeries" begin
        @test primal_value(Taylor1([2.0, 1.0], 3)) === 2.0
        # TaylorN variables as in taylor_series.jl: a JetSpace of their own from TaylorSeries 0.23, set_variables before
        x, y = isdefined(TaylorSeries, :JetSpace) ? TaylorSeries.variables(TaylorSeries.JetSpace(; order = 2, variables = "x y")) : TaylorSeries.set_variables("x y"; order = 2)
        @test primal_value(2.0 + x + y) === 2.0
    end
    @testset "ReverseDiff" begin
        tape = ReverseDiff.InstructionTape()
        t = ReverseDiff.track(2.5, tape)
        @test primal_value(t) === 2.5
        @test innermost_value(t) === 2.5
    end
    @test_throws MethodError primal_value(NoPrimalValue())
    # no derivative in reverse or forward mode: d/dx (value(x) * x) = value(x)
    @testset "the derivative stops at the value: $name" for (name, grad) in ("Zygote" => f -> only(Zygote.gradient(f, 2.0)), "Mooncake reverse" => f -> Mooncake.value_and_gradient!!(Mooncake.prepare_gradient_cache(f, 2.0), f, 2.0)[2][2], "Mooncake forward" => f -> Mooncake.value_and_gradient!!(Mooncake.prepare_derivative_cache(f, 2.0), f, 2.0)[2][2], "Enzyme reverse" => f -> only(only(Enzyme.autodiff(Enzyme.Reverse, Enzyme.Const(f), Enzyme.Active, Enzyme.Active(2.0)))), "Enzyme forward" => f -> only(Enzyme.autodiff(Enzyme.Forward, Enzyme.Const(f), Enzyme.Duplicated(2.0, 1.0))))
        @test grad(x -> primal_value(x) * x) == 2.0
        @test grad(x -> innermost_value(x) * x) == 2.0
    end
    # Second order: the value stays a constant, as with nested dual numbers. The Hessian of DifferentiationInterface with
    # Mooncake, which differentiates its gradient, was wrong without an error, Enzyme's on Julia 1.10 and 1.11 too.
    @testset "the second derivative stops at the innermost value: $name" for (name, hess) in ("Mooncake" => (f, x) -> DifferentiationInterface.hessian(f, SecondOrder(AutoMooncakeForward(; config = Mooncake.Config(; enable_nfwd = false)), AutoMooncake(; config = nothing)), x), "Enzyme" => (f, x) -> reduce(hcat, Enzyme.gradient(Enzyme.set_runtime_activity(Enzyme.Forward), Enzyme.Const(y -> Enzyme.gradient(Enzyme.set_runtime_activity(Enzyme.Reverse), Enzyme.Const(f), y)[1]), x)))
        x = [2.0, 0.5]
        for f in (x -> innermost_value(x[1]) * x[1] * x[2]^2, x -> exp(x[1] * x[2] - innermost_value(x[1] * x[2])), x -> real(innermost_value(complex(x[1], x[2])) * complex(x[1], x[2]) * x[2]))
            @test hess(f, x) ≈ ForwardDiff.hessian(f, x)
        end
    end
end

# The implied volatility of dual numbers and of series removes a level of derivatives and is differentiated by another
# back-end (D-021): with primal_value, a constant for Enzyme and Mooncake, the second derivative was wrong without an error.
@testset "The implied volatility, a back-end with dual numbers or series" begin
    enzyme_forward(f, x) = only(Enzyme.autodiff(Forward, Const(f), Duplicated(x, one(x))))
    enzyme_reverse(f, x) = only(only(Enzyme.autodiff(Reverse, Const(f), Active, Active(x))))
    mooncake_reverse(f, x) = Mooncake.value_and_gradient!!(Mooncake.prepare_gradient_cache(f, x), f, x)[2][2]
    volatility(price) = blsimpv(100.0, 105.0, 0.01, 1.0, price, 0.0)
    round_trip(σ) = blsimpv(100.0, 105.0, 0.01, 1.0, blsprice(100.0, 105.0, 0.01, 1.0, σ, 0.0), 0.0)
    in_the_forward(F0) = blkimpv(F0, 105.0, 0.01, 1.0, 10.0)
    @testset "$f" for (f, x) in ((volatility, 10.0), (round_trip, 0.2), (in_the_forward, 100.0))
        first_derivative(y) = ForwardDiff.derivative(f, y)
        exact = ForwardDiff.derivative(first_derivative, x)
        @test ForwardDiff.derivative(y -> enzyme_forward(f, y), x) ≈ exact atol = 1e-13
        @testset "$name" for (name, derivative) in ("Enzyme forward" => enzyme_forward, "Enzyme reverse" => enzyme_reverse, "Mooncake" => mooncake_reverse)
            @test derivative(first_derivative, x) ≈ exact atol = 1e-13
            # on Julia 1.10 Enzyme stops at a deepcopy of TaylorSeries, for which it has no rule in forward mode
            (name == "Mooncake" || (name == "Enzyme forward" && VERSION >= v"1.11")) && @test derivative(y -> f(Taylor1([y, 1.0], 2))[1], x) ≈ exact atol = 1e-13
        end
    end
end
