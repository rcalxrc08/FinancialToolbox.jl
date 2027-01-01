# Forward mode number types: ForwardDiff, DualNumbers and HyperDualNumbers. First derivatives of the prices against the
# shared references (DERIVATIVE_CASES), of blsdelta against the closed form vanna, the implied volatility (solved on
# the values, derivatives by the implicit function theorem), second derivatives with HyperDualNumbers.
include(joinpath(@__DIR__, "..", "setup.jl"))
using ForwardDiff, DualNumbers, HyperDualNumbers

# name => (x -> number seeded with dx = 1, first derivative, value)
const FORWARD_TYPES = ("ForwardDiff" => (x -> ForwardDiff.Dual(x, one(x)), y -> ForwardDiff.partials(y)[1], ForwardDiff.value), "DualNumbers" => (x -> DualNumbers.Dual(x, one(x)), DualNumbers.epsilon, DualNumbers.value), "HyperDualNumbers" => (x -> HyperDualNumbers.Hyper(x, one(x), one(x), zero(x)), y -> y.epsilon1, y -> y.value))

@testset "$name" for (name, (seed, derivative, value)) in FORWARD_TYPES
    # prices of the European and barrier options, against the shared references
    test_derivative_cases((f, x) -> ntuple(i -> derivative(f(seeded(seed, x, i)...)), length(x)))
    (; S0, K, r, T, σ, d) = REFERENCE
    toll = 1e-13
    for FlagIsCall in (true, false)
        g = closed_form_greeks(FlagIsCall)
        @test abs(derivative(blsdelta(S0, K, r, T, seed(σ), d, FlagIsCall)) - g.vanna) < toll
        # implied volatility: of a price with the same dependence on S0, σ is constant; dσ/dprice = 1 / vega
        vol = blsimpv(seed(S0), K, r, T, blsprice(seed(S0), K, r, T, σ, d, FlagIsCall), d, FlagIsCall)
        @test abs(value(vol) - σ) < toll
        @test abs(derivative(vol)) < toll
        vol = blsimpv(seed(S0), K, r, T, blsprice(seed(S0), K, r, T, seed(σ), d, FlagIsCall), d, FlagIsCall)
        @test abs(derivative(vol) - 1) < toll
        @test abs(derivative(blsimpv(S0, K, r, T, seed(g.price), d, FlagIsCall)) - 1 / g.vega) < toll
        vol = blkimpv(seed(S0), K, r, T, blkprice(seed(S0), K, r, T, σ, FlagIsCall), FlagIsCall)
        @test abs(value(vol) - σ) < toll
        @test abs(derivative(vol)) < toll
    end
    # input validation is generic code: one check per input
    x = Any[S0, K, r, T, σ, d]
    for i in (1, 2, 4, 5)
        y = copy(x)
        y[i] = -seed(y[i])
        @test_throws DomainError blsprice(y...)
    end
    @test_throws DomainError blsimpv(seed(S0), K, r, T, -0.2, d)
end

# The branch-free functions have methods for the duals of Float32 and Float64; nested duals take Base's functions
@testset "Branch-free complex functions" begin
    test_branch_free_derivatives(ForwardDiff.gradient)
    for f in (BRANCH_FREE_CASES.exp, BRANCH_FREE_CASES.divide, BRANCH_FREE_CASES.sincos)
        x = [0.7, -1.9]
        @test ForwardDiff.hessian(f, x) ≈ ForwardDiff.hessian(f, big.(x)) rtol = 1e-14
    end
    # on the branch cut, the root of the plain numbers, whatever the partials
    z = Complex(ForwardDiff.Dual(-4.0, 1.0), ForwardDiff.Dual(0.0, -1.0))
    root = BRANCH_FREE.sqrt(z)
    @test ForwardDiff.value(imag(root)) == 2 && ForwardDiff.partials(imag(root))[1] ≈ -1 / 4 && ForwardDiff.partials(real(root))[1] ≈ -1 / 4
end

@testset "HyperDualNumbers: second order" begin
    test_derivative_cases(gamma = (f, x) -> f(Hyper(x[1], 1.0, 1.0, 0.0), Base.tail(x)...).epsilon12)
    (; S0, K, r, T, σ, d) = REFERENCE
    toll = 1e-13
    S0_h = Hyper(S0, 1.0, 1.0, 0.0)
    K_h = Hyper(K, 1.0, 1.0, 0.0)
    σ_h = Hyper(σ, 1.0, 2.0, 3.0)
    for FlagIsCall in (true, false)
        g = closed_form_greeks(FlagIsCall)
        @test abs(blsprice(Hyper(S0, 1.0, 0.0, 0.0), K, r, T, Hyper(σ, 0.0, 1.0, 0.0), d, FlagIsCall).epsilon12 - g.vanna) < toll
        # the implied volatility recovers σ to the second order
        vol = blsimpv(S0_h, K, r, T, blsprice(S0_h, K, r, T, σ, d, FlagIsCall), d, FlagIsCall)
        @test abs(vol.value - σ) < toll
        @test abs(vol.epsilon1) < toll
        @test abs(vol.epsilon12) < toll
        vol = blsimpv(S0_h, K_h, r, T, blsprice(S0_h, K_h, r, T, σ_h, d, FlagIsCall), d, FlagIsCall)
        @test abs(vol.value - σ_h.value) < toll
        @test abs(vol.epsilon1 - σ_h.epsilon1) < toll
        @test abs(vol.epsilon2 - σ_h.epsilon2) < toll
        @test abs(vol.epsilon12 - σ_h.epsilon12) < toll
    end
end

# The implied volatility where the arguments are dual numbers of different depths: in the derivative in one input (inner) of
# the derivative in another (outer), some have both levels and some the outer one only (D-017). Every pair of inputs, the
# volatility behind the price included, in both orders, against central differences of the first derivatives.
@testset "Mixed second derivatives of the implied volatility, ForwardDiff in ForwardDiff" begin
    x0 = (100.0, 110.0, 0.01, 0.7, 0.02, 0.25)
    shifted(x, i, t) = ntuple(k -> k == i ? x[k] + t : x[k], 6)
    # not the volatility itself: the price is 1% above that of σ
    black_scholes(S0, K, r, T, d, σ) = blsimpv(S0, K, r, T, 1.01 * blsprice(S0, K, r, T, σ, d), d)
    black(F0, K, r, T, d, σ) = blkimpv(F0, K, r, T, 1.01 * blkprice(F0, K, r, T, σ))
    for f in (black_scholes, black)
        first_derivative(i, x) = ForwardDiff.derivative(t -> f(shifted(x, i, t)...), 0.0)
        for inner = 1:6, outer = 1:6
            h = 1e-5 * max(1, x0[outer])
            reference = (first_derivative(inner, shifted(x0, outer, h)) - first_derivative(inner, shifted(x0, outer, -h))) / 2h
            @test ForwardDiff.derivative(t -> first_derivative(inner, shifted(x0, outer, t)), 0.0) ≈ reference rtol = 1e-6 atol = 1e-8
        end
    end
end

# The type of the implied volatility is known in the second and the third derivative, nested in the price only and in every input: Julia 1.10 gave
# Any, which a GPU kernel cannot hold (FinancialCalibrator.jl#100).
@testset "Inferred nested derivatives of the implied volatility, ForwardDiff" begin
    price = blsprice(100.0, 110.0, 0.01, 0.7, 0.25, 0.02)
    in_the_price(p) = blsimpv(100.0, 110.0, 0.01, 0.7, p, 0.02)
    in_every_input(t) = blsimpv(100.0 * t, 110.0 * t, 0.01 * t, 0.7 * t, price * t, 0.02 * t)
    black(p) = blkimpv(100.0, 110.0, 0.01, 0.7, p)
    second(f, x) = ForwardDiff.derivative(t -> ForwardDiff.derivative(f, t), x)
    third(f, x) = ForwardDiff.derivative(t -> second(f, t), x)
    for (f, x) in ((in_the_price, price), (in_every_input, 1.0), (black, price))
        @test (@inferred second(f, x)) isa Float64
        @test (@inferred third(f, x)) isa Float64
    end
end
