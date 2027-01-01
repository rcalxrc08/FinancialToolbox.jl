# Mooncake, reverse and forward mode through DifferentiationInterface: blprice_impl and blimpv are primitives (their
# ChainRulesCore rules), checked against ForwardDiff. The NDual of Mooncake (GPU broadcasts) is called directly.
include(joinpath(@__DIR__, "..", "setup.jl"))
using Mooncake, ForwardDiff, ChainRulesCore
import DifferentiationInterface as DI

const S0, K, r, T, σ, d = 100.0, 100.0, 0.02, 1.0, 0.2, 0.01

for sig in (Tuple{typeof(FinancialToolbox.blimpv), Float64, Float64, Float64, Float64, Bool, Float64, Int}, Tuple{typeof(FinancialToolbox.blprice_impl), Float64, Float64, Float64, Float64, Bool})
    @test Mooncake.is_primitive(Mooncake.DefaultCtx, Mooncake.ReverseMode, sig, Base.get_world_counter())
end

# European and barrier options, against the shared references
@testset "Derivative cases" begin
    for backend in (DI.AutoMooncake(), DI.AutoMooncakeForward())
        test_derivative_cases((f, x) -> Tuple(DI.gradient(y -> f(y...), backend, collect(x))))
    end
end

@testset "Gradients" begin
    x = [S0, K, r, T, σ, d]
    for FlagIsCall in (true, false)
        # scalars read from views: Mooncake differentiates with respect to the vector
        impv(x) = @views blsimpv(x[1:1][], x[2:2][], x[3:3][], x[4:4][], x[5:5][], x[6:6][], FlagIsCall, 1e-12, 4)
        price(x) = @views blsprice(x[1:1][], x[2:2][], x[3:3][], x[4:4][], x[5:5][], x[6:6][], FlagIsCall)
        black(x) = @views blkprice(x[1:1][], x[2:2][], x[3:3][], x[4:4][], x[5:5][], FlagIsCall)
        x_impv = [x[1:4]; blsprice(x..., FlagIsCall); d]
        for (f, x0) in ((impv, x_impv), (price, x), (black, x[1:5]))
            g_ref = ForwardDiff.gradient(f, x0)
            for backend in (DI.AutoMooncake(), DI.AutoMooncakeForward())
                @test DI.gradient(f, DI.prepare_gradient(f, backend, x0), backend, x0) ≈ g_ref
            end
        end
    end
end

# ChainRulesCore rules of blimpv: the derivatives are -(∂price/∂θ) / vega, and 1 / vega with respect to the price
@testset "ChainRulesCore rules of blimpv" begin
    price = blsprice(S0, K, r, T, σ, d)
    σ_rr, pullback = ChainRulesCore.rrule(FinancialToolbox.blimpv, S0, K, T, price, true, 1e-12, 4)
    _, dS0, dK, dT, dprice = pullback(1.0)
    σ_fr, dσ = ChainRulesCore.frule((NoTangent(), 1.0, 2.0, 3.0, 4.0, NoTangent(), NoTangent(), NoTangent()), FinancialToolbox.blimpv, S0, K, T, price, true, 1e-12, 4)
    @test σ_rr == σ_fr
    @test dprice ≈ 1 / FinancialToolbox.blvega_impl(S0, K, T, σ_rr)
    @test dσ ≈ dS0 + 2 * dK + 3 * dT + 4 * dprice
end

# Mooncake differentiates GPU broadcasts with its own dual numbers (Nfwd.NDual): the extension solves on the values and
# adds the derivatives. Called directly here, on the CPU.
if isdefined(Mooncake, :Nfwd) && isdefined(Mooncake.Nfwd, :NDual)
    @testset "Mooncake NDual" begin
        K = 95.0
        price = blsprice(S0, K, r, T, σ, d)
        vega = blsvega(S0, K, r, T, σ, d)
        y = blsimpv(S0, K, r, T, Mooncake.Nfwd.NDual{Float64, 2}(price, (1.0, 2.0)), d)
        @test y.value ≈ σ
        @test y.partials[1] ≈ inv(vega)
        @test y.partials[2] ≈ 2 * inv(vega)
        y = blsimpv(Mooncake.Nfwd.NDual{Float64, 1}(S0, (1.0,)), K, r, T, price, d)
        @test y.partials[1] ≈ ForwardDiff.derivative(s -> blsimpv(s, K, r, T, price, d), S0)
    end
end

# Vectorized broadcasts (D-012): a broadcast over numbers and arrays, top-level or fused into another one (an argument
# of `.-`, evaluated first), is branch_free_broadcast, a primitive whose rule evaluates the values and the partials in
# one vectorized pass; in one with a nested broadcast as an argument (fused_sum), the branch-free element functions are
# primitives (the rules of the scalar ones), and so are the elementary functions of BranchFreeMath. Against
# ForwardDiff, whose dual numbers take the scalar broadcast.
@testset "Vectorized broadcasts" begin
    B = FinancialToolbox.BranchFreeMath
    FT = FinancialToolbox
    for sig in (Tuple{typeof(FT.blimpv_branch_free), Float64, Float64, Float64, Float64, Bool, Float64, Int}, Tuple{typeof(FT.blprice_impl_branch_free), Float32, Float32, Float32, Float32, Bool}, Tuple{typeof(B.erfc), Float32}, Tuple{typeof(B.exp), Float64}, Tuple{typeof(FT.branch_free_broadcast), typeof(FT.blsimpv_branch_free), Float64, Vector{Float64}, Float64, Float64, Vector{Float64}, Float64, Vector{Bool}}, Tuple{typeof(FT.branch_free_broadcast), typeof(FT.blkprice_branch_free), Float32, Vector{Float32}, Float32, Float32, Vector{Float32}})
        @test Mooncake.is_primitive(Mooncake.DefaultCtx, Mooncake.ReverseMode, sig, Base.get_world_counter())
    end
    for F in (Float32, Float64)
        Ks = F[80, 100, 120]
        σs = F[0.3, 0.25, 0.22]
        flags = [false, true, true]
        s0, rr, M, dd = F(S0), F(r), F(T), F(d)
        Ps = blsprice.(s0, Ks, rr, M, σs, dd, flags)
        PB = blkprice.(s0, Ks, rr, M, σs, flags)
        price_sum(v) = sum(blsprice.(v[1], Ks, rr, M, v[2:4], dd, flags))
        impv_sum(v) = sum(blsimpv.(v[1], Ks, rr, M, v[2:4], dd, flags))
        black_sum(v) = sum(blkprice.(v[1], Ks, rr, M, v[2:4], flags))
        blkimpv_sum(v) = sum(blkimpv.(v[1], Ks, rr, M, v[2:4], flags))
        fused_sum(v) = sum(blsprice.(v[1], Ks, rr, M, 2 .* v[2:4], dd, flags))
        # call flags as a BitVector (taken as a Vector{Bool}); a grid of strikes × maturities (the scalar broadcast)
        bit_flags = BitVector(flags)
        bit_sum(v) = sum(blsimpv.(v[1], Ks, rr, M, v[2:4], dd, bit_flags))
        # the implied volatilities fed to another broadcast, as a calibration does: a broadcast of one type whatever
        # the values, which Enzyme needs (a Union there was an IllegalTypeAnalysisException), and the same fused
        chained_sum(v) = (σ = blsimpv.(v[1], Ks, rr, M, v[2:4], dd, bit_flags);
        sum(abs2, σ .- σs ./ 2))
        outer_sum(v) = sum(abs2, blsimpv.(v[1], Ks, rr, M, v[2:4], dd, bit_flags) .- σs ./ 2)
        # nested broadcasts over the rates (exp(r * T) differentiated) and over the strikes (no vega: T and σ constant)
        rate_sum(v) = sum(blsprice.(v[1], Ks, 1 .* v[2:4], M, σs, dd, flags))
        strike_sum(v) = sum(blsprice.(v[1], 1 .* v[2:4], rr, M, σs, dd, flags))
        Ms = F[0.5 1 2]
        Pm = blsprice.(s0, Ks, rr, Ms, σs, dd)
        grid_sum(v) = sum(blsimpv.(v[1], Ks, rr, reshape(v[2:4], 1, 3), Pm, dd))
        # the pullback computes the partials from the values and the arguments (#99): an argument broadcast along the
        # vector (an array of length 1, the scalar path), the values changed in place and an argument overwritten
        # after the broadcast
        spot_sum(v) = sum(blsprice.(v[1:1], Ks, rr, M, v[2:4], dd, flags))
        squared_sum(v) = (σ = blsimpv.(v[1], Ks, rr, M, v[2:4], dd, flags);
        σ .*= σ;
        sum(σ))
        # a view as an argument: its fdata is its parent's, so the native rule takes the ChainRules rules there
        view_sum(v) = sum(blsprice.(v[1], Ks, rr, M, view(v, 2:4), dd, flags))
        overwritten_sum(v) = (p = v[2:4];
        σ = blsimpv.(v[1], Ks, rr, M, p, dd, flags);
        p .= 0;
        sum(abs2, σ))
        for (f, x) in ((price_sum, [s0; σs]), (impv_sum, [s0; Ps]), (black_sum, [s0; σs]), (blkimpv_sum, [s0; PB]), (fused_sum, [s0; σs ./ 2]), (bit_sum, [s0; Ps]), (chained_sum, [s0; Ps]), (outer_sum, [s0; Ps]), (rate_sum, [s0; fill(rr, 3)]), (strike_sum, [s0; Ks]), (grid_sum, [s0; vec(Ms)]), (spot_sum, [s0; σs]), (squared_sum, [s0; Ps]), (overwritten_sum, [s0; Ps]), (view_sum, [s0; σs]))
            g_ref = ForwardDiff.gradient(f, x)
            for backend in (DI.AutoMooncake(), DI.AutoMooncakeForward())
                @test DI.gradient(f, backend, x) ≈ g_ref rtol = 100 * eps(F)
            end
        end
    end
end

@testset "Branch-free complex functions" begin
    for backend in (DI.AutoMooncake(), DI.AutoMooncakeForward())
        test_branch_free_derivatives((f, x) -> DI.gradient(f, backend, x))
    end
end
