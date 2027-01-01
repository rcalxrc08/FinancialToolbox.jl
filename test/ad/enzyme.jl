# Enzyme: rules of blimpv (forward, reverse, batched, mixed activity), blsprice differentiated by Enzyme itself, the
# Jacobian of a strike strip. Against ForwardDiff.
include(joinpath(@__DIR__, "..", "setup.jl"))
using Enzyme, ForwardDiff

const S0, K, r, T, σ, d = 100.0, 95.0, 0.02, 1.2, 0.25, 0.01

@test Base.get_extension(FinancialToolbox, :FinancialToolboxEnzymeCoreExt) !== nothing

# European and barrier options, differentiated by Enzyme itself, against the shared references. A function barrier:
# the closure of each case (it captures the case, with its Float64 fields) is passed as Const with a concrete type,
# otherwise Enzyme reaches it through a dynamic call and asks for a shadow of it
enzyme_gradient(mode, f, x) = Enzyme.gradient(mode, Const(f), x...)
@testset "Derivative cases" begin
    test_derivative_cases((f, x) -> enzyme_gradient(Enzyme.Reverse, f, x))
    test_derivative_cases((f, x) -> enzyme_gradient(Enzyme.Forward, f, x))
end

for FlagIsCall in (true, false)
    price = blsprice(S0, K, r, T, σ, d, FlagIsCall)
    x = [S0, K, r, T, price, d]
    f(x) = @views blsimpv(x[1:1][], x[2:2][], x[3:3][], x[4:4][], x[5:5][], x[6:6][], FlagIsCall, 1e-12, 4)
    g_ref = ForwardDiff.gradient(f, x)

    # Gradient Rev and Fwd
    @test Enzyme.gradient(Enzyme.Reverse, f, x)[1] ≈ g_ref
    @test collect(Enzyme.gradient(Enzyme.Forward, f, x)[1]) ≈ g_ref

    # Mixed activity: only S0 and Price are differentiated
    f_partial(S0, Price) = blsimpv(S0, K, r, T, Price, d, FlagIsCall, 1e-12, 4)
    @test collect(Enzyme.autodiff(Enzyme.Reverse, f_partial, Active, Active(S0), Active(price))[1]) ≈ g_ref[[1, 5]]
    @test Enzyme.autodiff(Enzyme.Forward, f_partial, Duplicated(S0, 1.0), Const(price))[1] ≈ g_ref[1]
    # Batched forward mode with a constant argument
    @test collect(values(Enzyme.autodiff(Enzyme.Forward, f_partial, BatchDuplicated(S0, (1.0, 2.0)), Const(price))[1])) ≈ [g_ref[1], 2 * g_ref[1]]

    # blsprice is differentiated directly by Enzyme
    p(x) = @views blsprice(x[1:1][], x[2:2][], x[3:3][], x[4:4][], x[5:5][], x[6:6][], FlagIsCall)
    xp = [S0, K, r, T, σ, d]
    @test Enzyme.gradient(Enzyme.Reverse, p, xp)[1] ≈ ForwardDiff.gradient(p, xp)
end

# Jacobian of a strike strip (puts and calls): batched reverse mode, forward mode
strikes = (80.0, 100.0, 120.0)
flags = (false, true, true)
prices = [blsprice(S0, k, r, T, v, d, fl) for (k, v, fl) in zip(strikes, (0.3, 0.25, 0.22), flags)]
x_strip = [S0, r, T, d, prices...]
F_strip = let strikes = strikes, flags = flags
    x -> [blsimpv(x[1], strikes[i], x[2], x[3], x[4+i], x[4], flags[i], 1e-12, 4) for i = 1:3]
end
J_ref = ForwardDiff.jacobian(F_strip, x_strip)
@test Enzyme.jacobian(Enzyme.Reverse, F_strip, x_strip)[1] ≈ J_ref
@test Enzyme.jacobian(Enzyme.Reverse, F_strip, x_strip; chunk = Val(3))[1] ≈ J_ref
@test Enzyme.jacobian(Enzyme.Forward, F_strip, x_strip)[1] ≈ J_ref

# Vectorized broadcasts (D-012): a broadcast over numbers and arrays, top-level or fused into another one (an argument
# of `.-`, evaluated first), is branch_free_broadcast, whose rules evaluate the values and the partials in one
# vectorized pass; one with a nested broadcast as an argument (fused_sum) is differentiated element by element,
# through the rules of blimpv (shared with blimpv_branch_free), of blprice_impl_branch_free and of the elementary
# functions of BranchFreeMath. Against ForwardDiff, whose dual numbers take the scalar broadcast.
@testset "Vectorized broadcasts" begin
    for F in (Float32, Float64)
        Ks = F[80, 100, 120]
        σs = F[0.3, 0.25, 0.22]
        flags = [false, true, true]
        s0, rr, M, dd = F(S0), F(r), F(T), F(d)
        Ps = blsprice.(s0, Ks, rr, M, σs, dd, flags)
        PB = blkprice.(s0, Ks, rr, M, σs, flags)
        @test Broadcast.broadcasted(blsimpv, s0, Ks, rr, M, Ps, dd, flags).f === FinancialToolbox.ElementFunction(blsimpv, FinancialToolbox.blsimpv_branch_free, true)
        sig = Tuple{typeof(FinancialToolbox.branch_free_broadcast), typeof(FinancialToolbox.blsimpv_branch_free), F, Vector{F}, F, F, Vector{F}, F, Vector{Bool}}
        @test EnzymeRules.has_frule_from_sig(sig) && EnzymeRules.has_rrule_from_sig(sig)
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
        overwritten_sum(v) = (p = v[2:4];
        σ = blsimpv.(v[1], Ks, rr, M, p, dd, flags);
        p .= 0;
        sum(abs2, σ))
        for (f, x) in ((price_sum, [s0; σs]), (impv_sum, [s0; Ps]), (black_sum, [s0; σs]), (blkimpv_sum, [s0; PB]), (fused_sum, [s0; σs ./ 2]), (bit_sum, [s0; Ps]), (chained_sum, [s0; Ps]), (outer_sum, [s0; Ps]), (rate_sum, [s0; fill(rr, 3)]), (strike_sum, [s0; Ks]), (grid_sum, [s0; vec(Ms)]), (spot_sum, [s0; σs]), (squared_sum, [s0; Ps]), (overwritten_sum, [s0; Ps]))
            g_ref = ForwardDiff.gradient(f, x)
            # Const: the closures capture the strikes and the flags, which carry no derivative
            @test Enzyme.gradient(Enzyme.Reverse, Const(f), x)[1] ≈ g_ref rtol = 100 * eps(F)
            @test collect(Enzyme.gradient(Enzyme.Forward, Const(f), x)[1]) ≈ g_ref rtol = 100 * eps(F)
        end
    end
end

# Enzyme over a ForwardDiff gradient through the vectorized broadcasts of dual numbers (#100), constant arrays next to
# the duals (globals: constant memory for Enzyme): without runtime activity (#108), against nested ForwardDiff. The
# derivative in the spot of the sums, differentiated in a scale of the volatilities or of the prices: the mixed second
# derivatives are not zero (the implied volatilities of prices computed at the same spot would not move with it)
const NESTED_K = collect(range(80.0, 120.0, length = 33))
const NESTED_FLAGS = collect(NESTED_K .>= 100.0)
const NESTED_SIGMAS = collect(range(0.3, 0.2, length = 33))
const NESTED_PRICES = blsprice.(S0, NESTED_K, r, T, NESTED_SIGMAS, d, NESTED_FLAGS)
const NESTED_BLACK = blkprice.(S0, NESTED_K, r, T, NESTED_SIGMAS, NESTED_FLAGS)
@testset "Enzyme over ForwardDiff, broadcasts of duals" begin
    price_sum(p) = sum(blsprice.(p[1], NESTED_K, r, T, p[2] .* NESTED_SIGMAS, d, NESTED_FLAGS))
    impv_sum(p) = sum(blsimpv.(p[1], NESTED_K, r, T, p[2] .* NESTED_PRICES, d, NESTED_FLAGS))
    black_sum(p) = sum(blkimpv.(p[1], NESTED_K, r, T, p[2] .* NESTED_BLACK, NESTED_FLAGS))
    x0 = [S0, 1.0]
    for f in (price_sum, impv_sum, black_sum)
        first_partial(x) = ForwardDiff.gradient(f, x)[1]
        reference = ForwardDiff.gradient(first_partial, x0)[2]
        @test abs(reference) > 1e-3
        @test Enzyme.autodiff(Enzyme.Forward, Const(first_partial), Duplicated(x0, [0.0, 1.0]))[1] ≈ reference rtol = 1e-10
    end
end

# With set_runtime_activity an array that is constant at run time, but not known to be when Enzyme compiles, comes to the rules
# with itself as its shadow: no derivative goes through it, and the reverse pass must not write into it (it changed the strikes
# of the caller). Enzyme's error on such a function advises this mode.
struct MaybeActive{F, V}
    f::F
    K::V
end
(s::MaybeActive)(x) = (K = x[1] > 0 ? s.K : x[1] .* s.K; s.f.(x[2] * S0, K, r, T, x[3], d))
@testset "Runtime activity" begin
    strikes = [80.0, 95.0, 110.0, 120.0]
    forward, reverse = Enzyme.set_runtime_activity(Enzyme.Forward), Enzyme.set_runtime_activity(Enzyme.Reverse)
    for (f, last) in ((blsprice, 0.25), (blsimpv, 40.0))
        s = MaybeActive(f, copy(strikes)); total(x) = sum(abs2, s(x)); x = [1.0, 1.1, last]
        J, g = ForwardDiff.jacobian(s, x), ForwardDiff.gradient(total, x)
        @test collect(Enzyme.gradient(forward, Const(total), x)[1]) ≈ g rtol = 1e-10 # the three directions in one batch
        @test Enzyme.autodiff(forward, Const(total), Duplicated(x, [1.0, 0.0, 1.0]))[1] ≈ g[1] + g[3] rtol = 1e-10
        @test Enzyme.gradient(reverse, Const(total), x)[1] ≈ g rtol = 1e-10
        @test Enzyme.jacobian(reverse, Const(s), x)[1] ≈ J rtol = 1e-10
        @test s.K == strikes
    end
end

@testset "Branch-free complex functions" begin
    test_branch_free_derivatives((f, x) -> Enzyme.gradient(Enzyme.Reverse, f, x)[1])
    test_branch_free_derivatives((f, x) -> collect(Enzyme.gradient(Enzyme.Forward, f, x)[1])) # both directions in one batch
    # one direction, and two cotangents at once
    for f in (BRANCH_FREE_CASES.sincos, BRANCH_FREE_CASES.divide, BRANCH_FREE_CASES.log)
        x = [0.7, -1.9]
        g = Enzyme.gradient(Enzyme.Reverse, f, x)[1]
        @test Enzyme.autodiff(Enzyme.Forward, Const(f), Duplicated(x, [1.0, 2.0]))[1] ≈ g[1] + 2 * g[2]
        # written into an array of the caller: with one allocated in the function Enzyme 0.13.240 aborts, for two cotangents (0.13.245 does not)
        pair!(out, y) = (v = f(y); out[1] = v; out[2] = 2 * v; nothing)
        dx = (zero(x), zero(x))
        Enzyme.autodiff(Enzyme.Reverse, Const(pair!), Const, BatchDuplicated(zero(x), ([1.0, 0.0], [0.0, 1.0])), BatchDuplicated(x, dx))
        @test dx[1] ≈ g && dx[2] ≈ 2 * g
    end
end

# map over a tuple of 32 or more has no inferred result, and Enzyme rejects a rule that returns one
@testset "A batch of 40 directions" begin
    strikes = collect(range(80.0, 120.0, 40))
    elementary = map(f -> (K -> sum(k -> f((k / 100, 0.7)), K)), values(BRANCH_FREE_CASES))
    prices = (K -> sum(k -> blsimpv(S0, k, r, T, 30.0, d), K), K -> sum(blsimpv.(S0, K, r, T, 30.0, d)), K -> sum(blsprice.(S0, K, r, T, σ, d)), K -> sum(log.(blsprice.(S0, K, r, T, σ, d) .+ K)))
    for total in (elementary..., prices...)
        @test collect(Enzyme.gradient(Enzyme.Forward, Const(total), strikes)[1]) ≈ ForwardDiff.gradient(total, strikes) rtol = 1e-12
    end
    # 40 cotangents
    for f in (BRANCH_FREE_CASES.real_functions, BRANCH_FREE_CASES.atan, BRANCH_FREE_CASES.sincos, x -> blsimpv(S0, 100 * x[2], r, T, 100 * x[1], d))
        multiples!(out, y) = (v = f(y); foreach(b -> out[b] = b * v, eachindex(out)); nothing)
        x = [0.3, 0.9]
        dx = ntuple(_ -> zero(x), 40)
        Enzyme.autodiff(Enzyme.Reverse, Const(multiples!), Const, BatchDuplicated(zeros(40), ntuple(b -> Float64.(1:40 .== b), 40)), BatchDuplicated(x, dx))
        @test reduce(hcat, dx) ≈ ForwardDiff.gradient(f, x) * (1:40)' rtol = 1e-12
    end
end
