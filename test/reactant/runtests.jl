# Prices, Greeks and their gradients compiled by Reactant (XLA), against plain Julia. Not run on CI (Reactant takes
# minutes to precompile); run it locally after a change to src/00_branch_free_math, src/02_pricing, src/03_barriers,
# src/04_implied_volatility or the Reactant extension:
#     julia --project=test/reactant -e 'import Pkg; Pkg.instantiate(); include("test/reactant/runtests.jl")'
# The XLA backend comes from the environment variable REACTANT_BACKEND ("cpu" by default, "cuda" on Linux with a GPU).
using Test, Reactant, Enzyme, FinancialToolbox

const BACKEND = get(ENV, "REACTANT_BACKEND", "cpu")
Reactant.set_default_backend(BACKEND)

# Every function in the trace is a named function: @jit of a closure defined at top level does not compile it again.
const S0, r, d, H_down, H_up = 100.0, 0.02, 0.01, 80.0, 130.0
call_price(K, T, σ) = blsprice(S0, K, r, T, σ, d)
put_price(K, T, σ) = blsprice(S0, K, r, T, σ, d, false)
black_price(K, T, σ) = blkprice(S0, K, r, T, σ)
binary(K, T, σ) = blsbin(S0, K, r, T, σ, d)
delta(K, T, σ) = blsdelta(S0, K, r, T, σ, d)
gamma(K, T, σ) = blsgamma(S0, K, r, T, σ, d)
vega(K, T, σ) = blsvega(S0, K, r, T, σ, d)
theta(K, T, σ) = blstheta(S0, K, r, T, σ, d)
rho(K, T, σ) = blsrho(S0, K, r, T, σ, d)
lambda(K, T, σ) = blslambda(S0, K, r, T, σ, d)
psi(K, T, σ) = blspsi(S0, K, r, T, σ, d)
vanna(K, T, σ) = blsvanna(S0, K, r, T, σ, d)
down_out(K, T, σ) = blsdownout(S0, K, r, T, σ, d, H_down)
up_in_put(K, T, σ) = blsupin(S0, K, r, T, σ, d, H_up, false)
const FUNCTIONS = (call_price, put_price, black_price, binary, delta, gamma, vega, theta, rho, lambda, psi, vanna, down_out, up_in_put)
# On Windows the XLA CPU JIT cannot link the barrier prices (EnzymeAD/Reactant.jl#3848, Reactant 0.2.309: "___chkstk_ms",
# the stack probe of a large fused kernel); they compile on Linux, CPU and CUDA.
const WINDOWS_BROKEN = (down_out, up_in_put)

call_price_32(K, T, σ) = blsprice(100.0f0, K, 0.02f0, T, σ, 0.01f0)

traced_broadcast(f, K, T, σ) = f.(K, T, σ)
sum_of_prices(σ, K, T) = sum(call_price.(K, T, σ))
implied_vol(K, T, price) = blsimpv(S0, K, r, T, price, d)
# in the type of the strike (Float64 or Float32), call or put
implied_vol(K::F, T, price, ::Val{call}) where {F, call} = blsimpv(F(S0), K, F(r), T, price, F(d), call)
traced_implied_vol(K, T, price, call) = implied_vol.(K, T, price, call)
sum_of_implied_vols(price, K, T) = sum(implied_vol.(K, T, price))
sum_of_implied_vols_strike(K, price, T) = sum(implied_vol.(K, T, price))
sum_of_implied_vols_flag(price, K, T, flag) = sum(blsimpv.(S0, K, r, T, price, d, flag))
# The distance of a parametric volatility surface from 0.2, through prices and implied volatilities, as a calibration
surface(θ, K, T) = θ[1:1] .+ θ[2:2] .* log.(K ./ S0) .+ θ[3:3] .* abs2.(log.(K ./ S0)) .+ θ[4:4] .* sqrt.(T) .+ θ[5:5] .* T
fit_error(θ, K, T) = sum(abs2, implied_vol.(K, T, call_price.(K, T, surface(θ, K, T))) .- 0.2)
fit_error_gradient(θ, K, T) = Enzyme.gradient(Reverse, fit_error, θ, Const(K), Const(T))[1]
# Strikes, maturities and volatilities across the branches of Let's Be Rational (deep in and out of the money, short
# and long maturities), as vectors: the points the solver of the concrete numbers accepts (a price strictly between its
# bounds, not rounded to one of them)
function implied_vol_grid(T_float, call)
    points = [(T_float(K), T_float(t), T_float(σ)) for K in (1, 20, 50, 80, 95, 100, 105, 125, 200, 500, 5000), t in (1 / 365, 0.1, 1, 5, 30), σ in (0.005, 0.05, 0.2, 0.6, 1.5, 4)]
    S, rate, div = T_float(S0), T_float(r), T_float(d)
    solvable = filter(vec(points)) do (K, t, σ)
        try
            return isfinite(blsimpv(S, K, rate, t, blsprice(S, K, rate, t, σ, div, call), div, call))
        catch
            return false
        end
    end
    K, t, σ = map(i -> getindex.(solvable, i), (1, 2, 3))
    return K, t, σ, blsprice.(S, K, rate, t, σ, div, call)
end

@testset "Reactant ($BACKEND)" begin
    n = 101
    K = collect(range(60.0, 160.0; length = n))
    T = collect(range(0.1, 3.0; length = n))
    σ = collect(range(0.1, 0.5; length = n))
    Kr, Tr, σr = Reactant.to_rarray.((K, T, σ))
    @testset "$f" for f in FUNCTIONS
        expected = f.(K, T, σ)
        if Sys.iswindows() && f in WINDOWS_BROKEN
            @test_broken try
                Array(@jit(traced_broadcast(f, Kr, Tr, σr))) ≈ expected
            catch
                false
            end
        else
            @test Array(@jit(traced_broadcast(f, Kr, Tr, σr))) ≈ expected rtol = 1e-12 atol = 1e-12
        end
    end
    # A traced call/put flag, one per strike (#93): every function with a flag, Float64 and Float32
    @testset "traced flag / $f" for f in (blsprice, blsbin, blsdelta, blsgamma, blsvega, blsrho, blstheta, blslambda, blspsi, blsvanna, blsdownout, blsdownin, blsupout, blsupin, blkprice)
        for F in (Float64, Float32)
            Kf, Tf, σf = F.(K), F.(T), F.(σ)
            flags = Kf .>= F(S0)
            args(K, T, σ, flag) = f in (blsdownout, blsdownin) ? (F(S0), K, F(r), T, σ, F(d), F(H_down), flag) : f in (blsupout, blsupin) ? (F(S0), K, F(r), T, σ, F(d), F(H_up), flag) : f === blkprice ? (F(S0), K, F(r), T, σ, flag) : (F(S0), K, F(r), T, σ, F(d), flag)
            expected = [f(args(Kf[i], Tf[i], σf[i], flags[i])...) for i in eachindex(Kf)]
            traced(K, T, σ, flag) = f.(args(K, T, σ, flag)...)
            if Sys.iswindows() && f in (blsdownout, blsdownin, blsupout, blsupin)
                continue # EnzymeAD/Reactant.jl#3848, see WINDOWS_BROKEN
            end
            out = Array(@jit(traced(Reactant.to_rarray.((Kf, Tf, σf, flags))...)))
            @test eltype(out) == F
            # the puts are deep out of the money at the low strikes: XLA's erfc in the tail (EnzymeAD/Reactant.jl#3850) moves
            # the elasticity (delta·S0/price) there by 3e-11 in Float64 and 1e-3 in Float32 (K = 61, T = 0.1: a price with
            # few Float32 digits). Where the Float32 price is near the subnormal range XLA on the CPU flushes it to zero
            # (NaN elasticity): compared where the price is above 1e-30
            valid = blsprice.(F(S0), Kf, F(r), Tf, σf, F(d), flags) .> F(1e-30)
            rtol = F == Float64 ? 1e-10 : f === blslambda ? 5e-3 : 1e-4
            @test isapprox(out[valid], expected[valid]; rtol = rtol, atol = (F == Float64 ? 1e-12 : 1e-4))
        end
    end
    @testset "Float32" begin
        K32, T32, σ32 = Float32.(K), Float32.(T), Float32.(σ)
        out = Array(@jit(traced_broadcast(call_price_32, Reactant.to_rarray.((K32, T32, σ32))...)))
        @test eltype(out) == Float32
        @test out ≈ call_price.(K, T, σ) rtol = 1e-4
    end
    @testset "Enzyme reverse and forward mode" begin
        @test Array(@jit(Enzyme.gradient(Reverse, sum_of_prices, σr, Const(Kr), Const(Tr)))[1]) ≈ vega.(K, T, σ) rtol = 1e-12
        tangent = Reactant.to_rarray(ones(n))
        @test only(@jit(Enzyme.autodiff(Forward, sum_of_prices, Duplicated(σr, tangent), Const(Kr), Const(Tr)))) ≈ sum(vega.(K, T, σ)) rtol = 1e-12
    end
    # Let's Be Rational, the branch-free one of the vectorized broadcasts (D-019), with erfc and erfcx from
    # BranchFreeMath. It agrees with the one of the concrete numbers where the implied volatility is well determined:
    # there the price changes by at least 1/100 of itself when σ doubles, price / (σ·vega) < 100. Elsewhere (a time value
    # lost in the rounding of the price) any σ in a wide range gives the same price: the volatility found must reprice
    # the option as well as the one of the concrete numbers does.
    # XLA on the CPU flushes subnormal numbers to zero (Float32 prices below floatmin(Float32) give σ = 0), CUDA gives
    # NaN for them. The larger tolerances of CUDA and the range σ√T < 10 come from the solver with XLA's erfc (before D-019).
    @testset "blsimpv $T_float $(call ? "call" : "put")" for T_float in (Float64, Float32), call in (true, false)
        Kg, tg, σg, pg = implied_vol_grid(T_float, call)
        S, rate, div = T_float(S0), T_float(r), T_float(d)
        expected = implied_vol.(Kg, tg, pg, Val(call))
        if Sys.iswindows() # the solver is a large fused kernel: EnzymeAD/Reactant.jl#3848, as the barrier prices
            @test_broken try
                Array(@jit(traced_implied_vol(Reactant.to_rarray.((Kg, tg, pg))..., Val(call)))) ≈ expected
            catch
                false
            end
            continue
        end
        out = Array(@jit(traced_implied_vol(Reactant.to_rarray.((Kg, tg, pg))..., Val(call))))
        @test eltype(out) == T_float
        in_range = (pg .>= floatmin(T_float)) .& (T_float == Float64 ? trues(length(pg)) : σg .* sqrt.(tg) .< 10)
        @test all(isfinite, out[in_range])
        well_determined = (pg ./ (σg .* blsvega.(S, Kg, rate, tg, σg, div)) .< 100) .& in_range
        tolerance = BACKEND == "cpu" ? 100 * eps(T_float) : T_float == Float64 ? 1e-11 : 1e-3
        @test maximum(abs.(out[well_determined] .- expected[well_determined]) ./ expected[well_determined]) < tolerance
        # where σ is not well determined the price barely depends on it (where it is, a difference of σ of 1e-13 can
        # move a deep out-of-the-money price by 1e-9)
        repriced = (out .> 0) .& (expected .> 0) .& .!well_determined .& in_range
        price_error(σ_found) = abs.(blsprice.(S, Kg[repriced], rate, tg[repriced], σ_found[repriced], div, call) .- pg[repriced]) ./ pg[repriced]
        @test all(price_error(out) .<= 10 .* price_error(expected) .+ 100 * eps(T_float))
    end
    # The calls and the puts of the grid in one broadcast, with a traced flag per quote (#93), against the concrete numbers
    # where σ is well determined (see above)
    traced_implied_vol_flag(K, T, price, flag) = blsimpv.(S0, K, r, T, price, d, flag)
    @testset "blsimpv with a traced flag" begin
        grids = [implied_vol_grid(Float64, call) for call in (true, false)]
        Kg, tg, σg, pg = map(i -> vcat(grids[1][i], grids[2][i]), 1:4)
        flags = vcat(trues(length(grids[1][1])), falses(length(grids[2][1])))
        expected = blsimpv.(S0, Kg, r, tg, pg, d, flags)
        if Sys.iswindows() # EnzymeAD/Reactant.jl#3848, as above
            @test_broken try
                Array(@jit(traced_implied_vol_flag(Reactant.to_rarray.((Kg, tg, pg, flags))...))) ≈ expected
            catch
                false
            end
        else
            out = Array(@jit(traced_implied_vol_flag(Reactant.to_rarray.((Kg, tg, pg, flags))...)))
            well_determined = (pg ./ (σg .* blsvega.(S0, Kg, r, tg, σg, d)) .< 100) .& (pg .>= floatmin(Float64))
            @test count(well_determined) > length(pg) ÷ 2
            @test maximum(abs.(out[well_determined] .- expected[well_determined]) ./ expected[well_determined]) < 1e-11
        end
    end
    # A traced branch is a conditional of the compiled program, evaluated quote by quote: XLA vectorizes none of it. The
    # solver has none (D-019), neither in the value nor in the gradient of a loss in several parameters.
    @testset "blsimpv compiles without conditionals" begin
        θ = Reactant.to_rarray([0.3, -0.05, 0.1, 0.02, -0.01])
        if Sys.iswindows() # EnzymeAD/Reactant.jl#3848, as above
            @test_skip "the solver does not link"
        else
            for f in (fit_error, fit_error_gradient)
                program = repr(@code_xla f(θ, Kr, Tr))
                @test occursin(" divide(", program)
                @test !occursin(" conditional(", program)
            end
            gradient = Array(@jit(fit_error_gradient(θ, Kr, Tr)))
            h = 1e-6
            shifted(i, h) = fit_error([θ_j + (j == i) * h for (j, θ_j) in enumerate(Array(θ))], K, T)
            @test gradient ≈ [(shifted(i, h) - shifted(i, -h)) / (2h) for i = 1:5] rtol = 1e-6
        end
    end
    # The derivatives of blsimpv come from the implicit function theorem (the extension), not from differentiating the
    # solver: dσ/dprice = 1/vega, dσ/dK = -(∂price/∂K)/vega
    @testset "blsimpv Enzyme" begin
        price = call_price.(K, T, σ)
        pr = Reactant.to_rarray(price)
        if Sys.iswindows() # EnzymeAD/Reactant.jl#3848, see above
            @test_broken try
                Array(@jit(Enzyme.gradient(Reverse, sum_of_implied_vols, pr, Const(Kr), Const(Tr)))[1]) ≈ inv.(vega.(K, T, σ))
            catch
                false
            end
        else
            # compared where σ is well determined (see above): elsewhere 1/vega depends on which σ of a wide range was found
            well_determined = price ./ (σ .* vega.(K, T, σ)) .< 100
            @test count(well_determined) > n ÷ 2
            dσ_dprice = Array(@jit(Enzyme.gradient(Reverse, sum_of_implied_vols, pr, Const(Kr), Const(Tr)))[1])
            @test dσ_dprice[well_determined] ≈ inv.(vega.(K, T, σ))[well_determined] rtol = 1e-12
            h = 1e-5
            dσ_dK = [-(call_price(K[i] + h, T[i], σ[i]) - call_price(K[i] - h, T[i], σ[i])) / (2h) / vega(K[i], T[i], σ[i]) for i in eachindex(K)]
            @test Array(@jit(Enzyme.gradient(Reverse, sum_of_implied_vols_strike, Kr, Const(pr), Const(Tr)))[1])[well_determined] ≈ dσ_dK[well_determined] rtol = 1e-6
            # out-of-the-money quotes, a traced flag per quote (#93): dσ/dprice = 1/vega for the calls and the puts
            flags = K .>= S0
            otm = ifelse.(flags, price, put_price.(K, T, σ))
            dσ_dotm = Array(@jit(Enzyme.gradient(Reverse, sum_of_implied_vols_flag, Reactant.to_rarray(otm), Const(Kr), Const(Tr), Const(Reactant.to_rarray(flags))))[1])
            well_otm = otm ./ (σ .* vega.(K, T, σ)) .< 100
            @test count(well_otm) > n ÷ 2
            # the tolerance is for the deep out-of-the-money puts (the price through XLA's erfc, EnzymeAD/Reactant.jl#3850)
            @test dσ_dotm[well_otm] ≈ inv.(vega.(K, T, σ))[well_otm] rtol = 1e-10
            # forward mode
            tangent = Reactant.to_rarray(Float64.(well_determined))
            @test only(@jit(Enzyme.autodiff(Forward, sum_of_implied_vols, Duplicated(pr, tangent), Const(Kr), Const(Tr)))) ≈ sum(inv.(vega.(K, T, σ))[well_determined]) rtol = 1e-12
        end
    end
end
