# Prices, Greeks and their gradients compiled by Reactant (XLA), against plain Julia. Not run on CI (Reactant takes
# minutes to precompile); run it locally after a change to src/02_pricing, src/03_barriers or the Reactant extension:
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
    # Let's Be Rational: its branches are conditionals of the program, its Householder iterations a fixed number of
    # steps that keep a converged value. XLA's erfc and erfcx are less accurate than SpecialFunctions' (up to ~500 ulp
    # in the tail, EnzymeAD/Reactant.jl#3850), so the implied volatility agrees with the one of the concrete numbers to
    # ~1e-12 where it is well determined: there the price changes by at least 1/100 of itself when σ doubles,
    # price / (σ·vega) < 100. Elsewhere (a time value lost in the rounding of the price) any σ in a wide range gives the
    # same price: the volatility found must reprice the option as well as the one of the concrete numbers does.
    # XLA on the CPU flushes subnormal numbers to zero (Float32 prices below floatmin(Float32) give σ = 0), CUDA gives
    # NaN for them; in Float32 erfcx overflows to NaN above 9.42 (EnzymeAD/Reactant.jl#3850), reached on CUDA for
    # σ√T ≈ 20. The Float32 special functions of XLA are less accurate on CUDA than on the CPU: tolerance 1e-3.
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
        tolerance = T_float == Float64 ? 1e-11 : 1e-3
        @test maximum(abs.(out[well_determined] .- expected[well_determined]) ./ expected[well_determined]) < tolerance
        # where σ is not well determined the price barely depends on it (where it is, a difference of σ of 1e-13 can
        # move a deep out-of-the-money price by 1e-9)
        repriced = (out .> 0) .& (expected .> 0) .& .!well_determined .& in_range
        price_error(σ_found) = abs.(blsprice.(S, Kg[repriced], rate, tg[repriced], σ_found[repriced], div, call) .- pg[repriced]) ./ pg[repriced]
        @test all(price_error(out) .<= 10 .* price_error(expected) .+ 100 * eps(T_float))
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
            # Enzyme forward mode on the traced solver: MethodError in Enzyme's activity analysis, active_reg_inner(::TypeVar, …)
            # for any @trace if in a broadcast (EnzymeAD/Reactant.jl#3853, Reactant 0.2.309, Enzyme 0.13.220); reverse mode works
            tangent = Reactant.to_rarray(Float64.(well_determined))
            @test_broken only(@jit(Enzyme.autodiff(Forward, sum_of_implied_vols, Duplicated(pr, tangent), Const(Kr), Const(Tr)))) ≈ sum(inv.(vega.(K, T, σ))[well_determined]) rtol = 1e-12
        end
    end
end
