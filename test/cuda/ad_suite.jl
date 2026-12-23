# Automatic differentiation on CUDA, as in a calibration: the derivative of a loss over device data with respect to a
# shared parameter, and the gradient with respect to a device vector of prices. References are computed on the CPU.
using FinancialToolbox, CUDA, Test, ForwardDiff, DualNumbers, Zygote, Mooncake, Enzyme, TaylorDiff
using FinancialToolbox.PrimalValues: primal_value, innermost_value

function calibration_data(Tp, n)
    S0, r, T, d, σ = Tp(100), Tp(0.02), Tp(1.2), Tp(0.01), Tp(0.2)
    strikes = Tp.(collect(range(70, 140, length = n)))
    prices = blsprice.(S0, strikes, r, T, σ, d)
    return S0, r, T, d, σ, strikes, prices
end

# derivative of blsimpv with respect to the price, one thread per option (reverse mode with Enzyme)
function enzyme_price_kernel!(out, S0, K, r, T, σ, d)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(K)
        out[i] = Enzyme.autodiff_deferred(Enzyme.Reverse, Const(blsprice), Active, Const(S0), Const(K[i]), Const(r), Const(T), Active(σ), Const(d))[1][5]
    end
    return nothing
end
function enzyme_vega_kernel!(out, S0, K, r, T, σ, d)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(K)
        out[i] = Enzyme.autodiff_deferred(Enzyme.Forward, Const(blsprice), Duplicated, Const(S0), Const(K[i]), Const(r), Const(T), Duplicated(σ, one(σ)), Const(d))[1]
    end
    return nothing
end
function enzyme_impv_kernel!(out, S0, K, r, T, P, d)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(K)
        out[i] = Enzyme.autodiff_deferred(Enzyme.Reverse, Const(blsimpv), Active, Const(S0), Const(K[i]), Const(r), Const(T), Active(P[i]), Const(d))[1][5]
    end
    return nothing
end

# both modes of Enzyme on a function of one number, inside a kernel
function enzyme_derivative_kernel!(out, f, x)
    out[1] = Enzyme.autodiff_deferred(Enzyme.Forward, Const(f), Duplicated, Duplicated(x, one(x)))[1]
    out[2] = Enzyme.autodiff_deferred(Enzyme.Reverse, Const(f), Active, Active(x))[1][1]
    return nothing
end

function test_gpu_ad(element_types)
    n = 256
    for Tp in element_types
        rtol = Tp == Float32 ? 1e-3 : 1e-9
        S0, r, T, d, σ, strikes, prices = calibration_data(Tp, n)
        K, P = CuArray(strikes), CuArray(prices)
        # loss of a calibration of σ against market prices, and a loss of the implied volatilities
        loss_σ(s, K, P) = sum(abs2, blsprice.(S0, K, r, T, s, d) .- P .* Tp(1.01))
        loss_P(P, K) = sum(blsimpv.(S0, K, r, T, P, d))
        ref_σ = ForwardDiff.derivative(s -> loss_σ(s, strikes, prices), σ)
        ref_P = inv.(blsvega.(S0, strikes, r, T, σ, d))
        @testset "$Tp" begin
            @testset "ForwardDiff" begin
                @test ForwardDiff.derivative(s -> loss_σ(s, K, P), σ) ≈ ref_σ rtol = rtol
                # ForwardDiff.gradient does not support GPU arrays (JuliaDiff/ForwardDiff.jl#759): one dual per option
                dP = map((k, p) -> ForwardDiff.derivative(q -> blsimpv(S0, k, r, T, q, d), p), K, P)
                @test dP isa CuArray
                @test Array(dP) ≈ ref_P rtol = rtol
            end
            @testset "DualNumbers" begin
                # rtol: DualNumbers promotes erfc to Float64 (#74)
                @test DualNumbers.dualpart(loss_σ(DualNumbers.Dual(σ, one(σ)), K, P)) ≈ ref_σ rtol = rtol
            end
            @testset "Zygote" begin
                @test only(Zygote.gradient(s -> loss_σ(s, K, P), σ)) ≈ ref_σ rtol = rtol
                dP = only(Zygote.gradient(p -> loss_P(p, K), P))
                @test dP isa CuArray
                @test Array(dP) ≈ ref_P rtol = rtol
            end
            @testset "TaylorDiff" begin
                # TaylorDiff's own erfc in a broadcast kernel (no allocation): second order Taylor coefficients of the
                # prices in σ, and the implied volatility of the price series (Newton on the whole series) is the σ series
                σt = TaylorDiff.TaylorScalar(σ, (one(σ), zero(σ)))
                pt = blsprice.(S0, K, r, T, σt, d)
                ref_vega = blsvega.(S0, strikes, r, T, σ, d)
                @test Array(map(x -> TaylorDiff.partials(x)[1], pt)) ≈ ref_vega rtol = rtol
                ref_volga = map(k -> ForwardDiff.derivative(s -> blsvega(S0, k, r, T, s, d), σ), strikes) ./ 2
                @test Array(map(x -> TaylorDiff.partials(x)[2], pt)) ≈ ref_volga rtol = 10 * rtol atol = 10 * rtol
                vt = blsimpv.(S0, K, r, T, pt, d)
                @test Array(map(TaylorDiff.value, vt)) ≈ fill(σ, n) rtol = rtol
            end
            @testset "Barrier options" begin
                # generic code (no rules of its own): the derivative of a loss with respect to σ and to the barrier
                loss_barrier(s, H, K) = sum(blsdownout.(S0, K, r, T, s, d, H) .+ blsupin.(S0, K, r, T, s, d, H + 50, false))
                ref_s = ForwardDiff.derivative(s -> loss_barrier(s, Tp(90), strikes), σ)
                ref_H = ForwardDiff.derivative(h -> loss_barrier(σ, h, strikes), Tp(90))
                @test ForwardDiff.derivative(s -> loss_barrier(s, Tp(90), K), σ) ≈ ref_s rtol = rtol
                @test collect(Zygote.gradient((s, h) -> loss_barrier(s, h, K), σ, Tp(90))) ≈ [ref_s, ref_H] rtol = rtol
                cache = Mooncake.prepare_gradient_cache(loss_barrier, σ, Tp(90), K)
                @test collect(Mooncake.value_and_gradient!!(cache, loss_barrier, σ, Tp(90), K)[2][2:3]) ≈ [ref_s, ref_H] rtol = rtol
            end
            @testset "Mooncake" begin
                cache = Mooncake.prepare_gradient_cache(loss_σ, σ, K, P)
                @test Mooncake.value_and_gradient!!(cache, loss_σ, σ, K, P)[2][2] ≈ ref_σ rtol = rtol
                cache = Mooncake.prepare_gradient_cache(loss_P, P, K)
                dP = Mooncake.value_and_gradient!!(cache, loss_P, P, K)[2][2]
                @test dP isa CuArray
                @test Array(dP) ≈ ref_P rtol = rtol
            end
            @testset "Enzyme (in kernels)" begin
                out = CUDA.zeros(Tp, n)
                blocks = cld(n, 256)
                ref_vega = blsvega.(S0, strikes, r, T, σ, d)
                if pkgversion(CUDA) < v"6.6"
                    @cuda threads = 256 blocks = blocks enzyme_vega_kernel!(out, S0, K, r, T, σ, d)
                    @test Array(out) ≈ ref_vega rtol = rtol
                    @cuda threads = 256 blocks = blocks enzyme_price_kernel!(out, S0, K, r, T, σ, d)
                    @test Array(out) ≈ ref_vega rtol = rtol
                else
                    # CUDA.jl 6.6 reports the throws of a kernel through throw sites, and the error paths of Enzyme still
                    # call the legacy gpu_report_exception, so these kernels fail to compile (InvalidIRError; with
                    # CUDA.jl 6.6.0 and Enzyme 0.13.221, EnzymeAD/Enzyme.jl#4154): recheck with new Enzyme releases
                    @test_broken try
                        @cuda threads = 256 blocks = blocks enzyme_vega_kernel!(out, S0, K, r, T, σ, d)
                        isapprox(Array(out), ref_vega; rtol = rtol)
                    catch
                        false
                    end
                    @test_broken try
                        @cuda threads = 256 blocks = blocks enzyme_price_kernel!(out, S0, K, r, T, σ, d)
                        isapprox(Array(out), ref_vega; rtol = rtol)
                    catch
                        false
                    end
                end
                # the rule of the implied volatility does not compile in kernels (EnzymeAD/Enzyme.jl#3962)
                @test_broken try
                    @cuda threads = 256 blocks = blocks enzyme_impv_kernel!(out, S0, K, r, T, P, d)
                    Array(out) ≈ ref_P
                catch
                    false
                end
                # a value without its derivatives (#121): within_autodiff() is false in a kernel, so the derivative goes through
                # the value (EnzymeAD/Enzyme.jl#4359, Enzyme 0.13.228): recheck with new Enzyme releases
                x = Tp(3)
                for (f, derivative) in ((x -> innermost_value(x) * x, x), (x -> primal_value(x) * x, x), (x -> exp(x - innermost_value(x)) * x, 1 + x))
                    derivatives = CUDA.zeros(Tp, 2)
                    @cuda enzyme_derivative_kernel!(derivatives, f, x)
                    @test_broken Array(derivatives) ≈ [derivative, derivative]
                end
            end
        end
    end
end
