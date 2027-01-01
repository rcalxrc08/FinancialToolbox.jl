# Pricing, sensitivities and implied volatilities broadcast over GPU arrays, compared with the CPU. `to_device` moves
# a Vector to the device; scalar indexing must be disabled by the caller, so that every function runs inside the
# broadcast kernel. Run with JLArrays in gpu/jlarrays.jl (CI) and with CUDA in test/cuda/runtests.jl.
using FinancialToolbox, Test
const BRANCH_FREE = FinancialToolbox.BranchFreeMath # a constant: a module in a local variable is not inferred in a kernel

function test_gpu(to_device, element_types)
    sensitivities = (blsdelta, blsgamma, blsvega, blsrho, blstheta, blslambda, blspsi, blsvanna)
    for Tp in element_types
        # results of the device and of the CPU differ by the last bits of erfc, exp and log, amplified by 1 / vega
        # in the implied volatility
        rtol = 1000 * eps(Tp)
        n = 64
        S0, r, T, σ, d = Tp(100), Tp(0.02), Tp(1.2), Tp(0.2), Tp(0.01)
        strikes = Tp.(collect(range(70, 140, length = n)))
        K = to_device(strikes)
        S0_device = to_device(fill(S0, n))
        @testset "$Tp" begin
            for FlagIsCall in (true, false)
                price = blsprice.(S0_device, K, r, T, σ, d, FlagIsCall)
                @test !(price isa Array) # computed on the device
                @test Array(price) ≈ blsprice.(S0, strikes, r, T, σ, d, FlagIsCall) rtol = rtol
                @test Array(blsbin.(S0_device, K, r, T, σ, d, FlagIsCall)) ≈ blsbin.(S0, strikes, r, T, σ, d, FlagIsCall) rtol = rtol
                for f in sensitivities
                    @test Array(f.(S0_device, K, r, T, σ, d, FlagIsCall)) ≈ f.(S0, strikes, r, T, σ, d, FlagIsCall) rtol = rtol
                end
                @test Array(blsimpv.(S0_device, K, r, T, price, d, FlagIsCall)) ≈ fill(σ, n) rtol = rtol
                # barrier options, strikes on both sides of the barriers
                for (f, H) in ((blsdownout, Tp(90)), (blsdownin, Tp(90)), (blsupout, Tp(120)), (blsupin, Tp(120)))
                    @test Array(f.(S0_device, K, r, T, σ, d, H, FlagIsCall)) ≈ f.(S0, strikes, r, T, σ, d, H, FlagIsCall) rtol = rtol atol = rtol * S0
                end
                price_black = blkprice.(S0_device, K, r, T, σ, FlagIsCall)
                @test Array(price_black) ≈ blkprice.(S0, strikes, r, T, σ, FlagIsCall) rtol = rtol
                @test Array(blkimpv.(S0_device, K, r, T, price_black, FlagIsCall)) ≈ fill(σ, n) rtol = rtol
            end
            # the branch-free functions of the characteristic exponents
            z = complex.(strikes .- 100, strikes ./ 7)
            z_device = to_device(z)
            for f in (x -> BRANCH_FREE.exp(x / 10), BRANCH_FREE.log, BRANCH_FREE.sqrt, x -> BRANCH_FREE.divide(x, x + 1), x -> BRANCH_FREE.atan(imag(x), real(x)))
                @test Array(f.(z_device)) ≈ f.(z) rtol = rtol
            end
            @test Array((x -> sum(BRANCH_FREE.sincos(x))).(K)) ≈ (x -> sum(BRANCH_FREE.sincos(x))).(strikes) rtol = rtol
            # scalars broadcast against a device array
            @test Array(blsprice.(S0, K, r, T, σ, d)) ≈ blsprice.(S0, strikes, r, T, σ, d) rtol = rtol
        end
    end
end
