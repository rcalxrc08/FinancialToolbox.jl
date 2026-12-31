using BenchmarkTools, FinancialMonteCarlo, VibratoMonteCarlo, Random
using FinancialToolbox: BranchFreeMath
const FMC = FinancialMonteCarlo; const VMC = VibratoMonteCarlo
best(f; s = 0.2) = minimum(minimum(@benchmark $f() seconds = s).time for _ = 1:3)
show_(n, a, b, per = 1) = println(rpad(n, 58), "Float64 ", lpad(round(a / per; digits = 2), 8), "  Float32 ", lpad(round(b / per; digits = 2), 8), "  ratio ", round(b / a; digits = 2))
mc = MonteCarloConfiguration(20_000, 10)
both(n, f, per = 1) = show_(n, f(Float64), f(Float32), per)
rng = MersenneTwister(1)
for n in (16, 1000)
    both("rand! of $n uniforms, per number", F -> (V = zeros(F, n); best(() -> rand!(rng, V))), n)
    both("normal_quantiles! of $n, per number", F -> (V = F.(rand(MersenneTwister(2), n) ./ 2); Z = similar(V); best(() -> FMC.normal_quantiles!(Z, V))), n)
end
# PureLRM on Gauss-Legendre: the nodes of the rule, computed at every price, and the integral
rule = VibratoMonteCarloGaussLegendre()
both("PureLRM: nodes of the rule (ns)", F -> best(() -> VMC.init_lrm_vec(rule, mc, F(4.6))))
both("PureLRM: the integral (ns)", F -> (Z = VMC.init_lrm_vec(rule, mc, F(4.6)); a = VMC.LRMInterfaceArguments(Z, EuropeanOption(F(1), F(105))); best(() -> VMC.lrm_interface_vec!(F(4.6), F(0.2), a, mc, rule))))
both("set_seed! (ns)", F -> best(() -> FMC.set_seed!(mc)))
