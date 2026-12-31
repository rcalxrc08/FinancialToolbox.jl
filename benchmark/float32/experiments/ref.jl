# reference prices in BigFloat, the same models and contracts as sleef.jl, by the Lewis formula with a fine grid
using FinancialFFT, FinancialMonteCarlo, Serialization
const FMC = FinancialMonteCarlo
setprecision(BigFloat, 128)
const F = BigFloat
f(x) = parse(BigFloat, string(x))
models = ("Heston" => HestonProcess(f.((0.3, 0.2, 0, 1.5, -0.7, 0.04))...), "VarianceGamma" => VarianceGammaProcess(f.((0.2, -0.1, 0.2))...), "NIG" => NormalInverseGaussianProcess(f.((0.2, -0.1, 0.2))...))
Ks = collect(60.0:1.0:160.0)
smile = FMC.EuropeanOptionSmile(F(1), F.(Ks), Ks .>= 100)
serialize(ARGS[1], Dict(m => Float64.(pricer(p, Underlying(F(100), f(0.01)), ZeroRate(f(0.02)), LewisMethod(F(2000), 40001), smile)) for (m, p) in models))
