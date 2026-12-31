using FinancialMonteCarlo, ForwardDiff, Zygote, Mooncake
const FMC = FinancialMonteCarlo
const Nsim, Nstep = 10_000, 50
const mc = MonteCarloConfiguration(Nsim, Nstep)
const few = MonteCarloConfiguration(2_000, 10)
market(F) = (Underlying(F(100), F(0.01)), ZeroRate(F(0.02)))
european(F) = EuropeanOption(F(1), F(100))
black_scholes(F) = BlackScholesProcess(F(0.2))
heston(F) = HestonProcess(F.((0.2, 0.2, 1.5, 0.04, -0.7, 0.04))...)
kou(F) = KouProcess(F.((0.2, 3.0, 0.5, 25.0, 30.0))...)
const MODELS = (BlackScholes = black_scholes, Heston = heston, Kou = kou, Merton = F -> MertonProcess(F.((0.2, 3.0, -0.05, 0.1))...), VarianceGamma = F -> VarianceGammaProcess(F.((0.2, -0.1, 0.2))...), NIG = F -> NormalInverseGaussianProcess(F.((0.2, -0.1, 0.2))...), LogNormalMixture = F -> LogNormalMixture(F.((0.2, 0.3)), F.((0.4,))), Bachelier = F -> BachelierProcess(F(20)), ShiftedBlackScholes = F -> ShiftedProcess(BlackScholesProcess(F(0.2)), F(0.3)))
stat!(make, name; summary = identity) = add!(make, name; tolerance = 0.1, statistical = true, summary)

# the paths alone, then the price of a call, on every model
for (name, model) in pairs(MODELS)
    stat!(F -> ((m, u, z, c, T) -> simulate(m, u, z, c, T), (model(F), market(F)..., mc, F(1))), "$name, paths"; summary = X -> sum(X[:, end]) / size(X, 1))
    stat!(F -> (pricer, (model(F), market(F)..., mc, european(F))), "$name, call")
end
const SAMPLINGS = (antithetic = MonteCarloConfiguration(Nsim, Nstep; sampling = FMC.AntitheticMC()), Sobol = MonteCarloConfiguration(Nsim, Nstep; sampling = FMC.SobolMC()))
for name in (:BlackScholes, :Heston, :Kou, :VarianceGamma), (sampling, method) in pairs(SAMPLINGS)
    stat!(F -> (pricer, (MODELS[name](F), market(F)..., method, european(F))), "$name, call, $sampling")
end
const strikes = collect(80.0:5.0:120.0)
const PAYOFFS = (Forward = F -> Forward(F(1)), BinaryEuropean = F -> BinaryEuropeanOption(F(1), F(100)), American = F -> AmericanOption(F(1), F(100), false), Bermudan = F -> BermudanOption(F.(collect(0.25:0.25:1.0)), F(100), false), BarrierDownOut = F -> BarrierOptionDownOut(F(1), F(100), F(90)), DoubleBarrier = F -> DoubleBarrierOption(F(1), F(100), F(90), F(120)), AsianFixedStrike = F -> AsianFixedStrikeOption(F(1), F(100)), AsianFloatingStrike = F -> AsianFloatingStrikeOption(F(1)), Smile = F -> FMC.EuropeanOptionSmile(F(1), F.(strikes), strikes .>= 100), Position = F -> EuropeanOption(F(1), F(90)) - F(2) * EuropeanOption(F(1), F(100)) + EuropeanOption(F(1), F(110)))
for (name, option) in pairs(PAYOFFS)
    # the payoff on paths that are there already, and the whole price
    stat!(F -> (pricer, (black_scholes(F), market(F)..., mc, option(F))), "BlackScholes, $name")
end
const T_surface = collect(0.25:0.25:1.0)
stat!(F -> (pricer, (heston(F), market(F)..., mc, FMC.EuropeanOptionSurface(F.(T_surface), [F.(strikes) for _ in T_surface], [strikes .>= 100 for _ in T_surface]))), "Heston, surface of 4 x 9")
stat!(F -> (pricer, (black_scholes(F), Underlying(F(100), F(0.01)), ZeroRate(FMC.RateCurve(F.(collect(range(0.01, 0.03; length = 12))), F(1))), mc, european(F))), "BlackScholes on a rate curve, call")
stat!(F -> (pricer, (MultivariateBlackScholesProcess(black_scholes(F), black_scholes(F), F(0.4)), (Underlying(F(100), F(0.01)), Underlying(F(100), F(0.01))), ZeroRate(F(0.02)), mc, EuropeanOptionND(F(1), F(100)))), "Correlated BlackScholes, basket")
stat!(F -> (variance, (black_scholes(F), market(F)..., mc, european(F))), "BlackScholes, variance")
stat!(F -> (confinter, (black_scholes(F), market(F)..., mc, european(F))), "BlackScholes, confinter")

# gradients: ForwardDiff and Mooncake through the simulation; Zygote is for the models and the payouts (D-010)
bs_price(x) = pricer(BlackScholesProcess(x[1]), Underlying(x[2], x[3]), ZeroRate(x[4]), mc, EuropeanOption(x[5], x[6]))
heston_price(x) = pricer(HestonProcess(x[1], x[2], x[3], x[4], x[5], x[6]), Underlying(x[7], zero(x[7])), ZeroRate(zero(x[7])), mc, EuropeanOption(one(eltype(x)), eltype(x)(100)))
kou_price(x) = pricer(KouProcess(x[1], x[2], x[3], x[4], x[5]), Underlying(x[6], zero(x[6])), ZeroRate(zero(x[6])), mc, EuropeanOption(one(eltype(x)), eltype(x)(100)))
vg_price(x) = pricer(VarianceGammaProcess(x[1], x[2], x[3]), Underlying(x[4], zero(x[4])), ZeroRate(zero(x[4])), few, EuropeanOption(one(eltype(x)), eltype(x)(100)))
gradient!(make, name) = add!(make, name; tolerance = 0.2, statistical = true)
for (name, f, x) in (("BlackScholes", bs_price, [0.2, 100.0, 0.01, 0.02, 1.0, 100.0]), ("Heston", heston_price, [0.2, 0.2, 0.1, 1.5, -0.7, 0.04, 100.0]), ("Kou", kou_price, [0.2, 3.0, 0.5, 25.0, 30.0, 100.0]), ("VarianceGamma", vg_price, [0.2, -0.1, 0.2, 100.0]))
    gradient!(F -> (ForwardDiff.gradient, (f, F.(x))), "$name, call, ForwardDiff")
    gradient!(F -> ((c, g, y) -> copy(Mooncake.value_and_gradient!!(c, g, y)[2][2]), (Mooncake.prepare_gradient_cache(f, F.(x)), f, F.(x))), "$name, call, Mooncake")
end
payouts(x) = sum(FMC.payout_untyped.(x, Ref(EuropeanOption(one(eltype(x)), eltype(x)(1)))))
add!(F -> ((f, y) -> only(Zygote.gradient(f, y)), (payouts, F.(collect(range(0.5, 1.5; length = 1000))))), "1000 payouts, Zygote")
