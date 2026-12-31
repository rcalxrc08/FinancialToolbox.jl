using VibratoMonteCarlo, FinancialMonteCarlo, ForwardDiff, Zygote, Mooncake
const FMC = FinancialMonteCarlo
const VMC = VibratoMonteCarlo
market(F) = (Underlying(F(100), F(0.01)), ZeroRate(F(0.02)))
call_(F) = EuropeanOption(F(1), F(105))
smile(F) = FMC.EuropeanOptionSmile(F(1), collect(F, 80:5:120), fill(true, 9))
put(F) = AmericanOption(F(1), F(105), false)
black_scholes(F) = BlackScholesProcess(F(0.2))
heston(F) = HestonProcess(F.((0.3, 0.2, 0, 2, -0.5, 0.04))...)
kou(F) = KouProcess(F.((0.2, 3, 0.4, 20, 25))...)
variance_gamma(F) = VarianceGammaProcess(F.((0.2, -0.1, 0.2))...)
nig(F) = NormalInverseGaussianProcess(F.((0.2, -0.1, 0.2))...)
const PAYOFFS = ("call" => call_, "smile of 9" => smile)
const GAUSS_LEGENDRE = F -> VibratoMonteCarloGaussLegendre()
# the bounds are Float64 fields; the pricers convert the nodes to the type of the price (init_lrm_vec)
const ANALYTIC = F -> VibratoMonteCarloAnalytic(50, -7.0, 7.0)
const RULES = ("Gauss-Legendre" => GAUSS_LEGENDRE, "Analytic 50" => ANALYTIC, "Gauss-Hermite 200" => F -> VMC.VibratoMonteCarloGaussHermite(200), "Standard 20" => F -> VibratoMonteCarloStandard(20), "Stratified 32" => F -> VMC.VibratoMonteCarloStratified(32))
const mc = MonteCarloConfiguration(20_000, 10)
stat!(make, name; tolerance = 0.1) = add!(make, name; tolerance, statistical = true)
case!(name, model, method, payoff) = stat!(F -> (pricer, (model(F), market(F)..., method(F), payoff(F))), name)
for (payoff_name, payoff) in PAYOFFS
    for (rule_name, rule) in RULES
        case!("BlackScholes, $rule_name, $payoff_name", black_scholes, F -> Vibrato(mc, rule(F)), payoff)
    end
    case!("BlackScholes, Standard 2000, $payoff_name", black_scholes, F -> Vibrato(MonteCarloConfiguration(2_000, 10), VibratoMonteCarloStandard(2000)), payoff)
    case!("Heston, Gauss-Legendre, $payoff_name", heston, F -> Vibrato(mc, GAUSS_LEGENDRE(F)), payoff)
    case!("Heston, Analytic 50, $payoff_name", heston, F -> Vibrato(mc, ANALYTIC(F)), payoff)
    case!("Kou saltando, Gauss-Legendre, $payoff_name", kou, F -> VibratoSaltando(mc, GAUSS_LEGENDRE(F)), payoff)
    case!("Kou saltando, Standard 20, $payoff_name", kou, F -> VibratoSaltando(mc, VibratoMonteCarloStandard(20)), payoff)
    case!("VarianceGamma saltando, Gauss-Legendre, $payoff_name", variance_gamma, F -> VibratoSaltando(mc, GAUSS_LEGENDRE(F)), payoff)
    case!("NIG saltando, Gauss-Legendre, $payoff_name", nig, F -> VibratoSaltando(mc, GAUSS_LEGENDRE(F)), payoff)
    case!("Kou, FFT density, $payoff_name", kou, F -> Vibrato(mc, ANALYTIC(F)), payoff)
    case!("VarianceGamma, FFT density, $payoff_name", variance_gamma, F -> Vibrato(mc, ANALYTIC(F)), payoff)
end
case!("BlackScholes, closed form, call", black_scholes, F -> VMC.Conditional(mc), call_)
case!("Kou saltando, closed form, call", kou, F -> VMC.ConditionalSaltando(mc), call_)
case!("VarianceGamma saltando, closed form, call", variance_gamma, F -> VMC.ConditionalSaltando(mc), call_)
case!("NIG saltando, closed form, call", nig, F -> VMC.ConditionalSaltando(mc), call_)
case!("Kou, PureLRM, call", kou, F -> PureLRM(mc, ANALYTIC(F)), call_)
case!("BlackScholes, PureLRM, call", black_scholes, F -> PureLRM(mc, GAUSS_LEGENDRE(F)), call_)
const mc_american = MonteCarloConfiguration(5_000, 20)
for (name, model, rule) in (("BlackScholes", black_scholes, GAUSS_LEGENDRE), ("Heston", heston, GAUSS_LEGENDRE), ("Kou", kou, ANALYTIC))
    case!("$name, American put", model, F -> Vibrato(mc_american, rule(F)), put)
end
# gradients in S0, σ, r, d; Zygote differentiates PureLRM only
const mc_gradient = MonteCarloConfiguration(2_000, 10)
gradient_of(model, method, payoff) = F -> (m = method(F); o = payoff(F); x -> sum(pricer(model(x), Underlying(x[1], x[4]), ZeroRate(x[3]), m, o)))
const x0 = [100.0, 0.2, 0.02, 0.01]
bs_of(x) = BlackScholesProcess(x[2])
heston_of(x) = (F = FMC.innermost_value(x[1]) |> typeof; HestonProcess(x[2], F(0.2), F(0), F(2), F(-0.5), F(0.04)))
vg_of(x) = (F = FMC.innermost_value(x[1]) |> typeof; VarianceGammaProcess(x[2], F(-0.1), F(0.2)))
for (name, f, zygote, mooncake) in (("BlackScholes, Gauss-Legendre, call", gradient_of(bs_of, F -> Vibrato(mc_gradient, GAUSS_LEGENDRE(F)), call_), false, true), ("Heston, Gauss-Legendre, call", gradient_of(heston_of, F -> Vibrato(mc_gradient, GAUSS_LEGENDRE(F)), call_), false, true), ("BlackScholes, PureLRM, call", gradient_of(bs_of, F -> PureLRM(mc_gradient, GAUSS_LEGENDRE(F)), call_), true, true), ("VarianceGamma, PureLRM, call", gradient_of(vg_of, F -> PureLRM(mc_gradient, ANALYTIC(F)), call_), true, false), ("BlackScholes, American put", gradient_of(bs_of, F -> Vibrato(mc_american, GAUSS_LEGENDRE(F)), put), false, false))
    stat!(F -> (ForwardDiff.gradient, (f(F), F.(x0))), "$name, ForwardDiff"; tolerance = 0.2)
    zygote && stat!(F -> ((g, y) -> only(Zygote.gradient(g, y)), (f(F), F.(x0))), "$name, Zygote"; tolerance = 0.2)
    mooncake && stat!(F -> (g = f(F); ((c, h, y) -> copy(Mooncake.value_and_gradient!!(c, h, y)[2][2]), (Mooncake.prepare_gradient_cache(g, F.(x0)), g, F.(x0)))), "$name, Mooncake"; tolerance = 0.2)
end
