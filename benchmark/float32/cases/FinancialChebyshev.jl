using FinancialChebyshev, FinancialMonteCarlo, FinancialFFT, FinancialClosedForms, ForwardDiff, Zygote, Mooncake
const FMC = FinancialMonteCarlo
const strikes = collect(range(75.0, 125.0; length = 12))
market(F) = (Underlying(F(100), F(0.01)), ZeroRate(F(0.02)))
smile(F) = FMC.EuropeanOptionSmile(F(1), F.(strikes), strikes .>= 100)
# name => (model of the parameters, their values, inner method, box, Monte Carlo)
const CASES_ = ("BlackScholes, closed form" => ((x, F) -> BlackScholesProcess(x[1]), [0.2], AnalyticMethod(), F -> (σ = F.((0.1, 0.5)), logmoneyness = F.((-0.5, 0.3))), false), "BlackScholes, Monte Carlo" => ((x, F) -> BlackScholesProcess(x[1]), [0.2], MonteCarloConfiguration(20_000, 1; seed = 0), F -> (σ = F.((0.1, 0.5)), logmoneyness = F.((-0.5, 0.3))), true), "Merton, CosMethod" => ((x, F) -> MertonProcess(x[1], x[2], F(-0.1), F(0.2)), [0.2, 0.5], CosMethod(256), F -> (σ = F.((0.1, 0.4)), λ = F.((0.1, 1.0)), logmoneyness = F.((-0.5, 0.3))), false), "Heston, CosMethod" => ((x, F) -> HestonProcess(F(0.3), x[1], F(0), F(1.5), F(-0.7), x[2]), [0.2, 0.04], CosMethod(256), F -> (σ₀ = F.((0.1, 0.4)), θ = F.((0.02, 0.1)), logmoneyness = F.((-0.5, 0.3))), false))
degrees(plan) = only(plan.structure.reports).degrees
for (name, (model_of, x, inner, box, statistical)) in CASES_
    model(F) = model_of(F.(x), F)
    # the same degrees in both types (mindegree = maxdegree), and the degrees that each type chooses by itself
    method(F; degree = 16) = ChebyshevProxyMethod(inner, box(F); mindegree = degree, maxdegree = degree)
    adaptive(F) = ChebyshevProxyMethod(inner, box(F); maxdegree = 16)
    plan(F) = init(method(F), model(F), market(F)...; T = F[1])
    fit(m, model, und, zr, T) = (p = init(m, model, und, zr; T); solve(p, EuropeanOption(only(T), oftype(only(T), 100))))
    tolerance = statistical ? 0.05 : 2e-3
    add!(F -> (fit, (method(F), model(F), market(F)..., F[1])), "$name, fit, degree 16"; tolerance, statistical)
    add!(F -> (fit, (adaptive(F), model(F), market(F)..., F[1])), "$name, fit, adaptive degree"; tolerance, statistical)
    add!(F -> (pricer, (model(F), market(F)..., inner, smile(F))), "$name, smile, inner pricer"; tolerance, statistical)
    add!(F -> (solve, (plan(F), smile(F))), "$name, smile, proxy"; tolerance, statistical)
    add!(F -> (solve, (plan(F), EuropeanOption(F(1), F(105)))), "$name, option, proxy"; tolerance, statistical)
    total(F) = (p = plan(F); s = smile(F); y -> sum(solve(with_model(p, model_of(y, F)), s)))
    add!(F -> (total(F), (F.(x),)), "$name, smile, other parameters"; tolerance, statistical)
    add!(F -> (ForwardDiff.gradient, (total(F), F.(x))), "$name, smile, ForwardDiff"; tolerance = 0.05, statistical)
    add!(F -> ((f, y) -> only(Zygote.gradient(f, y)), (total(F), F.(x))), "$name, smile, Zygote"; tolerance = 0.05, statistical)
    add!(F -> (f = total(F); ((c, g, y) -> copy(Mooncake.value_and_gradient!!(c, g, y)[2][2]), (Mooncake.prepare_gradient_cache(f, F.(x)), f, F.(x)))), "$name, smile, Mooncake"; tolerance = 0.05, statistical)
end
