using FinancialClosedForms, FinancialMonteCarlo, ForwardDiff, Zygote, Mooncake
const FMC = FinancialMonteCarlo
const MODELS = ("BlackScholes" => (x -> BlackScholesProcess(x[1]), [0.2]), "LogNormalMixture(3)" => (x -> LogNormalMixture((x[1], x[2], x[3]), (x[4], x[5])), [0.2, 0.25, 0.3, 0.2, 0.3]), "ShiftedLogNormalMixture(3)" => (x -> ShiftedProcess(LogNormalMixture((x[1], x[2], x[3]), (x[4], x[5])), x[6]), [0.2, 0.25, 0.3, 0.2, 0.3, -0.1]))
strikes(F, n) = F.(collect(range(60.0, 160.0; length = n)))
smile(F, n; option = FMC.EuropeanOptionSmile) = option(one(F), strikes(F, n), strikes(Float64, n) .>= 100)
const MATURITIES = collect(0.25:0.25:2.25)
surface(F) = FMC.EuropeanOptionSurface(F.(MATURITIES), [strikes(F, 11) for _ in MATURITIES], [strikes(Float64, 11) .>= 100 for _ in MATURITIES])
curve(F, r) = ImpliedCurve(F.(r .+ 0.001 .* MATURITIES), F.(MATURITIES))
prices(model, und, zr, opt) = pricer(model, und, zr, AnalyticMethod(), opt)
total(model_of, x, d, zr, opt) = sum(prices(model_of(x), Underlying(x[end], d), zr, opt))
for (name, (model_of, x0)) in MODELS
    market(F) = (model_of(F.(x0)), Underlying(F(100), F(0.02)), ZeroRate(F(0.01)))
    curves(F) = (model_of(F.(x0)), Underlying(F(100), curve(F, 0.02)), ZeroRate(curve(F, 0.01)))
    add!(F -> (prices, (market(F)..., EuropeanOption(F(1), F(105)))), "$name, one option")
    add!(F -> (prices, (market(F)..., BinaryEuropeanOption(F(1), F(105)))), "$name, one cash-or-nothing option")
    for n in (12, 100, 1000)
        add!(F -> (prices, (market(F)..., smile(F, n))), "$name, smile of $n")
    end
    add!(F -> (prices, (market(F)..., smile(F, 100; option = FMC.BinaryEuropeanOptionSmile))), "$name, cash-or-nothing smile of 100")
    add!(F -> (prices, (curves(F)..., surface(F))), "$name, surface of 9 x 11 on curves")
    for (shape, d, r, opt) in (("smile of 100", F -> F(0.02), F -> F(0.01), F -> smile(F, 100)), ("surface of 9 x 11", F -> curve(F, 0.02), F -> curve(F, 0.01), surface))
        objective(F) = (dd = d(F); zr = ZeroRate(r(F)); o = opt(F); y -> total(model_of, y, dd, zr, o))
        x(F) = F.([x0; 100.0])
        add!(F -> (ForwardDiff.gradient, (objective(F), x(F))), "$name, $shape, ForwardDiff"; tolerance = 1e-3)
        add!(F -> ((f, y) -> only(Zygote.gradient(f, y)), (objective(F), x(F))), "$name, $shape, Zygote"; tolerance = 1e-3)
        add!(F -> (f = objective(F); ((c, g, y) -> copy(Mooncake.value_and_gradient!!(c, g, y)[2][2]), (Mooncake.prepare_gradient_cache(f, x(F)), f, x(F)))), "$name, $shape, Mooncake"; tolerance = 1e-3)
    end
end
