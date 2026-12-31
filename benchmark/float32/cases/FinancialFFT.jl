using FinancialFFT, FinancialMonteCarlo, ForwardDiff, Zygote, Mooncake
const FMC = FinancialMonteCarlo
market(F) = (Underlying(F(100), F(0.01)), ZeroRate(F(0.02)))
const Ks = collect(range(60.0, 160.0, length = 101))
option(F) = EuropeanOption(F(1), F(105))
binary(F) = BinaryEuropeanOption(F(1), F(105))
smile(F, K = Ks) = FMC.EuropeanOptionSmile(F(1), F.(K), K .>= 100)
binary_smile(F, K = Ks) = FMC.BinaryEuropeanOptionSmile(F(1), F.(K), K .>= 100)
const MATURITIES = [0.08, 0.16, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0]
const K13 = collect(70.0:5.0:130.0)
surface(F) = FMC.EuropeanOptionSurface(F.(MATURITIES), [F.(K13) for _ in MATURITIES], [K13 .>= 100 for _ in MATURITIES])
const PARAMETERS = ("BlackScholes" => (x -> BlackScholesProcess(x[1]), [0.2]), "Merton" => (x -> MertonProcess(x...), [0.2, 5.0, 0.03, 0.02]), "Kou" => (x -> KouProcess(x...), [0.2, 5.0, 0.3, 30.0, 20.0]), "VarianceGamma" => (x -> VarianceGammaProcess(x...), [0.2, -0.1, 0.2]), "NIG" => (x -> NormalInverseGaussianProcess(x...), [0.2, -0.1, 0.2]), "Heston" => (x -> HestonProcess(x...), [0.3, 0.2, 0.0, 1.5, -0.7, 0.04]), "LogNormalMixture" => (x -> LogNormalMixture((x[1], x[2]), (x[3],)), [0.2, 0.3, 0.4]))
const METHODS = ("CosMethod(256)" => F -> CosMethod(256), "CosMethod(1e-3)" => F -> CosMethod(F(1e-3)), "LewisMethod(400, 4001)" => F -> LewisMethod(F(400), 4001), "LewisMethod(1e-3)" => F -> LewisMethod(F(1e-3)), "CarrMadanLewisMethod(400, 12)" => F -> CarrMadanLewisMethod(F(400), 12), "CarrMadanMethod(400, 12)" => F -> CarrMadanMethod(F(400), 12), "CosDensityMethod()" => F -> CosDensityMethod(), "FFTDensityInverter()" => F -> FFTDensityInverter())
for (name, (model_of, p)) in PARAMETERS
    model(F) = model_of(F.(p))
    for (method_name, method) in METHODS
        # a tolerance gives other sizes to the two types: the prices agree within it
        tolerance = occursin("1e-3", method_name) ? 1e-3 : 5e-4
        add!(F -> (pricer, (model(F), market(F)..., method(F), option(F))), "$name, $method_name, option"; tolerance)
        add!(F -> (pricer, (model(F), market(F)..., method(F), smile(F))), "$name, $method_name, smile of 101"; tolerance)
        name in ("Heston", "VarianceGamma") && add!(F -> (pricer, (model(F), market(F)..., method(F), binary_smile(F))), "$name, $method_name, cash-or-nothing smile of 101"; tolerance)
    end
    for (method_name, method) in METHODS[[1, 3]]
        add!(F -> (pricer, (model(F), market(F)..., method(F), surface(F))), "$name, $method_name, surface of 9 x 13"; tolerance = 1e-3)
        add!(F -> ((plan, m, s) -> solve(with_model(plan, m), s), (init(method(F), model(F), market(F)...), model(F), surface(F))), "$name, $method_name, surface of 9 x 13 on a plan"; tolerance = 1e-3)
    end
    add!(F -> (FinancialFFT.compute_chernorff_limits, (model(F), F(0.02), F(0.01), F(1))), "$name, Chernoff range"; tolerance = 0.6) # another tail probability in each type: 1e-14 scaled by its eps
end
for (method_name, method) in METHODS[7:8]
    grid(F) = F.(collect(range(-1.0, 1.0, length = 1000)))
    f(F) = density(BlackScholesProcess(F(0.2)), market(F)..., method(F), F(1))
    add!(F -> ((m, u, z, d, T) -> (density(m, u, z, d, T); nothing), (BlackScholesProcess(F(0.2)), market(F)..., method(F), F(1))), "$method_name, density setup")
    add!(F -> (FinancialFFT.density_values, (f(F), grid(F))), "$method_name, density_values, 1000 points"; tolerance = 1e-3)
end
# gradients of the sum of a smile in the parameters and the spot
for (name, (model_of, p)) in PARAMETERS[[1, 4, 5, 6]], (method_name, method) in METHODS[[1, 3]]
    x(F) = F.([p; 100.0])
    objective(F) = (m = method(F); s = smile(F, K13); d = F(0.01); z = ZeroRate(F(0.02)); y -> sum(pricer(model_of(y[1:(end-1)]), Underlying(y[end], d), z, m, s)))
    add!(F -> (ForwardDiff.gradient, (objective(F), x(F))), "$name, $method_name, smile of 13, ForwardDiff"; tolerance = 5e-3)
    add!(F -> ((f, y) -> only(Zygote.gradient(f, y)), (objective(F), x(F))), "$name, $method_name, smile of 13, Zygote"; tolerance = 5e-3)
    add!(F -> (f = objective(F); ((c, g, y) -> copy(Mooncake.value_and_gradient!!(c, g, y)[2][2]), (Mooncake.prepare_gradient_cache(f, x(F)), f, x(F)))), "$name, $method_name, smile of 13, Mooncake"; tolerance = 5e-3)
end
