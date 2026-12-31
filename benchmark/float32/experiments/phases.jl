# the accuracy of sincos_fast by the size of the phase, and the phases of the grids
using FinancialFFT, FinancialMonteCarlo, SLEEFPirates
const FFT = FinancialFFT
for F in (Float32, Float64), M in (10, 100, 300, 1e3, 3e3, 1e4, 1e5, 1e6)
    xs = F.(range(-M, M; length = 200_001) .+ 1e-3)
    err(f) = maximum(xs) do x
        s, c = f(x); S, C = sincos(big(x))
        max(abs(s - S), abs(c - C))
    end / eps(F)
    println("$F |x| <= $M: largest absolute error in units of eps: Base ", round(Float64(err(sincos)); digits = 2), "  sincos_fast ", round(Float64(err(SLEEFPirates.sincos_fast)); sigdigits = 3))
end
market = (Underlying(100.0, 0.01), ZeroRate(0.02))
for (m, model) in ("Heston" => HestonProcess(0.3, 0.2, 0.0, 1.5, -0.7, 0.04), "VarianceGamma" => VarianceGammaProcess(0.2, -0.1, 0.2), "NIG" => NormalInverseGaussianProcess(0.2, -0.1, 0.2)), T in (0.08, 1.0, 3.0)
    a, b = FFT.compute_chernorff_limits(model, 0.02T, 0.01T, T)
    u = (0:1024) .* (π / (b - a)); ψ = FFT.characteristic_exponent_i.(u .* im, Ref(model), T); phase = abs.(u .* (-a) .+ imag.(ψ))
    v = range(0, 400; length = 2001); χ = FFT.characteristic_exponent_i.(complex.(0.5, v), Ref(model), T)
    kept(x) = isempty(x) ? 0.0 : maximum(x)
    println("$m, T = $T: COS (1024 terms) largest phase ", round(maximum(phase); digits = 1), ", where the modulus is above 1e-7: ", round(kept(phase[real.(ψ).>log(1e-7)]); digits = 1), " | Lewis (A = 400) ", round(maximum(abs, imag.(χ)); digits = 1), ", ", round(kept(abs.(imag.(χ))[real.(χ).>log(1e-7)]); digits = 1))
end
