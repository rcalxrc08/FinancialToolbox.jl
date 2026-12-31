using BenchmarkTools, FinancialFFT, FinancialMonteCarlo
using FinancialToolbox: BranchFreeMath
const FMC = FinancialMonteCarlo; const FFT = FinancialFFT
best(f; s = 0.3) = minimum(minimum(@benchmark $f() seconds = s).time for _ = 1:4)
Ks = collect(60.0:1.0:160.0)
smile(F) = FMC.EuropeanOptionSmile(F(1), F.(Ks), Ks .>= 100); bin(F) = FMC.BinaryEuropeanOptionSmile(F(1), F.(Ks), Ks .>= 100)
model(F) = HestonProcess(F.((0.3, 0.2, 0, 1.5, -0.7, 0.04))...)
und(F) = (Underlying(F(100), F(0.01)), ZeroRate(F(0.02)))
grid(F, o) = (f = density(model(F), und(F)..., FFTDensityInverter(), F(1)); lk = transpose(log.(o(F).K ./ F(100))); best(() -> FFT.constant_integration_grid(f.a, f.b, lk, 2^10, o(F), FMC.SerialMode())))
price(F, o) = (a = (model(F), und(F)..., FFTDensityInverter(), o(F)); best(() -> pricer(a...)))
row(n) = for (on, o) in (("vanilla", smile), ("binary", bin)), (w, f) in (("grid and weights", grid), ("price", price))
    a, b = f(Float64, o) / 1e6, f(Float32, o) / 1e6
    println(rpad("$n, $on, $w", 48), "Float64 ", round(a; digits = 3), " ms  Float32 ", round(b; digits = 3), " ms  ratio ", round(b / a; digits = 2))
end
p0 = [Float64.(pricer(model(F), und(F)..., FFTDensityInverter(), smile(F))) for F in (Float64, Float32)]
row("now")
@eval FFT density_put_payoff(::VanillaPayoff) = z -> 1 - $(BranchFreeMath.exp)(z)
row("branch-free exp")
println("largest change of a price: ", [maximum(abs, Float64.(pricer(model(F), und(F)..., FFTDensityInverter(), smile(F))) .- p) for (F, p) in zip((Float64, Float32), p0)])
