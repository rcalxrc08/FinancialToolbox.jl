using BenchmarkTools, FinancialFFT, FinancialMonteCarlo
using FinancialToolbox: BranchFreeMath
import SLEEFPirates
const FFT = FinancialFFT; const FMC = FinancialMonteCarlo
best(f; s = 0.25) = minimum(minimum(@benchmark $f() seconds = s).time for _ = 1:4)
const MODE = Ref(0)
@noinline pr(a) = pricer(a...)
K = collect(60.0:1.0:160.0)
cases(F) = ("Black-Scholes, LewisMethod(400, 4001), option" => (BlackScholesProcess(F(0.2)), Underlying(F(100), F(0.01)), ZeroRate(F(0.02)), LewisMethod(F(400), 4001), EuropeanOption(F(1), F(105))), "Merton, LewisMethod(400, 4001), option" => (MertonProcess(F.((0.2, 5.0, 0.03, 0.02))...), Underlying(F(100), F(0.01)), ZeroRate(F(0.02)), LewisMethod(F(400), 4001), EuropeanOption(F(1), F(105))), "Merton, LewisMethod(1e-3), smile of 101" => (MertonProcess(F.((0.2, 5.0, 0.03, 0.02))...), Underlying(F(100), F(0.01)), ZeroRate(F(0.02)), LewisMethod(F(1e-3)), FMC.EuropeanOptionSmile(F(1), F.(K), K .>= 100)))
row(v) = for i = 1:3
    n, a = cases(Float64)[i]; b = cases(Float32)[i][2]; Base.invokelatest(pr, a)
    x, y = Base.invokelatest(best, () -> pr(a)), Base.invokelatest(best, () -> pr(b))
    println(rpad(v, 22), rpad(n, 48), "Float64 ", round(x / 1e3; digits = 1), " μs  Float32 ", round(y / 1e3; digits = 1), " μs  ratio ", round(y / x; digits = 2))
end
row("now")
const IEEE = Union{Float32, Float64}
@eval FFT @inline function exp_or_zero(x::T) where {T <: Union{Float32, Float64}}
    negligible = x < log(floatmin(T)) / 2
    return ifelse(negligible, zero(T), $(BranchFreeMath.exp)(ifelse(negligible, zero(T), x)))
end
row("exp branch-free")
@eval FFT @inline exp_mod(z::Complex{T}) where {T <: Union{Float32, Float64}} = exp_or_zero(real(z)) * last($(SLEEFPirates.sincos_fast)(imag(z)))
@eval FFT @inline function exp_or_zero(z::Complex{T}) where {T <: Union{Float32, Float64}}
    r = exp_or_zero(real(z)); s, c = $(SLEEFPirates.sincos_fast)(imag(z)); return Complex(r * c, r * s)
end
row("exp and cos")
