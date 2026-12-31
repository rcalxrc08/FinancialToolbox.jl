# FinancialToolbox.jl#143: a smile and a surface with the sincos of the characteristic functions from SLEEFPirates. One process per number type
# and variant: julia sleef.jl Float32|Float64 base|sincos|sincos+exp
using BenchmarkTools, FinancialFFT, FinancialMonteCarlo, Serialization
const FMC = FinancialMonteCarlo
const FFT = FinancialFFT
const F = ARGS[1] == "Float32" ? Float32 : Float64
const variant = ARGS[2]
if variant != "base"
    using SLEEFPirates: sincos_fast
    using FinancialToolbox: BranchFreeMath
    const IEEE = Union{Float32, Float64}
    real_exp(x) = variant == "sincos" ? exp(x) : BranchFreeMath.exp(x)
    FFT.sincos_mod(x::IEEE) = sincos_fast(x)
    @inline function FFT.exp_or_zero(z::Complex{T}) where {T <: IEEE}
        x = real(z)
        negligible = x < log(floatmin(T)) / 2
        r = real_exp(ifelse(negligible, zero(T), x))
        s, c = sincos_fast(imag(z))
        r = ifelse(negligible, zero(T), r)
        return Complex(r * c, r * s)
    end
    if variant != "sincos"
        @inline function FFT.exp_or_zero(x::T) where {T <: IEEE}
            negligible = x < log(floatmin(T)) / 2
            return ifelse(negligible, zero(T), BranchFreeMath.exp(ifelse(negligible, zero(T), x)))
        end
    end
    # the cosine of the COS coefficients, and of exp_mod, from the same function
    @inline FFT.cos_density_coefficient(ψ_re::T, ψ_im::T, u::T, x::T, first) where {T <: IEEE} = (1 + !first) * (FFT.exp_or_zero(ψ_re) * last(sincos_fast(muladd(u, x, ψ_im))))
    @inline FFT.exp_mod(z::Complex{T}) where {T <: IEEE} = FFT.exp_or_zero(real(z)) * last(sincos_fast(imag(z)))
end
models(F) = ("Heston" => HestonProcess(F.((0.3, 0.2, 0, 1.5, -0.7, 0.04))...), "VarianceGamma" => VarianceGammaProcess(F.((0.2, -0.1, 0.2))...), "NIG" => NormalInverseGaussianProcess(F.((0.2, -0.1, 0.2))...))
methods_(F) = ("CosMethod(256)" => CosMethod(256), "CosMethod(1024)" => CosMethod(1024), "LewisMethod(400, 4001)" => LewisMethod(F(400), 4001))
const Ks = collect(60.0:1.0:160.0)
const K13 = collect(70.0:5.0:130.0)
const Ts = [0.08, 0.16, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0]
smile(F) = FMC.EuropeanOptionSmile(F(1), F.(Ks), Ks .>= 100)
surface(F) = FMC.EuropeanOptionSurface(F.(Ts), [F.(K13) for _ in Ts], [K13 .>= 100 for _ in Ts])
market(F) = (Underlying(F(100), F(0.01)), ZeroRate(F(0.02)))
results = Dict()
for (m, model) in models(F), (k, method) in methods_(F), (o, opt) in ("smile of 101" => smile(F), "surface of 9 x 13" => surface(F))
    price = pricer(model, market(F)..., method, opt)
    ns = minimum(@benchmark pricer($model, $(market(F))..., $method, $opt) seconds = 0.4).time
    results[m, k, o] = (ns, Float64.(collect(price isa AbstractVector ? reduce(vcat, price) : price)))
end
serialize(ARGS[3], results)
