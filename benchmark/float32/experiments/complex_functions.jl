using BenchmarkTools, FinancialFFT, FinancialMonteCarlo
using FinancialToolbox: BranchFreeMath
import SLEEFPirates
const FMC = FinancialMonteCarlo; const FFT = FinancialFFT; const B = BranchFreeMath
best(f; s = 0.2) = minimum(minimum(@benchmark $f() seconds = s).time for _ = 1:3)
show_(n, f, per = 1) = (a = f(Float64) / per; b = f(Float32) / per; println(rpad(n, 66), "Float64 ", lpad(round(a; digits = 2), 9), "  Float32 ", lpad(round(b; digits = 2), 9), "  ratio ", round(b / a; digits = 2)))
# branch-free complex functions (no scaling against overflow: the arguments of the exponents are moderate)
@inline cdiv(z, w) = (d = inv(muladd(real(w), real(w), imag(w)^2)); Complex(muladd(real(z), real(w), imag(z) * imag(w)) * d, muladd(imag(z), real(w), -real(z) * imag(w)) * d))
@inline function csqrt(z)
    a, b = real(z), imag(z); r = B.sqrt(muladd(a, a, b * b)); t = B.sqrt((r + abs(a)) / 2); u = b / (2 * t)
    return Complex(ifelse(a >= 0, t, abs(u)), ifelse(a >= 0, u, copysign(t, b)))
end
@inline clog(z) = Complex(B.log(muladd(real(z), real(z), imag(z)^2)) / 2, SLEEFPirates.atan_fast(imag(z), real(z)))
@inline function cexp(z)
    x = real(z); neg = x < log(floatmin(x)) / 2; r = ifelse(neg, zero(x), B.exp(ifelse(neg, zero(x), x))); s, c = SLEEFPirates.sincos_fast(imag(z)); return Complex(r * c, r * s)
end
@inline function heston(imv, κ_s, ρσ, σ², adj_κθ, v0, T)
    β = κ_s - ρσ * imv; α = imv * (imv - 1); γ = csqrt(β * β - σ² * α); e = cexp(-γ * T); den = γ + β + (γ - β) * e
    return adj_κθ * ((β - γ) * T - 2 * clog(cdiv(den, 2 * γ))) + v0 * α * cdiv(1 - e, den)
end
heston_all!(y, x, p, T) = @inbounds @simd ivdep for i in eachindex(y, x); y[i] = heston(x[i], p..., T); end
map_simd!(b, g::G, a) where {G} = (@inbounds @simd ivdep for i in eachindex(b, a)
    b[i] = g(a[i])
end; b)
model(F) = HestonProcess(F.((0.3, 0.2, 0, 1.5, -0.7, 0.04))...)
vg(F) = VarianceGammaProcess(F.((0.2, -0.1, 0.2))...)
nodes(F) = Complex{F}.(0, range(0.01, 400; length = 1025))
for (n, f, g) in (("sqrt", sqrt, csqrt), ("log", log, clog), ("exp", exp, cexp), ("inv(z) z", z -> z / (z + 1), z -> cdiv(z, z + 1)))
    x(F) = Complex{F}.(range(-20, 1; length = 1024), range(-300, 300; length = 1024)); y(F) = similar(x(F))
    show_("complex $n, Base", F -> (a = x(F); b = y(F); best(() -> (b .= f.(a)))), 1024)
    show_("complex $n, branch-free", F -> (a = x(F); b = y(F); best(() -> map_simd!(b, g, a))), 1024)
end
let F = Float64, x = nodes(F), y = similar(x); heston_all!(y, x, FFT.heston_constants(model(F)), 1.0); println("Heston exponent, largest relative difference ", maximum(abs.(y .- FFT.characteristic_exponent_vi(x, model(F), 1.0)) ./ abs.(y))); end
show_("Heston exponent, 1025 nodes, now (μs)", F -> (x = nodes(F); m = model(F); T = F(1); best(() -> FFT.characteristic_exponent_vi(x, m, T))), 1000)
show_("Heston exponent, 1025 nodes, branch-free (μs)", F -> (x = nodes(F); y = similar(x); p = FFT.heston_constants(model(F)); T = F(1); best(() -> heston_all!(y, x, p, T))), 1000)
# FFTDensityInverter on Heston: the parts
und(F) = (Underlying(F(100), F(0.01)), ZeroRate(F(0.02)))
for (mn, m) in (("Heston", model), ("VG", vg))
    d(F) = density(m(F), und(F)..., FFTDensityInverter(), F(1))
    show_("$mn: the density, set up (μs)", F -> best(() -> d(F)), 1000)
    show_("$mn: the density, set up, subnormals to zero (μs)", F -> (set_zero_subnormals(true); t = best(() -> d(F)); set_zero_subnormals(false); t), 1000)
    show_("$mn: its values at 1025 x 101 points (μs)", F -> (f = d(F); y = F.(rand(1025, 101) .- 0.5); best(() -> FFT.density_array(f, y))), 1000)
    show_("$mn: the exponent on its nodes (μs)", F -> (f = d(F); x = FFT.fft_density_nodes((f.b - f.a) / 2, 2^13, FMC.SerialMode()); mm = m(F); T = F(1); best(() -> FFT.characteristic_exponent_vi(x, mm, T))), 1000)
end
show_("brfft of 2^14 (μs)", F -> (x = rand(Complex{F}, 2^13 + 1); best(() -> FFT.brfft_mod(x, 2^14))), 1000)
