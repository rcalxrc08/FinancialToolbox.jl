# each change alone and all together, on whole prices, alternating in one process
using BenchmarkTools, FinancialMonteCarlo, Random
using FinancialToolbox: BranchFreeMath
const FMC = FinancialMonteCarlo
const E, V, H = Ref(false), Ref(false), Ref(false)
const Fl = Union{Float32, Float64}
@noinline exp_new!(X, S0) = (@inbounds @simd ivdep for i in eachindex(X); X[i] = S0 * BranchFreeMath.exp(X[i]); end; nothing)
@noinline exp_old!(X, S0) = (@. X = S0 * exp(X); nothing)
FMC.exp_paths!(X::Matrix{F}, S0) where {F <: Fl} = E[] ? exp_new!(X, S0) : exp_old!(X, S0)
@noinline function draws_new!(rng, Z)
    B = Vector{Float64}(undef, min(length(Z), 2048)); i = 0
    while i < length(Z)
        m = min(length(B), length(Z) - i); m < length(B) && resize!(B, m)
        randn!(rng, B); copyto!(Z, i + 1, B, 1, m); i += m
    end
    Z
end
FMC.draw_normals!(Z::Array{Float32}, mc::MonteCarloConfiguration) = V[] ? draws_new!(FMC.host_rng(mc), Z) : randn!(FMC.host_rng(mc), Z)
@noinline function heston_new!(X_to, X_from, v, e1, e2, drift, dt, a, κ, θ, σ, ρ, ρo, fl)
    @inbounds @simd ivdep for i in eachindex(X_to, X_from, v, e1, e2)
        X_to[i] = FMC.heston_log_step(X_from[i], v[i], e1[i], drift, dt, a)
        w = FMC.heston_variance_step(v[i], e1[i], e2[i], dt, a, κ, θ, σ, ρ, ρo)
        v[i] = ifelse(w > fl, w, fl)
    end
end
@noinline heston_old!(X_to, X_from, v, e1, e2, drift, dt, a, κ, θ, σ, ρ, ρo, fl) = (@. X_to = FMC.heston_log_step(X_from, v, e1, drift, dt, a); @. v = max(FMC.heston_variance_step(v, e1, e2, dt, a, κ, θ, σ, ρ, ρo), fl); nothing)
FMC.heston_step!(X_to, X_from, v::Vector{F}, e1::Vector{F}, e2::Vector{F}, args::Vararg{F, 9}) where {F <: Fl} = H[] ? heston_new!(X_to, X_from, v, e1, e2, args...) : heston_old!(X_to, X_from, v, e1, e2, args...)
const mc = MonteCarloConfiguration(10_000, 50)
const sobol = MonteCarloConfiguration(10_000, 50; sampling = FMC.SobolMC())
models(F) = (BS = (BlackScholesProcess(F(0.2)), mc), Heston = (HestonProcess(F.((0.2, 0.2, 1.5, 0.04, -0.7, 0.04))...), mc), Kou = (KouProcess(F.((0.2, 3.0, 0.5, 25.0, 30.0))...), mc), VG = (VarianceGammaProcess(F.((0.2, -0.1, 0.2))...), mc), NIG = (NormalInverseGaussianProcess(F.((0.2, -0.1, 0.2))...), mc), BSSobol = (BlackScholesProcess(F(0.2)), sobol), HestonSobol = (HestonProcess(F.((0.2, 0.2, 1.5, 0.04, -0.7, 0.04))...), sobol))
t(F, m) = ((p, c) = models(F)[m]; a = (p, Underlying(F(100), F(0.01)), ZeroRate(F(0.02)), c, EuropeanOption(F(1), F(100))); minimum(@benchmark pricer($a...) seconds = 0.35).time / 1e6)
const CFG = ("now" => (false, false, false), "exp" => (true, false, false), "draws" => (false, true, false), "exp+draws" => (true, true, false), "all" => (true, true, true))
for m in keys(models(Float64))
    best = Dict{Any, Float64}()
    for _ = 1:3, (n, (e, v, h)) in CFG, F in (Float64, Float32)
        E[], V[], H[] = e, v, h; best[n, F] = min(get(best, (n, F), Inf), t(F, m))
    end
    println(rpad(m, 12), join(("$n $(round(best[n, Float64]; digits = 2))/$(round(best[n, Float32]; digits = 2)) = $(round(best[n, Float32] / best[n, Float64]; digits = 2))" for (n, _) in CFG), " | "))
end
