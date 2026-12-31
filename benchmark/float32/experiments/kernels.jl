using BenchmarkTools, FinancialMonteCarlo, Random, InteractiveUtils
using FinancialMonteCarlo.Distributions: Gamma, InverseGaussian
using FinancialToolbox: BranchFreeMath
const FMC = FinancialMonteCarlo
const N, M = 10_000, 51
bcast!(X, Y, S0) = (@. X = S0 * BranchFreeMath.exp(Y); nothing)
function loop!(X, Y, S0)
    @inbounds @simd for i in eachindex(X, Y); X[i] = S0 * BranchFreeMath.exp(Y[i]); end
end
function loop_inplace!(X, S0)
    @inbounds @simd ivdep for i in eachindex(X); X[i] = S0 * BranchFreeMath.exp(X[i]); end
end
base!(X, Y, S0) = (@. X = S0 * exp(Y); nothing)
rows = Dict{String, Vector{Float64}}(); order = String[]
rec(n, x) = (n in order || push!(order, n); push!(get!(rows, n, Float64[]), x))
for round = 1:3, F in (Float64, Float32)
    Y = F.(0.1 .* randn(MersenneTwister(1), N, M)); X = similar(Y); S0 = F(100); Z = F.(randn(N)); v = fill(F(0.04), N); rng = MersenneTwister(1)
    t(f) = minimum(@benchmark $f() seconds = 0.12).time
    e = length(Y)
    rec("exp, Base, broadcast $F", t(() -> base!(X, Y, S0)) / e)
    rec("exp, branch-free, broadcast $F", t(() -> bcast!(X, Y, S0)) / e)
    rec("exp, branch-free, loop $F", t(() -> loop!(X, Y, S0)) / e)
    rec("exp, branch-free, in place $F", t(() -> (copyto!(X, Y); loop_inplace!(X, S0))) / e)
    rec("bm_step! $F", t(() -> FMC.bm_step!(view(X, :, 3), view(X, :, 2), F(1e-3), F(1e-2), Z)) / N)
    rec("heston_step! $F", t(() -> FMC.heston_step!(view(X, :, 3), view(X, :, 2), v, Z, Z, F(1e-3), F(0.02), F(0.14), F(1.5), F(0.04), F(0.2), F(-0.7), F(0.7), F(1e-19))) / N)
    rec("normals, randn! $F", t(() -> randn!(rng, Z)) / N)
    rec("gamma draws $F", t(() -> rand!(rng, Gamma(F(0.1), F(0.2)), Z)) / N)
    rec("inverse Gaussian draws $F", t(() -> rand!(rng, InverseGaussian(F(0.02), F(0.002)), Z)) / N)
    rec("new array, filled $F", t(() -> fill!(Matrix{F}(undef, N, M), zero(F))) / e)
    u = rand(1000); m = KouProcess(F.((0.2, 3.0, 0.5, 25.0, 30.0))...); rec("Kou jump size $F", t(() -> FMC.jump_sizes(m, u)) / 1000)
end
for n in order; endswith(n, "Float64") || continue; k = n[1:(end-8)]; a, b = minimum(rows[n]), minimum(rows[k*" Float32"]); println(rpad(k, 36), "Float64 ", lpad(round(a; digits = 2), 6), "  Float32 ", lpad(round(b; digits = 2), 6), " ns  ratio ", round(b / a; digits = 2)); end
io = IOBuffer(); code_llvm(io, bcast!, (Matrix{Float32}, Matrix{Float32}, Float32)); println("broadcast vectorized: ", occursin(r"<\d+ x float>", String(take!(io))))
