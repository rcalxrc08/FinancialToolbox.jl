# The minimax coefficients of kernels.jl, with Remez.jl in BigFloat: julia --project=benchmark/float32 benchmark/float32/fit.jl
using Remez, SpecialFunctions
setprecision(256)
# erfc: g(q) = (1 + 2a)·exp(a²)·erfc(a) - 1, a = 2(1 + q)/(1 - q), on a ∈ [0, 10.0546875]
amax = big"10.0546875"
g(q) = (a = 2 * (1 + q) / (1 - q); (1 + 2a) * exp(a * a) * erfc(a) - 1)
N, _, e = ratfn_minimax(g, (big(-1), (amax - 2) / (amax + 2)), 9, 0)
println("erfc, degree 9: abs error ", Float64(e), "\n  ", Float32.(N))
# exp on [-ln2/2, ln2/2], relative error
h = log(big(2)) / 2
N, _, e = ratfn_minimax(exp, (-h, h), 6, 0, (x, y) -> 1 / y)
println("exp, degree 6: rel error ", Float64(e), "\n  ", Float32.(N))
# log: R(z) = (2·atanh(√z)/√z - 2)/z on z ∈ [0, ((√2 - 1)/(√2 + 1))²]
R(z) = iszero(z) ? big(2) / 3 : (2 * atanh(sqrt(z)) / sqrt(z) - 2) / z
N, _, e = ratfn_minimax(R, (big(0), ((sqrt(big(2)) - 1) / (sqrt(big(2)) + 1))^2), 2, 0)
println("log, degree 2: abs error ", Float64(e), "\n  ", Float32.(N))
