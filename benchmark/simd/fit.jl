# The minimax coefficients of kernels.jl, with Remez.jl in BigFloat (a few minutes, the Float64 erfcx most of them):
#   julia --project=benchmark/simd benchmark/simd/fit.jl
using Remez, SpecialFunctions
setprecision(512)
show_tuple(name, T, N, e) = println(name, " (", T, ", error ", Float64(e), "):\n    (", join(repr.(T.(N)), ", "), ")")

# exp on [-ln2/2, ln2/2], relative error
h = log(big(2)) / 2
for (T, n) in ((Float32, 6), (Float64, 11))
    N, _, e = ratfn_minimax(exp, (-h, h), n, 0, (x, y) -> 1 / y)
    show_tuple("exp, degree $n", T, N, e)
end

# log m = 2s + s·z·R(z), s = (m - 1)/(m + 1), z = s², on z ∈ [0, ((√2 - 1)/(√2 + 1))²], absolute error on R
R(z) = iszero(z) ? big(2) / 3 : (2 * atanh(sqrt(z)) / sqrt(z) - 2) / z
for (T, n) in ((Float32, 2), (Float64, 6))
    N, _, e = ratfn_minimax(R, (big(0), ((sqrt(big(2)) - 1) / (sqrt(big(2)) + 1))^2), n, 0)
    show_tuple("log, degree $n", T, N, e)
end

# erfcx on [0, ∞) (Shepherd & Laframboise, Math. Comp. 36, 1981): g(q) = (1 + 2a)·erfcx(a) - 1 with a = k(1 + q)/(1 - q),
# q ∈ [-1, 1], absolute error on g (g(1) = 2/√π - 1)
function fit_erfcx(k, n)
    k = big(k)
    g(q) = q == 1 ? 2 / sqrt(big(π)) - 1 : (a = k * (1 + q) / (1 - q); (1 + 2a) * erfcx(a) - 1)
    N, _, e = ratfn_minimax(g, (big(-1), big(1)), n, 0)
    return N, e
end
for (T, k, n) in ((Float32, 3, 11), (Float64, 3, 24))
    N, e = fit_erfcx(k, n)
    show_tuple("erfcx, k = $k, degree $n", T, N, e)
end
