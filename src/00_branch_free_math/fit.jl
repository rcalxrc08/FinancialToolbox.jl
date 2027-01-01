# The minimax coefficients of BranchFreeMath.jl, fitted with Remez.jl in BigFloat. Not part of the module (Remez is a
# test dependency): test/core/branch_free_math.jl includes this file and refits the cheap ones, and
#     julia --project=test -e 'include("src/00_branch_free_math/fit.jl"); print_fits()'
# prints them all (a few minutes, the Float64 erfcx most of them). Each fit returns the coefficients, in increasing
# degree, and the minimax error.
using Remez: ratfn_minimax
using SpecialFunctions: erfcx

# exp on [-ln2/2, ln2/2], relative error
function fit_exp(n)
    h = log(big(2)) / 2
    p, _, e = ratfn_minimax(exp, (-h, h), n, 0, (x, y) -> 1 / y)
    return p, e
end

# log m = 2s + s·z·R(z), s = (m - 1)/(m + 1), z = s², m ∈ [√½, √2): R on z ∈ [0, ((√2 - 1)/(√2 + 1))²], absolute error
function fit_log(n)
    R(z) = iszero(z) ? big(2) / 3 : (2 * atanh(sqrt(z)) / sqrt(z) - 2) / z
    p, _, e = ratfn_minimax(R, (big(0), ((sqrt(big(2)) - 1) / (sqrt(big(2)) + 1))^2), n, 0)
    return p, e
end

# erfcx on [0, ∞) (Shepherd & Laframboise, Math. Comp. 36, 1981): g(q) = (1 + 2a)·erfcx(a) - 1 with a = k(1 + q)/(1 - q),
# q ∈ [-1, 1], absolute error (g(1) = 2/√π - 1)
function fit_erfcx(k, n)
    k = big(k)
    g(q) = q == 1 ? 2 / sqrt(big(π)) - 1 : (a = k * (1 + q) / (1 - q); (1 + 2a) * erfcx(a) - 1)
    p, _, e = ratfn_minimax(g, (big(-1), big(1)), n, 0)
    return p, e
end

# sin r = r + r·z·P(z) and cos r = 1 - z/2 + z²·Q(z), z = r², |r| <= π/4, absolute error
function fit_sin(n)
    P(z) = iszero(z) ? -big(1) / 6 : (sin(sqrt(z)) / sqrt(z) - 1) / z
    p, _, e = ratfn_minimax(P, (big(0), (big(π) / 4)^2), n, 0)
    return p, e
end
function fit_cos(n)
    Q(z) = iszero(z) ? big(1) / 24 : (cos(sqrt(z)) - 1 + z / 2) / z^2
    p, _, e = ratfn_minimax(Q, (big(0), (big(π) / 4)^2), n, 0)
    return p, e
end

# atan t = t + t·z·P(z), z = t², |t| <= tan(π/8), absolute error
function fit_atan(n)
    P(z) = iszero(z) ? -big(1) / 3 : (atan(sqrt(z)) / sqrt(z) - 1) / z
    p, _, e = ratfn_minimax(P, (big(0), (sqrt(big(2)) - 1)^2), n, 0)
    return p, e
end

# The degrees of BranchFreeMath: (Float32, Float64)
const FITS = (exp = (6, 11), log = (2, 6), sin = (2, 5), cos = (2, 5), atan = (4, 10), erfcx = (11, 24))

# COV_EXCL_START: run by hand, when a fit changes
function print_fits()
    setprecision(BigFloat, 512) do
        for (i, T) in enumerate((Float32, Float64))
            for (name, fit) in ((:exp, fit_exp), (:log, fit_log), (:sin, fit_sin), (:cos, fit_cos), (:atan, fit_atan), (:erfcx, n -> fit_erfcx(3, n)))
                n = FITS[name][i]
                p, e = fit(n)
                println(name, ", ", T, ", degree ", n, ", error ", Float64(e), ":\n    (", join(repr.(T.(p)), ", "), ")")
            end
        end
    end
end
# COV_EXCL_STOP
