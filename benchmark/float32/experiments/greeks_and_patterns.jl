using BenchmarkTools, FinancialToolbox, PatternVectors
using FinancialToolbox: BranchFreeMath
const FT = FinancialToolbox
best(f; s = 0.15) = minimum(minimum(@benchmark $f() seconds = s).time for _ = 1:3)
show_(n, a, b, per = 1) = println(rpad(n, 58), "Float64 ", lpad(round(a / per; digits = 2), 8), "  Float32 ", lpad(round(b / per; digits = 2), 8), "  ratio ", round(b / a; digits = 2))
# 1. the elementary functions of one call, at the arguments of the calls, one at a time (a chain: each call waits for the previous one)
chain(f, x, n) = (y = x; for _ = 1:n; y = x + 0 * f(y); end; y)
for (n, f, x) in (("exp(-0.1), chain of calls", exp, -0.1), ("log(1.1), chain of calls", log, 1.1), ("erfc(0.2), chain", FT.erfc, 0.2), ("exp branch-free, chain", BranchFreeMath.exp, -0.1), ("log branch-free, chain", BranchFreeMath.log, 1.1))
    show_(n, best(() -> chain(f, Ref(x)[], 1000)), best(() -> chain(f, Ref(Float32(x))[], 1000)), 1000)
end
# 2. the Greeks: the broadcast now, and the same formulas with BranchFreeMath in a loop without a check
@inline function d1_(S0, K, r, T, σ, d)
    s = σ * sqrt(T)
    return (BranchFreeMath.log(S0 / K) + (r - d) * T) / s + s / 2, s
end
@inline vega_(S0, K, r, T, σ, d) = ((d1, s) = d1_(S0, K, r, T, σ, d); S0 * BranchFreeMath.exp(-d * T) * FT.normpdf_branch_free(d1) * sqrt(T))
@inline gamma_(S0, K, r, T, σ, d) = ((d1, s) = d1_(S0, K, r, T, σ, d); BranchFreeMath.exp(-d * T) * FT.normpdf_branch_free(d1) / (S0 * s))
@inline delta_(S0, K, r, T, σ, d) = ((d1, s) = d1_(S0, K, r, T, σ, d); BranchFreeMath.exp(-d * T) * FT.normcdf_branch_free(d1))
for (n, f, g) in (("blsvega", blsvega, vega_), ("blsgamma", blsgamma, gamma_), ("blsdelta", blsdelta, delta_))
    a(F) = (F(100), F.(collect(range(70.0, 140.0, length = 1000))), F(0.01), F(1), F(0.2), F(0.01))
    @assert maximum(abs, f.(a(Float64)...) .- g.(a(Float64)...)) < 1e-12 * maximum(abs, f.(a(Float64)...))
    t(h, F) = (x = a(F); best(() -> h.(x...)))
    show_("$n, 1000 strikes, now", t(f, Float64), t(f, Float32), 1000)
    show_("$n, 1000 strikes, branch-free", t(g, Float64), t(g, Float32), 1000)
end
# 3. PatternVectors: exp of the values of the pattern alone
for v in ((0.3,), (0.3, 1.2), (0.3, 1.2, 0.7, 0.4))
    t(F) = (r = Ref(F.(v)); minimum(minimum(@benchmark map(exp, $r[]) seconds = 0.15).time for _ = 1:3))
    show_("map(exp, $(length(v)) values)", t(Float64), t(Float32))
end
