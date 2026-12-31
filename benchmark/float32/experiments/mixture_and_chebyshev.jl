using BenchmarkTools, FinancialMonteCarlo, FinancialChebyshev, FinancialClosedForms
using FinancialToolbox: BranchFreeMath
const FMC = FinancialMonteCarlo; const CH = FinancialChebyshev
best(f; s = 0.2) = minimum(minimum(@benchmark $f() seconds = s).time for _ = 1:3)
show_(n, a, b, per = 1) = println(rpad(n, 58), "Float64 ", lpad(round(a / per; digits = 2), 8), "  Float32 ", lpad(round(b / per; digits = 2), 8), "  ratio ", round(b / a; digits = 2))
# the step of the lognormal mixture: the kernel now, and with the branch-free exp
@inline function local_variance(x, t, η, logw)
    e = map((η_i, l) -> FMC.lnm_exponent(x, t, η_i, l), η, logw)
    m = reduce((a, b) -> ifelse(a > b, a, b), e)
    w = map(e_i -> BranchFreeMath.exp(e_i - m), e)
    return sum(map((w_i, η_i) -> w_i * η_i^2, w, η)) / sum(w)
end
function step_new!(dest, src, Z, t, h, drift, carry, η, logw)
    @inbounds @simd ivdep for i in eachindex(dest, src, Z)
        σ2 = local_variance(src[i] - carry, t, η, logw)
        dest[i] = muladd(BranchFreeMath.sqrt(σ2 * h), Z[i], src[i] + drift - σ2 * (h / 2))
    end
end
let N = 10_000
    t(F, new) = (x = F.(0.05 .* randn(N)); y = similar(x); z = F.(randn(N)); η = F.((0.2, 0.3)); l = F.((log(0.4 / 0.2), log(0.6 / 0.3))); new ? best(() -> step_new!(y, x, z, F(0.5), F(0.02), F(1e-3), F(1e-3), η, l)) : best(() -> FMC.lnm_step!(y, x, z, Int8(1), F(0.5), F(0.02), F(1e-3), F(1e-3), F(0.05), η, l)))
    show_("lnm_step!, two components, now (per path)", t(Float64, false), t(Float32, false), N)
    show_("lnm_step!, two components, branch-free exp", t(Float64, true), t(Float32, true), N)
end
# the contraction of a Chebyshev tensor: one recurrence at a time, and L columns together
@inline function columns!(v, A, n, x, j, ::Val{L}) where {L}
    b1 = b2 = ntuple(_ -> zero(eltype(v)), Val(L))
    @inbounds for i = n:-1:2
        c = ntuple(l -> A[(j+l-2)*n+i], Val(L))
        b1, b2 = map((b1_, b2_, c_) -> muladd(2 * x, b1_, c_ - b2_), b1, b2, c), b1
    end
    @inbounds for l = 1:L; v[j+l-1] = muladd(x, b1[l], A[(j+l-2)*n+1] - b2[l]); end
end
function contract_lanes(A, n, x, lanes::Val{L}) where {L}
    v = Vector{eltype(A)}(undef, length(A) ÷ n); j = 1
    while j + L - 1 <= length(v); columns!(v, A, n, x, j, lanes); j += L; end
    while j <= length(v); columns!(v, A, n, x, j, Val(1)); j += 1; end
    v
end
# the parameter in the last dimension: one recurrence on whole columns, contiguous in memory
function contract_last(A::Matrix, x)
    m, n = size(A); b1 = zeros(eltype(A), m); b2 = zeros(eltype(A), m)
    for i = n:-1:2
        @inbounds @simd ivdep for k = 1:m; b2[k] = muladd(2 * x, b1[k], A[k, i] - b2[k]); end
        b1, b2 = b2, b1
    end
    @inbounds @simd ivdep for k = 1:m; b1[k] = muladd(x, b1[k], A[k, 1] - b2[k]); end
    b1
end
let n = 17
    A(F) = F.(reshape([cos(k) / (1 + k % 17)^2 for k = 1:n^3], n, n^2)); x = 0.3
    @assert CH.contract(A(Float64), (x,)) ≈ contract_lanes(A(Float64), n, x, Val(8)) ≈ contract_last(permutedims(A(Float64)), x)
    show_("contract 17 x 289, now", (a = A(Float64); best(() -> CH.contract(a, (0.3,)))), (a = A(Float32); best(() -> CH.contract(a, (0.3f0,)))))
    for L in (4, 8, 16)
        show_("contract 17 x 289, $L columns together", (a = A(Float64); best(() -> contract_lanes(a, n, 0.3, Val(L)))), (a = A(Float32); best(() -> contract_lanes(a, n, 0.3f0, Val(L)))))
    end
    show_("contract 289 x 17 along the last dimension", (a = permutedims(A(Float64)); best(() -> contract_last(a, 0.3))), (a = permutedims(A(Float32)); best(() -> contract_last(a, 0.3f0))))
end
