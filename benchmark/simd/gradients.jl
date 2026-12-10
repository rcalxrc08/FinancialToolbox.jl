# Gradients of the vectorized broadcasts (stage 06, D-012), per option, 1000 strikes, alternated in one process (across
# processes timings drift by 10-20%, more than the differences): the gradient of the sum with respect to the volatilities
# or the prices (reverse), the derivative of the strip with respect to S0 (forward).
# - Enzyme and Mooncake: the broadcast as it is (branch_free_broadcast, whose rules compute the values and the partials in
#   one vectorized pass; also what a broadcast fused into another one gets, evaluated first), the vectorized broadcast
#   differentiated element by element (what a broadcast with a nested broadcast as an argument, or written in place,
#   gets: the rules of the element functions) and the scalar broadcast (Broadcast.broadcasted with an explicit style,
#   what master evaluates).
# - Zygote: the broadcast rule of stage 05 with the vectorized values and partials, and with the scalar ones (master),
#   switched by redefining the method of broadcast_value_and_partials below.
# ForwardDiff and ReverseDiff never reach the branch-free functions. With the test environment, optionally the backends
# whose name contains a string:
#     julia --project=test benchmark/simd/gradients.jl ["Enzyme forward"]
using FinancialToolbox, Printf
const FT = FinancialToolbox
import DifferentiationInterface as DI
using DifferentiationInterface: Constant
import Mooncake, Enzyme, Zygote

# the method of stage 06, with a switch to the scalar values and partials
const VECTORIZED = Ref(true)
for (f, f_vp, f_valid) in ((:blsprice, :blsprice_value_and_partials_branch_free, :blsprice_valid), (:blsimpv, :blsimpv_value_and_partials_branch_free, :blsimpv_valid))
    @eval FT function Broadcast.broadcasted(::typeof(broadcast_value_and_partials), ::typeof($f), arg1, args::Vararg{Any, N}) where {N}
        args′ = map(plain_argument, (arg1, args...))
        style = Broadcast.combine_styles(args′...)
        $VECTORIZED[] && use_branch_free(style, $f_valid, args′) && return Broadcast.broadcasted(style, $f_vp, args′...)
        return Broadcast.broadcasted(style, broadcast_value_and_partials, Ref($f), args′...)
    end
end

function timeit(f; budget = 0.3)
    t1 = @elapsed f()
    reps = max(1, round(Int, 0.02 / max(t1, 1e-9)))
    best = Inf
    t_end = time() + budget
    while time() < t_end
        t = @elapsed for _ = 1:reps
            f()
        end
        best = min(best, t / reps)
    end
    return best
end

# Vararg{Any, N} and F: Julia does not specialize on a function argument or on varargs that are only passed along
scalar_broadcast(f::F, args::Vararg{Any, N}) where {F, N} = Broadcast.materialize(Broadcast.broadcasted(Broadcast.combine_styles(args...), f, args...))
per_element(f::F, args::Vararg{Any, N}) where {F, N} = copy(Broadcast.instantiate(Broadcast.broadcasted(f, args...)))
price_new(σ, K, S0, r, T, d) = sum(blsprice.(S0, K, r, T, σ, d))
price_pe(σ, K, S0, r, T, d) = sum(per_element(blsprice, S0, K, r, T, σ, d))
price_old(σ, K, S0, r, T, d) = sum(scalar_broadcast(blsprice, S0, K, r, T, σ, d))
impv_new(P, K, S0, r, T, d) = sum(blsimpv.(S0, K, r, T, P, d))
impv_pe(P, K, S0, r, T, d) = sum(per_element(blsimpv, S0, K, r, T, P, d))
impv_old(P, K, S0, r, T, d) = sum(scalar_broadcast(blsimpv, S0, K, r, T, P, d))
strip_new(S0, K, σ, r, T, d) = blsprice.(S0, K, r, T, σ, d)
strip_pe(S0, K, σ, r, T, d) = per_element(blsprice, S0, K, r, T, σ, d)
strip_old(S0, K, σ, r, T, d) = scalar_broadcast(blsprice, S0, K, r, T, σ, d)
istrip_new(S0, K, P, r, T, d) = blsimpv.(S0, K, r, T, P, d)
istrip_pe(S0, K, P, r, T, d) = per_element(blsimpv, S0, K, r, T, P, d)
istrip_old(S0, K, P, r, T, d) = scalar_broadcast(blsimpv, S0, K, r, T, P, d)

const ONLY = isempty(ARGS) ? "" : ARGS[1]
backends = [("Zygote reverse", :reverse, DI.AutoZygote()), ("Enzyme reverse", :reverse, DI.AutoEnzyme(mode = Enzyme.Reverse, function_annotation = Enzyme.Const)), ("Mooncake reverse", :reverse, DI.AutoMooncake()), ("Enzyme forward", :forward, DI.AutoEnzyme(mode = Enzyme.Forward, function_annotation = Enzyme.Const)), ("Mooncake forward", :forward, DI.AutoMooncakeForward())]

println("| Backend | Type | Function | Scalar broadcast (master) | Element by element | As it is | Speedup over element by element | Speedup over master | Largest relative difference from master |")
println("|:--|:--|:--|--:|--:|--:|--:|--:|--:|")
for Tp in (Float32, Float64)
    n = 1000
    K = Tp.(collect(range(70, 140, length = n)))
    σ = Tp.(collect(range(0.1, 0.5, length = n)))
    S0, r, T, d = Tp(100), Tp(0.02), Tp(1.2), Tp(0.01)
    P = blsprice.(S0, K, r, T, σ, d)
    for (bname, mode, backend) in backends
        occursin(ONLY, bname) || continue
        cases = mode === :reverse ? (("blsprice", price_new, price_pe, price_old, σ, (K, S0, r, T, d)), ("blsimpv", impv_new, impv_pe, impv_old, P, (K, S0, r, T, d))) : (("blsprice", strip_new, strip_pe, strip_old, S0, (K, σ, r, T, d)), ("blsimpv", istrip_new, istrip_pe, istrip_old, S0, (K, P, r, T, d)))
        for (fname, f_new, f_pe, f_old, x, ctx) in cases
            c = map(Constant, ctx)
            zyg = bname == "Zygote reverse"
            runs = map(zyg ? (f_new, f_new) : (f_new, f_pe, f_old)) do f
                if mode === :reverse
                    p = DI.prepare_gradient(f, backend, x, c...)
                    () -> DI.gradient(f, p, backend, x, c...)
                else
                    p = DI.prepare_derivative(f, backend, x, c...)
                    () -> DI.derivative(f, p, backend, x, c...)
                end
            end
            # Zygote: the first run with the vectorized values and partials, the second with the scalar ones
            run_with(i) = zyg ? (VECTORIZED[] = (i == 1);
            try
                runs[i]()
            finally
                VECTORIZED[] = true
            end) : runs[i]()
            gs = map(run_with, eachindex(runs))
            err = maximum(abs.(gs[1] .- gs[end]) ./ max.(abs.(gs[end]), eps(Tp)))
            ts = fill(Inf, length(runs))
            for _ = 1:6, i in eachindex(runs)
                if zyg
                    VECTORIZED[] = (i == 1)
                end
                ts[i] = min(ts[i], timeit(runs[i]))
                VECTORIZED[] = true
            end
            t_new, t_old = ts[1], ts[end]
            t_pe = zyg ? NaN : ts[2]
            pe = zyg ? ("", "") : (@sprintf("%.1f ns", 1e9t_pe / n), @sprintf("%.2f×", t_pe / t_new))
            @printf("| %s | %s | `%s` | %.1f ns | %s | %.1f ns | %s | %.2f× | %.1e |\n", bname, Tp, fname, 1e9t_old / n, pe[1], 1e9t_new / n, pe[2], t_old / t_new, err)
            flush(stdout)
        end
    end
end
