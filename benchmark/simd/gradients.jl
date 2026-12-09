# Gradients of the vectorized broadcasts (stage 06, D-012) with the backends that reach the branch-free functions,
# Enzyme and Mooncake: each gradient on the broadcast as it is and on the scalar broadcast (Broadcast.broadcasted with an
# explicit style, what master evaluates), alternated in one process (across processes timings drift by 10-20%, more
# than the differences). Per option, 1000 strikes: the gradient of the sum with respect to the volatilities or the
# prices (reverse), the derivative of the strip with respect to S0 (forward). Zygote, ForwardDiff and ReverseDiff never
# reach the branch-free functions. With the test environment, optionally the backends whose name contains a string:
#     julia --project=test benchmark/simd/gradients.jl ["Enzyme forward"]
using FinancialToolbox, Printf
import DifferentiationInterface as DI
using DifferentiationInterface: Constant
import Mooncake, Enzyme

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

scalar_broadcast(f, args...) = Broadcast.materialize(Broadcast.broadcasted(Broadcast.combine_styles(args...), f, args...))
price_new(σ, K, S0, r, T, d) = sum(blsprice.(S0, K, r, T, σ, d))
price_old(σ, K, S0, r, T, d) = sum(scalar_broadcast(blsprice, S0, K, r, T, σ, d))
impv_new(P, K, S0, r, T, d) = sum(blsimpv.(S0, K, r, T, P, d))
impv_old(P, K, S0, r, T, d) = sum(scalar_broadcast(blsimpv, S0, K, r, T, P, d))
strip_new(S0, K, σ, r, T, d) = blsprice.(S0, K, r, T, σ, d)
strip_old(S0, K, σ, r, T, d) = scalar_broadcast(blsprice, S0, K, r, T, σ, d)
istrip_new(S0, K, P, r, T, d) = blsimpv.(S0, K, r, T, P, d)
istrip_old(S0, K, P, r, T, d) = scalar_broadcast(blsimpv, S0, K, r, T, P, d)

const ONLY = isempty(ARGS) ? "" : ARGS[1]
backends = [("Enzyme reverse", :reverse, DI.AutoEnzyme(mode = Enzyme.Reverse, function_annotation = Enzyme.Const)), ("Mooncake reverse", :reverse, DI.AutoMooncake()), ("Enzyme forward", :forward, DI.AutoEnzyme(mode = Enzyme.Forward, function_annotation = Enzyme.Const)), ("Mooncake forward", :forward, DI.AutoMooncakeForward())]

println("| Backend | Type | Function | Scalar broadcast | Vectorized broadcast | Speedup | Largest relative difference |")
println("|:--|:--|:--|--:|--:|--:|--:|")
for Tp in (Float32, Float64)
    n = 1000
    K = Tp.(collect(range(70, 140, length = n)))
    σ = Tp.(collect(range(0.1, 0.5, length = n)))
    S0, r, T, d = Tp(100), Tp(0.02), Tp(1.2), Tp(0.01)
    P = blsprice.(S0, K, r, T, σ, d)
    for (bname, mode, backend) in backends
        occursin(ONLY, bname) || continue
        cases = mode === :reverse ? (("blsprice", price_new, price_old, σ, (K, S0, r, T, d)), ("blsimpv", impv_new, impv_old, P, (K, S0, r, T, d))) : (("blsprice", strip_new, strip_old, S0, (K, σ, r, T, d)), ("blsimpv", istrip_new, istrip_old, S0, (K, P, r, T, d)))
        for (fname, f_new, f_old, x, ctx) in cases
            c = map(Constant, ctx)
            if mode === :reverse
                p_new, p_old = DI.prepare_gradient(f_new, backend, x, c...), DI.prepare_gradient(f_old, backend, x, c...)
                run_new = () -> DI.gradient(f_new, p_new, backend, x, c...)
                run_old = () -> DI.gradient(f_old, p_old, backend, x, c...)
            else
                p_new, p_old = DI.prepare_derivative(f_new, backend, x, c...), DI.prepare_derivative(f_old, backend, x, c...)
                run_new = () -> DI.derivative(f_new, p_new, backend, x, c...)
                run_old = () -> DI.derivative(f_old, p_old, backend, x, c...)
            end
            g_new, g_old = run_new(), run_old()
            err = maximum(abs.(g_new .- g_old) ./ max.(abs.(g_old), eps(Tp)))
            t_new, t_old = Inf, Inf
            for _ = 1:6
                t_new = min(t_new, timeit(run_new))
                t_old = min(t_old, timeit(run_old))
            end
            @printf("| %s | %s | `%s` | %.1f ns | %.1f ns | %.2f× | %.1e |\n", bname, Tp, fname, 1e9t_old / n, 1e9t_new / n, t_old / t_new, err)
            flush(stdout)
        end
    end
end
