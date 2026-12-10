# The branch-free element functions of the vectorized broadcasts (stage 06, D-012) on a GPU: broadcasts of blsprice and
# blsimpv over n options on GPU arrays, with the scalar functions (what a GPU broadcast evaluates today) and with the
# branch-free ones (what it would evaluate if use_branch_free accepted GPU arrays), their times and their largest
# relative difference. Not run on CI. With CUDA (NVIDIA):
#     julia --project=benchmark/gpu -e 'import Pkg; Pkg.instantiate(); include("benchmark/gpu/branch_free.jl")'
# with oneAPI (Intel GPUs):
#     julia --project=benchmark/gpu/oneapi -e 'import Pkg; Pkg.instantiate(); include("benchmark/gpu/branch_free.jl")'
# The backend is the one the environment has: CUDA, oneAPI, or JLArrays (a check of the script on the CPU).
using FinancialToolbox, BenchmarkTools, Printf
const FT = FinancialToolbox

const BACKEND = Base.find_package("CUDA") !== nothing ? :CUDA : Base.find_package("oneAPI") !== nothing ? :oneAPI : :JLArrays
@eval using $BACKEND
if BACKEND === :CUDA
    CUDA.functional() || error("CUDA is not functional on this machine")
    CUDA.allowscalar(false)
    const gpu_array, synchronize, device_name = CuArray, CUDA.synchronize, CUDA.name(CUDA.device())
elseif BACKEND === :oneAPI
    oneAPI.functional() || error("oneAPI is not functional on this machine")
    oneAPI.allowscalar(false)
    const gpu_array, synchronize, device_name = oneArray, oneAPI.synchronize, string(oneAPI.properties(oneAPI.device()).name)
else
    JLArrays.allowscalar(false)
    const gpu_array, synchronize, device_name = JLArray, () -> nothing, "JLArrays (CPU)"
end

format_time(t) = t < 1e-3 ? @sprintf("%.1f μs", 1e6t) : @sprintf("%.2f ms", 1e3t)
max_relative_difference(a, b) = maximum(abs.(Array(a) .- Array(b)) ./ abs.(Array(b)))

function operations(Tp, n)
    S0, r, T, d = Tp(100), Tp(0.02), Tp(1.2), Tp(0.01)
    strikes = Tp.(collect(range(70, 140, length = n)))
    vols = Tp.(collect(range(0.1, 0.6, length = n)))
    flags = isodd.(1:n)
    prices = blsprice.(S0, strikes, r, T, vols, d, flags)
    K, σ, P, F = gpu_array(strikes), gpu_array(vols), gpu_array(prices), gpu_array(flags)
    return (("`blsprice`", () -> blsprice.(S0, K, r, T, σ, d, F), () -> FT.blsprice_branch_free.(S0, K, r, T, σ, d, F)), ("`blsimpv`", () -> blsimpv.(S0, K, r, T, P, d, F), () -> FT.blsimpv_branch_free.(S0, K, r, T, P, d, F)))
end

println("GPU: ", device_name, "; Julia ", VERSION, ", FinancialToolbox ", pkgversion(FinancialToolbox))
println()
println("| Function | Type | n | scalar functions | branch-free | speedup | largest relative difference |")
println("|:--|:--|--:|--:|--:|--:|--:|")
const SIZES = BACKEND === :JLArrays ? (10^3,) : (10^3, 10^5, 10^6)
for Tp in (Float32, Float64), n in SIZES
    ops = try
        operations(Tp, n)
    catch e # e.g. no Float64 on the GPU
        println("| | ", Tp, " | ", n, " | ", sprint(showerror, e)[1:min(end, 80)], " | | | |")
        continue
    end
    for (name, scalar, branch_free) in ops
        # a path may not compile on a backend: the scalar blsimpv calls SpecialFunctions' erfcx, a ccall without device
        # override on JLArrays (pocl)
        times = map((scalar, branch_free)) do f
            try
                f()
                synchronize()
                return @belapsed ($f(); $synchronize()) seconds = 2 samples = 100
            catch e
                return sprint(showerror, e)[1:min(end, 40)]
            end
        end
        if all(t -> t isa Float64, times)
            @printf("| %s | %s | %d | %s | %s | %.2f× | %.1e |\n", name, Tp, n, format_time(times[1]), format_time(times[2]), times[1] / times[2], max_relative_difference(branch_free(), scalar()))
        else
            @printf("| %s | %s | %d | %s | %s | | |\n", name, Tp, n, (t isa Float64 ? format_time(t) : "fails: " * t for t in times)...)
        end
        flush(stdout)
    end
end
