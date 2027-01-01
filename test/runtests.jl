# Every file runs in a module of its own (no names shared between files), from its own directory
# (core/implied_volatility_dataset.jl reads its JSON by a relative path), inside a testset. A file also runs alone:
#     julia --project=test -e 'include("test/core/pricing.jl")'
# The core tests come first, then the number types and the AD backends (slow to load), then the GPU and Aqua.
# With arguments, only the files whose path starts with one of them: Pkg.test("FinancialToolbox"; test_args = ["core", "ad/zygote"]).
using Test

const TEST_FILES = [
    # prices, Greeks, barrier options, implied volatility, dates
    "core/pricing.jl",
    "core/barrier.jl",
    "core/implied_volatility.jl",
    "core/implied_volatility_dataset.jl",
    "core/dates.jl",
    "core/element_types.jl",
    # the branch-free functions and the vectorized broadcasts
    "core/branch_free_math.jl",
    "core/broadcasts.jl",
    "core/vectorization.jl",
    # number types of the extensions
    "numbers/complex.jl",
    "numbers/dual_numbers.jl",
    "numbers/taylor_series.jl",
    "numbers/taylor_diff.jl",
    "numbers/symbolics.jl",
    "numbers/primal_values.jl",
    # AD backends
    "ad/zygote.jl",
    "ad/broadcast_rules.jl",
    "ad/reversediff.jl",
    "ad/mooncake.jl",
    "ad/enzyme.jl",
    "ad/constants.jl",
    # GPU code path on JLArrays, package quality
    "gpu/jlarrays.jl",
    "aqua.jl",
    # the context layers follow the code
    "context.jl"
]

function run_test_file(file)
    path = joinpath(@__DIR__, file)
    name = Symbol("Test_", replace(file, r"[^A-Za-z0-9]" => "_"))
    elapsed = @elapsed @testset "$file" begin
        cd(dirname(path)) do
            Core.eval(Main, Expr(:module, true, name, Expr(:block, :(include($path)))))
        end
    end
    println(rpad(file, 40), round(elapsed, digits = 1), " s")
    return
end

const SELECTED_FILES = isempty(ARGS) ? TEST_FILES : filter(file -> any(prefix -> startswith(file, prefix), ARGS), TEST_FILES)
isempty(SELECTED_FILES) && error("no test file starts with one of $(ARGS)")
@testset "FinancialToolbox" begin
    foreach(run_test_file, SELECTED_FILES)
end
