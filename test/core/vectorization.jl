# Vectorization (D-012), as users compile the code: the loops of the branch-free functions (stage 00) and of the
# branch-free element functions (stage 06) hold vectors of Float32 or Float64 in their LLVM code (any SIMD width), and a
# reduction over a branch-free function does not allocate. Pkg.test (CI) runs the tests with --check-bounds=yes, which
# keeps a bounds check (a throw) in the loops of erfc, erfcx and cbrt, and CI adds --code-coverage, whose counters (an
# atomic add per line) keep loops scalar: under either, this file runs again in a process of its own without them.
include(joinpath(@__DIR__, "..", "setup.jl"))
using InteractiveUtils
const FT = FinancialToolbox
const B = FT.BranchFreeMath

if Base.JLOptions().code_coverage != 0 || Base.JLOptions().check_bounds == 1
    @testset "Vectorization, in a process without coverage or forced bounds checks" begin
        cmd = `$(Base.julia_cmd()) --code-coverage=none --check-bounds=auto --project=$(Base.active_project()) $(@__FILE__)`
        @test success(pipeline(cmd; stdout = stdout, stderr = stderr))
    end
else
    # F: Julia does not specialize on a function argument that a method only passes along (an untyped loop)
    llvm_code(f::F, types) where {F} = sprint(io -> code_llvm(io, f, types; debuginfo = :none))
    vector_type(T) = T == Float32 ? r"<\d+ x float>" : r"<\d+ x double>"
    @testset "Branch-free functions" begin
        bc!(f::F, ys, xs) where {F} = (ys .= f.(xs))
        for T in (Float32, Float64), f in (B.exp, B.log, B.cbrt, B.erfc, B.erfcx)
            @test occursin(vector_type(T), llvm_code(bc!, (typeof(f), Vector{T}, Vector{T})))
        end
        # measured inside a function, after a first call: at top level Julia 1.10 boxes the result (16 B)
        sum_of(f::F, xs) where {F} = sum(f, xs)
        function allocations_of_sum(f::F, xs) where {F}
            sum_of(f, xs)
            return @allocated sum_of(f, xs)
        end
        @test allocations_of_sum(B.erfc, rand(Float32, 100)) == 0
    end
    @testset "Branch-free element functions" begin
        kernel_price!(out, S0, K, r, M, σ, d) = (out .= FT.blsprice_branch_free.(S0, K, r, M, σ, d))
        kernel_impv!(out, S0, K, r, M, P, d) = (out .= FT.blsimpv_branch_free.(S0, K, r, M, P, d))
        for T in (Float32, Float64), f! in (kernel_price!, kernel_impv!)
            @test occursin(vector_type(T), llvm_code(f!, (Vector{T}, T, Vector{T}, T, T, Vector{T}, T)))
        end
    end
end
