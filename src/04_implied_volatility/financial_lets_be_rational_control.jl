# Branches and iterations of the scalar Let's Be Rational (financial_lets_be_rational.jl, included after this file),
# with the elementary functions it uses. The branch-free solver of financial_lets_be_rational_branch_free.jl compiles
# the same source with its own: selects, unrolled steps and the functions of BranchFreeMath.

using SpecialFunctions: SpecialFunctions, erf, erfc, erfinv
# erfcx in pure Julia for Float32 and Float64 (BranchFreeMath's polynomial, within 2.3 ulp), SpecialFunctions' for the
# other types: SpecialFunctions' is a ccall into openspecfun for Float32 and Float64, which no generic GPU kernel
# compiles (JLArrays 0.5 through POCL, #94; CUDA.jl overrides it with its device library). A branch on the sign: the
# solver's arguments are mostly nonnegative, where no exp is needed (BranchFreeMath.erfcx computes it for both signs).
@inline erfcx(x::Union{Float32, Float64}) = x >= 0 ? BranchFreeMath.erfcx_nonnegative(x) : BranchFreeMath.erfcx(x)
@inline erfcx(x) = SpecialFunctions.erfcx(x)

# Every branch on a value goes through lbr_if and every iteration through householder_iterations: a plain `if` and
# `while` here, for every number type with values, selects and unrolled steps in the branch-free solver, which the
# numbers traced by Reactant take (they have no value while Reactant traces the program). @lbr_branch(cond, a, b) is
# `cond ? a : b`: a and b become closures, inlined (a call per branch costs 20% in Float32 kernels on CUDA). A name
# assigned inside a branch must not exist outside it (the closure would box it).
@inline lbr_if(cond::Bool, a, b) = cond ? a() : b()
macro lbr_branch(cond, a, b)
    return esc(:($lbr_if($cond, @inline(() -> $a), @inline(() -> $b))))
end
# s += step(s), at most N times, until the step is below tol·s (the first step is always taken)
@inline function householder_iterations(step, s, N, tol)
    iterations = 0
    ds = -dbl_max(s)
    while iterations < N && abs(ds) > tol * s
        iterations += 1
        ds = step(s)
        s += ds
    end
    return s
end
