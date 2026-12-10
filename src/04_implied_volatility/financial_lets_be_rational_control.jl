# Branches and iterations of the scalar Let's Be Rational (financial_lets_be_rational.jl, included after this file),
# with the elementary functions it uses. The branch-free solver of financial_lets_be_rational_branch_free.jl compiles
# the same source with its own: selects, unrolled steps and the functions of BranchFreeMath.

using SpecialFunctions: erf, erfc, erfcx, erfinv

# Every branch on a value goes through lbr_if and every iteration through householder_iterations: a plain `if` and
# `while` here, for every number type with values; the Reactant extension traces them (its numbers have no value while
# Reactant traces the program). @lbr_branch(cond, a, b) is `cond ? a : b`: a and b become closures, inlined (a call per
# branch costs 20% in Float32 kernels on CUDA). A name assigned inside a branch must not exist outside it (the closure
# would box it).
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
