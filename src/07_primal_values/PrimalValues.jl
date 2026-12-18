"""
    FinancialToolbox.PrimalValues

The value of a number without its derivatives, for every number type of the automatic differentiation back-ends that
the packages built on FinancialToolbox support (#81):

- [`primal_value`](@ref FinancialToolbox.PrimalValues.primal_value): one level, the value of a dual number or the
  constant term of a Taylor series;
- [`innermost_value`](@ref FinancialToolbox.PrimalValues.innermost_value): the plain number under any nesting (a
  Hessian's duals of duals).

The methods for ForwardDiff, DualNumbers, HyperDualNumbers, ReverseDiff, TaylorSeries and Mooncake's forward-mode dual
numbers are in the extensions of FinancialToolbox. Plain numbers are their own value. Any other `Real` has no method, so
a derivative type without one fails with a `MethodError` instead of silently losing its derivatives.

    using FinancialToolbox.PrimalValues: primal_value, innermost_value
"""
module PrimalValues

import ChainRulesCore

export primal_value, innermost_value

"""
    primal_value(x)

The value of `x` without its derivatives, one level: `ForwardDiff.value` of a dual number, the constant term of a
Taylor series, `x` itself for a plain number. Nested derivative types keep their inner level: see
[`innermost_value`](@ref FinancialToolbox.PrimalValues.innermost_value).
"""
function primal_value end
primal_value(x::Union{AbstractFloat, Integer, Rational, AbstractIrrational}) = x
primal_value(x::Complex) = complex(primal_value(real(x)), primal_value(imag(x)))

"""
    innermost_value(x)

The plain number under any nesting of derivative types: `primal_value` applied until it returns its argument's type.
"""
innermost_value(x) = innermost_value(x, primal_value(x))
innermost_value(x::T, ::T) where {T} = x
innermost_value(_, v) = innermost_value(v)

# A value without its derivatives has no derivative: reverse mode stops here (Zygote through these rules, Mooncake and
# Enzyme through the extensions), so code that branches or sizes grids on a value never differentiates through it.
ChainRulesCore.@non_differentiable primal_value(::Any)
ChainRulesCore.@non_differentiable innermost_value(::Any)

end
