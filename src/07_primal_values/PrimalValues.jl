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
primal_value(x::Base.IEEEFloat) = differentiates_floats(primal_value) ? detached_value(x) : x
primal_value(x::Complex) = complex(primal_value(real(x)), primal_value(imag(x)))

# The number below the outermost level of derivatives of x, as primal_value, but not a constant: another back-end that
# differentiates the code (Enzyme or Mooncake, around or inside the dual numbers) goes through it. For a formula that is
# solved on the values and needs all their derivatives, as the implied volatility (D-021); primal_value is for a number that
# must not have a derivative.
function lower_level end
lower_level(x::Union{AbstractFloat, Integer, Rational, AbstractIrrational}) = x

"""
    innermost_value(x)

The plain number under any nesting of derivative types: `primal_value` applied until it returns its argument's type.
"""
innermost_value(x) = innermost_value(x, primal_value(x))
innermost_value(x::Base.IEEEFloat) = differentiates_floats(innermost_value) ? detached_value(x) : x
innermost_value(x::Complex) = complex(innermost_value(real(x)), innermost_value(imag(x)))
innermost_value(x::T, ::T) where {T} = x
innermost_value(_, v) = innermost_value(v)

# Whether plain floats are being differentiated by a back-end for which the identity above does not stop the derivative: a
# constant for the compiler, false here, true only in the code that Enzyme (both functions) and Mooncake (innermost_value,
# for when its gradient is differentiated) compile, through their extensions. The identity of a float is optimized away before their rule is looked
# for, and the derivative goes through, without an error.
differentiates_floats(::Any) = false
# x itself, through an xor with a zero that the compiler cannot know: the call stays, with its rule in the extensions. A
# plain @noinline identity is not enough: Enzyme on Julia 1.10 and 1.11 still sees through it.
const ZERO_BITS = Ref(0x0000000000000000)
@noinline detached_value(x::T) where {T <: Base.IEEEFloat} = reinterpret(T, reinterpret(Unsigned, x) ⊻ (ZERO_BITS[] % Base.uinttype(T)))

# A value without its derivatives has no derivative: reverse mode stops here (Zygote through these rules, Mooncake and
# Enzyme through the extensions), so code that branches or sizes grids on a value never differentiates through it.
ChainRulesCore.@non_differentiable primal_value(::Any)
ChainRulesCore.@non_differentiable innermost_value(::Any)

end
