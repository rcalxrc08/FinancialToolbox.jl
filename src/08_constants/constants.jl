# The constants for differentiation (#130, D-020): one list for the three rule systems, which do not read each other's
# marks. Included last, since it names functions of every stage. ChainRules (Zygote) reads the @non_differentiable next to
# each function; the extensions of Enzyme and Mooncake define their rules in a loop over this list. What a back-end leaves
# out is below, with the reason. test/ad/constants.jl compares the list with the marks and with the rules: a function
# missing here fails there, where it would be differentiated, or give a wrong derivative, without a message.
# A function is here only if it has no derivative with respect to any argument, for any number type.

# The day counts: functions of dates and conventions.
const DAY_COUNTS = (fromExcelNumberToDate, daysact, yearfrac)
# The sign of the payoff and the domain checks.
const CHECKS = (call_put_sign, check_positive, blcheck, check_implied_volatility)
const CONSTANTS = (
    # the value of a number, whose derivatives are dropped on purpose (#81), and the call that keeps its rule (D-016)
    PrimalValues.primal_value,
    PrimalValues.innermost_value,
    PrimalValues.detached_value,
    DAY_COUNTS...,
    CHECKS...,
    # the default tolerance of the complex implied volatility, from the function and the types of the inputs
    default_xtol,
    # the choice of the vectorized broadcast, a Bool of the values
    use_branch_free
)

# Not marked @non_differentiable: called only in the code that Enzyme and Mooncake compile (D-016).
const NOT_CHAINRULES = (PrimalValues.detached_value,)
# Not inactive for Enzyme, which finds them constant by itself, inlined: a rule keeps a call of each. With rules for the
# checks the gradient of blsdownout takes 823 ns instead of 556 in reverse mode and 533 instead of 434 in forward mode
# (Julia 1.13.4); for a day count there is nothing to gain.
const NOT_ENZYME = (DAY_COUNTS..., CHECKS...)
# Not a primitive of Mooncake: its rule is one level below, on detached_value. With a rule here, second derivatives went
# through the identity of a float, inlined, without an error (D-016).
const NOT_MOONCAKE = (PrimalValues.innermost_value,)
