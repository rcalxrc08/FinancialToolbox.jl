# Stage 07: primal values

The value of a number without its derivatives, shared with the packages built on FinancialToolbox (#81): FinancialFFT,
VibratoMonteCarlo and FinancialCalibrator import it instead of keeping their own (`v_value_mod`, `v_value`,
`primal_value`). A submodule for now; it may become a package of its own, re-exported here.

## Inputs

| Load | Why |
|:--|:--|
| `PrimalValues.jl` | the module `FinancialToolbox.PrimalValues`: `primal_value` (one level), `innermost_value` (any nesting), the methods of the plain number types |
| `ext/CONTEXT.md` | the methods of each number type, one line per extension |
| `src/04_implied_volatility/CONTEXT.md` | `blimpv_first_order`, the first user |

## Process

- No `Real` fallback: plain numbers (`AbstractFloat`, `Integer`, `Rational`, `AbstractIrrational`) and `Complex` have
  methods, every derivative type gets one in its extension, and any other `Real` fails with a `MethodError` rather than
  lose its derivatives silently.
- `innermost_value` applies `primal_value` until the type stops changing: it compiles to nothing on a plain float.
- Enzyme and Mooncake differentiate plain floats: in the code that they compile, `differentiates_floats` is true and a float
  goes through `detached_value`, a call that is never inlined, with the zero-derivative rule (D-016). `primal_value` does so
  under Enzyme only: under Mooncake it removes one level, as with nested dual numbers.
- The three functions are in the list `CONSTANTS` (`src/08_constants/`, D-020), from which the extensions define those rules;
  `innermost_value` is an exception for Mooncake, whose rule is on `detached_value`.
- `lower_level` is `primal_value` without a rule: for a formula solved on the values that needs all their derivatives (D-021).
- A new number type of an extension adds its `primal_value` method there, and `lower_level` if its implied volatility is solved on
  the values, in the same commit as its other methods.

## Outputs

`FinancialToolbox.PrimalValues.primal_value`, `FinancialToolbox.PrimalValues.innermost_value`. Checked by
`test/numbers/primal_values.jl` (plain numbers, ForwardDiff nested and complex, DualNumbers, HyperDualNumbers,
TaylorSeries, ReverseDiff, the `MethodError`, first derivatives with Zygote, Mooncake and Enzyme, Hessians with Mooncake
through DifferentiationInterface and with Enzyme).

## Verify (Kaimon)

Setup: `using FinancialToolbox, ForwardDiff; using FinancialToolbox.PrimalValues`.

| Check | Expect |
|:--|:--|
| `primal_value(1.5)` | `1.5` |
| `innermost_value(ForwardDiff.Dual{Val{:a}}(ForwardDiff.Dual{Nothing}(1.5, 1.0), 1.0))` | `1.5` |
