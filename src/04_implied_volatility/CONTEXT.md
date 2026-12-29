# Stage 04: implied volatility

`blsimpv`/`blkimpv`: Let's Be Rational for real floats, Newton for complex numbers and series, the derivatives by the
implicit function theorem.

## Inputs

| Load | Why |
|:--|:--|
| `financial_implied_volatility.jl` | `blsimpv`, `blkimpv` → `blimpv` → `blimpv_impl` (dispatch on the promoted type), `blimpv_sensitivities` (and `blimpv_sensitivities_branch_free`, for the rules of whole broadcasts of stage 06), the `frule`/`rrule` (of `blimpv` and `blimpv_branch_free`), `blimpv_series_newton` |
| `financial_lets_be_rational_control.jl` | the branches (`lbr_if`, `@lbr_branch`) and iterations (`householder_iterations`) of the scalar solver, the SpecialFunctions it uses |
| `financial_lets_be_rational.jl` | the solver (Jäckel 2024): `blimpv_lets_be_rational` (promotion, Float16 in Float32), `@irrational` constants, the named coefficients of its rational functions |
| `financial_lets_be_rational_coefficients.jl` | the coefficients of the asymptotic expansion |
| `financial_lets_be_rational_branch_free.jl` | `LetsBeRationalBranchFree`: the same source compiled again with selects, `BranchFreeMath` and every function `@inline`, plus the solver with one Householder step shared by every branch (`lets_be_rational_shared_step`) for the vectorized broadcasts (D-012) and for the numbers traced by Reactant (D-019) |
| `references/implied_volatility.md` | dispatch, the promotion rules, the derivatives, Float16 |
| `references/autodiff.md` | the rules of every backend reuse `blimpv_sensitivities` |
| `references/conventions.md` | `@irrational` constants, no Float64 |

## Process

- The derivatives never go through the solver: implicit function theorem (`blimpv_sensitivities`), here and in every
  extension.
- `blimpv_impl` dispatches on `promote_type` of the inputs (a type, not a value): real floats run the domain checks and
  the solver, `Complex` runs Newton from the real solution (analytic continuation), extensions add their number types.
- `blimpv_first_order` takes the outermost level of derivatives of the four arguments together off each of them, not one
  level off each (`value_in`, D-017): nested dual numbers have arguments of different depths. With `lower_level`, never
  `primal_value`: σ and vega keep the derivatives that Enzyme or Mooncake take of them (D-021).
- The dual numbers of an extension call it from `blimpv_impl`, and those of ForwardDiff, which can be nested, from `blimpv_of_values` too, with named
  arguments: with a splat, or through `blimpv`, Julia 1.10 does not resolve nested dual numbers at compile time, and a GPU broadcast stops
  (rcalxrc08/FinancialCalibrator.jl#100). Any other type of the values goes through `blimpv`, which has the rules of the AD backends.
- Solver constants stay `@irrational` (exact for `BigFloat`, no promotion for `Float32`).
- Every branch on a value in Let's Be Rational is `@lbr_branch(cond, a, b)` and every iteration `householder_iterations`
  (plain `if`/`while` here, selects and unrolled steps in the branch-free solver, D-010, D-012): no `if`, `&&`, `||` or `while` on a value in the
  solver. Names assigned inside a branch must not exist outside it (closures box them); helpers called in branches stay
  `@inline` (a non-inlined closure costs 20% on CUDA in Float32). Check with the timing script of D-010 against `master`.
- The source of `financial_lets_be_rational.jl` is compiled twice: here, and in `LetsBeRationalBranchFree`
  (`include(inline_definitions, …)`), where `@lbr_branch` is a select, the elementary functions are those of
  `BranchFreeMath` and the Householder steps are unrolled (`householder_steps`: one in Float32, two in Float64). So it
  defines no `lbr_if`, `householder_iterations` nor elementary function of its own (they are in the control file:
  SpecialFunctions' `erf`, `erfc` and `erfinv`, and `erfcx` from `BranchFreeMath` for `Float32`/`Float64`, which compiles
  in any GPU kernel, D-015, #94), and
  its helpers must stay correct when both sides of every branch are evaluated (no throw, NaN is fine). A change to the
  solver changes both: run `test/core/broadcasts.jl` too, and `test/reactant/runtests.jl` (local only), whose traced numbers
  take the branch-free one (D-019).
- `lets_be_rational_shared_step` mirrors the branches of `lets_be_rational`: a change to an initial guess or an
  objective goes into both. It evaluates each piece once with selected inputs (one map, one interpolation, one inverse
  normal cdf, two erfcx and one log per step) and multiplies by reciprocals instead of dividing by constants.

## Outputs

`blsimpv`, `blkimpv`, and `blimpv_branch_free` for stage 06. Checked by `test/core/implied_volatility.jl` (round
trips, accuracy grids in Float64 and Float32 against BigFloat), `test/core/implied_volatility_dataset.jl` (reference
dataset), `test/core/broadcasts.jl` (the branch-free solver on a wide grid), and the number-type and AD tests.

## Verify (Kaimon)

Setup: `using FinancialToolbox, Test`; `p = blsprice(100.0, 95.0, 0.01, 1.0, 0.25, 0.0)`.

| Check | Expect |
|:--|:--|
| `blsimpv(100.0, 95.0, 0.01, 1.0, p, 0.0)` | `0.25` to ~1e-15 |
| `@inferred blsimpv(100f0, 95f0, 0.01f0, 1f0, Float32(p), 0f0)` | `Float32` |
| `@allocated blsimpv(100.0, 95.0, 0.01, 1.0, p, 0.0)` after warm-up, inside a function | `0` |
