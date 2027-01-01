# Extensions

One extension per AD backend or number type; the package loads and works without any of them.

## Inputs

| Load | Why |
|:--|:--|
| `FinancialToolboxForwardDiffExt.jl` | `primal_value` of a `Dual`; implied volatility on `Dual`s through `blimpv_first_order` (solve on the values, add `(price - blprice(σ)) / vega`); vectorized broadcasts of `Dual`s (#100): `other_broadcast` for `Float32`/`Float64` duals of one tag and chunk, numbers and `Array`s (nested broadcasts of duals or plain numbers evaluated first, `materialized`; `dual_signature` from the types), the values checked as for plain numbers (`use_branch_free`), then values and partials in one vectorized pass (`value_and_partials_branch_free`) and the duals in a second (`dual_partials`, unrolled over the dual inputs); otherwise the scalar broadcast (materialized when only the values rule it out); `exp`, `log`, `sqrt`, `divide` and `sincos` of `BranchFreeMath` on real and complex duals of `Float32`/`Float64`: the value and the derivative once, then the partials (D-022) |
| `FinancialToolboxDualNumbersExt.jl` | the same, plus `normcdf` and `internal_sqrt` of a `Dual` (its `erfc` and `sqrt` promote to Float64) |
| `FinancialToolboxHyperDualNumbersExt.jl` | the same, plus `normcdf` and `internal_sqrt` |
| `FinancialToolboxMooncakeExt.jl` | `@from_chainrules` for the closed-form rules (also of `blprice_impl_branch_free`, `blimpv_branch_free`, the `BranchFreeMath` functions), native `rrule!!`/`frule!!` for `branch_free_broadcast` (one `Vararg` signature; the pullback writes the cotangents of the `Array` arguments into Mooncake's fdata, `accumulate_cotangents!` with `Val(true)`, so the gradient allocates as master's; an argument of another array type, a view, takes the ChainRules rules through `rrule_wrapper`/`frule_wrapper`), `@zero_derivative` in a loop over `CONSTANTS` (stage 08, D-020); `Nfwd.NDual` (Mooncake inside GPU broadcasts) implied volatility |
| `FinancialToolboxEnzymeCoreExt.jl` | `forward`/`augmented_primal`/`reverse` rules for `blimpv` and `blimpv_branch_free`, for `blprice_impl_branch_free` (closed form, vega only when T or σ is differentiated), for the `BranchFreeMath` functions (their exact derivatives) and for `branch_free_broadcast` (a whole vectorized broadcast, batched forward mode included; its tape holds the values and the arguments, copied when returned or `overwritten(config)`, never the partials, which the reverse pass computes again, #99; the single passes called through a dynamic dispatch, `natively`, compiled by Julia: in Enzyme's own pipeline they did not vectorize; the reverse pass of a batch is one call of `accumulate_lane_cotangents!` for all the lanes, #101; an array whose shadow is itself, with runtime activity, is a constant, #133); `inactive` in a loop over `CONSTANTS` (stage 08, D-020); reverse rules for a constant result too (constant arguments, such as `exp(r * T)` in a broadcast over strikes) |
| `FinancialToolboxReverseDiffExt.jl` | `blsprice`, `blkprice`, `blsimpv`, `blkimpv` as single hand-written tape instructions with `value_and_partials` |
| `FinancialToolboxTaylorSeriesExt.jl` | `erfc` of a series (coefficient recurrence, coefficients in the input's `JetSpace`), Newton on the series for the implied volatility, `square(::TaylorN)` |
| `FinancialToolboxTaylorDiffExt.jl` | `primal_value` of a `TaylorScalar`; implied volatility by Newton on the series (TaylorDiff's own `erfc` is exact since 0.3.6) |
| `FinancialToolboxReactantExt.jl` | `domain_value(::TracedRNumber)` (`nothing`: no check, a branch on a traced value does not compile); `call_put_sign(::TracedRNumber{Bool})` (a traced flag, a select, D-011); prices, Greeks and their Enzyme derivatives compile with Reactant; `blimpv_impl(::Type{<:TracedRNumber})` (the branch-free solver on inputs without derivatives, the implicit-function correction, D-019), and what that solver needs for traced Float32/Float64: `LetsBeRationalBranchFree`'s `lbr_if`, `select_tuple`, `householder_steps`, `typed_literal`, `uses_double_approximations`, `dbl_*`, and `BranchFreeMath`'s `erfc`, `erfcx` and their pairs |
| `FinancialToolboxSymbolicsExt.jl` | `domain_value(::Num)` (`nothing`: no check), `blimpv` registered as a symbolic function with its derivative |
| `references/autodiff.md` | what each backend needs and why |
| `references/dependencies.md` | compat floors, upstream workarounds |

## Process

- An extension adds methods (`domain_value`, `blimpv_impl`, rules); it never changes the meaning of a package method.
- Derivatives of the implied volatility come from `blimpv_sensitivities` (implicit function theorem), never the solver.
- No `ReverseDiff.@grad`: it keeps the pullback of the recording point, so compiled tapes are wrong elsewhere.
- Upstream workarounds are listed in `references/dependencies.md` with the issue and version.

## Outputs

`Base.get_extension(FinancialToolbox, :FinancialToolbox<Dep>Ext) !== nothing` after `using <Dep>`. Checked by
`test/numbers/*.jl`, `test/ad/*.jl`, `test/cuda/ad_suite.jl`, `test/reactant/runtests.jl` (local only).

## Verify (Kaimon)

| Check | Expect |
|:--|:--|
| `run_tests()` | `numbers/` and `ad/` files pass |
