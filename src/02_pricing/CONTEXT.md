# Stage 02: pricing

`normcdf`, `normpdf`, the Black and Black–Scholes prices and Greeks, the shared helpers and the domain checks.

## Inputs

| Load | Why |
|:--|:--|
| `financial.jl` | `blprice_impl` (undiscounted Black) and `blprice_impl_branch_free` (with `BranchFreeMath`, for stage 06) with their `frule`/`rrule` (`blprice_and_sensitivities`; `blprice_and_deltas` without vega, for rules that need no derivative in T and σ, `@inline` so that `blprice_and_sensitivities` compiles to one function as before the split;
`blprice_and_sensitivities_branch_free` for the rules of whole broadcasts of stage 06), the public pricers and Greeks, `blcheck`, `check_positive`, `domain_value`, `call_put_sign`, `square`, `cube`, `internal_sqrt` |
| `references/pricing.md` | the reduction to `blprice_impl`, the domain checks, the helpers |
| `references/conventions.md` | number types, no branches, `muladd`, `square`/`cube` |
| `references/autodiff.md` | why the checks are constants for differentiation |

## Process

- Every price and Greek reduces to `blprice_impl(F, K, T, σ, FlagIsCall)`; a new closed form gets its partials there,
  not a rule per public function. `blprice_impl_branch_free` is the same formula for the vectorized broadcasts: a change
  to one goes into the other.
- Domain checks go argument by argument through `domain_value` (extensions add methods); reuse `check_positive`,
  messages are constant strings (GPU kernels).
- The flag is untyped in every signature; `call_put_sign(::Bool)` is its type check and every function with a flag goes
  through it (D-011, #93).
- `check_positive`, `blcheck` and `call_put_sign` stay `@non_differentiable` here and in the list `CONSTANTS`
  (`src/08_constants/`, D-020), from which the other back-ends take their rules.
- A new exported function: docstring with all its arguments, a row in `DERIVATIVE_CASES` (`test/setup.jl`), a line in
  `references/public_api.md`, a test in `test/core/element_types.jl`.

## Outputs

The exported pricers and Greeks. Checked by `test/core/pricing.jl` (Matlab values, BigFloat/Float32/Float16, input
validation), `test/core/element_types.jl`, and every number-type and AD test through `DERIVATIVE_CASES`.

## Verify (Kaimon)

Setup: `using FinancialToolbox, Test`.

| Check | Expect |
|:--|:--|
| `blsprice(10.0, 10.0, 0.02, 2.0, 0.2, 0.01)` (`REFERENCE` of `test/setup.jl`) | `1.191201316999582` (`MATLAB.call.price`) to ~1e-15 |
| `@inferred blsprice(10f0, 10f0, 0.02f0, 2f0, 0.2f0, 0.01f0)` | `Float32` |
| `@allocated blsprice(10.0, 10.0, 0.02, 2.0, 0.2, 0.01)` after warm-up, inside a function | `0` |
