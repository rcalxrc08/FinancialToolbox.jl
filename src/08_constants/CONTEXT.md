# Stage 08: constants for differentiation

One list of the functions without a derivative, for ChainRules (Zygote), Enzyme and Mooncake (D-020). Included last.

## Inputs

| Load | Why |
|:--|:--|
| `constants.jl` | `CONSTANTS`, and what a back-end leaves out with the reason: `NOT_CHAINRULES`, `NOT_ENZYME`, `NOT_MOONCAKE` |
| `references/autodiff.md` | what each back-end needs and why |
| `references/decisions.md` | D-016 (`detached_value`), D-020 (the list) |

## Process

- A function goes in the list only if it has no derivative with respect to any argument, for any number type: dual numbers,
  nested ones, Taylor series and complex numbers included. `domain_value` is not in it: it returns dual numbers as they are.
- A new constant is `ChainRulesCore.@non_differentiable` next to the function and its name in `CONSTANTS`. The extensions of
  Enzyme (`inactive`) and Mooncake (`@zero_derivative`, both modes) define their rules in a loop over the list.
- A rule that fails or slows a back-end goes in its exception list, with the reason and the measurement.
- No `ignore_derivatives` block: a named function of the list, which every back-end sees.

## Outputs

The rules of the Enzyme and Mooncake extensions. Checked by `test/ad/constants.jl` (the list, the marks and the rules).

## Verify (Kaimon)

Setup: `using FinancialToolbox, Enzyme, Mooncake`.

| Check | Expect |
|:--|:--|
| `allunique(FinancialToolbox.CONSTANTS)` | `true` |
| `include("test/ad/constants.jl")` | pass |
