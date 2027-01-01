# Stage 00: branch-free math

`FinancialToolbox.BranchFreeMath`: `exp`, `log`, `sqrt`, `cbrt`, `erfc`, `erfcx` (and `erfc_and_erfcx`), `sincos`, `atan(y, x)` of `Float32` and
`Float64`, and `exp`, `log`, `sqrt`, `divide` of their complex numbers (#143, D-022), that inline, never branch nor throw, so that a broadcast of them vectorizes (#94, #95, #96). Every other number
type falls back to Base and SpecialFunctions. Self-contained, so that it can become a package of its own or be replaced
(D-012).

## Inputs

| Load | Why |
|:--|:--|
| `BranchFreeMath.jl` | the module: type constants, minimax coefficients, `exp_minus` (Cody–Waite), `erfcx_nonnegative` (Shepherd & Laframboise), the functions, `derivative` and the ChainRules `frule`/`rrule` |
| `complex_functions.jl` | the functions of the characteristic exponents: `sincos` (the reduction by π/2), `scaled_angle`, `exponent_of` and `power_of_two` (the scaling against overflow), the complex functions, `derivatives` of the functions of two arguments and their rules |
| `fit.jl` | the Remez.jl fits of the coefficients (`fit_exp`, `fit_log`, `fit_sin`, `fit_cos`, `fit_atan`, `fit_erfcx`, `print_fits`); not included by the module |
| `references/conventions.md` | `muladd`/`fma`, no Float64 constants in generic code |
| `references/performance.md` | what keeps a broadcast from vectorizing |
| `references/autodiff.md` | the rules of the branch-free functions in every backend |

## Process

- Depends on ChainRulesCore and SpecialFunctions only, uses nothing of FinancialToolbox; FinancialToolbox imports
  `horner` and calls the functions qualified (`BranchFreeMath.exp`).
- A method for `Float32` and `Float64` per function, a generic fallback to Base/SpecialFunctions; type constants as
  methods of the type (`ln2_hi(T)`), so that Float32 is not promoted.
- No `throw`, no branch on a value, no call left after inlining (`horner`, not `Base.evalpoly`): every special case is a
  select, invalid inputs give NaN (`sqrt` and `log` of negative numbers), and the functions are `@inline`.
- `fma`, not `muladd`, where it carries an error-free correction (an unfused `muladd` would drop it).
- New coefficients come from `fit.jl` and are checked by the refit in `test/core/branch_free_math.jl` (the cheap ones);
  the accuracy bounds of the docstrings are the bounds of the test.
- Integers stay of `inttype(T)`: a literal (`2 * k`) makes an `Int32` an `Int64`, and a vector of half the lanes.
- Derivatives are the exact ones (`derivative(f, x, Ω)`), never the derivative of the approximation: ChainRules here,
  Enzyme and Mooncake rules in `ext/`.

## Outputs

The functions used by the branch-free element functions of stages 02, 04 and 06. Checked by
`test/core/branch_free_math.jl` (accuracy against BigFloat, special values, types, rules,
fallbacks, Remez refits), `test/core/vectorization.jl` (vectors in the LLVM code of a broadcast, a reduction without
allocations), and through the broadcasts by `test/core/broadcasts.jl`, `test/ad/enzyme.jl`, `test/ad/mooncake.jl`.

## Verify (Kaimon)

Setup: `using FinancialToolbox, Test; B = FinancialToolbox.BranchFreeMath`.

| Check | Expect |
|:--|:--|
| `B.erfc(0.5f0)`, `B.exp(1.0)`, `B.log(2.0)` | `0.47950011f0`, `2.718281828459045`, `0.6931471805599453` |
| `B.sqrt(-1.0)`, `B.log(-1.0)` | `NaN`, `NaN` (no `DomainError`) |
| `B.erfc(big(0.5)) == SpecialFunctions.erfc(big(0.5))` | `true` |
| `code_llvm` of `ys .= B.erfc.(xs)` for `Vector{Float32}` | `<8 x float>` (AVX2 and wider) |
