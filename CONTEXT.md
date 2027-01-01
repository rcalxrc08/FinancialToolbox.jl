# CONTEXT.md: task routing (Layer 1)

Find the task, open the contract it points to, and load only the inputs listed there.

| Task | Contract |
|:--|:--|
| Branch-free `exp`, `log`, `sqrt`, `cbrt`, `erfc`, `erfcx`, `sincos`, `atan` of Float32/Float64, and the functions of complex numbers (`BranchFreeMath`), their fits and rules | `src/00_branch_free_math/CONTEXT.md` |
| Day counts: `yearfrac`, `daysact`, Excel dates | `src/01_dates/CONTEXT.md` |
| The value of a number without its derivatives, shared with the downstream packages (`PrimalValues`, #81) | `src/07_primal_values/CONTEXT.md` |
| Black and Black–Scholes prices, Greeks, `normcdf`, domain checks, the closed-form rules of `blprice_impl` | `src/02_pricing/CONTEXT.md` |
| Barrier options (`blsdownout`, `blsupin`, …), new analytical options | `src/03_barriers/CONTEXT.md` |
| Implied volatility: `blsimpv`/`blkimpv`, Let's Be Rational, complex and series solvers, its rules | `src/04_implied_volatility/CONTEXT.md` |
| `value_and_partials`, the broadcast rules (Zygote on GPU arrays) | `src/05_value_and_partials/CONTEXT.md` |
| Vectorized broadcasts of `blsprice`, `blkprice`, `blsimpv`, `blkimpv` (Float32/Float64 on the CPU) | `src/06_broadcasts/CONTEXT.md` |
| A number type or AD backend (ForwardDiff, Dual/HyperDual, Taylor, Symbolics, Mooncake, Enzyme, ReverseDiff) | `ext/CONTEXT.md` |
| Adding or running tests, `DERIVATIVE_CASES`, the CUDA tests | `test/CONTEXT.md` |
| Documentation pages, figures, the GPU calibration example | `docs/CONTEXT.md` |
| Benchmark suite, retuning, the GPU table | `benchmark/CONTEXT.md` |
| A function without a derivative: the list for ChainRules, Enzyme and Mooncake (`CONSTANTS`) | `src/08_constants/CONTEXT.md` |
| The logo | `etc/CONTEXT.md` |
| Commands, CI, releases, sub-environments | `references/workflows.md` |
| What is being worked on, known issues | `state/STATUS.md` |
| Whether a change fits the package's goals; why a rule exists | `references/mission.md`, `references/decisions.md` |

Shared references (Layer 3), each loaded only when a contract lists it: `public_api.md`, `conventions.md`,
`autodiff.md`, `gpu.md`, `dependencies.md`, `workflows.md`, `testing.md`, `performance.md`, `docs_design.md`, and per
stage `dates.md`, `pricing.md`, `barriers.md`, `implied_volatility.md`.

The stages communicate through Julia functions: 00 is a self-contained module of elementary functions; 02 reduces every
price and Greek to `blprice_impl(F, K, T, σ, FlagIsCall)`; 03 builds barriers from `blsprice`/`blsbin`; 04 inverts
`blprice_impl`; 05 returns values and closed-form partials of 02 and 04 for the broadcast rules and ReverseDiff; 06 sends
broadcasts of Float32/Float64 to the branch-free versions of 02 and 04 (`blprice_impl_branch_free`,
`blimpv_branch_free`), built on 00; 08 lists the functions without a derivative, from which the extensions of Enzyme and
Mooncake define their rules.
