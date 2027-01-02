# Tests and CI

How the suite is organized, how to run a part of it, what CI runs.

## Inputs

| Load | Why |
|:--|:--|
| `runtests.jl` | `TEST_FILES`: each file runs in a module of its own, from its directory, in a testset, with its time; with `test_args`, the files whose path starts with one of them (`core`, `ad/zygote`), to split the suite in more processes (the phone needs it) |
| `setup.jl` | `REFERENCE`, `MATLAB`, `QUANTLIB_BARRIER`, `closed_form_greeks`, `DERIVATIVE_CASES`, `test_derivative_cases`, `BRANCH_FREE_CASES`, `test_branch_free_derivatives` (every back-end against differences in BigFloat); `VECTORIZED_FLOAT64_SOLVER` on, so that arm64 tests the vectorized `Float64` solver too (D-014) |
| `core/pricing.jl` | Matlab values, BigFloat/Float32/Float16, input validation |
| `core/barrier.jl` | QuantLib 1.32 values, in-out parity, limits, validation |
| `core/implied_volatility.jl` | round trips, accuracy grids in Float64 and Float32 against BigFloat |
| `core/implied_volatility_dataset.jl` | reference dataset (`implied_volatility_dataset.json`, relative path) |
| `core/dates.jl` | Matlab values |
| `core/element_types.jl` | Float32 in, Float32 out, for every function, input position and number type (#74) |
| `core/branch_free_math.jl` | `BranchFreeMath`: accuracy against BigFloat (the complex functions over the whole range of the exponents and next to the unit circle), special values, types, rules, fallbacks, the Remez refits of the cheap coefficients (`src/00_branch_free_math/fit.jl`, Remez.jl) |
| `core/broadcasts.jl` | the vectorized broadcasts (stage 06): which path (flags as a `BitVector`, grids and matrices on the scalar path), values against the scalar calls, the same errors, borderline elements, the branch-free implied volatility on a wide grid, the values and partials of the rules of whole broadcasts, their `rrule`/`frule` against the scalar partials (an argument of length 1, empty arrays) and their memory (no partial stored, #99), allocations (a `BitVector` of flags: its copy only) |
| `core/vectorization.jl` | as users compile the code: vectors of `Float32`/`Float64` in the LLVM code of the loops of the branch-free functions and element functions (stages 00, 06) and vector loads and no bounds check in the single passes of the rules of whole broadcasts (#99: one left in the forward pass kept it scalar on the AVX2 runners with Julia 1.10), a reduction without allocations; under `--check-bounds=yes` (`Pkg.test`), which keeps a bounds check in the loops of `erfc`/`erfcx`/`cbrt`, or `--code-coverage` (CI), whose counters keep loops scalar, it runs again in a process without them |
| `numbers/complex.jl` | complex step |
| `numbers/dual_numbers.jl` | ForwardDiff, DualNumbers, HyperDualNumbers against the closed-form Greeks; the branch-free functions on ForwardDiff's duals |
| `numbers/taylor_series.jl` | TaylorSeries |
| `numbers/taylor_diff.jl` | TaylorDiff |
| `numbers/symbolics.jl` | derivatives, not simplified |
| `ad/zygote.jl` | Zygote |
| `ad/broadcast_rules.jl` | the broadcast rules against ForwardDiff, every argument and broadcast shape, the vectorized values and partials (Float32, Float64) |
| `ad/reversediff.jl` | compiled tapes away from the recording point |
| `ad/mooncake.jl` | Mooncake, vectorized broadcasts included (an argument of length 1, the values changed in place and an argument overwritten before the pullback) |
| `ad/enzyme.jl` | Enzyme, through the `enzyme_gradient` function barrier, vectorized broadcasts included (an argument of length 1, the values changed in place and an argument overwritten before the pullback: the tape) |
| `ad/constants.jl` | the list of the functions without a derivative (`CONSTANTS`) against the `@non_differentiable` marks and the rules of Enzyme and Mooncake (#130, D-020) |
| `gpu/jlarrays.jl` | `gpu/gpu_suite.jl` on JLArrays (GPU code path without a GPU, on CI) |
| `gpu/gpu_suite.jl` | the GPU suite shared with CUDA |
| `cuda/runtests.jl` | the GPU suite on CUDA, locally only |
| `cuda/ad_suite.jl` | ForwardDiff, DualNumbers, Zygote, Mooncake, TaylorDiff, Enzyme in kernels |
| `reactant/runtests.jl` | prices, Greeks, `blsimpv` (a grid across the branches, Float64 and Float32, calls and puts) and Enzyme derivatives compiled by Reactant against plain Julia, locally only; Windows `@test_broken` for barriers and `blsimpv` (Reactant#3848) |
| `aqua.jl` | Aqua |
| `context.jl` | the context layers follow the code |
| `references/testing.md` | the reference values and their sources, the layout rules |
| `references/workflows.md` | commands, CI matrix |

## Process

- A new pricing function is a new row of `DERIVATIVE_CASES`, not a new check in every file.
- A new test file is added to `TEST_FILES`, and `.github/workflows/CI.yml` has its folder in one line of `files` (a job per line, in parallel; `context.jl` checks it); it includes `setup.jl` so it also runs alone.
- Keep the tests lean: a property checked once per code path, not once per number type.
- CI has no GPU: run `test/cuda/` locally before pushing any change to `src/` or `ext/`.
- Code reached only on GPUs or by compiled tapes needs a CPU test that calls it directly (coverage).

## Outputs

A green `Pkg.test()` (each file's time printed); `context.jl` green whenever a file is added, moved or renamed.

## Verify (Kaimon)

| Check | Expect |
|:--|:--|
| `run_tests()` summary | pass; reports the Julia of `kaimon.toml` |
| `include("test/context.jl")` | pass |
