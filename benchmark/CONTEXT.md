# Benchmarks

The suite that AirspeedVelocity.jl compares on every pull request, on x64 and arm64 runners (D-018), and the GPU table.

## Inputs

| Load | Why |
|:--|:--|
| `benchmarks.jl` | `SUITE`, in `Float64` and `Float32`: 1000 scalar calls one by one (the scalar path), one call with its gradient for every back-end, the vectorized broadcasts of 1000 options (out of and in the money) with their gradients, the loops on `BranchFreeMath` that FinancialFFT and FinancialMonteCarlo run, 1000 score weights `exp(x - innermost_value(x))` (D-016) |
| `Project.toml` | the environment of the suite |
| `gpu/run.jl` | the GPU vs CPU table of `docs/src/gpu.md` |
| `simd/run.jl` | vectorized broadcasts on the CPU (stage 06) and `BranchFreeMath` (stage 00), its own environment, not in the suite: accuracy and timings of the branch-free functions against Base and SpecialFunctions, broadcasts with the branch-free and the scalar element functions, the width of each loop |
| `simd/paths.jl` | the vectorized path of the broadcasts against the scalar one, values and Zygote gradients, for smiles near the money, wide and in the wings: the numbers of D-014 |
| `simd/scalar_erfcx.jl` | one scalar `blsimpv` with the `erfcx` of `BranchFreeMath` and with that of SpecialFunctions: the numbers of D-015 |
| `simd/gradients.jl` | Zygote, Enzyme and Mooncake gradients of the broadcasts as they are, element by element (Enzyme, Mooncake) and on the scalar broadcast (master), alternated in one process (`--project=test`): the check of a change to the rules of stage 06 |
| `gpu/branch_free.jl` | the branch-free element functions on a GPU (CUDA with `gpu/`, oneAPI with `gpu/oneapi/`, JLArrays otherwise) against the scalar ones: the measurement that would enable GPU arrays in stage 06 (D-012) |
| `references/performance.md` | how to measure, traps |

## Process

- **On a pull request** (`.github/workflows/Benchmark.yml`, the same file in every package of the author, with an arm64
  runner here) AirspeedVelocity runs the suite of the branch
  on master and on the branch, one process each, and keeps one comment. The ratio is master over the branch: above one, the branch is faster. Against any other version, by hand:
  `gh workflow run Benchmark.yml --ref <branch> -f base=v0.8.15`, tables in the summary of the job.
- **A ratio beyond 20%** is measured again before it is believed: a version is one process on a shared runner, and processes differ by up to a third on
  the same code (rcalxrc08/FinancialFFT.jl#162). A wide ± is noise by itself (2.01 ± 2.7 on the same code, FinancialClosedForms.jl#13). Locally `ab_bench.py` of the kaimon-workflow tools runs the same suite, or a part of it, on
  two versions in alternating fresh processes.
- **A row has a reason** (D-024): it measures a path of the package that no other row measures, or a use in a package that depends on this one. At least about a microsecond: of a single call of some nanoseconds the clock decides the time. A new row
  replaces one that always moved with another: `bench_history.py` of the kaimon-workflow tools reads the comments of the past pull requests.
- On a breaking release keep the previous version in the package's own `[compat]` of `Project.toml` here: AirspeedVelocity installs both versions in it.
- Zygote benchmarks: interpolated non-constant arguments, no `$(args)...` splat (`references/performance.md`).
- A change to a hot path is timed before and after (old commit in a `git worktree`, fresh processes).
- How to read the comment, and what it cannot show: `references/performance.md`, "Reading the benchmark comment".

## Outputs

The comment of the pull request (x64), the summary of the arm64 job; the GPU table in `docs/src/gpu.md`.
