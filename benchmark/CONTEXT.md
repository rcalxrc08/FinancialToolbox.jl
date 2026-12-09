# Benchmarks

The BenchmarkCI suite (CI compares a pull request with master, a push with the previous commit) and the GPU table.

## Inputs

| Load | Why |
|:--|:--|
| `benchmarks.jl` | the suite: scalar calls in Float64, Float32, Float16, DualNumbers; Zygote, Mooncake and ReverseDiff gradients of `blsprice`, `blsvega`, `blsimpv`, `blsdownout`; a smile of 1000 options (`blsimpv` broadcasts and gradients), a strip of 1000 strikes (`blsprice` broadcasts) |
| `environment.jl` | the environment the scripts activate |
| `run.jl` | runs the suite with `tune.json` and prints the summary |
| `tune.jl` | retunes `tune.json` |
| `summary.jl` | the summary table |
| `gpu/run.jl` | the GPU vs CPU table of `docs/src/gpu.md` |
| `simd/run.jl` | vectorized broadcasts on the CPU (stage 06) and `BranchFreeMath` (stage 00), its own environment, not in the suite: accuracy and timings of the branch-free functions against Base and SpecialFunctions, broadcasts with the branch-free and the scalar element functions, the width of each loop |
| `simd/gradients.jl` | Zygote, Enzyme and Mooncake gradients of the broadcasts as they are, element by element (Enzyme, Mooncake) and on the scalar broadcast (master), alternated in one process (`--project=test`): the check of a change to the rules of stage 06 |
| `gpu/branch_free.jl` | the branch-free element functions on a GPU (CUDA with `gpu/`, oneAPI with `gpu/oneapi/`, JLArrays otherwise) against the scalar ones: the measurement that would enable GPU arrays in stage 06 (D-012) |
| `references/performance.md` | how to measure, traps |

## Process

- After adding or renaming a benchmark, rerun `tune.jl` on an idle machine and commit `tune.json`.
- Zygote benchmarks: interpolated non-constant arguments, no `$(args)...` splat (`references/performance.md`).
- A change to a hot path is timed before and after (old commit in a `git worktree`, fresh processes).

## Outputs

The BenchmarkCI comment; the GPU table in `docs/src/gpu.md`.
