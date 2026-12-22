# Benchmarks

The benchmark suite (CI compares a pull request with master, a push with the previous commit, on x64, arm64 and macOS
arm64 runners) and the GPU table.

## Inputs

| Load | Why |
|:--|:--|
| `benchmarks.jl` | the suite: scalar calls in Float64, Float32, Float16, DualNumbers; Zygote, Mooncake and ReverseDiff gradients of `blsprice`, `blsvega`, `blsimpv`, `blsdownout`; a smile of 1000 options (`blsimpv` broadcasts and gradients), a strip of 1000 strikes (`blsprice` broadcasts and gradients); for these two, each benchmark again as `"<input>, scalar path"`, with `FinancialToolbox.VECTORIZED_BROADCASTS[]` off during its samples; 1000 score weights `exp(x - innermost_value(x))` (`PrimalValues` on floats, D-016) |
| `environment.jl` | the environment the scripts activate |
| `run.jl` | runs the suite with `tune.json` and prints the summary |
| `tune.jl` | retunes `tune.json` |
| `judge.jl` | the suite on the commit and on a baseline, with PkgBenchmark, into `benchmark/results/`: `julia benchmark/judge.jl <baseline>`, on CI and locally (changes committed first) |
| `summary.jl` | the summary table |
| `comparison.jl` | on CI, after `judge.jl`: the minimum time and memory of each benchmark of the commit and of its baseline, from `benchmark/results/`, into a TOML file per runner |
| `comment.jl` | on CI: the TOML files of every runner as one markdown table (base Julia only), and the vectorized path over the scalar path for each pair `"<input>"`, `"<input>, scalar path"`; the comment of the pull request and the summary of each job (D-013) |
| `gpu/run.jl` | the GPU vs CPU table of `docs/src/gpu.md` |
| `simd/run.jl` | vectorized broadcasts on the CPU (stage 06) and `BranchFreeMath` (stage 00), its own environment, not in the suite: accuracy and timings of the branch-free functions against Base and SpecialFunctions, broadcasts with the branch-free and the scalar element functions, the width of each loop |
| `simd/gradients.jl` | Zygote, Enzyme and Mooncake gradients of the broadcasts as they are, element by element (Enzyme, Mooncake) and on the scalar broadcast (master), alternated in one process (`--project=test`): the check of a change to the rules of stage 06 |
| `gpu/branch_free.jl` | the branch-free element functions on a GPU (CUDA with `gpu/`, oneAPI with `gpu/oneapi/`, JLArrays otherwise) against the scalar ones: the measurement that would enable GPU arrays in stage 06 (D-012) |
| `references/performance.md` | how to measure, traps |

## Process

- After adding or renaming a benchmark, rerun `tune.jl` on an idle machine and commit `tune.json`.
- Zygote benchmarks: interpolated non-constant arguments, no `$(args)...` splat (`references/performance.md`).
- A change to a hot path is timed before and after (old commit in a `git worktree`, fresh processes).
- How to read the comment, and what it cannot show: `references/performance.md`, "Reading the benchmark comment".
- The comment of a pull request (D-013) marks a time beyond 15% (🟢 faster, 🔴 slower) and memory beyond 1%; its
  ratios are only comparable within a run, since the runner's processor changes between runs. A pull request from a fork
  gets the tables in the summaries of the jobs, not a comment (read-only token).

## Outputs

On a pull request, one comment, edited on each push, with a column per runner (x64, arm64, macOS arm64), and the summary
of each job; the GPU table in `docs/src/gpu.md`.
