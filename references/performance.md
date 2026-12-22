# Performance

_Where the numbers live and how to measure._ (Layer 3 reference; `benchmark/` updates them.)

| Numbers | Where | Conditions |
|:--|:--|:--|
| Scalar calls and gradients, a 1000-option smile | the benchmarks of each PR/push (`benchmark/benchmarks.jl`); on a PR one comment, edited on each push, with a column per runner (`benchmark/comparison.jl`, `benchmark/comment.jl`, D-013) | x64 and arm64 CI runners, each compared with the base commit in the same job; 🟢/🔴 beyond 15% in time, memory beyond 1% |
| Performance page | `docs/src/performance.md` | measured at build time on the building machine |
| GPU vs CPU | `docs/src/gpu.md` (static) | MX150, `benchmark/gpu/run.jl` |
| Gradients of the vectorized broadcasts (stage 06, D-012) | `benchmark/simd/gradients.jl` (`--project=test`): Zygote, Enzyme and Mooncake on the broadcast as it is (the rules of whole broadcasts), element by element (Enzyme, Mooncake: what a fused broadcast gets) and on the scalar broadcast (master), alternated in one process; across processes this machine drifts by 10–20%, more than the differences | Xeon 2.3 GHz AVX-512, Julia 1.13.4, 1000 strikes, gradient of the sum (reverse) or derivative of the strip in S0 (forward), speedup over master (2026-12-09), Float32 / Float64: Zygote `blsprice` 3.21 / 1.80, `blsimpv` 3.36 / 1.49; Enzyme reverse 3.15 / 1.86, 2.93 / 1.24; Enzyme forward 2.83 / 1.71, 3.31 / 1.40; Mooncake reverse 4.90 / 2.69, 4.06 / 1.76; Mooncake forward 3.06 / 2.07, 3.07 / 1.40. Over element by element 1.3–3.3×. Per option, as it is: Zygote `blsprice` 28.0 / 61.4 ns, `blsimpv` 91.6 / 260.2 ns. ForwardDiff and ReverseDiff take the paths of master (ForwardDiff and the scalar `blsimpv` within ±3% of master in alternated processes) |
| Vectorized broadcasts (stage 06, D-012) | benchmark groups `blsimpv, smile of 1000 options` and `blsprice, strip of 1000 strikes`; `benchmark/simd/run.jl` for the elementary functions | Xeon 2.3 GHz AVX-512, Julia 1.13.4, strike broadcast of 1000 options (2026-12-09): `blsprice` 45.7 → 10.3 ns (Float32), 51.1 → 21.5 ns (Float64); `blsimpv` 203.6 → 55.5 ns (Float32), 255.6 → 168.4 ns (Float64), the validity pass included |
| Vectorized broadcasts on another processor and on a volatility surface (FinancialCalibrator) | the scripts of the assessment on PR #97 (in-place broadcast against a scalar loop, named functions, one process) | Xeon 2.8 GHz, 4 cores, AVX-512 with 4 `Float64` / 8 `Float32` lanes chosen by LLVM, Julia 1.13.4 (2026-12-09), ns an option, scalar → vectorized: 1000 strikes `blsprice` 84.9 → 32.5 (`Float64`), 74.4 → 14.8 (`Float32`); `blsimpv` 281.0 → 239.4, 220.7 → 83.2; 99 DAX quotes of mixed maturities, `blsimpv` 28.6 → 29.0 μs (`Float64`), 22.5 → 11.3 μs (`Float32`), flags as a `Vector{Bool}` or a `BitVector` alike |
| Vectorized broadcasts, branch-free `exp`/`log`/`erfc`/`erfcx`/`cbrt`, selects-only `blsimpv` (the experiment before stage 06) | #95, #96 (`benchmark/simd/run.jl`) | Xeon 2.3 GHz AVX-512, Julia 1.13.4: strike broadcast of `blsprice` 35/38 ns (Float32/Float64) → 9.8/15 ns without `blcheck`; `blsimpv` 150/189 ns → 115 ns (Float32, 1 step), 481 ns (Float64, 2 steps); with one Householder step shared by every branch (`solver.jl`, another run, package 188/221 ns) 65 ns (Float32, 1 step), 211 ns (Float64, 2 steps), as accurate as the package; profiled (`profile.jl`) and trimmed, one evaluation per piece of the initial guess and about 20 divisions a step instead of 41 (package 207/257 ns in that run) 55 ns (3.8×) and 169 ns (1.5×) |
| Vectorized broadcasts on CI runners (D-012, D-013) | the benchmark comment on PR #97 (from 2026-12-10 also the vectorized path over the scalar path, `"<input>, scalar path"`, per runner, macOS arm64 included) | smile of 1000 options, this PR over master, minimum time (2026-12-10). AMD EPYC 7763 (AVX2): `blsimpv` 0.22 Float32, 0.62 Float64, Zygote 0.59, Mooncake 0.51. AMD EPYC 9V45 (AVX-512): 0.13, 0.31, 0.33, 0.31. arm64 Neoverse N2 (128-bit NEON, 2 `Float64` lanes): 0.55, 1.61, 1.54, 1.31, so `Float64` is slower where vectors hold 2 lanes. Mooncake memory 7.44× on every runner (#99). The vectorized path over the scalar one in the same job (cf9a397), x64 EPYC 7763 / arm64 Neoverse N2 / macOS arm64: smile `Float32` 0.22 / 0.54 / 0.37, `Float64` 0.62 / 1.62 / 1.12, Mooncake 0.59 / 1.47 / 0.95, Zygote 0.58 / 1.48 / 1.03; strip `Float32` 0.13 / 0.25 / 0.21, `Float64` 0.36 / 0.65 / 0.52, Mooncake 0.40 / 0.73 / 0.52, Zygote 0.34 / 0.65 / 0.47: the gate of D-014 |
| Memory of the rules of whole broadcasts (#99) | the gradients of the sum of a smile (`blsimpv`, 1000 options, with respect to the prices) and of a strip (`blsprice`, 1000 strikes, with respect to the volatilities), before and after the rules stopped storing the partials, two alternated processes each | Xeon AVX-512, Julia 1.13.4 (2026-12-10), minimum time and memory, before → after. Smile Float64: Mooncake 253 μs, 118.21 KiB → 202 μs, 31.92 KiB; Enzyme reverse 238 μs, 86.29 KiB → 202 μs, 31.69 KiB; Enzyme forward (one direction) 236 μs, 70.52 KiB → 207 μs, 15.91 KiB. Smile Float32: Mooncake 87 → 65 μs, 59.90 → 16.42 KiB; Enzyme reverse 78 → 66 μs; forward 77 → 62 μs. Strip Float64: Mooncake 52-60 → 40 μs; Enzyme reverse 38 → 41 μs (the partials of a price computed again); forward 36 → 21 μs. Zygote unchanged (the stage-05 rules: 78.44 KiB). Master's Mooncake smile: about 15.9 KiB; the rest of the 31.92 is the cotangent of the strikes the closure captures, which Mooncake accumulates in its cache on master and the ChainRules `rrule` returns as a new array. Native Mooncake rules (`rrule!!` writing into Mooncake's fdata), same machine: smile Float64 202 → 201 μs, 31.92 → 16.16 KiB, 16 → 10 allocations; Float32 64 μs, 16.42 → 8.41 KiB; strip Float64 42 μs, 16.16 KiB. Before the dynamic dispatch (`natively`), the Enzyme rules took 562 μs forward and 142 μs reverse on the Float32 smile |
| Bounds check in the forward pass of the rules of whole broadcasts (#99), Julia 1.10 | `values_and_tangents` (the forward pass of the rules, one direction) of `blsprice` and `blsimpv` over 1000 options, vectors of strikes and of volatilities or prices, before and after the `@inbounds` in the closure that writes the tangents, minimum of 2000 calls | Xeon AVX-512, Julia 1.10.4 (2026-12-10), native / `-C haswell` (AVX2), before → after. `Float32`: price 65.9 → 7.7 / 85.5 → 11.6 μs, implied volatility 546.5 → 66.2 / 424.6 → 72.3 μs; `Float64`: price 88.9 → 21.2 / 116.4 → 29.0 μs, implied volatility 884.1 → 215.1 / 678.9 → 246.4 μs. Julia 1.13.4 vectorized the loop with the check: unchanged (implied volatility `Float32` 69.4 → 62.2 μs, `Float64` 206.0 → 206.7). Found by CI: no vector load in the loop on the x64 runner (Julia 1.10.14, AVX2), reproduced with `-C znver3`; the local check had passed on a vector load outside the loop |
| `innermost_value` of a float (D-016, #120) | the score weights of VibratoMonteCarlo, `sum(exp(x - innermost_value(x)) x)` over 1000 floats, before and after `detached_value` | i7-8550U, minimum of three alternated processes each (2026-12-22), Julia 1.13.4 / 1.11.9: value 5.7 μs, unchanged; Zygote 12.2-12.5 μs, unchanged; Mooncake reverse 19.8 → 20.8 / 20.0 → 21.7 μs; Enzyme reverse 15.7 → 19.8 / 14.1 → 26.1 μs, forward 17.3 → 22.6 / 12.2 → 25.9 μs: about 5 ns a call on 1.13 and 12-14 ns on 1.11, where the reverse gradient was wrong before |
| Branches under Zygote | `conventions.md` | barrier gradient 55 μs with `if`, 2.8 μs branch free (#80) |
| `x^2` vs `square` | `conventions.md` | BigFloat, DualNumbers, TaylorN |

## Reading the benchmark comment

- The first table and the list of all the benchmarks compare the commit with its base. Every ratio at 1.00 is the normal
  result of a change that leaves the compiled code of the suite as it was: minimum times on the x64 and arm64 runners mostly
  repeat within 2%, the gradients of arrays within 7% (#109, #117, #119, #120). It says nothing about code that no benchmark
  reaches.
- The table of the vectorized path compares two paths of the same commit, never the commit with its base: its ratios are
  about the same on every pull request. `blsimpv` in `Float64` is 1.00 there on arm64 because both take the scalar path (D-014).
- Times in ns or μs are comparable within one runner of one run only: the processor changes between runs.
- The macOS arm64 runner is noisy (0.71-1.49 on unchanged code in #109, #117 and #119) and sometimes never starts, for lack of
  capacity: its column is then missing from the comment.
- A benchmark added by the pull request has no ratio (the base runs its own `benchmarks.jl`): compare it by hand, in
  alternated fresh processes.

## How to measure

- Zygote: interpolated non-constant arguments and no `$(args)...` splat: literals constant-fold the gradient, the splat
  adds its own run-time `_apply_iterate` (FluxML/Zygote.jl#1752: `gradient`/`pullback` are compiled for
  `f::Function`, microseconds of dynamic dispatch once the pullback is not inlined, 57 ns when specialized; it may also
  affect the Zygote rows of the benchmarks, not checked). Fixed in Zygote 0.7.19 (2026-11-22).
- After adding or renaming a benchmark, rerun `benchmark/tune.jl` and commit `tune.json`.
- A broadcast is fast only if it vectorizes: check `code_llvm` for `<8 x float>` (the widest vector type: `<2 x …>` alone is incidental pairing), or
  `JULIA_LLVM_ARGS="-pass-remarks=loop-vectorize"`. A `throw` in the loop (`blcheck`), a
  callee over the inlining threshold (`normcdf` around a pure-Julia `erfc`, `Base.evalpoly` of 25 coefficients) or a `Ref` read inside the broadcasted
  function keeps it scalar; literal arguments constant-fold `exp(r*T)` and flatter the timing. So do the loads of a
  `BitArray` (flags from `K .>= F`: widest vector 2), two dimensions (a grid `K` against `T'`, a matrix: 824 ns an
  option for the branch-free `blsimpv` instead of 284 for the scalar one) and a `mapreduce` over a `Broadcasted` whose
  arguments are all arrays (stage 06 copies `BitArray`s, takes one dimension only and checks in its own SIMD loop).
- Coverage counters (`--code-coverage`, an atomic add per line, as CI runs the tests) keep loops scalar, and so does
  `--check-bounds=yes` (as `Pkg.test` runs them: a bounds check left in the tuple indexing of `erfc`, `erfcx`, `cbrt`,
  16 B for a reduction): `test/core/vectorization.jl` checks the LLVM code and the allocations in a process without
  them, and timings never come from such a process.
- Julia does not specialize on a function argument or on varargs that a method only passes along (`run!(out, f, args...)`
  calling `f.(args...)`): the body runs untyped, microseconds a call that hide or invent differences. Write
  `f::F, args::Vararg{Any, N}) where {F, N}` or named functions with explicit arguments, in benchmarks and in package
  methods (stage 06's `broadcasted`, 7 μs instead of 0.5 on 99 quotes).
- In a vectorized loop with selects every branch is paid for: select the inputs (or the coefficient tuples) of a piece
  and evaluate it once. Count the divisions: a 4-wide `double` division costs about as much as 8 `float` lanes, and a
  division by a constant (`x / 60`) stays a division; multiply by the reciprocal where the rounding does not matter.
  A one-line `@muladd f(x) = …` is not inlined by `inline_all` (`benchmark/simd/`): write `@inline f(x) = @muladd …`.
- Timings that get written down come from an idle machine and fresh processes; `@allocated` also on Julia 1.10
  (`gpu.md`).
