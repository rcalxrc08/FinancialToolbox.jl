# Performance

_Where the numbers live and how to measure._ (Layer 3 reference; `benchmark/` updates them.)

| Numbers | Where | Conditions |
|:--|:--|:--|
| Scalar calls and gradients, a 1000-option smile | BenchmarkCI on each PR/push (`benchmark/benchmarks.jl`) | CI runner, compared with the base commit |
| Performance page | `docs/src/performance.md` | measured at build time on the building machine |
| GPU vs CPU | `docs/src/gpu.md` (static) | MX150, `benchmark/gpu/run.jl` |
| Vectorized broadcasts, branch-free `exp`/`log`/`erfc`/`erfcx`/`cbrt`, selects-only `blsimpv` | #95, #96 (`benchmark/simd/run.jl`) | Xeon 2.3 GHz AVX-512, Julia 1.13.4: strike broadcast of `blsprice` 35/38 ns (Float32/Float64) → 9.8/15 ns without `blcheck`; `blsimpv` 150/189 ns → 115 ns (Float32, 1 step), 481 ns (Float64, 2 steps); with one Householder step shared by every branch (`solver.jl`, another run, package 188/221 ns) 65 ns (Float32, 1 step), 211 ns (Float64, 2 steps), as accurate as the package |
| Branches under Zygote | `conventions.md` | barrier gradient 55 μs with `if`, 2.8 μs branch free (#80) |
| `x^2` vs `square` | `conventions.md` | BigFloat, DualNumbers, TaylorN |

How to measure:

- Zygote: interpolated non-constant arguments and no `$(args)...` splat: literals constant-fold the gradient, the splat
  adds its own run-time `_apply_iterate` (FluxML/Zygote.jl#1752: `gradient`/`pullback` are compiled for
  `f::Function`, microseconds of dynamic dispatch once the pullback is not inlined, 57 ns when specialized; it may also
  affect the Zygote rows of BenchmarkCI, not checked). Fixed in Zygote 0.7.19 (2026-11-22).
- After adding or renaming a benchmark, rerun `benchmark/tune.jl` and commit `tune.json`.
- A broadcast is fast only if it vectorizes: check `code_llvm` for `<8 x float>` (the widest vector type: `<2 x …>` alone is incidental pairing), or
  `JULIA_LLVM_ARGS="-pass-remarks=loop-vectorize"`. A `throw` in the loop (`blcheck`), a
  callee over the inlining threshold (`normcdf` around a pure-Julia `erfc`, `Base.evalpoly` of 25 coefficients) or a `Ref` read inside the broadcasted
  function keeps it scalar; literal arguments constant-fold `exp(r*T)` and flatter the timing.
- Timings that get written down come from an idle machine and fresh processes; `@allocated` also on Julia 1.10
  (`gpu.md`).
