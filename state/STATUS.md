# Status

_What is in flight. Layer 4: volatile, rewritten freely; GitHub issues are the source of truth for tasks, this file is
the index an agent reads first._ Updated: 2026-12-08

## Current focus

Vectorized broadcasts (2026-12-08, branch `claude/compassionate-pascal-nj2lwh`, experiment only, `benchmark/simd/`):
Float32 `blsprice` is no faster than Float64 because `erfc` (openlibm `ccall`), `exp` and `log` (Base) are scalar.
Branch-free Float32/Float64 `exp`, `log`, `erfc`, `erfcx`, `cbrt` (within 2.7 ulp) vectorize 8 (Float32) and 4
(Float64) wide; a strike broadcast of `blsprice` goes from 35 to 9.8 ns (Float32) and from 38 to 15 ns (Float64), once
`blcheck` leaves the loop (#96; with it 25 and 36 ns). `blsimpv` with every `@lbr_branch` as a select and unrolled
Householder steps vectorizes too but evaluates every branch: Float32 1 step 115 ns against 150 (as accurate as the
package), Float64 2 steps (1 is not enough) 481 ns against 189. A vectorized `blsimpv` that pays needs the solver
restructured around one shared Householder step (#95): `benchmark/simd/solver.jl` (2026-12-09), two `erfcx`, three
`exp` and one `log` a step whatever the branch, as accurate as the package (Float32 1 step, Float64 2 steps). Profiled (`profile.jl`) and trimmed: the initial
guesses select their inputs and evaluate one map, one rational cubic interpolation and one inverse normal cdf (rational
functions merged by selecting coefficients); the step shares one Householder factor per order and replaces divisions
by constants or repeated divisors with products (41 → about 20 divisions a step: a 4-wide `double` division is the
costliest operation). `run.jl`: Float64 2 steps 169 ns against 257 for the package (1.5×), Float32 1 step
55 ns against 207 (3.8×), same accuracy (timings drift by 10–15% between runs on this machine: compare within a run). Not wired into `src/`; #94 (`erfcx` in kernels) is the same work.

A traced call/put flag under Reactant (#93, for FinancialCalibrator's out-of-the-money smiles): the flag is untyped in
every signature, `call_put_sign(::Bool)` checks it (D-011), merged d432f29, released 0.8.3 (2026-11-29). Before: 0.8.2
(`blsimpv` under Reactant #92, TaylorSeries `JetSpace` #91 #90).

## Active work

| Item | Branch | Issue | Next step |
|:--|:--|:--|:--|
| Traced call/put flag (D-011) | `master` (d432f29), 0.8.3 | #93 | done; FinancialMonteCarlo #91 and FinancialCalibrator's closed forms under Reactant next |
| `blsimpv` under Reactant: Let's Be Rational through `@lbr_branch`/`householder_iterations`, traced by the extension; derivatives by the implicit function theorem (D-010) | `master` (9696a80), released 0.8.2 | #92 (closed) | done; Enzyme forward mode on the traced solver waits on EnzymeAD/Reactant.jl#3853 |

## Known issues

| Issue | Symptom | Workaround |
|:--|:--|:--|
| EnzymeAD/Reactant.jl#3850 (Reactant 0.2.309) | `erfcx` = `exp(x²)·erfc(x)`: `NaN` above 26.65 (Float64), 9.42 (Float32); `erfc` up to ~500 ulp in the tail | traced `blsimpv` agrees with the concrete one to ~1e-12 (Float64), 1e-3 (Float32) where σ is well determined; documented in `docs/src/gpu.md` |
| EnzymeAD/Reactant.jl#3853 (Reactant 0.2.309, Enzyme 0.13.220) | Enzyme forward mode on a broadcast with `@trace if` (the traced `blsimpv`): `MethodError: active_reg_inner(::TypeVar, …)`; reverse mode works | `@test_broken` in `test/reactant/runtests.jl` |
| EnzymeAD/Enzyme.jl#3962 | Enzyme custom rules miss CUDA device overrides: `blsimpv` not differentiable with Enzyme in kernels | `@test_broken` in `test/cuda/ad_suite.jl` |
| EnzymeAD/Reactant.jl#3848 (Reactant 0.2.309) | barrier prices fail to link, `Symbols not found: [ ___chkstk_ms ]` | `@test_broken` on Windows in `test/reactant/runtests.jl`; Linux CPU and CUDA pass |
| JuliaDiff/ForwardDiff.jl#759 | ForwardDiff `gradient`/`jacobian` on GPU arrays | broadcast `ForwardDiff.derivative` |

## Enhancements

- #95 internal branch-free `exp`/`log`/`erfc`/`erfcx` (Float32 and Float64 measured in `benchmark/simd/`; AD rules, GPU
  and a solver restructured around one shared Householder step still to do).
- #96 vectorization blockers of broadcasts: `blcheck` in the loop, `normcdf` not inlined.
- #85 other options with analytical prices under Black–Scholes (references for FinancialMonteCarlo).
- #84 Bachelier price and implied normal volatility.
- #81 share the forward-mode implied volatility of the extensions (`primal_value`).

## Working notes

- `NOTES_2026-11-15.md` (untracked, repo root) is the session note of #80; that work was pushed and released in 0.8.1,
  so the note is stale and can be deleted. `etc/new_logo.jl` and `test/oneapi/` are untracked experiments.

Notes of an active initiative live next to this file as `state/YYYY-MM-DD-<topic>.md`. When the initiative ends, move
what stays true into `references/` or `references/decisions.md` and delete the note.
