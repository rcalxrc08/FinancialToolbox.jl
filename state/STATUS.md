# Status

_What is in flight. Layer 4: volatile, rewritten freely; GitHub issues are the source of truth for tasks, this file is
the index an agent reads first._ Updated: 2026-11-29

## Current focus

A traced call/put flag under Reactant (#93, for FinancialCalibrator's out-of-the-money smiles): the flag is untyped in
every signature, `call_put_sign(::Bool)` checks it (D-011), branch `traced-flag`. Last release 0.8.2 (2026-11-29,
`blsimpv` under Reactant #92, TaylorSeries `JetSpace` #91 #90).

## Active work

| Item | Branch | Issue | Next step |
|:--|:--|:--|:--|
| Traced call/put flag: `call_put_sign(::TracedRNumber{Bool})` in the Reactant extension, `::Bool` dropped elsewhere except the AD rules (D-011) | `traced-flag` | #93 | bit-identical to master (7498 values); test/reactant Linux CPU; timings master vs branch (CPU, CUDA, AD); CUDA Reactant run; merge, release 0.8.3 |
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

- #85 other options with analytical prices under Black–Scholes (references for FinancialMonteCarlo).
- #84 Bachelier price and implied normal volatility.
- #81 share the forward-mode implied volatility of the extensions (`primal_value`).

## Working notes

- `NOTES_2026-11-15.md` (untracked, repo root) is the session note of #80; that work was pushed and released in 0.8.1,
  so the note is stale and can be deleted. `etc/new_logo.jl` and `test/oneapi/` are untracked experiments.

Notes of an active initiative live next to this file as `state/YYYY-MM-DD-<topic>.md`. When the initiative ends, move
what stays true into `references/` or `references/decisions.md` and delete the note.
