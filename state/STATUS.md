# Status

_What is in flight. Layer 4: volatile, rewritten freely; GitHub issues are the source of truth for tasks, this file is
the index an agent reads first._ Updated: 2027-01-02

## Current focus

CI (2027-01-02): the tests run in two parallel jobs for each Julia version, the lines of `files` in `.github/workflows/CI.yml`, with one report of the coverage; the benchmark suite has a row for each path and none of a few nanoseconds (D-024).

0.8.18 (2027-01-02, LocalRegistry), #152 (PR #154, D-023): `blsimpv` and `blkimpv` throw a `DomainError` for a price below its value at a volatility of zero, in place of returning 0. FinancialCalibrator needs the same check before its GPU kernel.

0.8.17 (2027-01-01, LocalRegistry), #146 (PR #149): the reverse rules of every function of `BranchFreeMath` take dual numbers too, for `Zygote.hessian`; the tests compare all of them with ForwardDiff. The Enzyme rules take a batch of any width: with 32 directions or more their result was not inferred, and Enzyme rejected them.

0.8.16 (2027-01-01, LocalRegistry and General), #143 (PR #145, D-022): `sincos`, `atan(y, x)` and the complex `exp`, `log`, `sqrt` and division in `BranchFreeMath`, for the
characteristic exponents of FinancialFFT, which uses them from its next version. ForwardDiff's duals have methods of their own. `test_args` of `Pkg.test` chooses the test files: the phone runs the suite in several processes.

0.8.15 (2026-12-29, LocalRegistry and General): #140 and the GPU tests of Enzyme inside kernels, the two items below.

Enzyme 0.13.240 (2026-12-29) compiles the prices and the Greeks inside a kernel with CUDA.jl 6.6 (EnzymeAD/Enzyme.jl#4154), and the implied volatility in `Float64`: `test/cuda/ad_suite.jl` marks them broken before it only.

#140 (2026-12-29, D-021): the second derivatives of `blsimpv` and `blkimpv` with ForwardDiff and Enzyme's forward mode, or Mooncake around
ForwardDiff, were wrong without an error: σ and vega of the values were constants for these back-ends. Fixed; Enzyme's reverse mode
around ForwardDiff works too.

Documentation (2026-12-28): the design shared by the packages, a Theory group (`black_scholes.md`, `implied_volatility_theory.md`), the calibration of `gpu.md` dropped (FinancialCalibrator.jl has it), Dates in the API page.

HyperDualNumbers 5 (2026-12-28), next to 4.2: it removes `hyper`, `eps1` and the other old names; the code has `Hyper`, `epsilon1`, `epsilon2` and `epsilon12`, which are in both.

0.8.14 (2026-12-28, LocalRegistry and General): HyperDualNumbers 5 and PR #138, the vectorized broadcasts of ForwardDiff's dual numbers take any tag, a symbol too (`dual_signature` spliced the tag into its code as a name).

0.8.13 (2026-12-28, LocalRegistry and General): #130, #133 and PR #129 below.

PR #129 (2026-12-28, D-019): `blsimpv` and `blkimpv` of numbers traced by Reactant take the branch-free solver. `test/reactant` on CUDA 107 of 107.

0.8.12 (2026-12-25, LocalRegistry), rcalxrc08/FinancialCalibrator.jl#100: `blsimpv` of nested dual numbers was inferred as `Any` on Julia 1.10, from the splat of the
`blimpv_impl` methods of the extensions and the recursion through `blimpv`. The GPU stopped, the CPU allocated. Arguments named, and nested dual numbers
go straight to `blimpv_first_order` (`blimpv_of_values`). The sensitivities of FinancialCalibrator on the GPU pass on Julia 1.10 with it.

#130 (2026-12-27, branch `claude/constants-list`): one list of the functions without a derivative for ChainRules, Enzyme and Mooncake
(`src/08_constants/`, D-020). The day counts are constants too: a `yearfrac` inside a Zygote gradient costs nothing more.

#133 (2026-12-28): with Enzyme's `set_runtime_activity` the rules of the vectorized broadcasts took a constant array for its own tangent: wrong forward
derivatives without an error, and the strikes of the caller changed by the reverse pass. The rules check for it (`constant_lane`).

Benchmarks on AirspeedVelocity.jl (2026-12-24, D-018, instead of D-013): a comment on every pull request compares the suite with master on x64, the arm64
tables are in the summary of its job; the same workflow in every package of the author.

0.8.11 (2026-12-23, LocalRegistry), PR #125: the mixed second derivatives of `blsimpv` and `blkimpv` with ForwardDiff nested in
ForwardDiff were wrong, without an error, where the arguments have different depths (D-017); found by FinancialCalibrator.jl#75.
GPU suite 106 passed, 12 broken, as on 0.8.10 (#121 waits for EnzymeAD/Enzyme.jl#4359).

0.8.10 (2026-12-22, LocalRegistry), #120: `innermost_value` under Enzyme (Julia 1.10 and 1.11) and `DifferentiationInterface.hessian` with Mooncake (D-016): the derivative went through
the value without an error; fixed, no `@test_broken` left in `test/numbers/primal_values.jl`. VibratoMonteCarlo
can drop its own copy. Not fixed for Enzyme inside a CUDA kernel (#121): reported as EnzymeAD/Enzyme.jl#4359.
The benchmark comment showed 1.00 everywhere on PR #120: right (the suite compiles to the same code) but no benchmark reached
`innermost_value`. The suite has one now (`innermost_value, 1000 score weights`), the comment says that the table of the
vectorized path is not a comparison with `master`, and `references/performance.md` says how to read it.

0.8.7 (2026-12-12): #108 (PR #109), Enzyme over ForwardDiff through the vectorized broadcasts of dual numbers without
runtime activity: the tuples of the arguments by generated code (`plain_arguments`, `materialized_all`,
`values_of_all`), no identity called on an array, and a fused argument by `Broadcast.materialize` inlined (Julia 1.10
and CI's 1.13.5 passed the `Broadcasted` to a call). FinancialCalibrator's Enzyme inner backends (`x`, `y`,
`conditions_backend`) then need none. Against 0.8.6 (local, every path: plain arrays, ForwardDiff, Enzyme, Zygote,
Mooncake): 0.97-1.04.

0.8.6 (2026-12-11): #106 (PR #107), Enzyme's batched forward mode over a whole broadcast in two passes for 2 or more
lanes (the values and the partials vectorized, then every lane's tangent in one loop); one lane keeps its single pass.
The forward rule, 0.8.5 / 0.8.6 (fresh processes, idle machine, 2026-12-12): `blsimpv` over 99 options with 4 lanes
83.2 / 38.8 μs, over 1000 with 4 lanes 834 / 352 μs and 12 lanes 1125 / 625 μs, `blsprice` over 1000 with 12 lanes
454 / 359 μs, one lane unchanged; FinancialCalibrator's Enzyme forward loss gradient on its broadcast loss (#61) 131 →
81 μs. (The first numbers of this entry came from a run partly in standby: replaced.)

0.8.5 (2026-12-11): #101 (PR #102, Enzyme's batched reverse in one pass), #100 (PR #103, ForwardDiff's duals on the
vectorized broadcasts), #94 (PR #104, D-015: `erfcx` of the scalar Let's Be Rational from `BranchFreeMath`, the
JLArrays 0.5 suite on Julia 1.10, the complex Newton at the rounding floor; no comparison with an `Irrational` in kernel
code, `references/gpu.md`). FinancialCalibrator's benchmark (99 DAX quotes) with FinancialClosedForms 0.1.4: Enzyme
`vol_errors` Jacobian 3.60 → 1.75 ms (0.8.3: 1.43), ForwardDiff Jacobians 13-36% faster; follow-up
rcalxrc08/FinancialCalibrator.jl#61 (its scalar-loop loss against the broadcast).

Vectorized broadcasts (D-012, #94 #95 #96, merged 2026-12-10 by #97, aab5733, released in 0.8.4): a
broadcast of `blsprice`, `blkprice`, `blsimpv` or `blkimpv` over Float32/Float64 CPU arrays checks every element in
one pass, then evaluates branch-free element functions (stage 06) built on `BranchFreeMath` (stage 00: `exp`, `log`,
`sqrt`, `cbrt`, `erfc`, `erfcx` in pure Julia, Remez fits in `fit.jl`) and on Let's Be Rational compiled a second time
with selects plus one Householder step shared by every branch (`financial_lets_be_rational_branch_free.jl`). 1000
strikes, Xeon AVX-512: `blsprice` 45.7 → 10.3 ns (Float32), 51.1 → 21.5 ns (Float64); `blsimpv` 203.6 → 55.5 ns,
255.6 → 168.4 ns. Scalar calls unchanged; invalid or borderline elements, other number types, AD numbers and GPU arrays
take the scalar broadcast. GPU arrays stay there: on an MX150 (`benchmark/gpu/branch_free.jl`, CUDA.jl 6.6.0) the
branch-free functions are slower (`blsimpv` 0.33-1.01×, `blsprice` 0.63-1.16×); oneAPI not measured. Checked locally on
the merge (i7-8550U, MX150): scalar calls bit-identical to master, FinancialCalibrator's suite passes with GPU, the CUDA
suite passes but Enzyme in kernels (CUDA.jl 6.6, EnzymeAD/Enzyme.jl#4154, below); FinancialClosedForms#3 to use the
broadcasts there.
Gradients (`benchmark/simd/gradients.jl`): rules of whole broadcasts compute values and partials in one vectorized
pass (Zygote through the stage-05 broadcast rules, Enzyme and Mooncake through `branch_free_broadcast`): 2.8–4.9×
faster than master in Float32, 1.2–2.7× in Float64, also fused into another broadcast (`blsimpv.(…) .- target`,
evaluated first); a nested broadcast as an argument element by element, at par or faster; the type of a broadcast
never depends on the values (`ElementFunction`: with a `Union`, Enzyme failed on a chained broadcast), and it is
returned instantiated (Enzyme's own rewrite of `materialize` would bypass the rules of whole broadcasts);
ForwardDiff and ReverseDiff unchanged. Checked on FinancialCalibrator's surfaces (99 DAX quotes, flags `K .>= F`):
one-dimensional broadcasts only (grids and matrices stay scalar, 3× slower with the branch-free functions), `BitArray`
flags copied to `Array{Bool}`, a SIMD check, `Vararg{Any, N}` in the `broadcasted` methods; on a 4-lane Xeon `blsimpv`
there is at par in Float64 and 2× faster in Float32. The assessment of FinancialCalibrator is a comment on #97.
The benchmarks run on x64 and arm64 runners and keep one comment on each pull request, edited on each push (D-013, same
branch): the arm64 column shows the broadcasts with 2 `Float64` lanes. First run (2026-12-10), smile of 1000 options
against master: arm64 (Neoverse N2, 128-bit NEON) `blsimpv` 0.55 in Float32 but 1.61 in Float64, its Zygote and
Mooncake gradients 1.54 and 1.31, so `Float64` needs a gate on narrow vectors before merging; x64 (AMD EPYC 9V45,
AVX-512) 0.13 and 0.31, gradients 0.31-0.33. Measuring
before the gate (user's choice): `FinancialToolbox.VECTORIZED_BROADCASTS` switches the vectorized path off, the
1000-option benchmarks have `"<input>, scalar path"` twins, a macOS arm64 runner joins, and the comment shows the
vectorized over the scalar path per runner. Their first run (cf9a397): `Float64` `blsimpv` 0.62 on x64 (EPYC 7763,
AVX2), 1.62 on arm64 (Neoverse N2), 1.12 on macOS arm64; `Float32` and the prices faster everywhere. So the gate
(D-014): on arm64, `blsimpv`/`blkimpv` broadcasts in `Float64` take the scalar path
(`FinancialToolbox.VECTORIZED_FLOAT64_SOLVER`, `Sys.ARCH !== :aarch64` by default); the next benchmark comment should
show them at about 1.0 there. #99: the rules of whole broadcasts
stored the values and all the partials (Mooncake gradient of the smile 7.44× the memory of master); they now keep the
values only and compute the partials again in the pullback, in one vectorized pass (a `@generated` loop with a
variable per sum, which Julia 1.10 vectorizes too; the Enzyme rules call it through a dynamic dispatch, since Enzyme's
own pipeline kept it scalar). Smile, Float64: Mooncake 118.21 → 31.92 KiB and 253 → 202 μs, Enzyme reverse 86.29 →
31.69 KiB, forward 70.52 → 15.91 KiB (`references/performance.md`); master's Mooncake is about 15.9 KiB, the rest is
the cotangent of the captured strikes: native Mooncake rules now write it into Mooncake's fdata, 31.92 → 16.16 KiB
(Float32 16.42 → 8.41), as master.
`test/reactant/` on 08ebf96 (CPU, Reactant 0.2.312): 101 pass, 1 broken (Enzyme forward mode on the traced solver,
EnzymeAD/Reactant.jl#3853).
CI on Julia 1.10 (AVX2 runner) then found the forward pass scalar: a bounds check left in the closure that writes the
tangents, out of the reach of the loop's `@inbounds`, 4-9× slower on 1.10 (1.13 vectorized it all the same); fixed, and
`test/core/vectorization.jl` checks that neither pass keeps a bounds check. The scalar Zygote gradient of `blsprice`
stayed at 1.18 on arm64 in three comments (1.00 on x64): `blprice_and_deltas`, split out of `blprice_and_sensitivities`
in this PR, was not inlined (a call returning a 5-tuple through memory); now `@inline`, the next comment tells.

A traced call/put flag under Reactant (#93, for FinancialCalibrator's out-of-the-money smiles): the flag is untyped in
every signature, `call_put_sign(::Bool)` checks it (D-011), merged d432f29, released 0.8.3 (2026-11-29). Before: 0.8.2
(`blsimpv` under Reactant #92, TaylorSeries `JetSpace` #91 #90).

## Active work

| Item | Branch | Issue | Next step |
|:--|:--|:--|:--|
| Vectorized broadcasts (D-012): stages 00 and 06, branch-free Let's Be Rational | `claude/compassionate-pascal-nj2lwh` | #94, #95, #96 | review (remaining tasks listed in the PR); check the benchmark comment after the `Float64` gate on arm64 (D-014) and #99 (memory of the rules of whole broadcasts); then run `benchmark/gpu/branch_free.jl` on CUDA and oneAPI to decide on GPU arrays |
| Traced call/put flag (D-011) | `master` (d432f29), 0.8.3 | #93 | done; FinancialMonteCarlo #91 and FinancialCalibrator's closed forms under Reactant next |
| `blsimpv` under Reactant through the branch-free solver (D-019) | `claude/inspiring-maxwell-yqy39z` | none | review; run `test/reactant` with `REACTANT_BACKEND=cuda` and the timing script of the pull request on a GPU, then update the times in `docs/src/gpu.md` |
| `blsimpv` under Reactant: Let's Be Rational through `@lbr_branch`/`householder_iterations`, traced by the extension; derivatives by the implicit function theorem (D-010) | `master` (9696a80), released 0.8.2 | #92 (closed) | done; the traced solver replaced by D-019 |

## Known issues

| Issue | Symptom | Workaround |
|:--|:--|:--|
| EnzymeAD/Reactant.jl#3850 (Reactant 0.2.309) | XLA's `erfc` up to ~500 ulp in the tail | in the traced prices and Greeks; the traced `blsimpv` has its own `erfc` and `erfcx` since D-019; documented in `docs/src/gpu.md` |
| EnzymeAD/Enzyme.jl#3962 | Enzyme custom rules miss CUDA device overrides: `blsimpv` not differentiable with Enzyme in kernels | `@test_broken` in `test/cuda/ad_suite.jl` |
| EnzymeAD/Enzyme.jl#4154 (CUDA.jl 6.6.0, Enzyme 0.13.221) | Enzyme in a CUDA kernel of any function that can throw (`blsprice`): `InvalidIRError`, call to `gpu_report_exception`; CUDA.jl 6.5.1 passes | `@test_broken` from CUDA.jl 6.6 in `test/cuda/ad_suite.jl` |
| EnzymeAD/Reactant.jl#3848 (Reactant 0.2.309) | barrier prices fail to link, `Symbols not found: [ ___chkstk_ms ]` | `@test_broken` on Windows in `test/reactant/runtests.jl`; Linux CPU and CUDA pass |
| JuliaDiff/ForwardDiff.jl#759 | ForwardDiff `gradient`/`jacobian` on GPU arrays | broadcast `ForwardDiff.derivative` |

## Enhancements

- GPU arrays in the vectorized broadcasts (D-012): one change in `use_branch_free` once `benchmark/gpu/branch_free.jl`
  shows a gain on CUDA and oneAPI (the branch-free functions compile where SpecialFunctions' `ccall`s do not, e.g.
  JLArrays/pocl).
- #85 other options with analytical prices under Black–Scholes (references for FinancialMonteCarlo).
- #84 Bachelier price and implied normal volatility.
- #81 share the forward-mode implied volatility of the extensions (`primal_value`).

## Working notes

- `NOTES_2026-11-15.md` (untracked, repo root) is the session note of #80; that work was pushed and released in 0.8.1,
  so the note is stale and can be deleted. `etc/new_logo.jl` and `test/oneapi/` are untracked experiments.

Notes of an active initiative live next to this file as `state/YYYY-MM-DD-<topic>.md`. When the initiative ends, move
what stays true into `references/` or `references/decisions.md` and delete the note.
