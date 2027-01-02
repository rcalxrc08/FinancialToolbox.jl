# Decisions

_Architecture decisions, oldest first. Append; a reversed decision gets a new entry that says "supersedes D-NNN"._
(Layer 3 reference.) Read before a refactor: a structure that looks accidental may be an entry here.

## D-001 Everything reduces to `blprice_impl`

- **Decision:** every price and Greek reduces to the undiscounted Black formula `blprice_impl(F, K, T, σ, FlagIsCall)`,
  which carries the closed-form `frule`/`rrule`.
- **Why:** one set of partials for every public function and backend.
- **Consequences:** `pricing.md`; a new closed form gets its partials there.
- **Status:** active

## D-002 Implied volatility derivatives by the implicit function theorem

- **Decision:** derivatives of `blimpv` never go through the solver: `blimpv_sensitivities` in every rule and extension.
- **Why:** the solver has branches and iterations; the implicit function theorem is exact and cheap.
- **Consequences:** `implied_volatility.md`, `autodiff.md`.
- **Status:** active

## D-003 (2026-11-07, 6c0b74e) Element types: Float32 in, Float32 out

- **Decision:** no `Float64` constants or buffers; `@irrational` constants; a test of the output type for every
  function, input position and number type.
- **Why:** type-stability checks did not catch a promotion to a well-defined wider type (#74).
- **Consequences:** `test/core/element_types.jl`; rule in `CLAUDE.md`.
- **Status:** active

## D-004 (2026-11-07) Broadcast rules through `value_and_partials`

- **Decision:** ChainRules rules for the broadcasts of `blsprice`, `blkprice`, `blsimpv`, `blkimpv` with one fused pass;
  ReverseDiff tape instructions written by hand on the same function.
- **Why:** Zygote reran a GPU broadcast once per argument with duals (5-8 times slower than the CPU); `ReverseDiff.@grad`
  gave wrong gradients from compiled tapes away from the recording point.
- **Consequences:** stage 05; `autodiff.md`.
- **Status:** active

## D-005 (2026-11-15, 90a53d4) Branch-free differentiable code, `muladd`, `square`/`cube`

- **Decision:** no `if` on flags or values in differentiable code; `muladd` for `a * b + c`; `square`/`cube` instead of
  powers.
- **Why:** Zygote ~20x slower on control flow (barrier gradient 55 μs vs 2.8 μs, #80; FluxML/Zygote.jl#1736, #1754);
  `x^2` 1.3-6x slower than the product on BigFloat and duals. Zygote 0.7.19 (2026-11-22) fixed #1754: re-measured in
  fresh processes, a ternary on a flag 18-21 → 2.8-2.9 μs against 3.2-3.4 μs for a select, two nested branches 30-43 →
  5.4-5.7 μs against 5.1-5.2 μs for `ifelse`. The Zygote reason for the rule is gone from 0.7.19 on; the rule is relaxed
  in D-009.
- **Consequences:** rules in `CLAUDE.md`, `conventions.md`.
- **Status:** active for `muladd` and `square`/`cube`; the branch-free part is superseded by D-009.

## D-006 (2026-11-15, 90a53d4; 0.8.1) Barrier options from `blsprice` and `blsbin`

- **Decision:** barriers by the reflection principle over existing pricers, no rules of their own.
- **Why:** every backend differentiates them through the code; one formula for calls and puts (#80).
- **Consequences:** `barriers.md`.
- **Status:** active

## D-007 (2026-11-18, 7da0fd5) Rely on TaylorDiff's own `erfc`

- **Decision:** drop the own `normcdf(::TaylorScalar)`; compat floor TaylorDiff 0.3.6.
- **Why:** upstream fixed `erfc` (JuliaDiff/TaylorDiff.jl#113): exact, Float32, no allocation, runs in kernels, faster.
- **Consequences:** `autodiff.md`, `dependencies.md`.
- **Status:** active

## D-008 (2026-11-22) Layered context (ICM)

- **Decision:** the repository context follows the Interpretable Context Methodology: `CLAUDE.md` (L0), `CONTEXT.md`
  routing (L1), stage contracts (L2), `references/` (L3), `state/` (L4); `test/context.jl` keeps it in sync (#89).
- **Why:** the same layout worked in FinancialCalibrator and VibratoMonteCarlo; a single `CLAUDE.md` loads everything
  for every task and drifts.
- **Consequences:** every source file belongs to a stage folder and its contract.
- **Status:** active

## D-009 (2026-11-22) Branches allowed in differentiable code (supersedes the branch-free part of D-005)

- **Decision:** `if` and ternaries on flags or values are allowed in differentiable code; selects (`call_put_sign`
  weights, `max`/`min`) remain where they make one formula, and in GPU kernels; a sign weight rather than `ifelse` on a
  scalar flag.
- **Why:** Zygote 0.7.19 fixed the `Vector{Any}` stacks of branch-only code (FluxML/Zygote.jl#1754): re-measured, a
  ternary on a flag 18-21 → 2.8-2.9 μs against 3.2-3.4 μs for a sign weight, nested branches as fast as nested `ifelse`;
  `ifelse` on a scalar flag stays ~4x a sign weight. Mooncake and Enzyme never cared.
- **Consequences:** the tests require Zygote 0.7.19; rule in `CLAUDE.md`, `conventions.md`.
- **Status:** active

## D-010 (2026-11-29) Let's Be Rational branches through `lbr_if`, traced by the Reactant extension

- **Decision:** every value branch of the solver is `@lbr_branch(cond, a, b)` (`lbr_if(cond, () -> a, () -> b)`, the
  closures `@inline`), every Householder loop `householder_iterations(step, s, N, tol)`; plain `if`/`while` for every
  number type with values. `FinancialToolboxReactantExt` overrides them for traced numbers (`Reactant.@trace if`, N steps
  that keep the converged value) and computes the derivatives of `blsimpv` by the implicit function theorem
  (`σ + (r - r̄)/vega` on a solve without derivatives). No ReactantCore dependency.
- **Why:** one solver for every backend instead of a second one for XLA (#92). Measured against `master` in one
  process: bit-identical on 2640 points (Float64, Float32, Float16, BigFloat), CPU and CUDA timings 0.987-1.005, every
  AD backend within the noise. Differentiating the traced solver took more than 25 minutes and 7 GB to compile; the
  implicit-function form ~30 s and matches 1/vega to 1e-14.
- **Consequences:** no `if`/`&&`/`while` on a value in the solver (`src/04_implied_volatility/CONTEXT.md`); XLA's
  special functions limit the traced accuracy (EnzymeAD/Reactant.jl#3850); Windows cannot link the traced solver
  (EnzymeAD/Reactant.jl#3848). The conditionals cost speed (CPU 1.8x slower than the concrete numbers per quote at
  10⁴; MX150 GPU 0.3 ms per quote); selects for both (2026-11-29, measured) are 6-16x faster on that GPU but
  1.4-4.8x slower on the CPU, rejected: choosing per backend at trace time is fragile.
- **Status:** the traced part is superseded by D-019 (the branch-free solver of D-012 for traced numbers);
  `@lbr_branch` and `householder_iterations` stay, since D-012 compiles the same source with selects

## D-011 (2026-11-29) The call/put flag is untyped, `call_put_sign(::Bool)` checks it

- **Decision:** no signature types the flag (`FlagIsCall = true`, public and internal); `call_put_sign(::Bool)` is its
  type check, and every function goes through it (the Greeks that ignore the flag and `blimpv` call it once). The AD
  rules keep `FlagIsCall::Bool`. The Reactant extension adds `call_put_sign(::TracedRNumber{Bool})`, a select, so a
  traced flag (one per strike) compiles; the price bound of `blimpv_impl` is a `check_positive`, skipped on traced values.
- **Why:** a flag per strike in a Reactant broadcast is a traced `Bool` (#93, for FinancialCalibrator's out-of-the-money
  smiles). Loosening the flag to `Number` was rejected (the check of the API is kept), and so were internal `*_impl`
  functions per public one (too many new functions). Measured against `master`: 7498 values bit-identical (every function
  with a flag, Float64, Float32, Float16, BigFloat, ComplexF64), a flag of another type still a `MethodError`.
- **Consequences:** a new function with a flag calls `call_put_sign` (directly or through `blprice_impl`); never
  `::Bool` on a flag outside `call_put_sign` and the AD rules.
- **Status:** active


## D-012 (2026-12-09) Vectorized broadcasts through branch-free element functions, CPU arrays only

- **Decision:** a broadcast of `blsprice`, `blkprice`, `blsimpv` or `blkimpv` whose arguments are numbers or CPU arrays
  of `Float32`/`Float64` (`Bool` flags and integers allowed) checks every element in one vectorized pass, then evaluates
  branch-free element functions (stage 06): the scalar formulas with `FinancialToolbox.BranchFreeMath` (`exp`, `log`,
  `sqrt`, `cbrt`, `erfc`, `erfcx` in pure Julia, a self-contained module) and Let's Be Rational compiled a second time
  with selects, plus one Householder step shared by every branch. An invalid or borderline element, another number type,
  a GPU array or an AD number: the broadcast of the scalar function, as before. Scalar calls are unchanged.
- **Why:** #94, #95, #96. LLVM vectorizes a broadcast only when no throw, no call and no branch is left in the loop:
  `blcheck` throws, Base `exp`/`log` branch, SpecialFunctions `erfc`/`erfcx` are `ccall`s and Let's Be Rational branches
  per option. Alternatives (2026-12-09): SLEEFPirates/LoopVectorization (no `erfc`, a scalar Float64 `exp`, and `@turbo`
  cannot reach a user's broadcast), `@fastmath` (scalar `exp`), Reactant/XLA (only large `blsprice` batches gain, 95 µs a
  call, `blsimpv` slower), GPU device libraries (not on the CPU): none vectorizes `erfc` or the solver, so the elementary
  functions are in-house, in a module that can move out or be replaced. A branch-free scalar call is about 3× slower
  (both sides of every select): broadcasts only. Measured (Xeon AVX-512, Julia 1.13.4, 1000 strikes): `blsprice` 45.7 →
  10.3 ns (Float32), 51.1 → 21.5 ns (Float64); `blsimpv` 203.6 → 55.5 ns, 255.6 → 168.4 ns; the implied volatility as
  accurate as the scalar one on a wide grid. GPU arrays were left out by choice: the GPU device libraries already have
  `exp`/`erfc`, and the selects of the solver must first be measured there (`benchmark/gpu/branch_free.jl`; D-010
  found selects 6-16× faster on an MX150 for the traced solver).
- **Consequences:** broadcasts and scalar calls differ by a few ulps. The checks keep a margin (normal and finite values,
  prices `16eps` below their bound), so that the fast path only takes elements the scalar function accepts; any other
  element sends the whole broadcast to the scalar path, whose errors are unchanged. Let's Be Rational must stay correct
  with both sides of every branch evaluated, and `lets_be_rational_shared_step` mirrors its branches. Gradients get
  rules of whole broadcasts, values and partials in one vectorized pass (2026-12-09): Zygote through the broadcast
  `rrule`s of stage 05 (`broadcast_value_and_partials.(f, …)`), Enzyme and Mooncake through `branch_free_broadcast`, the
  `materialize` of a vectorized broadcast; 2.8–4.9× faster than master in Float32, 1.2–2.7× in Float64, every backend
  and mode. A broadcast with a nested broadcast as an argument (`f.(2 .* σ)`) and an in-place one are differentiated
  element by element, through rules of the element
  functions; such a rule runs without SIMD, so it evaluates the scalar functions (the branch-free solver costs 3× the
  scalar one there; with it the gradients were 1.3–2.4× slower than master), at par with master or faster.
  `use_branch_free` is non-differentiable for every backend. Enabling GPU arrays is one line in `use_branch_free`.
  One-dimensional broadcasts only (2026-12-09, after FinancialCalibrator's surfaces): over a matrix or a grid (`K`
  against `T'`) the loop stays scalar and the branch-free functions cost 3× (824 ns an option for `blsimpv` instead of
  284), so the arrays must have the axes of the broadcast; a `BitArray` of flags (`K .>= F`) is copied to an `Array` of
  `Bool`, whose loads vectorize (with the `BitVector` 0.34× of master on 99 quotes); the check is a SIMD loop (a
  `mapreduce` over a `Broadcasted` cost 15-19 ns an option); the `broadcasted` methods take `Vararg{Any, N}`, which
  forces their specialization. The gain follows the width of the vectors: on a Xeon where LLVM uses 4 `Float64` lanes,
  `blsimpv` on 99 DAX quotes is at par with master in `Float64` and 1.9-2.0× faster in `Float32`. The type of a
  broadcast never depends on the values (2026-12-10, found on FinancialCalibrator's loss with Enzyme): the choice is a
  field of one element function (`ElementFunction(f, f_branch_free, vectorized)`), whose `copyto!`, `materialize` and
  `preprocess` run the loop of the chosen function; with a `Union` of two `Broadcasted` types, Enzyme failed on
  `σ = blsimpv.(…)` followed by `σ .- target` (`IllegalTypeAnalysisException`), which master differentiates. A broadcast
  fused into another one (`blsimpv.(…) .- target`) is evaluated first, into a temporary (about 1 μs on 99 quotes),
  vectorized and with the rules of whole broadcasts. The `broadcasted` methods return it instantiated: Enzyme rewrites
  the `materialize` of a concrete broadcast with `Nothing` axes into its own loop, element by element, which bypassed
  those rules (the `Union` had escaped the rewrite by not being concrete); its `materialize` is one call of
  `branch_free_broadcast(e::ElementFunction, …)`, the choice inside the function with rules. The rules of
  `branch_free_broadcast` store no partial (2026-12-10, #99): the array of tuples of the values and the partials, and a
  product per argument, made the Mooncake gradient of a smile 7.44× the memory of master; the pullback computes the
  partials at the values again (an implied volatility's from σ, without a solve), in one pass that writes the cotangents.
  It reads the values and the arguments after the rest of the function has run, so the Enzyme tape copies the returned
  values and the arguments Enzyme reports overwritten; Mooncake restores them itself. Enzyme compiles a rule and its
  callees with its own pipeline, where the loops did not vectorize (forward mode 7× slower): its rules call them through
  a dynamic dispatch, compiled by Julia. A batch of reverse passes (Enzyme's width, up to 16 in a
  DifferentiationInterface Jacobian) is one pass for all its lanes, the partials of an element computed once
  (`accumulate_lane_cotangents!`, 2026-12-11, #101): a pass and a dynamic dispatch per lane, each computing the partials
  again, took a reverse Jacobian through FinancialClosedForms 0.1.3 2.1× the time. The broadcast `rrule`s of stage 05
  (Zygote, GPU arrays) still store the partials.
- **Amended (2026-12-11, #100):** ForwardDiff's duals of `Float32`/`Float64` (one tag, one chunk; numbers, `Array`s and
  broadcasts fused into the call) take the branch-free functions too: a broadcast of other types goes to
  `other_broadcast`, which `FinancialToolboxForwardDiffExt` overloads; the values are checked as for plain numbers, then
  the values and the partials with respect to the inputs are computed in one vectorized pass and the duals in a second.
  ForwardDiff is FinancialCalibrator's default backend, and it gained nothing from #97 (the slowest backend downstream).
  The result is an `Array` whatever the values (an invalid element: the scalar broadcast of the duals, materialized).
  Nested duals stay on the scalar broadcast.
- **Status:** active

## D-013 (2026-12-10) Benchmarks on x64 and arm64, one comment on the pull request

- **Decision:** `benchmark.yml` runs the suite on three runners, `ubuntu-latest` (x64), `ubuntu-24.04-arm` (arm64)
  and `macos-latest` (Apple Silicon, from 2026-12-10), each comparing the commit with its baseline in one job. `benchmark/comparison.jl` writes each runner's minimum times
  and memory, and `benchmark/comment.jl` turns them into one table, a column per runner. A pull request from this
  repository gets one comment, edited on each push (found by its first line, `<!-- benchmark-comparison -->`). A pull
  request from a fork has a read-only token: the tables stay in the summaries of the jobs. A time is marked beyond 15%
  and memory beyond 1%.
- **Why:** BenchmarkCI's judgement was only in the log of the job, which nobody read. On PR #97 it showed the smile on an
  AMD EPYC (AVX2) and a Mooncake gradient with 7.44× the memory, both missed by the local measurements. The gain of the
  vectorized broadcasts follows the width of the vectors (D-012). x64 runners have 4 `Float64` lanes, arm64 ones have 2
  (128-bit NEON), which free x64 runners cannot show. Timings of a few ns on shared runners move by 5–10% between runs,
  so BenchmarkCI's 5% flagged noise.
- **Consequences:** ratios are only comparable within a run, since the runner's processor changes between runs (the
  comment names it). A benchmark new in the commit has no ratio, only its time. The comment job needs no package, only
  Julia and `gh`. From 2026-12-22 (#98) `benchmark/judge.jl` calls PkgBenchmark, which BenchmarkCI wrapped, on Julia 1:
  BenchmarkCI 0.1.9 failed on Julia 1.12 and later, and on ARM without a redefinition of its `cpu_info`. The times before and
  after it are of two versions of Julia. The first run (2026-12-10) found `Float64` `blsimpv` 1.61× slower than master on arm64.
  So the 1000-option benchmarks were doubled with `"<input>, scalar path"` (`FinancialToolbox.VECTORIZED_BROADCASTS[]`
  off during the samples), and the comment shows the vectorized path over the scalar one per runner, so that the gate of
  the vectorized path on narrow vectors is decided from measurements on each kind of processor.
- **Status:** superseded by D-018 (AirspeedVelocity.jl); the `"<input>, scalar path"` benchmarks stay

## D-014 (2026-12-10) `Float64` implied volatilities take the scalar path on arm64

- **Decision:** a broadcast of `blsimpv` or `blkimpv` whose inputs promote to `Float64` takes the scalar path on arm64
  (`FinancialToolbox.VECTORIZED_FLOAT64_SOLVER`, a `Ref{Bool}`, `Sys.ARCH !== :aarch64` by default, read in
  `use_branch_free` after `VECTORIZED_BROADCASTS`). `Float32` implied volatilities and the prices keep the vectorized
  path everywhere.
- **Why:** measured first (user's choice), on the CI runners of PR #97 (2026-12-10), a smile of 1000 options and a strip
  of 1000 strikes, the vectorized path over the scalar one in the same job (D-013): `blsimpv` in `Float64` 0.62 on an
  AMD EPYC 7763 (AVX2, 4 lanes), 1.62 on a Neoverse N2 (128-bit NEON, 2 lanes), 1.12 on Apple Silicon; its Zygote and
  Mooncake gradients 0.58-0.59, 1.47-1.48, 0.95-1.03. In `Float32` `blsimpv` 0.22, 0.54, 0.37; `blsprice` in `Float64`
  0.36, 0.65, 0.52, its gradients 0.34-0.73. The solver evaluates both sides of every branch of Let's Be Rational,
  about 3× the work of the scalar one, which 2 lanes do not repay; the prices have no such branches.
- **Measured again (2027-01-01):** on a phone, Cortex-A78, 2 lanes (`benchmark/simd/paths.jl`, 100 and 1000 options, vectorized over scalar). `blsimpv` in `Float64`: 1.33-1.35
  near the money, 1.07-1.09 on a wide smile, 0.96 far in the wings, where the scalar solver takes its slower branches; its Zygote gradients 1.12-1.18, 0.94-0.96, 0.83-0.84.
  `Float32`: 0.42-0.62, gradients 0.38-0.58. `blsprice`: 0.45-0.71 in `Float64`, 0.23-0.27 in `Float32`, gradients 0.30-0.81. The decision stays: the scalar path wins where
  most quotes are, and loses little elsewhere.
- **Consequences:** the gate is known from the types and the architecture: no cost per element. x86 processors without
  AVX (2 `Float64` lanes) would need the same gate but are not detected; an arm64 processor whose vectors LLVM makes
  wider (SVE) is gated too, until measured. The tests force the vectorized path (`test/setup.jl`), so that arm64
  machines test it too, and test the gate by setting the switch. On arm64 runners the benchmark comment shows the
  `Float64` smile at about 1.0 over the scalar path.
- **Status:** active

## D-015 (2026-12-11) The scalar Let's Be Rational takes `erfcx` from `BranchFreeMath`

- **Decision:** for `Float32` and `Float64`, the scalar solver's `erfcx` is `BranchFreeMath`'s polynomial
  (`erfcx_nonnegative` for x ≥ 0, a branch on the sign; `BranchFreeMath.erfcx` below); SpecialFunctions' for the other
  types (`financial_lets_be_rational_control.jl`). `erfc`, `erf` and `erfinv` stay SpecialFunctions'.
- **Why:** #94. SpecialFunctions' `erfcx` is a `ccall` into openspecfun, which no generic GPU kernel compiles: JLArrays
  0.5 runs broadcasts as kernels through POCL, where `blsimpv` and `blkimpv` failed (`unsupported use of a non-constant
  global (OpenSpecFun_jll.libopenspecfun)`); CUDA.jl overrides `erfcx` with its device library, so CUDA worked. POCL
  resolves `erfc` from libm by name, so pricing compiled. Measured (i7-8550U, MX150, CUDA.jl 6.6): scalar `blsimpv`
  369-376 ns against 375-378 (`Float32`), 481 against 465-472 (`Float64`, +3%; without the branch on the sign +8%);
  over 200 000 random options the implied volatility differs from master's by at most 3.6 ulp (`Float32`) and 7 ulp
  (`Float64`), with the same errors against the volatility of the price at the 99th and 99.9th percentiles; CUDA
  broadcasts of 10⁴ and 10⁶ options at par within the noise of the MX150 (±12% between runs).
- **Measured again (2027-01-01):** on a phone, Cortex-A78 (`benchmark/simd/scalar_erfcx.jl`), scalar `blsimpv` with `BranchFreeMath`'s `erfcx` against SpecialFunctions': 429 ns against 421 in `Float32`, 577 against
  523 in `Float64` (+10%; the `erfcx` alone 31 ns against 18). The decision stays: one solver for the CPU and the GPU.
- **Consequences:** the JLArrays suite passes with JLArrays 0.5 (test compat `0.2, 0.3, 0.4, 0.5`). The implied
  volatility of a scalar call differs from 0.8.4's by a few ulps. That moved the start of the complex Newton (complex
  step) by an ulp, and in `Float32` with a complex rate its steps then cycled at ~1.3e-6 relative, above the tolerance of
  8 eps (the rounding of the price, ~10 ulp): the iteration also stops when a step no longer shrinks, within √eps. On
  Julia 1.10 the kernel then failed on `abs(u) < Φ1_minus_half` (`inverse_norm_cdf`): a comparison with an `Irrational`
  converts it with a rounding mode, through BigFloat at run time; the bound is `Φ1_minus_half * one(u)`, in both solvers.
- **Status:** active

## D-016 (2026-12-22) The value of a float stops the derivative through a call that is never inlined

- **Decision:** where Enzyme or Mooncake differentiate plain floats (`PrimalValues.differentiates_floats`, a constant for
  the compiler: `within_autodiff()` for Enzyme, an overlay for Mooncake), `innermost_value` of a float is
  `detached_value`: `@noinline`, an xor with a zero read at run time, with the zero-derivative rule in each extension.
  `primal_value` too under Enzyme, not under Mooncake, where its second order is that of nested dual numbers.
- **Why:** a rule on an identity is lost once the identity is inlined, without an error: `innermost_value(x) * x` had the
  derivative 4 instead of 2 at 2 with Enzyme on Julia 1.10 and 1.11 (known on 1.10 only, a `@test_broken`; CI does not run
  1.11), and the Hessians of `DifferentiationInterface.hessian` with Mooncake were wrong on every Julia: it differentiates
  Mooncake's gradient. Mooncake's own (`prepare_hessian_cache`) were right already (0.8.9, Julia 1.13.5; this entry blamed
  Mooncake at first). Found by VibratoMonteCarlo (#96, #97 there), whose
  score weights are `exp(x - innermost_value(x))`. A `@noinline` identity and `Base.inferencebarrier` are not enough for
  Enzyme.
- **Consequences:** plain calls compile to the same code; a call that Enzyme differentiates costs about 5 ns more on Julia
  1.13 (`references/performance.md`), where its first derivative was right already, the price of not depending on what the
  compiler inlines; `innermost_value` of a `Complex` takes its parts one by one. Not
  fixed inside a CUDA kernel, where `within_autodiff()` is false (#121, EnzymeAD/Enzyme.jl#4359, `references/autodiff.md`); the GPU suite passes as on `master`.
- **Status:** active

## D-017 (2026-12-22) The implied volatility of nested dual numbers takes the same level from every argument

- **Decision:** `blimpv_first_order` solves on its arguments without the outermost level of the four together: an argument
  whose type is already within that of the values keeps its derivatives (`value_in`).
- **Why:** `primal_value` of each argument took the outer level from an argument that had no inner one. In the derivative in
  σ of a derivative in S0 the price has both levels and S0 the outer one: the solver and vega then saw a constant S0,
  and the mixed second derivative was wrong without an error (0.0183 for 0.0002; up to 300 times over the pairs of
  inputs). First derivatives, and second derivatives in the same inputs (a Hessian, all the arguments duals of both
  levels), were right. Found by FinancialCalibrator.jl#75, whose conditions are differentiated in the market and in the
  parameters.
- **Consequences:** known from the types: no cost for duals of one level.
- **Status:** active


## D-018 (2026-12-24) The benchmarks run with AirspeedVelocity.jl

- **Decision:** `benchmark/benchmarks.jl` defines `SUITE`, and AirspeedVelocity.jl's GitHub action compares it with the default branch on every
  pull request, in one comment. The same layout and the same workflow file in every package of the author. The scripts whose numbers are in the
  docs or in the references stay in `benchmark/`, run by hand.
- **Why:** the packages had five runners of their own; the one here (D-013) was the longest, about 350 lines around PkgBenchmark for one comment with three runners. An established library replaces them (the author's choice, 2026-12-24).
- **Consequences:** the comment shows x64, the summary of the arm64 job its own tables; no macOS runner (0.71-1.49 on unchanged code, often missing for lack of capacity). The table
  of the vectorized over the scalar path is gone: its pairs are two rows of the same table. The suite tunes itself at each run (no `tune.json`). Each version is measured once, in one process, on a shared runner, so a ratio beyond 20% is measured again in
  alternating processes before it is believed (rcalxrc08/FinancialFFT.jl#162). No timings on the pushes to the default branch.
- **Alternatives:** a package of the author with alternating processes (one more repository); identical scripts copied in every package.
- **Status:** active

## D-019 (2026-12-27) Numbers traced by Reactant take the branch-free Let's Be Rational

- **Decision:** `blimpv_impl(::Type{<:TracedRNumber})` calls `LetsBeRationalBranchFree.blimpv`, the solver of the
  vectorized broadcasts (D-012), whose selects are now traced too, with `erfc` and `erfcx` from the polynomial of
  `BranchFreeMath` (plain products, no `fma` correction). σ and `1/vega` are behind optimization barriers. The traced
  `lbr_if` (`@trace if`) and `householder_iterations` of D-010 are gone.
- **Why:** a branch on a traced value is a conditional per quote, which XLA does not vectorize: a loss through `blsimpv`
  compiled to 216 conditionals, now to none. D-010 had rejected selects as slower on the CPU, but over the reference
  solver, where every branch has its own Householder steps; the branch-free one shares one step between them (D-012,
  ten days later). Without the barriers XLA cut the gradient of FinancialCalibrator's mixture loss into 430
  kernels instead of 320 (169 instead of 62 with every maturity in one broadcast), and it was slower than with the
  conditionals. Times on a shared 4-core Linux machine (Reactant 0.2.325), as an indication only: `blsimpv` on 100, 10³, 10⁴ and 10⁵ quotes in Float64 205 → 89 μs, 1.55 → 0.24 ms, 15.4 → 2.4 ms and
  149 → 19.5 ms (concrete numbers 19 μs, 0.2, 2 and 19 ms); in Float32 176 → 60 μs, 1.13 → 0.17 ms, 10.7 → 1.5 ms and
  107 → 12 ms (concrete 8 μs, 0.06, 0.7 and 6.4 ms); compilation 10-17 s → 1-3 s. Accuracy against the concrete solver
  on the grid of `test/reactant`: 1.2e-15 (Float64) and 9.3e-7 (Float32).
- **Consequences:** the accuracy no longer depends on XLA's `erfcx` (EnzymeAD/Reactant.jl#3850), only on its `erfc` in
  the price of the correction. Enzyme's forward mode works (EnzymeAD/Reactant.jl#3853 needed `@trace if`). Outside the
  bounds of the price the results are those of before (0 or `NaN`), and traced `Float16` still does not compile.
  Concrete numbers are not touched: the LLVM code of `blsimpv` and `blsprice` is the same with and without the change, Reactant loaded or not.
  On the CPU a call costs about 30 μs for one quote and 90 μs for 100 (concrete 1 and 19 μs): for small surfaces the
  concrete numbers stay faster.
  On an MX150 (2026-12-28, two processes per version): `blsimpv` on 100 quotes 22.4 → 3.0 ms, on 10⁴ quotes 2676 → 41 ms, the gradients the same; compilation 91-224 s → 29-46 s.
- **Status:** active

## Search visibility (2026-12-02)

The docs set `canonical` to https://rcalxrc08.github.io/FinancialToolbox.jl/, so the versioned and unversioned copies of a page count as one for search
engines, and `CITATION.cff` gives GitHub and Zenodo the citation metadata; the GitHub description, homepage and topics
were set at the same time.

## D-020 (2026-12-27, #130) One list of the functions without a derivative

- **Decision:** `CONSTANTS` in `src/08_constants/constants.jl` (included last) names every function without a derivative
  with respect to any argument, for any number type. The extensions of Enzyme and Mooncake define their rules in a loop
  over it. What a back-end leaves out is in `NOT_CHAINRULES`, `NOT_ENZYME` and `NOT_MOONCAKE`, with the reason. The
  `@non_differentiable` of ChainRules stays next to each function, and `test/ad/constants.jl` compares the marks, the list
  and the rules. The same as FinancialFFT.jl (D-027 there).
- **Why:** ChainRules, Enzyme and Mooncake do not read each other's marks, and nothing said which differences were meant.
- **New constants:** `yearfrac`, `daysact` and `fromExcelNumberToDate`, which Zygote differentiated: the gradient of a
  price whose maturity is a `yearfrac` took 1.0 μs (basis 1) or 2.5 μs (basis 0), now 0.12 μs, as with a number.
  `check_implied_volatility`, in place of an `ignore_derivatives` block. `default_xtol` for Enzyme and Mooncake, at par;
  it takes the function (`blsimpv` or `blkimpv`) instead of its tolerance, a number that it returned.
- **Not for Enzyme:** the checks and `call_put_sign`. It finds them constant by itself, and a rule keeps a call of each:
  `blsdownout` 556 → 823 ns in reverse mode, 434 → 533 ns in forward mode (Julia 1.13.4). Nor the day counts, at par.
- **Mooncake:** the rules of the checks are now for both modes and any arguments (`@zero_derivative`, `Vararg`).
- **Rejected:** the weights of the barrier options (`call_put_sign` minus one, halved) as constants: no gain with any back-end.
  `domain_value` is not a constant: it returns dual numbers with their derivatives.
- **Status:** active

## D-021 (2026-12-29, #140) The implied volatility removes a level of derivatives that is not a constant

- **Decision:** `PrimalValues.lower_level` returns what `primal_value` does, without a rule in any back-end, and the solvers of the dual
  numbers and of the series start from it (`value_in`, `blimpv_impl`). `primal_value` stays in `CONSTANTS`: it is for a number
  that must not have a derivative (a grid, a stopping test).
- **Why:** `blimpv_first_order` returns σ + (price - blprice(σ)) / vega, with σ and vega of the values. With `primal_value` they were
  constants for Enzyme and Mooncake, and the second derivative of a back-end with dual numbers was wrong without an error: 0 instead of
  8.4e-6 in the price, 0.138 instead of 0 for the volatility of the price of a volatility. Enzyme's forward mode inside and around
  ForwardDiff, and Mooncake around ForwardDiff; right where the compiler had inlined `primal_value` before Enzyme read
  its rule, which hid it from the tests on some machines. First derivatives, nested ForwardDiff, Zygote and the vectorized broadcasts were right.
- **With it:** the rules of Enzyme for a constant result accept plain numbers only (`PlainArg`): with any argument Enzyme took the dual numbers
  for ruled, and its reverse mode around ForwardDiff stopped with a `MethodError`.
- **Consequences:** a new number type whose implied volatility is solved on the values adds a `lower_level` method.
- **Status:** active

## D-022 (2027-01-01, #143) The complex functions of the characteristic exponents are in `BranchFreeMath`

- **Decision:** `sincos`, `atan(y, x)`, and `exp`, `log`, `sqrt` and `divide` of complex numbers of `Float32` and `Float64`, in the style of the
  other functions (D-012), with the exact derivatives for ChainRules, Enzyme and Mooncake. Not SLEEFPirates.jl.
- **Why:** FinancialFFT evaluates the exponents of its models in broadcasts of these functions, and Base's branch and compute `Float32` in
  `Float64`. One function alone gains nothing, since the others keep the loop scalar; with all of them whole prices are 1.5 to 4.4 times faster on a surface
  (FinancialFFT 0.11.13, i7-8550U, #143). In a broadcast, per number, Base against these (`Float32`, `Float64`): `exp` 24.4 → 2.9 ns, 32.8 → 9.3; `log` 48.2 → 5.3,
  61.5 → 11.8; `sqrt` 24.3 → 2.3, 29.9 → 5.7; division 9.4 → 1.4, 13.5 → 3.4; `sincos` 15.4 → 1.7, 21.1 → 3.6; `atan` 20.6 → 2.3, 18.3 → 5.7.
- **SLEEFPirates.jl:** its `sincos_fast` is slower (1.9 and 7.5 ns against 1.6 and 4.0 in the same test), it has no complex functions, and it adds 15 to 23 packages.
- **Scaling:** the arguments are multiplied by a power of two from the exponent bits of the larger component, so that no square overflows or loses digits. Next to the unit
  circle the logarithm takes |z|² - 1 as (hi - 1)(hi + 1) + lo². Both cost little, and the errors are those of Base.
- **Range of `sincos`:** up to 1e6 in `Float32` and 1e14 in `Float64`, `NaN` above: there the nearest multiple of π/2 is no longer the right one, and the result
  would be wrong without an error (18 ulp at 6e6 in `Float32`).
- **Derivatives:** never through the code: the multiple of π/2 comes from a rounding trick that Enzyme, Mooncake and Zygote take as proportional to x, which gives a derivative of 0.
- **ForwardDiff:** methods for the duals of `Float32` and `Float64` in the extension. In a broadcast, against Base's formulas on duals: 1.5 to 5.6 times faster with 3 partials, 1.2 to 3.4 with 10, where `sincos` in `Float32` is the same
  (and 15% slower with 12: the loop no longer vectorizes, and most of the time is the copy of the partials). On the branch cut of `sqrt` and `log` they stay on the side of the plain numbers; Base's look at the sign of the first partial.
- **Consequences:** for loops and broadcasts of arrays only, one call costs more than one of Base. Other number types, traced numbers and nested duals included, take Base's functions.
- **Status:** active

## D-023 (2027-01-02, #152) A price below its lower bound is a `DomainError`

- **Decision:** `blsimpv` and `blkimpv` check the lower bound of the price, its value for a volatility of zero, as they check the upper one. Before,
  the result was a volatility of 0 without an error. The user's choice.
- **Margin:** 16 eps of the spot (call) or the strike (put). By rounding `blsprice` is below its own bound for 7 to 10% of random options with many small volatilities,
  by up to 3 eps, and 6 with `r T = 5`; within the margin the volatility is 0. The vectorized broadcasts take the scalar path from half of it.
- **Derivatives:** the check is in `check_implied_volatility`, a constant for every back-end (`CHECKS`).
- **Consequences:** a broadcast with one such quote stops. On CUDA an error inside a kernel is a `KernelException`: FinancialCalibrator checks the bounds before.
  A `Float32` price of an option deep in the money, passed with `Float64` inputs, can be below the bound by its own rounding.
- **Status:** active

## D-024 (2027-01-02) The benchmark suite has a row for each path, and none of a few nanoseconds

- **Decision:** a scalar function is timed on 1000 options one by one, a gradient on one call for each back-end, Enzyme and ForwardDiff included. New: implied volatilities in the money, ForwardDiff's numbers in the broadcasts, the functions of `BranchFreeMath`, which
  FinancialFFT and FinancialMonteCarlo call in their loops. Gone: `Float16`, and each broadcast again with the vectorization off.
- **Why:** 37 of the 47 rows always moved together on the past pull requests, and single calls of 20 to 30 ns moved by 15% without a change in the code. A change of `BranchFreeMath` was not measured at all.
- **Status:** active
