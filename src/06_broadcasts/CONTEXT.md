# Stage 06: vectorized broadcasts

One-dimensional broadcasts of `blsprice`, `blkprice`, `blsimpv` and `blkimpv` over `Float32` and `Float64` on the CPU
evaluate branch-free element functions that vectorize, after one pass that checks every element (#95, D-012). Scalar calls are
unchanged.

## Inputs

| Load | Why |
|:--|:--|
| `financial_broadcasts.jl` | the element functions (`blsprice_branch_free`, …), their checks (`blsprice_valid`, …, `clearly_positive`, `clearly_below`), `branch_free_argument`, `branch_free_types`, `use_branch_free`, `all_valid`, `plain_argument`, `ElementFunction` and the `copyto!`/`materialize`/`preprocess` of its broadcasts, the `Broadcast.broadcasted` methods, `other_broadcast` (the hook for other number types); the rules of whole broadcasts: the value-and-partials element functions (`blsprice_value_and_partials_branch_free`, …) and the partials given the value (`blsprice_partials_branch_free`, …), `branch_free_broadcast` (the `materialize` of a vectorized broadcast), its single passes (`accumulate_cotangents!` and its loop `cotangents_in_one_pass!`, `broadcast_values_and_tangents` and its loop `values_and_tangents`) and its `rrule`/`frule` |
| `references/decisions.md` | D-012: why a broadcast fast path, why CPU arrays only |
| `references/performance.md` | the timings, what keeps a loop scalar |
| `references/autodiff.md` | which backends reach the branch-free functions and with which rules |

## Process

- `Broadcast.broadcasted(::typeof(f), arg1, arg2, args::Vararg{Any, N}) where {N}` (more specific than Base's generic
  methods: no ambiguity) takes the arguments as Base does (`broadcastable`), a `BitArray` as an `Array` of `Bool`
  (`plain_argument`: a `BitArray` load keeps the loop scalar). When the style is `DefaultArrayStyle{1}` and every
  argument is a number or an array of `Float32`, `Float64`, `Bool` or a bit integer (nested broadcasts by their element
  type; `branch_free_types`, known from the types), the element function is an `ElementFunction(f, f_branch_free,
  vectorized)`, `vectorized` when every array has the axes of the broadcast and every element is valid (`all_valid`, one
  SIMD pass): the branch-free element function then, otherwise the scalar one, which throws its errors as before; any
  other broadcast goes to `other_broadcast(style, f, f_branch_free, f_valid, args)`, the broadcast of the scalar
  function, which an extension may overload for its numbers: `FinancialToolboxForwardDiffExt` vectorizes ForwardDiff's
  duals of `Float32`/`Float64` of one tag and chunk (#100, `references/autodiff.md`). One type of broadcast whatever the values: with a `Union` of two
  `Broadcasted` there, Enzyme failed on a broadcast whose result feeds another one (`σ = blsimpv.(…)`, then
  `σ .- target`: `IllegalTypeAnalysisException`). Its loops run the chosen function itself: `copyto!` (in place, no
  allocation), `materialize` (below) and `preprocess`, which Base's `copyto!` applies to a broadcast fused into another
  one (`blsimpv.(…) .- target`): it is evaluated first, into a temporary, vectorized, and keeps the rules of whole
  broadcasts; a call of the `ElementFunction` (a lazy broadcast, `sum(Broadcast.instantiate(bc))`) evaluates the chosen
  function one element at a time. The broadcast is returned instantiated (its axes, not `Nothing`): Enzyme rewrites the
  `materialize` of a concrete `Broadcasted` with `Nothing` axes into its own element-by-element loop
  (`OverrideBCMaterialize`), which bypassed the rules of whole broadcasts. Only a one-dimensional loop over arrays with its axes
  vectorizes: over a matrix, a grid (`K` against `T'`), a vector of length 1 extruded or numbers only it stays scalar,
  where the branch-free functions cost 3× the scalar ones. `Vararg{Any, N}` forces the specialization, which Julia may
  widen to `Vararg{Any}` (an untyped body, 7 μs instead of 0.5 on 99 quotes with five arrays); `@inline`, so that the
  tuple of the arguments (constant and active arrays together, new with a `BitArray`) is not returned from a call, where
  Enzyme on Julia 1.10 asks for runtime activity. The tuple is built by generated code (`plain_arguments`), with no call
  per argument: Enzyme over ForwardDiff compiled `broadcastable` apart, which returned a constant array into the tuple
  next to the duals (runtime activity, #108). A `mapreduce` over a
  `Broadcasted` does not vectorize (15-19 ns an option for the check instead of 2-5).
- The checks are those of the scalar functions with a margin, computed with the branch-free functions:
  `clearly_positive` (normal and finite) and a price below its bound by `16eps`, so that the scalar function would
  accept every element too. NaN, Inf, subnormal and borderline elements take the scalar broadcast; a flag, `xtol` or
  `n_iter_max` of another type gives the scalar `MethodError`.
- The element functions are the scalar formulas with `BranchFreeMath` and the branch-free Let's Be Rational
  (`blprice_impl_branch_free`, stage 02; `blimpv_branch_free`, stage 04), `@inline`, no check. Their rules are those of
  the scalar functions, value included (a rule runs one element at a time, without SIMD: the scalar solver is 3× cheaper
  there); `use_branch_free` is non-differentiable (`@non_differentiable`, `@zero_adjoint` for Mooncake, `inactive` for
  Enzyme, which would otherwise compile the check again with the elementary functions out of line).
- Rules of whole broadcasts, so that gradients vectorize too: the value-and-partials element functions are
  `value_and_partials` of stage 05 with the branch-free functions (`blprice_and_sensitivities_branch_free`, stage 02;
  `blimpv_sensitivities_branch_free`, stage 04), flat tuples as `broadcast_value_and_partials`. Zygote: the broadcast
  `rrule`s of stage 05 evaluate `broadcast_value_and_partials.(f, args...)`, which takes them through the same check
  (`Broadcast.broadcasted(::typeof(broadcast_value_and_partials), ::typeof(f), …)`). Enzyme and Mooncake: the
  `materialize` of a broadcast of an `ElementFunction` over numbers and `Array`s, top-level or fused into another one
  (through `preprocess`), is one call of `branch_free_broadcast(e::ElementFunction, args...)` whatever the choice (the
  branch on it inside the function with rules, which Enzyme never differentiates; `@inline`, so that the arguments,
  constant and active arrays together, are never in a broadcast passed by reference, where Enzyme asks for runtime
  activity); it takes the scalar functions, with their errors, for an invalid element. Its rules (`rrule`/`frule` here,
  native `rrule!!`/`frule!!` for Mooncake, `forward`/`augmented_primal`/`reverse` in the Enzyme extension) store no
  partial (#99: the array of tuples of the values and the partials, and a product per argument, were 7.44× the memory
  of master): the forward pass computes the values only; the pullback computes the partials at the values again
  (`partials_branch_free`; those of an implied volatility from σ, without a solve, by the implicit function theorem),
  times the cotangent, in one `@simd` pass that writes the cotangent of each array argument and sums those of the
  numbers (`accumulate_cotangents!`, the one-lane case of `accumulate_lane_cotangents!`, which serves a batch of reverse
  passes, Enzyme's width, in the same pass, the partials of an element computed once for all the lanes, #101; its loop,
  `cotangents_in_one_pass!`, is `@generated` with a variable per sum and lane: a
  tuple of sums carried by the loop kept it scalar on Julia 1.10, and so did a sum per array argument or the other
  branch in the same function on 1.13); forward mode writes the values and the tangents in one pass for one lane, in two
  for more (Enzyme's batched forward mode: the values and the partials as tuples, then the tangent of each lane; one
  pass with 4 lanes did not vectorize, #106) (`broadcast_values_and_tangents`; the closure that writes each tangent has an `@inbounds` of its own, out of the reach
  of the loop's: the bounds check left there kept the loop scalar on Julia 1.10, 4-9× slower). The partials are those of
  the path the broadcast took: branch-free when vectorized, otherwise the scalar ones of stage 05 (`broadcast_partials`). With an argument of length 1 broadcast along
  the vector, or empty arrays, the partials are an array, summed for that argument. The pullback reads the values and the
  arguments: Mooncake restores what the function changed in place before it runs; the Enzyme tape copies the values when
  they are returned and the arrays Enzyme reports overwritten (`overwritten(config)`). The Enzyme rules call the single
  passes through a dynamic dispatch (`natively`): Enzyme compiles a rule and its callees with its own pipeline, where
  they did not vectorize (forward mode 7× slower). A broadcast with another one as an argument (`f.(2 .* σ)`, through
  Base's `materialize` of the broadcast with `Nothing` axes, which Enzyme rewrites into its own loop) or written in place
  (`out .= f.(…)`) is differentiated element by element, with the rules above. A new function with a vectorized
  broadcast gets its value-and-partials element function here.
- Gradients: `benchmark/simd/gradients.jl` times Zygote, Enzyme and Mooncake on the broadcast as it is, element by
  element and on the scalar broadcast in one process (`references/performance.md`); a change to the rules is checked
  there.
- Enabling GPU arrays is one change in `use_branch_free` (D-012): measure `benchmark/gpu/branch_free.jl` first.
- `VECTORIZED_BROADCASTS` (a `Ref{Bool}`, `true` by default, not exported) switches the vectorized path off: every
  broadcast takes the scalar functions and their partials, as an invalid element does. It is read once per broadcast, in
  `use_branch_free`, after the checks of the types. The benchmarks `"<input>, scalar path"` set it off during their
  samples, so that each CI runner times both paths (D-018).
- `VECTORIZED_FLOAT64_SOLVER` (a `Ref{Bool}`, `Sys.ARCH !== :aarch64` by default, not exported): off, a broadcast of
  `blsimpv` or `blkimpv` whose inputs promote to `Float64` (`float64_solver`, from the types; not the flag, `xtol` or
  `n_iter_max`) takes the scalar path. Measured on the CI runners first (D-014): with 2 `Float64` lanes the vectorized
  solver took 1.62× the scalar path (Neoverse N2) and 1.12× (Apple Silicon), against 0.62× on x64 with AVX2; the prices
  and `Float32` gain everywhere. Read after `VECTORIZED_BROADCASTS`; `test/setup.jl` turns it on, so that every machine
  tests the vectorized path.

## Outputs

Faster broadcasts of the four functions and of their gradients (Zygote, Enzyme, Mooncake), within a few ulps of the
scalar calls. Checked by `test/core/broadcasts.jl`
(which path, values against the scalar calls, errors, borderline elements, the wide-grid accuracy of the implied
volatility, allocations, the values and partials against the scalar ones, the scalar paths), `test/core/vectorization.jl`
(vectors in the LLVM code, without coverage or forced bounds checks, the single passes of the rules included, which
keep no bounds check),
`test/ad/enzyme.jl` and `test/ad/mooncake.jl` (the rules found, a nested broadcast, the implied volatilities fed to
another broadcast, chained and fused, a grid, an argument of length 1, the values changed in place and an argument
overwritten before the pullback), the rules of whole broadcasts against the scalar partials and their memory
(`test/core/broadcasts.jl`), `test/ad/broadcast_rules.jl` (Zygote, Float32 and Float64, an invalid
element, fused with a `BitVector` of flags), the benchmark suite (the groups `blsimpv, smile of 1000 options` and `blsprice, strip of 1000 strikes`).

## Verify (Kaimon)

Setup: `using FinancialToolbox, Test, Zygote`; `K = 5 .+ 10 .* rand(Float32, 1000)`; `σ = 0.1f0 .+ 0.5f0 .* rand(Float32, 1000)`.

| Check | Expect |
|:--|:--|
| `Broadcast.broadcasted(blsprice, 10f0, K, 0.02f0, 2f0, σ, 0.01f0).f` | `FinancialToolbox.ElementFunction(blsprice, FinancialToolbox.blsprice_branch_free, true)` |
| `Broadcast.broadcasted(blsprice, 10f0, [K; -1f0], 0.02f0, 2f0, [σ; 0.2f0], 0.01f0).f.vectorized` | `false` (an invalid element: the scalar function, its error at `copy`) |
| `Base.return_types((s, k, v) -> Broadcast.broadcasted(blsimpv, s, k, 0.02f0, 2f0, v, 0.01f0), (Float32, Vector{Float32}, Vector{Float32}))` | one concrete `Broadcasted` (Enzyme needs it) |
| `FinancialToolbox.VECTORIZED_BROADCASTS[] = false; Broadcast.broadcasted(blsprice, 10f0, K, 0.02f0, 2f0, σ, 0.01f0).f.vectorized` | `false`; set it back to `true` |
| `FinancialToolbox.VECTORIZED_FLOAT64_SOLVER[]` | `Sys.ARCH !== :aarch64` (D-014) |
| `FinancialToolbox.VECTORIZED_FLOAT64_SOLVER[] = false; Broadcast.broadcasted(blsimpv, 10.0, Float64.(K), 0.02, 2.0, blsprice.(10.0, Float64.(K), 0.02, 2.0, Float64.(σ), 0.01), 0.01).f.vectorized` | `false`, and `true` in `Float32`; set it back to its default |
| `Broadcast.broadcasted(blsprice, 10f0, K, 0.02f0, 2f0, σ, 0.01f0, K .>= 10f0).args[end]` | a `Vector{Bool}` |
| `Broadcast.broadcasted(blsprice, 10f0, K, 0.02f0, [2f0, 3f0]', σ, 0.01f0).f` | `blsprice` (a grid: the scalar functions) |
| `blsimpv.(10f0, K, 0.02f0, 2f0, blsprice.(10f0, K, 0.02f0, 2f0, σ, 0.01f0), 0.01f0) ≈ σ` | `true` (rtol 1e-4) |
| `blsprice.(10f0, [K; -1f0], 0.02f0, 2f0, [σ; 0.2f0], 0.01f0)` | `DomainError` "Strike price must be positive" |
| `@allocated` of `out .= blsprice.(…)` after warm-up, inside a function | `0`; with a `BitVector` of flags and arrays of rates, maturities and dividends, the copy of the flags only (at most 512 B) |
| `Broadcast.broadcasted(FinancialToolbox.broadcast_value_and_partials, blsprice, 10f0, K, 0.02f0, 2f0, σ, 0.01f0).f` | `FinancialToolbox.blsprice_value_and_partials_branch_free` |
| `Zygote.gradient(s -> sum(blsprice.(10f0, K, 0.02f0, 2f0, s, 0.01f0)), σ)[1] ≈ blsvega.(10f0, K, 0.02f0, 2f0, σ, 0.01f0)` | `true` (rtol 1e-4) |
| `bc = Broadcast.broadcasted(blsprice, 10f0, K, 0.02f0, 2f0, σ, 0.01f0); v, pb = FinancialToolbox.ChainRulesCore.rrule(FinancialToolbox.branch_free_broadcast, bc.f, bc.args...); pb(v); @allocated pb(v)`, inside a function | at most a cotangent per array argument (`2 * sizeof(v)`) and 512 B: no partial stored (#99) |
