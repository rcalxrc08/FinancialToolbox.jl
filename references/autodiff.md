# Automatic differentiation and number types

_What each backend needs and why._ (Layer 3 reference.)

- ChainRules (Zygote): `frule`/`rrule` of `blprice_impl` (closed-form partials) and of `blimpv` (implicit function
  theorem); broadcast `rrule`s of `blsprice`, `blkprice`, `blsimpv`, `blkimpv` through `value_and_partials` (one fused
  pass, partials as thunks, gradients reduced over the broadcast dimensions). Without them Zygote reruns a GPU
  broadcast once per argument with duals (5-8 times slower than the CPU in Float64).
- ForwardDiff, DualNumbers, HyperDualNumbers and Mooncake's `Nfwd.NDual` (Mooncake inside GPU broadcasts) solve the
  implied volatility on the values and add `(price - blprice(σ)) / vega`.
- DualNumbers also defines `normcdf` and `internal_sqrt` of a `Dual` (its own `erfc` and `sqrt` promote to Float64;
  `normpdf` needs nothing since `square` is a product); HyperDualNumbers `normcdf` and `internal_sqrt`.
- TaylorSeries defines `erfc` of a series (a coefficient recurrence: one pass with `@inbounds`/`muladd` for scalar
  `Taylor1`, a generic one for `TaylorN` and nested series). The coefficients of a `TaylorN` are built from the input's own
  polynomials (`zero(a[k])`), never from an order: those land in the global default `JetSpace`, which since TaylorSeries
  0.23 need not be the input's (#91). TaylorSeries and TaylorDiff both define the implied
  volatility by Newton on the whole series. TaylorDiff needs no `normcdf`: its own `erfc` (fixed in 0.3.6, the compat
  floor) is exact, keeps Float32, does not allocate, runs in GPU kernels and is faster than the recurrence the extension
  had until then (removed 2026-11-18).
- ReverseDiff records `blsprice`, `blkprice`, `blsimpv` and `blkimpv` as single tape instructions written by hand (with
  `value_and_partials`): `ReverseDiff.@grad` keeps the pullback of the point where a compiled tape was recorded, so its
  gradients elsewhere are wrong.
- Functions without a derivative (D-020): ChainRules, Enzyme and Mooncake do not read each other's marks, so
  `CONSTANTS` (`src/08_constants/constants.jl`) names them once. `@non_differentiable` stays next to each function, the
  extensions define `EnzymeRules.inactive` and `Mooncake.@zero_derivative` (both modes) in a loop over the list, and
  `NOT_CHAINRULES`, `NOT_ENZYME`, `NOT_MOONCAKE` hold what a back-end leaves out, with the reason.
- Mooncake: `@from_chainrules` for the closed-form rules.
- Enzyme: `forward`/`augmented_primal`/`reverse` rules for `blimpv`; the checks are found inactive by Enzyme itself.
- Enzyme and Mooncake on `PrimalValues` (D-016): both differentiate plain floats, where `innermost_value` is an identity that
  is optimized away before their rule is looked for (Enzyme on Julia 1.10 and 1.11; Mooncake on every Julia when its
  gradient is differentiated, as `DifferentiationInterface.hessian` does, not in its own `prepare_hessian_cache`), and the derivative goes through without an error. `detached_value` stays a call and keeps its rule. Its
  zero is a global `Ref`, read only in the code that Enzyme or Mooncake compile.
- Not inside a CUDA kernel (EnzymeAD/Enzyme.jl#4359, pinned with `@test_broken` in `test/cuda/ad_suite.jl`; measured 2026-12-22, Enzyme 0.13.227, CUDA.jl 6.6.0, Julia 1.13.4, `autodiff_deferred` forward and
  reverse, `Float32` and `Float64`): `within_autodiff()` is false there, so the float still goes through the identity and the
  derivative through `innermost_value` and `primal_value` is the one of `x`, without an error, as before D-016.
  `detached_value` cannot be used there either, a kernel does not compile the global `Ref`; a `@noinline` identity with the
  inactive rule does stop the derivative in a kernel. Only code that differentiates these functions with Enzyme inside a
  kernel of its own is affected: the broadcasts of the package have their rules, and ForwardDiff's duals are not concerned.
- Vectorized broadcasts (stage 06, D-012): tracked arrays, traced arrays, GPU arrays and nested duals never reach them
  (the scalar broadcast). ForwardDiff's duals of `Float32`/`Float64` of one tag and one chunk, as numbers and `Array`s
  (also fused into the call, `p .* x`), do (#100): `other_broadcast`, the hook of stage 06 for the broadcasts of other
  types, is overloaded by `FinancialToolboxForwardDiffExt`, which checks the values as for plain numbers, computes the
  values and the partials with respect to the inputs in one vectorized pass (`value_and_partials_branch_free`, a tuple
  per element) and then the duals, Σₖ ∂ₖ partials(xₖ) unrolled over the dual inputs. Enzyme over ForwardDiff goes
  through this code: the tuples of the arguments and of their values are built by generated code (`plain_arguments`,
  `materialized_all`, `values_of_all`) and the values and partials by a styled `broadcasted`, so that no identity
  (`broadcastable`, `materialized`, `values_of`) is called on an array. Enzyme compiled each apart (even `@inline`), and
  one returned a constant array (strikes held as `Const`) into the tuple next to the duals: runtime activity (#108).
  A broadcast fused into the call (`p[2] .* σs`) is evaluated by `Broadcast.materialize`, inlined, which Enzyme
  rewrites into a loop of its own: `copy(instantiate(bc))` passed the `Broadcasted` (a constant array next to a dual)
  to a call, in memory, which asked for runtime activity on Julia 1.10 and on CI's 1.13.5 (not on 1.13.4 here).
  An invalid element takes the
  scalar broadcast of the duals, materialized (one type whatever the values). One pass with the partials of the duals
  as lanes (`broadcast_values_and_tangents`) did not vectorize with a chunk of 12. Gradients vectorize too, through rules of whole broadcasts that compute the values and the
  partials in one vectorized pass (the value-and-partials element functions, `value_and_partials` with the branch-free
  functions): Zygote through the broadcast `rrule`s of stage 05, whose `broadcast_value_and_partials.(f, args...)` takes
  them; Enzyme and Mooncake through `branch_free_broadcast`, the `materialize` of a vectorized one-dimensional broadcast
  over numbers and `Array`s, top-level or fused into another one (`blsimpv.(…) .- target`, evaluated first by
  `preprocess`), of one type whatever the values (an `ElementFunction` holds the choice: with a `Union` of two
  `Broadcasted` types Enzyme failed on `σ = blsimpv.(…)` followed by `σ .- target`, `IllegalTypeAnalysisException`),
  returned instantiated (Enzyme rewrites the `materialize` of a concrete broadcast with `Nothing` axes into its own
  element-by-element loop, `OverrideBCMaterialize`, which bypasses our `materialize`), materialized by one call of
  `branch_free_broadcast(e::ElementFunction, …)` whatever the choice (a branch around the call failed with Enzyme;
  a `BitArray` of flags as an `Array` of `Bool`; the `broadcasted` methods are `@inline`, or
  Enzyme on Julia 1.10 asks for runtime activity on the new tuple of constant and active arrays), with its own rules (ChainRules `rrule`/`frule`, Mooncake native `rrule!!`/`frule!!` over a `Vararg` that write
  into Mooncake's fdata, Enzyme `forward`/`augmented_primal`/`reverse` with batches, all the lanes of a batch in one pass,
  #101). With `set_runtime_activity` an array that is constant at run time only comes to these rules as `Duplicated` with itself as
  its shadow: `constant_lane` takes it as a constant (#133; read as a tangent it gave wrong derivatives without an error, and the
  reverse pass wrote into it). These rules store no partial (#99): the
  forward pass keeps the values, the pullback computes the partials at the values again (an implied volatility's from
  σ, without a solve), times the cotangent, in one pass that writes the cotangents of the arrays and sums those of the
  numbers; forward mode writes the values and the tangents in one pass for one lane, in two for Enzyme's batches (the
  values and the partials, then the tangents: one pass did not vectorize from 2 lanes on, #106). The pullback reads the values and the
  arguments after the rest of the function has run: Mooncake restores them first, the Enzyme tape copies the returned
  values and the arguments `overwritten(config)` reports (the partials were 7.44× the memory of master in the Mooncake
  gradient of a smile). Enzyme compiles a rule and its callees with its own pipeline, where these loops did not vectorize
  (forward mode 7× slower): the Enzyme rules call them through a dynamic dispatch (`natively`), compiled by Julia. Against master (the scalar broadcast) 2.8–4.9×
  faster in Float32 and 1.2–2.7× in Float64 for every backend and mode (`references/performance.md`). A broadcast with a
  nested broadcast as an argument (`f.(2 .* σ)`), or written in place, is differentiated element by element: the branch-free element functions have
  the rules of the scalar ones (`blprice_impl_branch_free` the closed-form partials,
  `blimpv_branch_free` the implicit function theorem; Enzyme rules shared by a `Union` of the two `blimpv`s, Mooncake
  `@from_chainrules`), the `BranchFreeMath` functions their exact derivatives (ChainRules in the module, Enzyme and
  Mooncake rules in the extensions; the complex ones are holomorphic, so the cotangent of the argument is the one of the result times the conjugate
  of the derivative, D-022), and `use_branch_free` (a Bool) is in `CONSTANTS`. Never
  differentiate through the selects themselves: an AD engine differentiates both sides of a select, and the unselected
  side may be NaN (`log` of a negative number), which makes the gradient NaN.
  Such a rule runs one element at a time, without SIMD (Enzyme never inlines a function with a rule), so the rules of
  the element functions evaluate the scalar functions, value included: the branch-free solver evaluates every branch
  and costs 3× the scalar one outside a vectorized loop. With the branch-free values these gradients were 1.3–2.4×
  slower than master; with the scalar ones Enzyme and Mooncake are at par or up to 1.9× faster (the Enzyme rule of
  `blprice_impl_branch_free` computes vega only when T or σ is differentiated); the rules of whole broadcasts are a
  further 1.3–3.3× faster.
  Tests reach the closure of each case through a function barrier (`enzyme_gradient`): through a dynamic call Enzyme
  asks for a shadow of the captured case and fails.
- Symbolics: `domain_value(::Num)` is `nothing` (no check); `blimpv` is a registered symbolic function with its
  derivative; derivatives are not simplified in tests (slow).
- Reactant (XLA): `domain_value(::TracedRNumber)` is `nothing`, as for Symbolics: the checks would branch on traced
  values. Enzyme differentiates the compiled prices (reverse and forward). `blsimpv` compiles with the
  branch-free Let's Be Rational of the vectorized broadcasts (D-019); its derivatives by the implicit function theorem:
  the solver runs on inputs whose derivatives are ignored (`Reactant.Ops.ignore_derivatives`) and the result is
  `σ + (r - r̄)/vega`, `r = price - blprice(σ)` (value σ, derivative `dr/vega`), in reverse and forward mode. σ and
  `1/vega` are behind `Reactant.Ops.optimization_barrier`, so that XLA does not cut the solver and the reverse pass into
  many small kernels. Differentiating a traced solver instead took more than 25 minutes and 7 GB to compile (D-010).
  A traced call/put flag (one per strike) goes through `call_put_sign(::TracedRNumber{Bool})`, a select (D-011, #93):
  Enzyme reverse of `blsimpv` with mixed calls and puts matches 1/vega to 2e-11 (XLA's `erfc` on deep out-of-the-money
  puts, EnzymeAD/Reactant.jl#3850).
- Complex numbers: complex step through the whole code; the implied volatility by Newton (analytic continuation).
- Zygote and branches: see `conventions.md` and the upstream issues in `dependencies.md` (all fixed: FluxML/Zygote.jl#1736 in 0.7.16, #1751 in 0.7.20,
  #1752 and #1754 in 0.7.19, which the tests require: a branch now costs Zygote no more than a select, D-005).
