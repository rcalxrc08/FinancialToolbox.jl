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
- Mooncake: `@from_chainrules` for the closed-form rules; the checks are `@zero_adjoint` (Mooncake does not read
  `@non_differentiable`).
- Enzyme: `forward`/`augmented_primal`/`reverse` rules for `blimpv`; the checks are found inactive by Enzyme itself.
- Vectorized broadcasts (stage 06, D-012): Zygote never reaches them (the broadcast `rrule`s of stage 05 come first),
  nor do dual numbers, tracked arrays, traced arrays and GPU arrays (the scalar broadcast). Enzyme and Mooncake do: the
  branch-free element functions have the rules of the scalar ones (`blprice_impl_branch_free` the closed-form partials,
  `blimpv_branch_free` the implicit function theorem; Enzyme rules shared by a `Union` of the two `blimpv`s, Mooncake
  `@from_chainrules`), the `BranchFreeMath` functions their exact derivatives (ChainRules in the module, Enzyme and
  Mooncake rules in the extensions), and `use_branch_free` (a Bool) is non-differentiable (Enzyme: `inactive`). Never
  differentiate through the selects themselves: an AD engine differentiates both sides of a select, and the unselected
  side may be NaN (`log` of a negative number), which makes the gradient NaN.
  A rule runs one element at a time, without SIMD (Enzyme never inlines a function with a rule), so the rules evaluate
  the scalar functions, value included: the branch-free solver evaluates every branch and costs 3× the scalar one
  outside a vectorized loop. With the branch-free values the gradients were 1.3–2.4× slower than master; with the scalar
  ones Enzyme and Mooncake are 1.0–1.9× faster than on the scalar broadcast (`references/performance.md`), Enzyme
  forward at par (its closed-form rule of `blprice_impl_branch_free` computes vega only when T or σ is differentiated).
  Tests reach the closure of each case through a function barrier (`enzyme_gradient`): through a dynamic call Enzyme
  asks for a shadow of the captured case and fails.
- Symbolics: `domain_value(::Num)` is `nothing` (no check); `blimpv` is a registered symbolic function with its
  derivative; derivatives are not simplified in tests (slow).
- Reactant (XLA): `domain_value(::TracedRNumber)` is `nothing`, as for Symbolics: the checks would branch on traced
  values. Enzyme differentiates the compiled prices (reverse and forward). `blsimpv` compiles with Let's Be Rational
  traced (D-010); its derivatives by the implicit function theorem: the solver runs on inputs whose derivatives are
  ignored (`Reactant.Ops.ignore_derivatives`) and the result is `σ + (r - r̄)/vega`, `r = price - blprice(σ)` (value σ,
  derivative `dr/vega`). Differentiating the traced solver instead took more than 25 minutes and 7 GB to compile; this
  compiles in ~30 s. Forward mode fails in Enzyme's activity analysis (`active_reg_inner(::TypeVar)`), reverse works.
  A traced call/put flag (one per strike) goes through `call_put_sign(::TracedRNumber{Bool})`, a select (D-011, #93):
  Enzyme reverse of `blsimpv` with mixed calls and puts matches 1/vega to 2e-11 (XLA's `erfc` on deep out-of-the-money
  puts, EnzymeAD/Reactant.jl#3850).
- Complex numbers: complex step through the whole code; the implied volatility by Newton (analytic continuation).
- Zygote and branches: see `conventions.md` and the upstream issues in `dependencies.md` (FluxML/Zygote.jl#1736, #1751;
  #1752 and #1754 fixed in Zygote 0.7.19, which the tests require: a branch now costs Zygote no more than a select, D-005).
