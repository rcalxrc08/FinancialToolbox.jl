# Stage 06: vectorized broadcasts

Broadcasts of `blsprice`, `blkprice`, `blsimpv` and `blkimpv` over `Float32` and `Float64` on the CPU evaluate
branch-free element functions that vectorize, after one pass that checks every element (#95, D-012). Scalar calls are
unchanged.

## Inputs

| Load | Why |
|:--|:--|
| `financial_broadcasts.jl` | the element functions (`blsprice_branch_free`, …), their checks (`blsprice_valid`, …, `clearly_positive`, `clearly_below`), `branch_free_argument`, `use_branch_free`, the `Broadcast.broadcasted` methods |
| `references/decisions.md` | D-012: why a broadcast fast path, why CPU arrays only |
| `references/performance.md` | the timings, what keeps a loop scalar |
| `references/autodiff.md` | which backends reach the branch-free functions and with which rules |

## Process

- `Broadcast.broadcasted(::typeof(f), arg1, arg2, args...)` (more specific than Base's generic methods: no ambiguity)
  takes the arguments as Base does (`broadcastable`), then the branch-free element function only when the style is
  `DefaultArrayStyle`, every argument is a number or an array of `Float32`, `Float64`, `Bool` or a bit integer (nested
  broadcasts by their element type), and every element is valid; otherwise the broadcast of the scalar function, which
  throws its errors as before.
- The checks are those of the scalar functions with a margin, computed with the branch-free functions:
  `clearly_positive` (normal and finite) and a price below its bound by `16eps`, so that the scalar function would
  accept every element too. NaN, Inf, subnormal and borderline elements take the scalar broadcast; a flag, `xtol` or
  `n_iter_max` of another type gives the scalar `MethodError`.
- The element functions are the scalar formulas with `BranchFreeMath` and the branch-free Let's Be Rational
  (`blprice_impl_branch_free`, stage 02; `blimpv_branch_free`, stage 04), `@inline`, no check. Their rules are those of
  the scalar functions, value included (a rule runs one element at a time, without SIMD: the scalar solver is 3× cheaper
  there); `use_branch_free` is non-differentiable (`@non_differentiable`, `@zero_adjoint` for Mooncake, `inactive` for
  Enzyme, which would otherwise compile the check again with the elementary functions out of line).
- Gradients: `benchmark/simd/gradients.jl` times Enzyme and Mooncake on the vectorized and the scalar broadcast in one
  process (`references/performance.md`); a change to the rules is checked there.
- Enabling GPU arrays is one change in `use_branch_free` (D-012): measure `benchmark/gpu/branch_free.jl` first.

## Outputs

Faster broadcasts of the four functions, within a few ulps of the scalar calls. Checked by `test/core/broadcasts.jl`
(which path, values against the scalar calls, errors, borderline elements, the wide-grid accuracy of the implied
volatility, allocations, vectorization, the scalar paths), `test/ad/enzyme.jl`, `test/ad/mooncake.jl`,
`test/ad/broadcast_rules.jl` (Zygote, unaffected), BenchmarkCI (the groups `blsimpv, smile of 1000 options` and `blsprice, strip of 1000 strikes`).

## Verify (Kaimon)

Setup: `using FinancialToolbox, Test`; `K = 5 .+ 10 .* rand(Float32, 1000)`; `σ = 0.1f0 .+ 0.5f0 .* rand(Float32, 1000)`.

| Check | Expect |
|:--|:--|
| `Broadcast.broadcasted(blsprice, 10f0, K, 0.02f0, 2f0, σ, 0.01f0).f` | `FinancialToolbox.blsprice_branch_free` |
| `blsimpv.(10f0, K, 0.02f0, 2f0, blsprice.(10f0, K, 0.02f0, 2f0, σ, 0.01f0), 0.01f0) ≈ σ` | `true` (rtol 1e-4) |
| `blsprice.(10f0, [K; -1f0], 0.02f0, 2f0, [σ; 0.2f0], 0.01f0)` | `DomainError` "Strike price must be positive" |
| `@allocated` of `out .= blsprice.(…)` after warm-up, inside a function | `0` |
