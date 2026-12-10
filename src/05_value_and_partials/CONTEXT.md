# Stage 05: value and partials

The value and all the partials in closed form of `blsprice`, `blkprice`, `blsimpv` and `blkimpv`, and the ChainRules
rules of their broadcasts.

## Inputs

| Load | Why |
|:--|:--|
| `financial_value_and_partials.jl` | `value_and_partials(f, inputs..., parameters)`, the partials given the value (`partials_at_value`), `broadcast_value_and_partials`, `broadcast_partials`, `reduce_to_argument`, the broadcast `rrule`s |
| `references/autodiff.md` | why the broadcast rules exist (Zygote on GPU arrays) and how ReverseDiff uses them |
| `references/gpu.md` | the GPU constraints |

## Process

- One fused pass, partials as thunks, gradients reduced over the broadcast dimensions (`reduce_to_argument`). Over
  Float32/Float64 CPU arrays, `broadcast_value_and_partials.(f, args...)` evaluates the branch-free value-and-partials
  element functions of stage 06 (one vectorized pass); a change to `value_and_partials` goes into them too.
- The partials given the value (`partials_at_value`; `broadcast_partials` with the arguments of a broadcast): those of
  an implied volatility from σ, without a solve (the implicit function theorem), those of a price computed again.
  `value_and_partials` of an implied volatility calls it after the solve, on the same inputs, so both give the same
  partials. The pullbacks of whole broadcasts (stage 06) use it on the scalar path, from the values, instead of storing
  the partials (#99); the broadcast `rrule`s here still store them (`results`, one fused pass, which GPU arrays need).
- A new public function with a broadcast rule needs its partials here and a case in `test/ad/broadcast_rules.jl` (every
  argument, every broadcast shape).

## Outputs

`value_and_partials`, used by `ext/FinancialToolboxReverseDiffExt.jl`, by the broadcast `rrule`s and, through
`broadcast_value_and_partials`, `broadcast_partials` and `reduce_to_argument`, by the rules of whole broadcasts of
stage 06. Checked by
`test/ad/broadcast_rules.jl` (against ForwardDiff), `test/ad/reversediff.jl`, `test/gpu/jlarrays.jl`.

## Verify (Kaimon)

| Check | Expect |
|:--|:--|
| `run_tests()` | `ad/broadcast_rules.jl` and `gpu/jlarrays.jl` pass |
