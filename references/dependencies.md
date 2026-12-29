# Dependencies

_Why each dependency exists, hard or weak, and its compat floor._ (Layer 3 reference.)

| Package | Hard/weak | Why | Compat floor and why |
|:--|:--|:--|:--|
| `ChainRulesCore` | hard | `frule`/`rrule` of the closed forms and of the broadcasts | 1 |
| `Dates` | hard | day counts | stdlib |
| `IrrationalConstants` | hard | constants | 0.2.3 |
| `MuladdMacro` | hard | `@muladd` | 0.2 |
| `SpecialFunctions` | hard | `erfc`, `erfinv` | `erfinv(::Float16)` correct since 2.9.2 (JuliaMath/SpecialFunctions.jl#571) |
| `ForwardDiff`, `DualNumbers`, `HyperDualNumbers` | weak | implied volatility and promoting functions on duals | ForwardDiff 0.10 or 1; HyperDualNumbers 4 |
| `TaylorSeries`, `TaylorDiff` | weak | `erfc` of a series, Newton on the series | TaylorDiff 0.3.6 (exact `erfc`, JuliaDiff/TaylorDiff.jl#113) |
| `Mooncake` | weak | `@from_chainrules`, `@zero_adjoint`, `@is_primitive`, `rrule!!`/`frule!!` (whole broadcasts; `rrule_wrapper`/`frule_wrapper` for a view argument), `NDual` | 0.5 |
| `EnzymeCore` | weak | Enzyme rules for `blimpv` | 0.8 |
| `ReverseDiff` | weak | hand-written tape instructions | 1 |
| `Reactant` | weak | `domain_value(::TracedRNumber)`, `call_put_sign(::TracedRNumber{Bool})`, `blimpv_impl` through the branch-free Let's Be Rational (D-019) with `Reactant.Ops.ignore_derivatives` and `Reactant.Ops.optimization_barrier` | 0.2.309 (tested with 0.2.325, Enzyme 0.13.234) |
| `Symbolics` | weak | `domain_value(::Num)`, registered `blimpv` | 7 |

Julia floor 1.10 (CI tests 1.10 and 1; AutoMerge could not start Julia 1.9.4 on its runner, "libopenlibm.so: cannot
enable executable stack"). Test environments: Enzyme ≥ 0.13.220 (EnzymeAD/Enzyme.jl#4051, the abort on Julia 1.13.4).

Upstream workarounds (cite issue and version; recheck on every upstream release, remove when fixed):

| Workaround | Upstream issue | Affected versions | Last checked |
|:--|:--|:--|:--|
| `Float16` solved in `Float32` | JuliaMath/SpecialFunctions.jl#571 (fixed in 2.9.2); kept because some approximations return Float64 for Float16 | < 2.9.2 | 2026-11-18 |
| broadcast `ForwardDiff.derivative` on GPU arrays | JuliaDiff/ForwardDiff.jl#759 | ForwardDiff 1 | 2026-11-19 |
| Enzyme `blsimpv` in CUDA kernels, broken in `Float32` (in `Float64` it passes from Enzyme 0.13.240) | EnzymeAD/Enzyme.jl#3962 | Enzyme 0.13.240 | 2026-12-29 |
| Enzyme `blsprice` in CUDA kernels from CUDA.jl 6.6 (throw sites; Enzyme's error paths called the legacy `gpu_report_exception`, `InvalidIRError`), broken before Enzyme 0.13.240 | EnzymeAD/Enzyme.jl#4154 | CUDA.jl 6.6.0, Enzyme below 0.13.240 | 2026-12-29 |
| `@test_broken` Reactant barrier prices and `blsimpv` on Windows (`___chkstk_ms` not found by the XLA CPU JIT) | EnzymeAD/Reactant.jl#3848 | Reactant 0.2.309 (Reactant_jll 0.0.447) | 2026-11-29 |
| the traced-flag tolerances (1e-10 Float64, 5e-3 Float32 elasticity) and, for CUDA, the traced `blsimpv` ones (1e-3 Float32, the range `σ√T < 10`) in `test/reactant` | EnzymeAD/Reactant.jl#3850 (`erfc` ~500 ulp; its `erfcx` is not used since D-019) | Reactant 0.2.309 | 2026-11-29 |
| branch-free code, `promote` instead of `oftype`, Zygote benchmarks without splats | all fixed: FluxML/Zygote.jl#1736 in 0.7.16, #1752 and #1754 in 0.7.19, #1751 in 0.7.20 (reported 2026-11-19 from FinancialCalibrator#39); not needed with a floor of 0.7.20 | Zygote 0.7.25 | 2026-12-28 |

Resolved: TaylorDiff 0.3.6 (2026-11-12) fixed its `erfc` and the precompilation with ChainRules 1.74.11
(JuliaDiff/TaylorDiff.jl#113): the own `normcdf(::TaylorScalar)` and the ChainRules cap were removed on 2026-11-18.
Enzyme 0.13.220 fixed the abort on Julia 1.13.4 (#4051): CI is back to '1' (it pinned 1.13.3 from 2026-11-14 to
2026-11-18).
