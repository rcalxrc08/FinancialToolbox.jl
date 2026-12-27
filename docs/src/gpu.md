```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Guide</span> One kernel per broadcast</p>
```

# GPU and Reactant

The pricers, the Greeks and the implied volatility are plain scalar functions without allocations, so they broadcast
over GPU arrays as they are: a broadcast over `CuArray`s ([CUDA.jl](https://github.com/JuliaGPU/CUDA.jl)) compiles
to a single GPU kernel, with no scalar indexing. Every option of a smile, a surface or a book is priced, or inverted,
in parallel.

```@raw html
</div>
```

```julia
using FinancialToolbox, CUDA
S0, r, T, d = 100.0f0, 0.02f0, 1.2f0, 0.01f0
K = cu(collect(range(70.0f0, 140.0f0, length = 10^6)))  # a million strikes on the GPU
prices = blsprice.(S0, K, r, T, 0.2f0, d)                # CuArray
vols = blsimpv.(S0, K, r, T, prices, d)                  # CuArray, all equal to 0.2f0
```

The same works with any GPU array type (AMDGPU.jl, Metal.jl, oneAPI.jl), since only broadcasting is involved. The test
suite runs it on [JLArrays.jl](https://github.com/JuliaGPU/GPUArrays.jl), the reference GPU array of GPUArrays, and on
CUDA. The implied volatility evaluates `erfcx` in pure Julia, so it compiles in kernels of any backend, not only those
that override SpecialFunctions' (CUDA).

## Automatic differentiation on the GPU

Calibrating a model means minimising a loss over many quoted options, with the gradient of the loss with respect to
the parameters, and sometimes with respect to the data. These AD backends differentiate broadcasts over `CuArray`s:

| Backend | Derivative with respect to a parameter | Gradient with respect to a GPU array |
|:--|:--|:--|
| [Zygote.jl](https://github.com/FluxML/Zygote.jl) | yes | yes |
| [Mooncake.jl](https://github.com/chalk-lab/Mooncake.jl) | yes | yes |
| [ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl) | yes | one dual number per element (see below) |
| [DualNumbers.jl](https://github.com/JuliaDiff/DualNumbers.jl) | yes | one dual number per element |
| [Enzyme.jl](https://github.com/EnzymeAD/Enzyme.jl) | inside a kernel, for the pricers and the Greeks | not yet for the implied volatility (see below) |

Zygote uses the rules of the package for the broadcasts of `blsprice`, `blkprice`, `blsimpv` and `blkimpv`: a single
kernel computes the values and every partial derivative in closed form, and only the gradients that are needed are
reduced. Without them Zygote would rerun the broadcast once per argument.

Three limitations come from the AD packages, not from this one:
- `ForwardDiff.gradient` does not support GPU arrays ([ForwardDiff.jl#759](https://github.com/JuliaDiff/ForwardDiff.jl/issues/759)).
  When every output depends on its own input only, as the implied volatility of each option on its own price, the
  derivative of each element is a single dual number:
  `map((k, p) -> ForwardDiff.derivative(q -> blsimpv(S0, k, r, T, q, d), p), K, prices)` is one kernel.
- Enzyme custom rules do not compile inside CUDA kernels yet when their code calls special functions
  ([Enzyme.jl#3962](https://github.com/EnzymeAD/Enzyme.jl/issues/3962)), and the implied volatility relies on one.
- With CUDA.jl 6.6 Enzyme does not compile inside a kernel any function that can throw, the prices included
  ([Enzyme.jl#4154](https://github.com/EnzymeAD/Enzyme.jl/issues/4154)); CUDA.jl 6.5 works.

[FinancialCalibrator.jl](https://rcalxrc08.github.io/FinancialCalibrator.jl/) calibrates models on these implied volatilities, on the CPU and on the GPU, and differentiates the calibrated parameters.

## Performance

Time of the broadcasts and of their derivatives over `n` options, on the CPU (one thread) and on the GPU, with the
allocations: only the arrays of the results, on both. ForwardDiff differentiates the loss of a calibration with respect
to σ, Zygote the sum of the implied volatilities with respect to the prices. Measured with
[`benchmark/gpu/run.jl`](https://github.com/rcalxrc08/FinancialToolbox.jl/blob/master/benchmark/gpu/run.jl) on an Intel i7-8550U and an NVIDIA GeForce MX150, a laptop GPU whose `Float64` throughput is 1/32 of its `Float32` one:
data-center GPUs narrow the gap between the two.

| Operation | Type | n | CPU | GPU | Speedup |
|:--|:--|--:|--:|--:|--:|
| `blsprice` | Float32 | 10⁴ | 829 μs | 38 μs | 22× |
| `blsimpv` | Float32 | 10⁴ | 2.66 ms | 64 μs | 42× |
| ForwardDiff, calibration loss | Float32 | 10⁴ | 1.19 ms | 157 μs | 7.6× |
| Zygote, gradient w.r.t. the prices | Float32 | 10⁴ | 3.52 ms | 283 μs | 12× |
| `blsprice` | Float32 | 10⁶ | 91.6 ms | 642 μs | 143× |
| `blsimpv` | Float32 | 10⁶ | 291 ms | 2.38 ms | 123× |
| ForwardDiff, calibration loss | Float32 | 10⁶ | 108 ms | 3.95 ms | 27× |
| Zygote, gradient w.r.t. the prices | Float32 | 10⁶ | 342 ms | 7.81 ms | 44× |
| `blsprice` | Float64 | 10⁶ | 104 ms | 13.7 ms | 7.6× |
| `blsimpv` | Float64 | 10⁶ | 382 ms | 53.5 ms | 7.1× |
| ForwardDiff, calibration loss | Float64 | 10⁶ | 124 ms | 18.0 ms | 6.9× |
| Zygote, gradient w.r.t. the prices | Float64 | 10⁶ | 467 ms | 71.8 ms | 6.5× |

Below about a thousand options the fixed cost of launching the kernels and of copying the reductions back to the host,
about 100 μs on this machine, is comparable to the work: there the CPU is as fast.

## Reactant (XLA)

Every exported function compiles with [Reactant.jl](https://github.com/EnzymeAD/Reactant.jl), which traces a Julia
function into an XLA program for the CPU, CUDA or TPUs, and Enzyme differentiates the compiled program: the prices, the
Greeks, the barrier options and the implied volatilities, with traced numbers and a traced call/put flag (one per
strike), in Float64 and Float32. The domain checks are skipped on traced values (they are checked on concrete ones):

```julia
using FinancialToolbox, Reactant, Enzyme
S0, r, T, d = 100.0, 0.02, 1.2, 0.01
K = Reactant.to_rarray(collect(range(70.0, 140.0, length = 10^6)))
σ = Reactant.to_rarray(fill(0.2, 10^6))
prices(σ, K) = blsprice.(S0, K, r, T, σ, d)
total(σ, K) = sum(prices(σ, K))
@jit prices(σ, K)                                     # ConcreteRArray
@jit Enzyme.gradient(Reverse, total, σ, Const(K))     # the vegas
```

`blsimpv` and `blkimpv` compile too, with the same solver (Let's Be Rational): its branches become conditionals of the
XLA program, its Householder iterations a fixed number of steps that keep the converged value. Their derivatives
come from the implicit function theorem, as on the other backends (`dσ/dprice = 1/vega`): the solver itself is not
differentiated.

```julia
price = Reactant.to_rarray(blsprice.(S0, collect(range(70.0, 140.0, length = 10^6)), r, T, 0.2, d))
vols(price, K) = blsimpv.(S0, K, r, T, price, d)
@jit vols(price, K)
total_vol(price, K) = sum(vols(price, K))
@jit Enzyme.gradient(Reverse, total_vol, price, Const(K))       # 1 ./ vega
```

The call/put flag can be traced too, one per strike, e.g. out-of-the-money quotes (puts below the forward, calls above):

```julia
Kc = collect(range(70.0, 140.0, length = 10^6))
flags = Kc .>= S0 * exp((r - d) * T)
otm = Reactant.to_rarray(blsprice.(S0, Kc, r, T, 0.2, d, flags))
otm_vols(price, K, flag) = blsimpv.(S0, K, r, T, price, d, flag)
@jit otm_vols(otm, K, Reactant.to_rarray(flags))
```

What differs from the concrete numbers (Reactant 0.2.309):

- Accuracy: XLA's `erfc` is less accurate in the tails (up to ~500 ulp) and `erfcx` overflows to `NaN` above 26.65
  in Float64 and 9.42 in Float32
  ([EnzymeAD/Reactant.jl#3850](https://github.com/EnzymeAD/Reactant.jl/issues/3850)). Where the implied volatility is
  well determined it agrees with the one of the concrete numbers to about `1e-12` in Float64 and `1e-3` in Float32;
  Float32 on CUDA can give `NaN` for `σ√T` around 20.
- XLA on the CPU flushes subnormal numbers to zero: a Float32 price below `floatmin(Float32)` gives `σ = 0`.
- On Windows the XLA CPU compiler of this version cannot link the barrier prices and the implied volatility; the fix is
  merged upstream ([EnzymeAD/Reactant.jl#3848](https://github.com/EnzymeAD/Reactant.jl/issues/3848)). Linux, CPU and
  CUDA, compiles them.
- Enzyme's forward mode does not differentiate the compiled implied volatility yet (reverse mode does,
  [EnzymeAD/Reactant.jl#3853](https://github.com/EnzymeAD/Reactant.jl/issues/3853)).
- Speed of the implied volatility: the solver's branches are XLA conditionals, slower per quote than the concrete
  numbers (Linux, Reactant 0.2.309, Float64): on the CPU 0.5 ms for 100 quotes, 6.7 ms for 10⁴, 0.62 s for 10⁶
  (concrete 40 μs, 3.8 ms, 0.37 s); on an MX150 GPU 30 ms for 100 quotes and 2.9 s for 10⁴. Computing both sides
  of every branch instead (selects) is 6-16 times faster on that GPU but 1.4-4.8 times slower on the CPU, so the
  conditionals stay. The prices have no conditionals: on the CPU 6.4 ms for 10⁶ quotes (concrete 0.10 s), on the
  GPU 19 ms.
