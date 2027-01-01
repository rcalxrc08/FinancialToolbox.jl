# Use a GPU or Reactant

Put the strikes or the quotes in an array of the GPU and broadcast as usual. The whole array is computed in one step, and the result stays on the GPU:

```julia
using FinancialToolbox, CUDA
S, r, T, d = 100.0f0, 0.02f0, 1.2f0, 0.01f0
K = cu(collect(range(70.0f0, 140.0f0, length = 10^6)))   # a million strikes
prices = blsprice.(S, K, r, T, 0.2f0, d)
volatilities = blsimpv.(S, K, r, T, prices, d)
```

Every function works in this way, with the arrays of AMDGPU.jl, Metal.jl and oneAPI.jl too. The tests run with CUDA.

## When it is worth it

![Time for a million options on a CPU and on a GPU, in Float64 and Float32](assets/figures/gpu-light.svg)![Time for a million options on a CPU and on a GPU, in Float64 and Float32](assets/figures/gpu-dark.svg)

```@example gpu
Main.DocumentationFigures.gpu_note()  # hide
```

Use `Float32`: a card for laptops or games is slow in `Float64`. Below about a thousand options the CPU is as fast, because starting the GPU takes longer than the computation.

## Derivatives

- **In an array, such as the prices of all the quotes**: Zygote or Mooncake
- **In one parameter, such as a volatility for all the options**: ForwardDiff, DualNumbers, Zygote or Mooncake
- **Inside a GPU kernel of yours**: Enzyme, version 0.13.240 or later. For implied volatilities only in `Float64`

`ForwardDiff.gradient` does not take an array of the GPU. When each output depends on its own input only, as a volatility on its price, one dual number for each option is enough:

```julia
map(K, prices) do k, p
    ForwardDiff.derivative(q -> blsimpv(S, k, r, T, q, d), p)
end
```

[FinancialCalibrator.jl](https://rcalxrc08.github.io/FinancialCalibrator.jl/gpu/) uses this to calibrate a model on a GPU.

## Reactant

[Reactant.jl](https://github.com/EnzymeAD/Reactant.jl) compiles a Julia function with XLA, for a CPU, an NVIDIA GPU or a TPU. Every exported function compiles, except those on dates, and Enzyme differentiates the result:

```julia
using FinancialToolbox, Reactant, Enzyme
S, r, T, d = 100.0, 0.02, 1.2, 0.01
K = Reactant.to_rarray(collect(range(70.0, 140.0, length = 10^6)))
σ = Reactant.to_rarray(fill(0.2, 10^6))
prices(σ, K) = blsprice.(S, K, r, T, σ, d)
total(σ, K) = sum(prices(σ, K))
@jit prices(σ, K)
@jit Enzyme.gradient(Reverse, total, σ, Const(K))   # the vegas
```

It is worth the time of the compilation for the prices of a very large number of options. For implied volatilities it is not faster than a broadcast on the CPU.

These things differ from the other ways to call the functions:

- The inputs are not checked, so an invalid price gives no error
- Prices far out of the money have fewer right digits
- On a CPU, a `Float32` price that is almost zero counts as zero, and so does its volatility
- On Windows, barrier prices and implied volatilities do not compile on the CPU
