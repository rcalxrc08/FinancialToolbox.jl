# Make it faster

For many options, pass vectors and put a dot after the name of the function:

```@example performance
using FinancialToolbox
strikes = collect(range(70.0, 140.0, length = 1_000))
volatilities = collect(range(0.1, 0.5, length = 1_000))
prices = blsprice.(100.0, strikes, 0.02, 1.2, volatilities, 0.01)
extrema(blsimpv.(100.0, strikes, 0.02, 1.2, prices, 0.01) .- volatilities)
```

Such a call of `blsprice`, `blkprice`, `blsimpv` or `blkimpv` computes several options with each instruction of the processor. A loop over the options does not. This is the gain for each option:

![Time for one option of a thousand, in a loop and in a broadcast, for prices and implied volatilities in Float64 and Float32](assets/figures/broadcast-light.svg)![Time for one option of a thousand, in a loop and in a broadcast, for prices and implied volatilities in Float64 and Float32](assets/figures/broadcast-dark.svg)

```@example performance
Main.DocumentationFigures.timed_note()  # hide
```

## When a broadcast is fast

- The arguments are numbers, or vectors of the same length, of `Float64` or of `Float32`. The gain is largest in `Float32`
- The flags of calls and puts are a vector of `Bool`, a `BitVector` or one `Bool`
- All the options are valid. With one invalid option the slow functions run again, to give you the error
- It is not a grid: strikes in a column against maturities in a row give right results without the gain. Write the surface as one vector, with the maturity of each option next to its strike

The results differ from those of a loop by a few units in the last digit.

The gradients with Zygote, Mooncake and Enzyme, and the dual numbers of ForwardDiff, have the same gain.

## On a processor with short vectors

Processors such as ARM have vectors of two `Float64`. There the implied volatilities in `Float64` use the same functions as a loop, which are faster on them. Prices, and everything in `Float32`, still gain.

To switch the fast broadcasts off everywhere, for example to compare results, run `FinancialToolbox.VECTORIZED_BROADCASTS[] = false`.

## More options than a processor can handle

With tens of thousands of options, [a GPU](gpu.md) is faster still.
