# Float32 against Float64 on the CPU

Every main operation of the seven packages in both number types, with the same inputs (rcalxrc08/FinancialCalibrator.jl#141).

- `cases/<package>.jl`: the cases, each a function of the number type that returns a function and its inputs.
- `run_all.sh`: three rounds of fresh processes, one thread. The processes compile up to four at a time; the timed parts then run one at a
  time in alternating order (`Float64`, `Float32`, `Float64`, ...), while the other processes sleep. `JULIA=julia PROJECT=<environment> bash run_all.sh [package...]`.
  The environment has the seven packages, BenchmarkTools, ForwardDiff, Zygote and Mooncake.
- `compare.jl raw [package]`: first the results in the wrong type or that do not agree, then the minimum over the rounds of each type and
  the ratio `Float32 / Float64`.
- `raw/`: the output, one file per process: package, case, type, minimum in ns, bytes, allocations, type of the result.

A simulation draws other random numbers in the two types, so its results agree within the Monte Carlo error only.

- `rerun.jl`: some cases again, alone and with a longer sample; `raw/alone/` has the cases above 0.95 of the first run.
- `experiments/`: the proofs of the causes, one script each, and the test of SLEEFPirates.jl for the Fourier methods (`sleef.jl`, `complex_functions.jl`, #143).
  `sleef.jl` takes the type, the variant and an output file; `sleef_table.jl` reads the files `sl_<type>_<variant>_<round>` and that of `ref.jl` from a folder.
