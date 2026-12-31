# One process, one number type, one package: julia -t1 --project=<environment> run.jl FinancialFFT Float32 raw/FinancialFFT_Float32_1 [part of a name]
include("harness.jl")
include(joinpath("cases", ARGS[1] * ".jl"))
main(ARGS...)
