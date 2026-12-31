# The cases of a package whose ratio is above 0.95, alone and with a longer sample: julia -t1 --project=<environment> rerun.jl package Float32|Float64 output names
# names: a file with one case per line (compare.jl writes the ratios)
include("harness.jl")
include(joinpath("cases", ARGS[1] * ".jl"))
const NAMES = Set(eachline(ARGS[4]))
filter!(case -> case.name in NAMES, CASES)
main(ARGS[1:3]...; seconds = parse(Float64, get(ENV, "BENCH_SECONDS", "1.0")))
