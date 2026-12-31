# The tolerance of every case, from the files written by run.jl next to its results
tolerances(package) = mapreduce(deserialize, merge, filter(f -> startswith(basename(f), package) && endswith(f, "_tolerances"), readdir(ARGS[1]; join = true)); init = Dict{String, Float64}())
