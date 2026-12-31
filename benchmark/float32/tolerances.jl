# The tolerance of every case, from the files written by run.jl next to its results
tolerances(package) = (f = joinpath(ARGS[1], "$(package)_tolerances.jls"); isfile(f) ? deserialize(f) : Dict{String, Float64}())
