# The comparison of a commit with its baseline on one runner, from the results that benchmark/judge.jl saves in
# benchmark/results/: for each benchmark of the commit, the minimum time and the memory of both, in a TOML file.
# benchmark/comment.jl turns the files of every runner into one table. On CI (.github/workflows/benchmark.yml), after
# benchmark/judge.jl, in the environment that has PkgBenchmark:
#     julia benchmark/comparison.jl <runner> <file.toml>
using PkgBenchmark, BenchmarkTools, TOML

minimum_estimate(x::BenchmarkTools.Trial) = minimum(x)
minimum_estimate(x::BenchmarkTools.TrialEstimate) = x

# The benchmark of a group at an id (a vector of keys), nothing if the group has none
function find_benchmark(group, id)
    for key in id
        group isa BenchmarkGroup && haskey(group, key) || return nothing
        group = group[key]
    end
    return group
end

# One entry per benchmark of the target, sorted by id: the minimum time (ns) and its memory (bytes), and those of the
# baseline when it has the benchmark (a benchmark added by the target has none)
function comparison_entries(target::BenchmarkGroup, baseline::BenchmarkGroup)
    entries = Dict{String, Any}[]
    for (id, trial) in BenchmarkTools.leaves(target)
        estimate = minimum_estimate(trial)
        entry = Dict{String, Any}("id" => string.(id), "time" => time(estimate), "memory" => BenchmarkTools.memory(estimate))
        reference = find_benchmark(baseline, id)
        if reference !== nothing
            reference_estimate = minimum_estimate(reference)
            entry["baseline_time"] = time(reference_estimate)
            entry["baseline_memory"] = BenchmarkTools.memory(reference_estimate)
        end
        push!(entries, entry)
    end
    return sort!(entries, by = entry -> entry["id"])
end

# The processor: its model and the name LLVM compiles for, which sets the width of the vectors (libuv reports no model
# on ARM Linux)
function cpu_name()
    model = strip(first(Sys.cpu_info()).model)
    return isempty(model) || model == "unknown" ? Sys.CPU_NAME : string(model, " (", Sys.CPU_NAME, ")")
end

function write_comparison(runner::AbstractString, file::AbstractString; directory::AbstractString = joinpath(@__DIR__, "results"))
    target = PkgBenchmark.readresults(joinpath(directory, "result-target.json"))
    baseline = PkgBenchmark.readresults(joinpath(directory, "result-baseline.json"))
    comparison = Dict{String, Any}("runner" => runner, "cpu" => cpu_name(), "threads" => Threads.nthreads(), "arch" => string(Sys.ARCH), "julia" => string(VERSION), "commit" => PkgBenchmark.commit(target), "baseline_commit" => PkgBenchmark.commit(baseline), "benchmarks" => comparison_entries(PkgBenchmark.benchmarkgroup(target), PkgBenchmark.benchmarkgroup(baseline)))
    open(io -> TOML.print(io, comparison), file, "w")
    return file
end

if abspath(PROGRAM_FILE) == @__FILE__
    write_comparison(ARGS[1], ARGS[2])
end
