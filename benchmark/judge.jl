# The benchmark suite on this commit and on its baseline, each with its own benchmarks.jl and the parameters of its own
# tune.json: PkgBenchmark checks the baseline out and back, so the changes of the repository have to be committed. The
# results go to benchmark/results/, for summary.jl and comparison.jl. On CI (.github/workflows/benchmark.yml), or locally:
#     julia benchmark/judge.jl <baseline>
# where the baseline is a branch or a commit ("origin/master", "HEAD~1").
include(joinpath(@__DIR__, "environment.jl"))
using Logging, PkgBenchmark

const PACKAGE_DIRECTORY = dirname(@__DIR__)
const RESULTS_DIRECTORY = joinpath(@__DIR__, "results")

# Both commits run in the environment of environment.jl, resolved again for each: their dependencies can differ
const SUITE_SCRIPT = """
import Pkg
Pkg.resolve()
Pkg.instantiate()
include($(repr(joinpath(@__DIR__, "benchmarks.jl"))))
"""

function judge_commits(baseline::AbstractString)
    mkpath(RESULTS_DIRECTORY)
    mktempdir() do directory
        script = joinpath(directory, "benchmarks.jl")
        write(script, SUITE_SCRIPT)
        for (name, commit) in (("target", "HEAD"), ("baseline", String(baseline)))
            # ConsoleLogger: PkgBenchmark's own logger draws progress bars, one line per update in the log of a job
            PkgBenchmark.benchmarkpkg(PACKAGE_DIRECTORY, commit; script, resultfile = joinpath(RESULTS_DIRECTORY, "result-$name.json"), logger_factory = ConsoleLogger)
        end
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || throw(ArgumentError("usage: julia benchmark/judge.jl <baseline>"))
    judge_commits(ARGS[1])
end
