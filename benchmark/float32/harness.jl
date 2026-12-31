# The harness of the Float32 against Float64 measurements: a case is a function and its inputs, built from the number type alone.
using BenchmarkTools, Serialization
# name => F -> (f, args), every number of args in the type F. tolerance: the relative difference allowed between the two results, in the
# maximum norm; statistical: the two types draw other random numbers, so the results agree within the Monte Carlo error only
struct Case
    name::String
    make::Function
    tolerance::Float64
    statistical::Bool
    summary::Function # what is compared of the result, where the result is random (the mean of the paths)
end
const CASES = Case[]
add!(make, name; tolerance = 2e-4, statistical = false, summary = identity) = push!(CASES, Case(name, make, tolerance, statistical, summary))

# The numbers of a result, whatever its shape, and their types
numbers(x::Number) = [Float64(x)]
numbers(x::AbstractArray) = isempty(x) ? Float64[] : reduce(vcat, map(numbers, vec(collect(x))))
numbers(x::Union{Tuple, NamedTuple}) = reduce(vcat, map(numbers, collect(values(x))); init = Float64[])
numbers(::Any) = Float64[]
number_types(x::AbstractFloat) = Set{Any}([typeof(x)])
number_types(x::AbstractArray{<:AbstractFloat}) = Set{Any}([eltype(x)])
number_types(x::AbstractArray) = mapreduce(number_types, union, x; init = Set{Any}())
number_types(x::Union{Tuple, NamedTuple}) = mapreduce(number_types, union, values(x); init = Set{Any}())
number_types(::Any) = Set{Any}()

call(f::F, args::Tuple) where {F} = f(args...)
# The benchmark of a call: one evaluation a sample, or as many as fill 10 μs
function benchmark(f, args; seconds)
    reference = Ref(args)
    call(f, args)
    single = minimum(@elapsed(call(f, args)) for _ = 1:3)
    b = @benchmarkable call($f, $reference[]) seconds = seconds evals = max(1, ceil(Int, min(1000, 1e-5 / max(single, 1e-9)))) samples = 100_000
    run(b; samples = 1, evals = 1) # compiled here, not in the timed part
    return b
end

# Two parts: everything is compiled and called once, then, when the driver lets this process go (`output.go` exists, all the other
# processes sleep), the timed part. Without BENCH_WAIT the timed part follows at once.
#   julia run.jl package Float32|Float64 output [part of a name]
function main(package, type, output, filter_ = ""; seconds = parse(Float64, get(ENV, "BENCH_SECONDS", "0.2")))
    F = type == "Float32" ? Float32 : Float64
    results = Dict{String, Any}()
    benchmarks = Tuple{String, Any, String}[]
    lines = String[]
    for case in CASES
        occursin(filter_, case.name) || continue
        try
            f, args = Base.invokelatest(case.make, F)
            value = deepcopy(Base.invokelatest(call, f, args))
            results[case.name] = numbers(Base.invokelatest(case.summary, value))
            types = join(sort(string.(collect(number_types(value)))), "+")
            push!(benchmarks, (case.name, Base.invokelatest(benchmark, f, args; seconds), types))
        catch e
            message = first(split(sprint(showerror, e), '\n'))
            push!(lines, join((package, case.name, type, "ERROR", first(message, 200)), '\t'))
        end
    end
    serialize(output * ".jls", results)
    isempty(filter_) && serialize(joinpath(dirname(output), package * "_tolerances.jls"), Dict(case.name => case.tolerance for case in CASES))
    GC.gc()
    if haskey(ENV, "BENCH_WAIT")
        touch(output * ".ready")
        while !isfile(output * ".go")
            sleep(0.2)
        end
    end
    for (name, b, types) in benchmarks
        trial = minimum(run(b))
        push!(lines, join((package, name, type, trial.time, trial.memory, trial.allocs, types), '\t'))
    end
    write(output * ".tsv", join(lines, '\n') * "\n")
    foreach(suffix -> rm(output * suffix; force = true), (".ready", ".go"))
end
