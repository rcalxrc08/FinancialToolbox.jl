# The ratios Float32 / Float64 from the files of raw/: julia compare.jl raw [package]. Prints the type and accuracy problems first, then every case.
using Serialization
include("tolerances.jl")
folder = ARGS[1]
only_package = length(ARGS) > 1 ? ARGS[2] : ""
times = Dict{Tuple{String, String, String}, Vector{Float64}}()
memory = Dict{Tuple{String, String, String}, String}()
types = Dict{Tuple{String, String, String}, String}()
order = Tuple{String, String}[]
problems = String[]
for file in sort(filter(endswith(".tsv"), readdir(folder; join = true)))
    for line in eachline(file)
        fields = split(line, '\t')
        package, name, type = String.(fields[1:3])
        isempty(only_package) || package == only_package || continue
        (package, name) in order || push!(order, (package, name))
        if fields[4] == "ERROR"
            message = "$package | $name | $type: $(fields[5])"
            message in problems || push!(problems, message)
            continue
        end
        key = (package, name, type)
        push!(get!(times, key, Float64[]), parse(Float64, fields[4]))
        memory[key] = "$(fields[5]) B, $(fields[6]) allocations"
        types[key] = String(fields[7])
        types[key] in (type, "") || (m = "$package | $name | $type: the result has the type $(types[key])"; m in problems || push!(problems, m))
    end
end
values_of(package, type) = mapreduce(deserialize, merge, filter(f -> startswith(basename(f), package) && endswith(f, "_$(type)_1.jls"), readdir(folder; join = true)); init = Dict{String, Any}())
for package in unique(first.(order))
    v64, v32 = values_of(package, "Float64"), values_of(package, "Float32")
    allowed = tolerances(package)
    for (name, a) in v64
        haskey(v32, name) && haskey(allowed, name) || continue
        b = v32[name]
        if length(a) != length(b)
            push!(problems, "$package | $name: $(length(a)) numbers against $(length(b))")
        elseif !isempty(a)
            gap = maximum(abs, a - b) / max(maximum(abs, a), floatmin())
            gap <= allowed[name] || push!(problems, "$package | $name: relative difference $(round(gap; sigdigits = 2)), allowed $(allowed[name])")
        end
    end
end
println("# Problems (", length(problems), ")")
foreach(println, problems)
println("\n# package | case | Float64 ns | Float32 ns | ratio | rounds | Float64 memory | Float32 memory")
for (package, name) in order
    a, b = get(times, (package, name, "Float64"), nothing), get(times, (package, name, "Float32"), nothing)
    (isnothing(a) || isnothing(b)) && continue
    println(join((package, name, round(minimum(a); sigdigits = 4), round(minimum(b); sigdigits = 4), round(minimum(b) / minimum(a); digits = 3), length(b), memory[(package, name, "Float64")], memory[(package, name, "Float32")]), " | "))
end
