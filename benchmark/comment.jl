# The comparison of a commit with its baseline on every runner, as markdown: from the files of benchmark/comparison.jl,
# one column per runner. Base Julia only, so the job that posts the comment installs no package. On CI
# (.github/workflows/benchmark.yml), for the comment of a pull request and the summary of each job:
#     julia benchmark/comment.jl <file.toml>... > comment.md
# The first line marks the comment, so the workflow edits it on each push instead of adding one. The environment
# variables BASELINE_NAME ("master", "the previous commit") and RUN_URL (the workflow run) fill in the text.
using TOML, Printf

const COMMENT_MARKER = "<!-- benchmark-comparison -->"
# A change of the minimum time is marked beyond this fraction: times of a few ns on shared runners move by 5–10% between
# runs, and the 5% of BenchmarkTools flags some of them
const TIME_TOLERANCE = 0.15
# Memory does not depend on the runner's load: any change beyond 1% is shown
const MEMORY_TOLERANCE = 0.01
# A benchmark "<input>, scalar path" times the broadcast of "<input>" with VECTORIZED_BROADCASTS off (benchmarks.jl)
const SCALAR_PATH = ", scalar path"

format_time(t) = t < 1e3 ? @sprintf("%.1f ns", t) : t < 1e6 ? @sprintf("%.2f μs", t / 1e3) : @sprintf("%.2f ms", t / 1e6)
format_memory(m) = m < 1024 ? string(m, " B") : m < 1024^2 ? @sprintf("%.1f KiB", m / 1024) : @sprintf("%.1f MiB", m / 1024^2)
format_id(id) = string("`", replace(first(id), "|" => "\\|"), "`", join((" · " * replace(key, "|" => "\\|") for key in id[2:end])))
short_commit(commit) = first(commit, 7)

has_baseline(entry) = haskey(entry, "baseline_time")
time_ratio(entry) = entry["time"] / entry["baseline_time"]
beyond_tolerance(ratio) = abs(log(ratio)) > log1p(TIME_TOLERANCE)
ratio_marker(ratio) = !beyond_tolerance(ratio) ? "" : ratio < 1 ? "🟢 " : "🔴 "
time_changed(entry) = beyond_tolerance(time_ratio(entry))
memory_changed(entry) = abs(entry["memory"] - entry["baseline_memory"]) > MEMORY_TOLERANCE * entry["baseline_memory"]
is_significant(entry) = has_baseline(entry) && (time_changed(entry) || memory_changed(entry))

function memory_text(entry)
    memory, baseline_memory = entry["memory"], entry["baseline_memory"]
    baseline_memory == 0 && return string("memory +", format_memory(memory))
    memory == 0 && return string("memory −", format_memory(baseline_memory))
    return @sprintf("memory %.2f×", memory / baseline_memory)
end

# The cell of a benchmark against the baseline: the ratio of the minimum times, marked when it changed beyond the
# tolerance, the memory when it changed; with the time of the commit when all is true
function ratio_cell(entry; with_time::Bool = false)
    entry === nothing && return "–"
    has_baseline(entry) || return format_time(entry["time"])
    ratio = time_ratio(entry)
    cell = @sprintf("%s%.2f", ratio_marker(ratio), ratio)
    with_time && (cell *= string(" (", format_time(entry["time"]), ")"))
    memory_changed(entry) && (cell *= string(", ", memory_text(entry)))
    return cell
end

is_scalar_path(id) = endswith(last(id), SCALAR_PATH)
vectorized_id(id) = [id[1:(end-1)]; chopsuffix(last(id), SCALAR_PATH)]

# The cell of a pair of benchmarks on one runner: the time of the vectorized path over that of the scalar path, both
# times in brackets. Both paths are of this commit, so a faster one gets no 🟢, which read as a gain of the pull request
# (#120); 🔴 marks a vectorized path that should not be taken.
function path_cell(vectorized, scalar)
    (vectorized === nothing || scalar === nothing) && return "–"
    ratio = vectorized["time"] / scalar["time"]
    return @sprintf("%s%.2f (%s, %s)", ratio > 1 ? ratio_marker(ratio) : "", ratio, format_time(vectorized["time"]), format_time(scalar["time"]))
end

function table(io::IO, comparisons, ids, cell)
    println(io, "| Benchmark | ", join((comparison["runner"] for comparison in comparisons), " | "), " |")
    println(io, "|:--", repeat("|--:", length(comparisons)), "|")
    for id in ids
        cells = (cell(get(comparison["entries"], id, nothing)) for comparison in comparisons)
        println(io, "| ", format_id(id), " | ", join(cells, " | "), " |")
    end
end

function comment_markdown(io::IO, files; baseline_name::AbstractString = get(ENV, "BASELINE_NAME", "the baseline"), run_url::AbstractString = get(ENV, "RUN_URL", ""))
    comparisons = map(files) do file
        comparison = TOML.parsefile(file)
        comparison["entries"] = Dict(entry["id"] => entry for entry in comparison["benchmarks"])
        return comparison
    end
    sort!(comparisons, by = comparison -> (get(comparison, "arch", "") != "x86_64", comparison["runner"]))  # x64 first
    ids = sort!(unique(id for comparison in comparisons for id in keys(comparison["entries"])))
    entries(id) = (get(comparison["entries"], id, nothing) for comparison in comparisons)
    changed = filter(id -> any(entry -> entry !== nothing && is_significant(entry), entries(id)), ids)
    added = filter(id -> !is_scalar_path(id) && all(entry -> entry === nothing || !has_baseline(entry), entries(id)), ids)
    pairs = [(vectorized_id(id), id) for id in ids if is_scalar_path(id)]
    tolerance = round(Int, 100 * TIME_TOLERANCE)

    println(io, COMMENT_MARKER)
    println(io, "### Benchmarks against ", baseline_name)
    println(io)
    println(io, "Minimum time of this commit over that of ", baseline_name, ", both measured in the same job on each runner: ")
    println(io, "🟢 more than ", tolerance, "% faster, 🔴 more than ", tolerance, "% slower. Memory is shown where it changed.")
    println(io)
    if isempty(changed)
        println(io, "No benchmark changed by more than ", tolerance, "% in time or 1% in memory.")
    else
        table(io, comparisons, changed, ratio_cell)
    end
    if !isempty(pairs)
        println(io)
        println(io, "#### Vectorized against scalar path, both of this commit")
        println(io)
        println(io, "Not a comparison with ", baseline_name, ": the same broadcast with and without `FinancialToolbox.VECTORIZED_BROADCASTS[]`. ")
        println(io, "Below 1 the vectorized path is faster. In brackets the two minimum times.")
        println(io)
        println(io, "| Benchmark | ", join((comparison["runner"] for comparison in comparisons), " | "), " |")
        println(io, "|:--", repeat("|--:", length(comparisons)), "|")
        for (vectorized, scalar) in pairs
            cells = (path_cell(get(comparison["entries"], vectorized, nothing), get(comparison["entries"], scalar, nothing)) for comparison in comparisons)
            println(io, "| ", format_id(vectorized), " | ", join(cells, " | "), " |")
        end
    end
    if !isempty(added)
        println(io)
        println(io, "New benchmarks, not in ", baseline_name, " (minimum time):")
        println(io)
        table(io, comparisons, added, ratio_cell)
    end
    println(io)
    println(io, "<details><summary>All ", length(ids), " benchmarks: ratio (minimum time of this commit)</summary>")
    println(io)
    table(io, comparisons, ids, entry -> ratio_cell(entry; with_time = true))
    println(io)
    println(io, "</details>")
    println(io)
    for comparison in comparisons
        threads = comparison["threads"] == 1 ? "1 thread" : string(comparison["threads"], " threads")
        println(io, "- **", comparison["runner"], "**: ", comparison["cpu"], ", ", threads, ", Julia ", comparison["julia"], "; ", short_commit(comparison["commit"]), " against ", short_commit(comparison["baseline_commit"]), ".")
    end
    isempty(run_url) || println(io, "\n[Workflow run](", run_url, ")")
    return io
end

if abspath(PROGRAM_FILE) == @__FILE__
    comment_markdown(stdout, ARGS)
end
