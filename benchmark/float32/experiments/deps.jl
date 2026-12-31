# julia deps.jl <folder of the clones>
using Pkg
deps() = Set(p.name for p in values(Pkg.dependencies()))
Pkg.activate(temp = true)
Pkg.develop([PackageSpec(path = joinpath(ARGS[1], "$p.jl")) for p in ("FinancialToolbox", "PatternVectors", "FinancialClosedForms", "FinancialMonteCarlo", "FinancialFFT")]; io = devnull)
a = deps(); Pkg.add("SLEEFPirates"; io = devnull); b = deps()
println("packages of FinancialFFT: ", length(a), ", with SLEEFPirates: ", length(b), "; new: ", join(sort(collect(setdiff(b, a))), ", "))
for code in ("using FinancialFFT", "using FinancialFFT, SLEEFPirates")
    t = minimum(@elapsed(run(pipeline(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $code`; stdout = devnull, stderr = devnull))) for _ = 1:5)
    println(rpad(code, 36), round(t; digits = 2), " s (process included)")
end
