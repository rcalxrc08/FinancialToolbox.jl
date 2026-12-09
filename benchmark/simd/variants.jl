# The package built a second time from src/, as a module of its own, with exp, log, sqrt, cbrt, erfc, erfcx and erfinv
# of Float32 and Float64 rebound to kernels.jl (other number types keep Base and SpecialFunctions), every function
# @inline, and optionally:
#   selects = true: every @lbr_branch evaluates both sides (ifelse) and the Householder loop runs `steps` unrolled
#                   steps (4, the default n_iter_max of blsimpv; a larger n_iter_max is capped at it), a step kept only while not converged, so that a broadcast of blsimpv has no branch;
#   solver = true:  (with selects) Let's Be Rational restructured with one Householder step shared by every branch
#                   (solver.jl), so that a step evaluates erfcx twice and log once whatever the branch;
#   checks = false: the domain checks (check_positive, blcheck) do nothing, which shows the cost of their throw.
# An experiment for #95/#96: it measures what vectorized broadcasts would give, src/ is unchanged.
using SpecialFunctions, ChainRulesCore, Dates, IrrationalConstants, MuladdMacro

const SRC = normpath(joinpath(@__DIR__, "..", "..", "src"))

const SKIP = ("@", "const ", "using ", "import ", "include", "macro ", "export", "module ", "end", "#", "IrrationalConstants.")
# @inline in front of every top-level function definition
function inline_all(src)
    out = String[]
    for line in split(src, '\n')
        if startswith(line, "function ")
            line = "@inline " * line
        elseif startswith(line, "@muladd function ")
            line = "@inline " * line
        elseif !isempty(line) && !any(p -> startswith(line, p), SKIP) && !startswith(line, ' ') && occursin(r"^[^\s=]+\(.*\)(\s+where\s+[^=]+)?\s+=\s", line)
            line = "@inline " * line
        end
        push!(out, line)
    end
    return join(out, '\n')
end

const SELECT_LBR_IF = "@inline lbr_if(cond::Bool, a, b) = ifelse(cond, a(), b())"
unrolled_householder(steps) = """
@inline function householder_iterations(step, s, N, tol)
    converged = false
    Base.Cartesian.@nexprs $steps i -> begin
        ds = step(s)
        s_next = s + ds
        active = !converged & (i <= N)
        converged = converged | (active & !(abs(ds) > tol * s_next))
        s = ifelse(active, s_next, s)
    end
    return s
end
"""

function load_variant(name::Symbol; selects::Bool, checks::Bool, steps::Int = 4, solver::Bool = false)
    solver && !selects && error("solver = true needs selects = true")
    lbr = read(joinpath(SRC, "04_implied_volatility", "financial_lets_be_rational.jl"), String)
    coefficients = read(joinpath(SRC, "04_implied_volatility", "financial_lets_be_rational_coefficients.jl"), String)
    lbr = replace(lbr, "using SpecialFunctions: erf, erfc, erfcx, erfinv\n" => "", "include(\"financial_lets_be_rational_coefficients.jl\")" => coefficients)
    if selects
        lbr = replace(lbr, "@inline lbr_if(cond::Bool, a, b) = cond ? a() : b()" => SELECT_LBR_IF)
        lbr = replace(lbr, r"@inline function householder_iterations\(step, s, N, tol\)\n.*?\n    return s\nend\n"s => unrolled_householder(steps))
        occursin("ifelse(cond, a(), b())", lbr) && occursin("@nexprs", lbr) || error("the solver source changed: update variants.jl")
    end
    files = ("01_dates/dates.jl" => read(joinpath(SRC, "01_dates", "dates.jl"), String), "02_pricing/financial.jl" => read(joinpath(SRC, "02_pricing", "financial.jl"), String), "03_barriers/financial_barrier.jl" => read(joinpath(SRC, "03_barriers", "financial_barrier.jl"), String), "04_implied_volatility/financial_implied_volatility.jl" => read(joinpath(SRC, "04_implied_volatility", "financial_implied_volatility.jl"), String), "04_implied_volatility/financial_lets_be_rational.jl" => lbr, "05_value_and_partials/financial_value_and_partials.jl" => read(joinpath(SRC, "05_value_and_partials", "financial_value_and_partials.jl"), String))
    m = Module(name)
    Core.eval(m, quote
        import SpecialFunctions
        using Dates, ChainRulesCore
        # Horner's scheme inlined at every degree (Base.evalpoly is not inlined for the long tuples of the solver)
        @inline evalpoly(x, p::Tuple{Any}) = p[1]
        @inline evalpoly(x, p::Tuple) = muladd(x, evalpoly(x, Base.tail(p)), p[1])
        Base.include($m, $(joinpath(@__DIR__, "kernels.jl")))
        const IEEE = Union{Float32, Float64}
        @inline exp(x) = Base.exp(x)
        @inline exp(x::IEEE) = k_exp(x)
        @inline log(x) = Base.log(x)
        @inline log(x::IEEE) = k_log(x)
        @inline sqrt(x) = Base.sqrt(x)
        @inline sqrt(x::IEEE) = Base.sqrt_llvm(x) # NaN, not a DomainError, below 0: both sides of a select are evaluated
        @inline cbrt(x) = Base.cbrt(x)
        @inline cbrt(x::IEEE) = k_cbrt(x)
        @inline erfc(x) = SpecialFunctions.erfc(x)
        @inline erfc(x::IEEE) = k_erfc(x)
        @inline erfcx(x) = SpecialFunctions.erfcx(x)
        @inline erfcx(x::IEEE) = k_erfcx(x)
        @inline erfinv(x) = SpecialFunctions.erfinv(x)
        erf(x) = SpecialFunctions.erf(x) # only in constants
    end)
    for (file, src) in files
        # the checks of blimpv_impl in a let block: the closure of ignore_derivatives would be a call per element
        src = replace(src, "ChainRulesCore.ignore_derivatives() do" => "let")
        Base.include_string(m, inline_all(src), file)
    end
    Core.eval(m, quote
        # erfinv(x) = Φ⁻¹((1 + x)/2)/√2 through the solver's own inverse normal cdf (its branches are @lbr_branch), with
        # u = x/2 passed directly so that a small x keeps its precision
        @inline function erfinv(x::IEEE)
            u = x / 2
            p = (1 + x) / 2
            z = @lbr_branch(abs(u) < Φ1_minus_half, inverse_norm_cdf_minus_half_for_midrange_probabilities(u), (@lbr_branch(u > 0, -inverse_norm_cdf_for_low_probabilities((1 - x) / 2), inverse_norm_cdf_for_low_probabilities(p))))
            return z * IrrationalConstants.invsqrt2
        end
    end)
    # the restructured solver (solver.jl): one shared Householder step for every branch
    solver && Base.include_string(m, inline_all(replace(read(joinpath(@__DIR__, "solver.jl"), String), "__STEPS__" => string(steps))), "solver.jl")
    checks || Core.eval(m, :(@inline check_positive(x, message::String) = nothing))
    return m
end
