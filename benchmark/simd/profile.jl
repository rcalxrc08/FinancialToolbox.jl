# Where the time of a vectorized blsimpv goes (#95): the shared-step solver of solver.jl with one piece at a time
# replaced by a trivial stub; the time saved is what that piece costs. With selects the timing does not depend on the
# values (subnormals aside: `ftz` flushes them, to check), so stubs returning meaningless numbers are fine.
#   julia -t1 --project=benchmark/simd benchmark/simd/profile.jl [Float64|Float32] [ftz]   (about 15 minutes)
include("variants.jl")
include("kernels.jl")
using FinancialToolbox, BenchmarkTools, Printf, Random, InteractiveUtils

const T = get(ARGS, 1, "Float64") == "Float32" ? Float32 : Float64
const STEPS = T == Float64 ? 2 : 1 # the steps each type needs (run.jl)
get(ARGS, 2, "") == "ftz" && set_zero_subnormals(true)

bc6(f, out, S0, Ks, r, M, Xs, d) = (out .= f.(S0, Ks, r, M, Xs, d))
function lanes(f, types)
    io = IOBuffer()
    code_llvm(io, f, types; debuginfo = :none)
    return maximum((parse(Int, m[1]) for m in eachmatch(r"<(\d+) x (?:float|double)>", String(take!(io)))); init = 1)
end

const STUBS = [("full", STEPS, []), ("one step less", STEPS - 1, []), ("no step (initial guess and wrapper)", 0, []), ("step: region I, asymptotic expansion", STEPS, [:(@inline asymptotic_expansion_of_scaled_normalised_black(h, t) = h * t)]), ("step: region II, small-t expansion and Y'", STEPS, [:(@inline small_t_expansion_given_Yprime(h, t, a) = a * t), :(@inline Yprime_given_erfcx(h, e) = e)]), ("step: erfc and erfcx", STEPS, [:(@inline erfc_and_erfcx(q) = (q, q)), :(@inline erfc_and_erfcx_nonnegative(q) = (q, q))]), ("step: Householder(4)", STEPS, [:(@inline householder4(n, a, b, c) = a)]), ("every log", STEPS, [:(@inline log(x::IEEE) = x)]), ("guess: b_l and b_u", STEPS, [:(@inline bl_over_bmax(s) = s / 16), :(@inline bu_over_bmax(s) = s / 2)]), ("guess: one_minus_erfcx", STEPS, [:(@inline one_minus_erfcx(x) = x)]), ("guess: rational cubic interpolation", STEPS, [:(@inline rational_cubic_interpolation(x, a, b, c, d, e, f, r) = x * r), :(@inline convex_rational_cubic_control_parameter(left, a, b, c, d, e, f, g, h) = a)]), ("guess: inverse normal cdf", STEPS, [:(@inline inverse_norm_cdf_given_tail(u, tail) = u)])]

Random.seed!(2)
n = 1000
K = T.(5 .+ 10 .* rand(n))
σ = T.(0.1 .+ 0.5 .* rand(n))
S0, r, M, d = T(10), T(0.02), T(2), T(0.01)
P = FinancialToolbox.blsprice.(S0, K, r, M, σ, d)
out = similar(K)
@printf("%s, blsimpv broadcast per option (flush subnormals: %s); package %.1f ns\n", T, get_zero_subnormals(), minimum(@benchmark bc6($(FinancialToolbox.blsimpv), $out, $S0, $K, $r, $M, $P, $d)).time / n)
for (i, (name, steps, stubs)) in enumerate(STUBS)
    m = load_variant(Symbol("Profile", i); selects = true, checks = false, steps = steps, solver = true)
    foreach(s -> Core.eval(m, s), stubs)
    f = Base.invokelatest(getproperty, m, :blsimpv)
    time = Base.invokelatest(() -> minimum(@benchmark bc6($f, $out, $S0, $K, $r, $M, $P, $d)).time / n)
    width = Base.invokelatest(lanes, bc6, (typeof(f), Vector{T}, T, Vector{T}, T, T, Vector{T}, T))
    @printf("  %-42s %7.1f ns  SIMD×%d\n", name, time, width)
end
