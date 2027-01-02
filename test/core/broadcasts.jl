# Vectorized broadcasts (stage 06, D-012): which broadcasts take the branch-free element functions, their values against
# the scalar calls, the errors of invalid elements, borderline and NaN elements, the accuracy of the implied volatility
# on a wide grid (which checks the Householder steps of each type), allocations, the other paths. Vectorization:
# core/vectorization.jl.
include(joinpath(@__DIR__, "..", "setup.jl"))
using JLArrays, ForwardDiff, Random
const FT = FinancialToolbox

# the element function a broadcast evaluates: the one an ElementFunction chose when the broadcast was built
chosen(e::FT.ElementFunction) = e.vectorized ? e.branch_free : e.scalar
chosen(f) = f
element_function(f, args...) = chosen(Broadcast.broadcasted(f, args...).f)
# the exception thrown by f(), nothing if none
thrown(f) =
    try
        f()
        nothing
    catch e
        e
    end
max_relative_difference(a, b) = maximum(abs.(a .- b) ./ abs.(b))

Random.seed!(3)
const n = 101

@testset "Branch-free element functions" begin
    for T in (Float32, Float64)
        K = T.(5 .+ 10 .* rand(n))
        σ = T.(0.1 .+ 0.5 .* rand(n))
        flags = rand(Bool, n)
        S0, r, M, d = T(10), T(0.02), T(2), T(0.01)
        tol = T == Float32 ? 1e-4 : 1e-12
        P = blsprice.(S0, K, r, M, σ, d, flags)
        PB = blkprice.(S0, K, r, M, σ, flags)
        @test eltype(P) == eltype(PB) == T
        @test element_function(blsprice, S0, K, r, M, σ, d) === FT.blsprice_branch_free
        @test element_function(blsprice, S0, K, r, M, σ, d, flags) === FT.blsprice_branch_free
        @test element_function(blkprice, S0, K, r, M, σ, flags) === FT.blkprice_branch_free
        @test element_function(blsimpv, S0, K, r, M, P, d, flags) === FT.blsimpv_branch_free
        @test element_function(blsimpv, S0, K, r, M, P, d, flags, T(1e-6), 3) === FT.blsimpv_branch_free
        @test element_function(blkimpv, S0, K, r, M, PB, flags) === FT.blkimpv_branch_free
        # integers, ranges, nested lazy broadcasts; flags as a BitVector, taken as a Vector{Bool} (whose loads vectorize)
        @test element_function(blsprice, 10, K, 0, 2, σ, 0) === FT.blsprice_branch_free
        @test element_function(blsprice, S0, range(T(5), T(15), length = n), r, M, σ, d) === FT.blsprice_branch_free
        @test element_function(blsprice, S0, Broadcast.broadcasted(*, K, 2), r, M, σ, d) === FT.blsprice_branch_free
        bc = Broadcast.broadcasted(blsimpv, S0, K, r, M, P, d, BitVector(flags))
        @test chosen(bc.f) === FT.blsimpv_branch_free && bc.args[end] isa Vector{Bool} && copy(bc) == blsimpv.(S0, K, r, M, P, d, flags)
        # one-dimensional broadcasts only (the loops that vectorize): numbers only, a grid, a vector of length 1 extruded
        # along the others and a matrix take the scalar functions
        @test element_function(blsprice, S0, K[1], r, M, σ[1], d) === blsprice
        @test element_function(blsprice, S0, K, r, [M, 2M]', σ, d) === blsprice
        @test element_function(blsprice, S0, K, r, [M], σ, d) === blsprice
        @test element_function(blsprice, S0, reshape(K, :, 1), r, M, σ, d) === blsprice
        # within ulps of the scalar calls (relative to the prices; of the volatilities for well conditioned options)
        @test max_relative_difference(P, map((k, v, f) -> blsprice(S0, k, r, M, v, d, f), K, σ, flags)) < tol
        @test max_relative_difference(PB, map((k, v, f) -> blkprice(S0, k, r, M, v, f), K, σ, flags)) < tol
        @test max_relative_difference(blsimpv.(S0, K, r, M, P, d, flags), map((k, p, f) -> blsimpv(S0, k, r, M, p, d, f), K, P, flags)) < tol
        @test max_relative_difference(blkimpv.(S0, K, r, M, PB, flags), map((k, p, f) -> blkimpv(S0, k, r, M, p, f), K, PB, flags)) < tol
        @test max_relative_difference(blsimpv.(S0, K, r, M, P, d, flags), σ) < 100 * tol
        @test blsprice.(S0, K .* 1, r, M, σ, d) == blsprice.(S0, K, r, M, σ, d)
        @test blsprice.(S0, K[1], r, M, σ[1], d) isa T
        @test blsprice.(10, K, 0, 2, σ, 0) ≈ map((k, v) -> blsprice(10, k, 0, 2, v, 0), K, σ) rtol = tol
        # mixed types promote as in the scalar calls
        @test eltype(blsprice.(S0, K, 0.02, M, σ, d)) == typeof(blsprice(S0, K[1], 0.02, M, σ[1], d))
        @test eltype(blsimpv.(S0, K, r, M, P, 0.01, flags)) == typeof(blsimpv(S0, K[1], r, M, P[1], 0.01, flags[1]))
    end
end

# The scalar broadcast (and its errors) for invalid, borderline and NaN elements
@testset "Errors and borderline elements" begin
    for T in (Float32, Float64)
        K = T.(5 .+ 10 .* rand(n))
        σ = T.(0.1 .+ 0.5 .* rand(n))
        S0, r, M, d = T(10), T(0.02), T(2), T(0.01)
        P = blsprice.(S0, K, r, M, σ, d)
        with(x, i, v) = (y = copy(x); y[i] = v; y)
        # the error of the scalar call on the invalid element
        same_error(bc, scalar) = (e = thrown(bc); e !== nothing && typeof(e) == typeof(thrown(scalar)) && (!(e isa DomainError) || (e.msg == thrown(scalar).msg && isequal(e.val, thrown(scalar).val))))
        @test same_error(() -> blsprice.(S0, with(K, 7, -one(T)), r, M, σ, d), () -> blsprice(S0, -one(T), r, M, σ[7], d))
        @test same_error(() -> blsprice.(S0, K, r, M, with(σ, 3, zero(T)), d), () -> blsprice(S0, K[3], r, M, zero(T), d))
        @test same_error(() -> blsprice.(-S0, K, r, M, σ, d), () -> blsprice(-S0, K[1], r, M, σ[1], d))
        @test same_error(() -> blkprice.(S0, K, r, zero(T), σ), () -> blkprice(S0, K[1], r, zero(T), σ[1]))
        @test same_error(() -> blsimpv.(S0, with(K, 5, -one(T)), r, M, P, d), () -> blsimpv(S0, -one(T), r, M, P[5], d))
        @test same_error(() -> blsimpv.(S0, K, r, M, with(P, 9, zero(T)), d), () -> blsimpv(S0, K[9], r, M, zero(T), d))
        @test same_error(() -> blsimpv.(S0, K, r, M, with(P, 9, S0), d), () -> blsimpv(S0, K[9], r, M, S0, d))
        # a price below the one for a volatility of zero
        @test same_error(() -> blsimpv.(S0, with(K, 9, T(5)), r, M, with(P, 9, T(4)), d), () -> blsimpv(S0, T(5), r, M, T(4), d))
        @test same_error(() -> blkimpv.(S0, with(K, 9, T(5)), r, M, with(P, 9, T(4))), () -> blkimpv(S0, T(5), r, M, T(4)))
        @test same_error(() -> blkimpv.(S0, K, r, M, P, false, T(1e-6), 0), () -> blkimpv(S0, K[1], r, M, P[1], false, T(1e-6), 0))
        @test same_error(() -> blsimpv.(S0, K, r, M, P, d, true, -one(T)), () -> blsimpv(S0, K[1], r, M, P[1], d, true, -one(T)))
        # a flag of another type: the MethodError of call_put_sign
        @test thrown(() -> blsprice.(S0, K, r, M, σ, d, 1)) isa MethodError
        @test thrown(() -> blsimpv.(S0, K, r, M, P, d, 1)) isa MethodError
        # NaN, Inf and prices at the bound take the scalar broadcast, with its values
        Kn = with(K, 4, T(NaN))
        @test element_function(blsprice, S0, Kn, r, M, σ, d) === blsprice
        @test isequal(blsprice.(S0, Kn, r, M, σ, d), map((k, v) -> blsprice(S0, k, r, M, v, d), Kn, σ))
        @test element_function(blsprice, S0, K, T(Inf), M, σ, d) === blsprice
        bound = S0 * exp(r * M) * exp(-d * M)
        Pb = with(P, 2, bound * (1 - 8 * eps(T)) / exp(r * M))
        @test element_function(blsimpv, S0, K, r, M, Pb, d) === blsimpv
        @test isequal(blsimpv.(S0, K, r, M, Pb, d), map((k, p) -> blsimpv(S0, k, r, M, p, d), K, Pb))
        # one type of broadcast whatever the values, the choice a field of its element function (with a Union of two
        # broadcasts, Enzyme failed on a broadcast whose result feeds another one)
        flags = [isodd(i) for i = 1:n]
        Pf = blsprice.(S0, K, r, M, σ, d, flags)
        @test (@inferred Broadcast.broadcasted(blsimpv, S0, K, r, M, Pf, d, BitVector(flags))) isa Broadcast.Broadcasted
        @test typeof(Broadcast.broadcasted(blsprice, S0, Kn, r, M, σ, d)) === typeof(Broadcast.broadcasted(blsprice, S0, K, r, M, σ, d))
        # the loops of the chosen function: fused into another broadcast (evaluated first), in place, lazy (the element
        # function called element by element); with an invalid element the scalar function, its values and its errors
        σ_impv = blsimpv.(S0, K, r, M, Pf, d, flags)
        @test blsimpv.(S0, K, r, M, Pf, d, flags) .- σ == σ_impv .- σ
        out = similar(K)
        out .= blsimpv.(S0, K, r, M, Pf, d, flags) .- σ
        @test out == σ_impv .- σ
        @test sum(Broadcast.instantiate(Broadcast.broadcasted(blsprice, S0, K, r, M, σ, d, flags))) ≈ sum(Pf)
        @test isequal(blsprice.(S0, Kn, r, M, σ, d) .* 2, 2 .* map((k, v) -> blsprice(S0, k, r, M, v, d), Kn, σ))
        @test isequal(out .= blsprice.(S0, Kn, r, M, σ, d), map((k, v) -> blsprice(S0, k, r, M, v, d), Kn, σ))
        Kneg = with(K, 3, -one(T))
        @test same_error(() -> blsprice.(S0, Kneg, r, M, σ, d) .- 1, () -> blsprice(S0, -one(T), r, M, σ[3], d))
        @test same_error(() -> sum(Broadcast.instantiate(Broadcast.broadcasted(blsprice, S0, Kneg, r, M, σ, d))), () -> blsprice(S0, -one(T), r, M, σ[3], d))
    end
end

# The predicates of the broadcasts, folded at compile time there, called at run time
dynamic(f, args...) = Base.invokelatest(f, args...)
@testset "Predicates" begin
    @test dynamic(FT.is_flag, true) && !dynamic(FT.is_flag, 1)
    @test dynamic(FT.branch_free_argument, 1.0f0) && dynamic(FT.branch_free_argument, [true]) && !dynamic(FT.branch_free_argument, big(1.0))
    @test dynamic(FT.same_axes, Broadcast.instantiate(Broadcast.broadcasted(+, [1.0], 2.0)), 2.0)
    @test dynamic(FT.n_inputs, FT.blsimpv_branch_free) == 6 && dynamic(FT.n_inputs, FT.blkprice_branch_free) == 5
    @test dynamic(FT.n_inputs, FT.ElementFunction(blsimpv, FT.blsimpv_branch_free, true)) == 6
    @test dynamic(FT.tangent_or_false, FT.ChainRulesCore.NoTangent()) === false
end

# Accuracy of the implied volatility on a wide grid (log-moneyness in [-3, 3], σ from 0.01 to 4, T from 0.02 to 10,
# calls and puts), of the options the broadcasts solve with the branch-free functions: the backward error
# |price(σ̂) - P|/P, with the price at σ̂ in BigFloat, within twice the one of the scalar calls. With one Householder step
# in Float32 and two in Float64 (householder_steps of financial_lets_be_rational_branch_free.jl).
@testset "Implied volatility on a wide grid" begin
    for T in (Float32, Float64)
        options = [(T(100), T(100 * exp(logm)), T(0.01), T(Tm), T(σ), call) for logm in range(-3, 3, length = 41) for σ in (0.01, 0.05, 0.2, 0.6, 1.5, 4.0) for Tm in (0.02, 1.0, 10.0) for call in (true, false)]
        prices = [blsprice(S0, K, r, M, σ, zero(T), call) for (S0, K, r, M, σ, call) in options]
        keep = [FT.blsimpv_valid(S0, K, r, M, P, zero(T), call) && P >= floatmin(T) for ((S0, K, r, M, σ, call), P) in zip(options, prices)]
        options, prices = options[keep], prices[keep]
        S0, K, r, M, _, flags = (getindex.(options, i) for i = 1:6)
        @test length(prices) > 1000
        @test element_function(blsimpv, S0, K, r, M, prices, zero(T), flags) === FT.blsimpv_branch_free
        vectorized = blsimpv.(S0, K, r, M, prices, zero(T), flags)
        scalar = map((s, k, rr, m, p, f) -> blsimpv(s, k, rr, m, p, zero(T), f), S0, K, r, M, prices, flags)
        function backward_error(v, s, k, rr, m, p, f)
            v > 0 || return Float64(abs(max((f ? 1 : -1) * (big(s) - big(k) * exp(-big(rr) * big(m))), 0) - big(p)) / big(p))
            return Float64(abs(blsprice(big(s), big(k), big(rr), big(m), big(v), big(0), f) - big(p)) / big(p))
        end
        worst_vectorized = maximum(map(backward_error, vectorized, S0, K, r, M, prices, flags))
        worst_scalar = maximum(map(backward_error, scalar, S0, K, r, M, prices, flags))
        @test worst_vectorized <= 2 * worst_scalar
        @test worst_vectorized < (T == Float32 ? 1e-4 : 1e-12)
    end
end

# The vectorization of the loops: core/vectorization.jl
@testset "Allocations" begin
    price!(out, S0, K, r, M, σ, d) = (out .= blsprice.(S0, K, r, M, σ, d))
    impv!(out, S0, K, r, M, P, d) = (out .= blsimpv.(S0, K, r, M, P, d))
    impv_flags!(out, S0, K, r, M, P, d, flags) = (out .= blsimpv.(S0, K, r, M, P, d, flags))
    for T in (Float32, Float64)
        K = T.(5 .+ 10 .* rand(n))
        σ = T.(0.1 .+ 0.5 .* rand(n))
        S0, r, M, d = T(10), T(0.02), T(2), T(0.01)
        out = similar(K)
        P = copy(price!(out, S0, K, r, M, σ, d))
        impv!(out, S0, K, r, M, P, d)
        @test (@allocated price!(out, S0, K, r, M, σ, d)) == 0
        @test (@allocated impv!(out, S0, K, r, M, P, d)) == 0
        # flags as a BitVector: only the copy as a Vector{Bool} (and the Union of the two broadcasts), with arrays of
        # rates, maturities and dividends too, where Julia may widen the arguments of broadcasted to Vararg{Any} (976 B)
        rs, Ms, ds, bits = fill(r, n), fill(M, n), fill(d, n), BitVector(rand(Bool, n))
        Pb = blsprice.(S0, K, rs, Ms, σ, ds, bits)
        impv_flags!(out, S0, K, rs, Ms, Pb, ds, bits)
        @test (@allocated impv_flags!(out, S0, K, rs, Ms, Pb, ds, bits)) <= 512
        @test max_relative_difference(out, σ) < (T == Float32 ? 1e-3 : 1e-8)
    end
end

# Values and partials of the broadcasts, branch-free (the rules of whole broadcasts, stage 06) against the scalar
# broadcast_value_and_partials of stage 05: each partial within ulps of the largest one; a top-level broadcast is
# materialized by branch_free_broadcast; an invalid element takes the scalar function and its error.
@testset "Values and partials" begin
    vp_function(f, args...) = Broadcast.broadcasted(FT.broadcast_value_and_partials, f, args...).f
    for T in (Float32, Float64)
        K = T.(5 .+ 10 .* rand(n))
        σ = T.(0.1 .+ 0.5 .* rand(n))
        flags = rand(Bool, n)
        S0, r, M, d = T(10), T(0.02), T(2), T(0.01)
        tol = T == Float32 ? 1e-4 : 1e-11
        P = blsprice.(S0, K, r, M, σ, d, flags)
        PB = blkprice.(S0, K, r, M, σ, flags)
        cases = ((blsprice, FT.blsprice_value_and_partials_branch_free, (S0, K, r, M, σ, d, flags)), (blkprice, FT.blkprice_value_and_partials_branch_free, (S0, K, r, M, σ, flags)), (blsimpv, FT.blsimpv_value_and_partials_branch_free, (S0, K, r, M, P, d, flags)), (blkimpv, FT.blkimpv_value_and_partials_branch_free, (S0, K, r, M, PB, flags)))
        for (f, f_vp, args) in cases
            @test vp_function(f, args...) === f_vp
            vectorized = FT.broadcast_value_and_partials.(f, args...)
            scalar = map((a...) -> FT.broadcast_value_and_partials(f, a...), map(x -> x isa AbstractArray ? x : fill(x, n), args)...)
            @test eltype(vectorized) == eltype(scalar)
            for i in eachindex(first(scalar))
                exact = getindex.(scalar, i)
                @test maximum(abs.(getindex.(vectorized, i) .- exact)) <= tol * maximum(abs.(exact))
            end
        end
        # a top-level broadcast over numbers and arrays: branch_free_broadcast, the values of the broadcast
        bc = Broadcast.broadcasted(blsimpv, S0, K, r, M, P, d, flags)
        @test parentmodule(which(Broadcast.materialize, Tuple{typeof(bc)})) === FT
        @test FT.branch_free_broadcast(bc.f, bc.args...) == copy(Broadcast.instantiate(bc))
        @test vp_function(blsprice, S0, K, r, M, -σ, d) === FT.broadcast_value_and_partials
        @test thrown(() -> FT.broadcast_value_and_partials.(blsprice, S0, K, r, M, -σ, d)) isa DomainError
    end
end

# VECTORIZED_BROADCASTS off: the broadcasts of the scalar functions, values and partials, as before the vectorized path
@testset "Switch of the vectorized path" begin
    vp_function(f, args...) = Broadcast.broadcasted(FT.broadcast_value_and_partials, f, args...).f
    K = 5 .+ 10 .* rand(n)
    σ = 0.1 .+ 0.5 .* rand(n)
    S0, r, M, d = 10.0, 0.02, 2.0, 0.01
    P = blsprice.(S0, K, r, M, σ, d)
    @test FT.VECTORIZED_BROADCASTS[]
    @test element_function(blsimpv, S0, K, r, M, P, d) === FT.blsimpv_branch_free
    FT.VECTORIZED_BROADCASTS[] = false
    try
        @test element_function(blsprice, S0, K, r, M, σ, d) === blsprice
        @test element_function(blsimpv, S0, K, r, M, P, d) === blsimpv
        @test vp_function(blsimpv, S0, K, r, M, P, d) === FT.broadcast_value_and_partials
        @test blsprice.(S0, K, r, M, σ, d) == [blsprice(S0, k, r, M, s, d) for (k, s) in zip(K, σ)]
        @test blsimpv.(S0, K, r, M, P, d) == [blsimpv(S0, k, r, M, p, d) for (k, p) in zip(K, P)]
    finally
        FT.VECTORIZED_BROADCASTS[] = true
    end
    @test element_function(blsimpv, S0, K, r, M, P, d) === FT.blsimpv_branch_free
end

# VECTORIZED_FLOAT64_SOLVER off, the default on arm64 (D-014): the implied volatilities computed in Float64 take the
# scalar path; those in Float32 (a Float64 tolerance included: not an input) and the prices the vectorized one
@testset "Float64 implied volatilities on 2-lane vectors" begin
    K = 5 .+ 10 .* rand(n)
    σ = 0.1 .+ 0.5 .* rand(n)
    S0, r, M, d = 10.0, 0.02, 2.0, 0.01
    P = blsprice.(S0, K, r, M, σ, d)
    PB = blkprice.(S0, K, r, M, σ)
    K32, P32 = Float32.(K), Float32.(P)
    @test FT.VECTORIZED_FLOAT64_SOLVER[]
    FT.VECTORIZED_FLOAT64_SOLVER[] = false
    try
        @test element_function(blsimpv, S0, K, r, M, P, d) === blsimpv
        @test element_function(blkimpv, S0, K, r, M, PB) === blkimpv
        @test Broadcast.broadcasted(FT.broadcast_value_and_partials, blsimpv, S0, K, r, M, P, d).f === FT.broadcast_value_and_partials
        @test element_function(blsimpv, 10.0f0, K32, 0.02, 2.0f0, P32, 0.01f0) === blsimpv
        @test element_function(blsimpv, 10.0f0, K32, 0.02f0, 2.0f0, P32, 0.01f0) === FT.blsimpv_branch_free
        @test element_function(blsimpv, 10.0f0, K32, 0.02f0, 2.0f0, P32, 0.01f0, true, 1e-6) === FT.blsimpv_branch_free
        @test element_function(blsprice, S0, K, r, M, σ, d) === FT.blsprice_branch_free
        @test blsimpv.(S0, K, r, M, P, d) == [blsimpv(S0, k, r, M, p, d) for (k, p) in zip(K, P)]
    finally
        FT.VECTORIZED_FLOAT64_SOLVER[] = true
    end
    @test element_function(blsimpv, S0, K, r, M, P, d) === FT.blsimpv_branch_free
end

# The rules of whole broadcasts (stage 06, #99): the forward pass computes the values only, the pullback the partials at
# the values again, in one pass, and frule the values and the tangents in one pass. Against the scalar partials of
# stage 05, on both paths: vectorized, and scalar for an argument broadcast along the vector (an array of length 1,
# whose cotangent is a sum) and for empty arrays. Memory: the values, then a cotangent per array argument, no partial.
rule_bytes(f, args) = @allocated FT.ChainRulesCore.rrule(FT.branch_free_broadcast, f, args...)
pullback_bytes(pullback, Δ) = @allocated pullback(Δ)
@testset "Rules of whole broadcasts" begin
    CRC = FT.ChainRulesCore
    for T in (Float32, Float64)
        K = T.(5 .+ 10 .* rand(n))
        σ = T.(0.1 .+ 0.5 .* rand(n))
        flags = rand(Bool, n)
        S0, r, M, d = T(10), T(0.02), T(2), T(0.01)
        P = blsprice.(S0, K, r, M, σ, d, flags)
        PB = blkprice.(S0, K, r, M, σ, flags)
        Δ = T.(rand(n))
        tol = T == Float32 ? 1e-4 : 1e-11
        cases = ((blsprice, (S0, K, r, M, σ, d, flags)), (blkprice, (S0, K, r, M, σ, flags)), (blsimpv, (S0, K, r, M, P, d, flags)), (blkimpv, (S0, K, r, M, PB, flags)), (blsprice, ([S0], K, r, M, σ, d, flags)), (blsimpv, (S0, K, [r], M, P, d, flags)))
        for (f, args) in cases
            bc = Broadcast.broadcasted(f, args...)
            @test bc.f isa FT.ElementFunction && bc.f.vectorized == !any(x -> x isa AbstractArray && length(x) == 1, args)
            values, pullback = CRC.rrule(FT.branch_free_broadcast, bc.f, bc.args...)
            @test values == copy(bc)
            scalar = broadcast((a...) -> FT.broadcast_value_and_partials(f, a...), args...)
            grads = pullback(Δ)
            inputs = FT.n_inputs(bc.f)
            @test grads[1:2] == (CRC.NoTangent(), CRC.NoTangent()) && all(g -> g isa CRC.NoTangent, grads[(inputs+3):end])
            # frule: the tangent along the arguments (1 for the numbers, random arrays)
            dargs = map(x -> x isa AbstractArray ? T.(rand(length(x))) : one(T), args[1:inputs])
            values_fr, tangent = CRC.frule((CRC.NoTangent(), CRC.NoTangent(), dargs..., map(_ -> CRC.NoTangent(), args[(inputs+1):end])...), FT.branch_free_broadcast, bc.f, bc.args...)
            # those of value_and_partials (a price times e^(-rT), not divided by e^(rT)): within ulps
            @test maximum(abs.(values_fr .- values)) <= tol * maximum(abs, values)
            expected_tangent = zeros(T, n)
            for k = 1:inputs
                ∂ = getindex.(scalar, k + 1)
                expected = FT.reduce_to_argument(args[k], Δ .* ∂)
                @test maximum(abs.(grads[k+2] .- expected)) <= tol * sum(abs, Δ .* ∂)
                @test typeof(grads[k+2]) == typeof(args[k])
                expected_tangent .+= dargs[k] .* ∂
            end
            @test maximum(abs.(tangent .- expected_tangent)) <= tol * maximum(abs, expected_tangent)
            # the values, then a cotangent per array argument (K and σ or the price): no partial stored (with an
            # argument of length 1, the partials as an array, summed for it)
            @test rule_bytes(bc.f, bc.args) <= sizeof(values) + 512
            bc.f.vectorized && @test pullback_bytes(pullback, Δ) <= 2 * sizeof(values) + 512
        end
        # empty arrays: no element, zero cotangents
        bc = Broadcast.broadcasted(blsimpv, S0, T[], r, M, T[], d)
        values, pullback = CRC.rrule(FT.branch_free_broadcast, bc.f, bc.args...)
        grads = pullback(T[])
        @test isempty(values) && grads[3] === zero(T) && grads[4] == T[] && grads[7] == T[]
    end
end

# Other number types and GPU arrays: the scalar broadcast
@testset "Scalar broadcasts" begin
    K = 5 .+ 10 .* rand(n)
    σ = 0.1 .+ 0.5 .* rand(n)
    S0, r, M, d = 10.0, 0.02, 2.0, 0.01
    @test element_function(blsprice, Float16(S0), Float16.(K), Float16(r), Float16(M), Float16.(σ), Float16(d)) === blsprice
    @test element_function(blsprice, big(S0), K, r, M, σ, d) === blsprice
    @test element_function(blsprice, S0 + 0im, K, r, M, σ, d) === blsprice
    @test element_function(blsprice, S0, JLArray(K), r, M, JLArray(σ), d) === blsprice
    @test element_function(blsimpv, S0, (K[1], K[2]), r, M, 1.0, d) === blsimpv
end

# ForwardDiff (#100): Float32/Float64 duals of one tag and chunk, numbers and Arrays, take the branch-free element
# functions, their values and partials in one vectorized pass (FinancialToolboxForwardDiffExt); against the scalar
# broadcast of the duals (VECTORIZED_BROADCASTS off) within ulps. Nested duals: the scalar broadcast.
@testset "Dual numbers" begin
    ext = Base.get_extension(FinancialToolbox, :FinancialToolboxForwardDiffExt)
    with_scalar_path(f) =
        try
            FT.VECTORIZED_BROADCASTS[] = false
            f()
        finally
            FT.VECTORIZED_BROADCASTS[] = true
        end
    for T in (Float32, Float64)
        K = T.(5 .+ 10 .* rand(n))
        σ = T.(0.1 .+ 0.5 .* rand(n))
        flags = rand(Bool, n)
        S0, r, M, d = T(10), T(0.02), T(2), T(0.01)
        P = blsprice.(S0, K, r, M, σ, d, flags)
        PB = blkprice.(S0, K, r, M, σ, flags)
        tol = T == Float32 ? 1e-4 : 1e-11
        # x scales the spot (a number), the strikes and the fifth argument (arrays), shifts the rate (a number): a chunk of 4
        x0 = T[1, 1, 0, 1]
        for (f, args) in ((blsprice, (S0, K, r, M, σ, d, flags)), (blkprice, (S0, K, r, M, σ, flags)), (blsimpv, (S0, K, r, M, P, d, flags)), (blkimpv, (S0, K, r, M, PB, flags)))
            g(x) = f.(args[1] * x[1], args[2] .* x[2], args[3] + x[3], args[4], args[5] .* x[4], args[6:end]...)
            J = ForwardDiff.jacobian(g, x0)
            J_scalar = with_scalar_path(() -> ForwardDiff.jacobian(g, x0))
            @test eltype(J) == T
            @test maximum(abs.(J .- J_scalar)) <= tol * maximum(abs, J_scalar)
            @test g(x0) == f.(args...)
            # the duals of one tag take the vectorized path, the values checked as plain numbers
            duals = ForwardDiff.Dual{Nothing}.(args[5], one(T))
            @test ext.dual_signature((args[1:4]..., duals, args[6:end]...)) == (Val(Nothing), Val(1))
            @test ext.dual_signature((args[1:4]..., ForwardDiff.Dual{Nothing}.(duals, one(T)), args[6:end]...)) === nothing
            # a tag that is not a type, as a symbol: the same numbers
            named = f.(args[1:4]..., ForwardDiff.Dual{:x}.(args[5], one(T)), args[6:end]...)
            @test eltype(named) == ForwardDiff.Dual{:x, T, 1}
            unnamed = f.(args[1:4]..., duals, args[6:end]...)
            @test ForwardDiff.value.(named) == ForwardDiff.value.(unnamed) && ForwardDiff.partials.(named, 1) == ForwardDiff.partials.(unnamed, 1)
        end
        # fused into another broadcast, flags as a BitVector (a calibration loss)
        bits, target = BitVector(flags), σ ./ 2
        loss(p) = sum(abs2, blsimpv.(S0, K, r, M, p, d, bits) .- target)
        @test ForwardDiff.gradient(loss, P) ≈ with_scalar_path(() -> ForwardDiff.gradient(loss, P)) rtol = 100 * eps(T)
        # an invalid element: the scalar broadcast of the duals, with its error
        @test_throws DomainError ForwardDiff.gradient(v -> sum(blsprice.(S0, K, r, M, v, d)), -σ)
        # nested duals (a Hessian): the scalar broadcast
        H = ForwardDiff.hessian(v -> sum(blsprice.(S0, K[1:3], r, M, v, d)), σ[1:3])
        @test H ≈ with_scalar_path(() -> ForwardDiff.hessian(v -> sum(blsprice.(S0, K[1:3], r, M, v, d)), σ[1:3]))
    end
end
