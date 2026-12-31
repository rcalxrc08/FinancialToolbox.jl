# how long the draws of 10_000 normals take, per number
using BenchmarkTools, Random
full!(rng, Z) = (B = Vector{Float64}(undef, length(Z)); randn!(rng, B); copyto!(Z, B))
function blocks!(rng, Z, n)
    B = Vector{Float64}(undef, n)
    i = 1
    while i <= length(Z)
        m = min(n, length(Z) - i + 1)
        m == n ? randn!(rng, B) : randn!(rng, resize!(B, m))
        @inbounds @simd for j = 1:m
            Z[i+j-1] = B[j]
        end
        i += m
    end
    Z
end
for N in (20, 200, 2000, 10_000, 100_000), rng in (MersenneTwister(0), Xoshiro(0))
    a, b = zeros(N), zeros(Float32, N)
    t(f) = round(minimum(@benchmark $f() seconds = 0.3).time / N; digits = 2)
    println(rpad(typeof(rng), 16), lpad(N, 7), "  Float64 ", t(() -> randn!(rng, a)), "  Float32 ", t(() -> randn!(rng, b)), "  full ", t(() -> full!(rng, b)), "  512 ", t(() -> blocks!(rng, b, 512)), "  2048 ", t(() -> blocks!(rng, b, 2048)))
end
