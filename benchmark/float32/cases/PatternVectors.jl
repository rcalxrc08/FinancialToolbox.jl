using PatternVectors, ForwardDiff, Zygote, Mooncake
const n = 10_000
values4(F) = F.((0.3, 1.2, 0.7, 0.4))
dense(F) = F.([abs(sin(k)) for k = 1:n])
const PATTERNS = ("ZeroPattern" => v -> ZeroPattern(v[1]), "FillPattern" => v -> FillPattern(v[1]), "InitialValuePattern" => v -> InitialValuePattern(v[1], v[2]), "FinalValuePattern" => v -> FinalValuePattern(v[1], v[2]), "PaddedFillPattern" => v -> PaddedFillPattern(v[1], v[2], v[3]), "EvenOddPattern" => v -> EvenOddPattern(v[1], v[2]), "PaddedEvenOddPattern" => v -> PaddedEvenOddPattern(v[1], v[2], v[3], v[4]))
poly(u) = u * u + 2 * u + 1
for (name, pattern) in PATTERNS
    p(F) = PatternVector(n, pattern(values4(F)))
    add!(F -> (sum, (p(F),)), "sum(p), $name")
    add!(F -> (v -> exp.(v), (p(F),)), "exp.(p), $name")
    add!(F -> ((v, x) -> v .* x, (p(F), dense(F))), "p .* x, $name")
    add!(F -> ((v, x) -> poly.(v) .* x .+ 1, (p(F), dense(F))), "poly.(p) .* x .+ 1, $name")
    add!(F -> ((v, x) -> sum(exp.(v) .* x), (p(F), dense(F))), "sum(exp.(p) .* x), $name")
    add!(F -> (PatternVectors.LinearAlgebra.dot, (p(F), dense(F))), "dot(p, x), $name")
    add!(F -> ((v, x) -> Zygote.gradient((a, b) -> sum(sin.(a) .* b), v, x)[2], (p(F), dense(F))), "sum(sin.(p) .* x), $name, Zygote")
    add!(F -> begin
        f = (a, b) -> sum(sin.(a) .* b)
        ((r, g, v, x) -> copy(Mooncake.value_and_gradient!!(r, g, v, x)[2][3]), (Mooncake.build_rrule(f, p(F), dense(F)), f, p(F), dense(F)))
    end, "sum(sin.(p) .* x), $name, Mooncake")
end
add!(F -> ((v, x) -> ForwardDiff.derivative(t -> sum(exp.(t .* v) .* x), one(eltype(x))), (PatternVector(n, EvenOddPattern(values4(F)[1:2]...)), dense(F))), "sum(exp.(t p) .* x), EvenOddPattern, ForwardDiff")
