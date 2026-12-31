using Serialization
S = ARGS[1]; r(F, v) = [deserialize("$S/sl_$(F)_$(v)_$i") for i in 1:3 if isfile("$S/sl_$(F)_$(v)_$i")]; ref = deserialize("$S/ref.jls")
D = Dict((F, v) => r(F, v) for F in ("Float64", "Float32"), v in ("base", "sincos", "sincos+exp"))
t(F, v, k) = minimum(d[k][1] for d in D[F, v]) / 1e3
for k in sort(collect(keys(D["Float64", "base"][1])); by = k -> (k[3], k[1], k[2]))
    print(rpad(join(k, ", "), 52))
    for F in ("Float64", "Float32"); b = t(F, "base", k); print(" | $F ", join((string(round(t(F, v, k); digits = 1)) for v in ("base", "sincos", "sincos+exp")), " "), " gain ", join((round(b / t(F, v, k); digits = 2) for v in ("sincos", "sincos+exp")), " ")); end
    e(F, v) = maximum(abs, D[F, v][1][k][2] - D[F, "base"][1][k][2])
    print(" | diff to now ", join((string(round(e(F, v); sigdigits = 1)) for F in ("Float64", "Float32") for v in ("sincos", "sincos+exp")), " "))
    if startswith(k[3], "smile"); print(" | err vs BigFloat ", join((string(round(maximum(abs, D[F, v][1][k][2] - ref[k[1]]); sigdigits = 2)) for F in ("Float64", "Float32") for v in ("base", "sincos", "sincos+exp")), " ")); end
    println()
end
