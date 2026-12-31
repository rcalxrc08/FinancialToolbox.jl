# time of one element of the elementary functions the Fourier methods use, on 1024 values, Float32 against Float64
using BenchmarkTools
import SLEEFPirates
for (name, f, make) in (("exp real", exp, F -> F.(range(-40, 1, 1024))), ("log real", log, F -> F.(range(0.1, 100, 1024))), ("log1p", log1p, F -> F.(range(0.1, 10, 1024))), ("sqrt", sqrt, F -> F.(range(0.1, 100, 1024))), ("sin", sin, F -> F.(range(-300, 300, 1024))), ("cos", cos, F -> F.(range(-300, 300, 1024))), ("cbrt", cbrt, F -> F.(range(0.1, 100, 1024))), ("tanh", tanh, F -> F.(range(0.1, 3, 1024))), ("x^2.5", x -> x^(oftype(x, 2.5)), F -> F.(range(0.1, 3, 1024))),
    ("sincos", x -> first(sincos(x)), F -> F.(range(-300, 300, 1024))), ("exp complex", exp, F -> Complex{F}.(range(-40, 1, 1024), range(-300, 300, 1024))), ("log complex", log, F -> Complex{F}.(range(0.1, 40, 1024), range(-300, 300, 1024))), ("sqrt complex", sqrt, F -> Complex{F}.(range(0.1, 40, 1024), range(-300, 300, 1024))), ("a / z", z -> (one(real(z)) + z) / (z + z * z), F -> Complex{F}.(range(0.1, 40, 1024), range(-300, 300, 1024))))
    t(F) = (x = make(F); y = f.(x); minimum(@benchmark $y .= $f.($x) seconds = 0.2).time / 1024)
    a, b = t(Float64), t(Float32)
    println(rpad(name, 14), "Float64 ", lpad(round(a; digits = 2), 7), "  Float32 ", lpad(round(b; digits = 2), 7), "  ratio ", round(b / a; digits = 2))
end
