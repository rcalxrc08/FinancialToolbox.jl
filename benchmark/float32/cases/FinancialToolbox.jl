using FinancialToolbox, ForwardDiff, Zygote, Mooncake
const N = 1000
# inputs in the type F: S0, K, r, T, σ, d
inputs(F) = F.((100, 100, 0.01, 1, 0.2, 0.01))
strikes(F) = F.(collect(range(70.0, 140.0, length = N)))
quotes(F) = F.(blsprice.(100.0, collect(range(70.0, 140.0, length = N)), 0.01, 1.0, 0.2, 0.01))

for (name, f) in (("blsprice", blsprice), ("blsbin", blsbin), ("blsdelta", blsdelta), ("blsgamma", blsgamma), ("blsvega", blsvega), ("blsrho", blsrho), ("blstheta", blstheta), ("blslambda", blslambda), ("blspsi", blspsi), ("blsvanna", blsvanna))
    add!(F -> (f, inputs(F)), "$name, one call")
    add!(F -> ((S0, K, r, T, σ, d) -> f.(S0, K, r, T, σ, d), (F(100), strikes(F), inputs(F)[3:6]...)), "$name, 1000 strikes"; tolerance = 1e-3)
end
add!(F -> (blkprice, F.((100, 105, 0.01, 1, 0.2))), "blkprice, one call")
add!(F -> ((F0, K, r, T, σ) -> blkprice.(F0, K, r, T, σ), (F(100), strikes(F), inputs(F)[3:5]...)), "blkprice, 1000 strikes"; tolerance = 1e-3)
for (name, f, barrier) in (("blsdownout", blsdownout, 90), ("blsdownin", blsdownin, 90), ("blsupout", blsupout, 120), ("blsupin", blsupin, 120))
    add!(F -> (f, (inputs(F)..., F(barrier))), "$name, one call")
end
add!(F -> (blsimpv, (inputs(F)[1:4]..., F(blsprice(100.0, 100.0, 0.01, 1.0, 0.2, 0.01)), F(0.01))), "blsimpv, one call")
add!(F -> (blkimpv, (F.((100, 105, 0.01, 1))..., F(blkprice(100.0, 105.0, 0.01, 1.0, 0.2)))), "blkimpv, one call")
implied(S0, K, r, T, p, d) = blsimpv.(S0, K, r, T, p, d)
add!(F -> (implied, (F(100), strikes(F), F(0.01), F(1), quotes(F), F(0.01))), "blsimpv, 1000 strikes"; tolerance = 1e-3)
# a call per strike, as a loop of a user: other inputs at every call
scalar_loop(f, S0, Ks, r, T, xs, d) = (s = zero(S0); for i in eachindex(Ks, xs); s += f(S0, Ks[i], r, T, xs[i], d); end; s)
add!(F -> (scalar_loop, (blsprice, F(100), strikes(F), F(0.01), F(1), fill(F(0.2), N), F(0.01))), "blsprice, loop of 1000 calls")
add!(F -> (scalar_loop, (blsimpv, F(100), strikes(F), F(0.01), F(1), quotes(F), F(0.01))), "blsimpv, loop of 1000 calls")
# a surface: 20 maturities × 50 strikes
function surface(S0, Ks, r, Ts, σ, d)
    return blsprice.(S0, Ks, r, Ts, σ, d)
end
add!(F -> (surface, (F(100), F.(collect(range(70.0, 140.0, length = 50))), F(0.01), F.(collect(range(0.1, 2.0, length = 20)))', F(0.2), F(0.01))), "blsprice, surface of 20 x 50 (matrix)"; tolerance = 2e-3)

# gradients
one_price(x) = blsprice(x[1], x[2], x[3], x[4], x[5], x[6])
one_vol(x) = blsimpv(x[1], x[2], x[3], x[4], x[5], x[6])
price_vector(F) = collect(inputs(F))
vol_vector(F) = F[100, 100, 0.01, 1, blsprice(100.0, 100.0, 0.01, 1.0, 0.2, 0.01), 0.01]
total_prices(v, S0, K, r, T, d) = sum(blsprice.(S0, K, r, T, v, d))
total_vols(p, S0, K, r, T, d) = sum(blsimpv.(S0, K, r, T, p, d))
prices_arguments(F) = (fill(F(0.2), N), F(100), strikes(F), F(0.01), F(1), F(0.01))
vols_arguments(F) = (quotes(F), F(100), strikes(F), F(0.01), F(1), F(0.01))
for (name, f, x) in (("blsprice", one_price, price_vector), ("blsimpv", one_vol, vol_vector))
    add!(F -> (ForwardDiff.gradient, (f, x(F))), "$name, one call, ForwardDiff")
    add!(F -> ((g, y) -> only(Zygote.gradient(g, y)), (f, x(F))), "$name, one call, Zygote")
    add!(F -> ((c, g, y) -> copy(Mooncake.value_and_gradient!!(c, g, y)[2][2]), (Mooncake.prepare_gradient_cache(f, x(F)), f, x(F))), "$name, one call, Mooncake")
end
for (name, f, arguments) in (("blsprice", total_prices, prices_arguments), ("blsimpv", total_vols, vols_arguments))
    add!(F -> ((g, a) -> first(Zygote.gradient(g, a...)), (f, arguments(F))), "$name, 1000 strikes, Zygote"; tolerance = 1e-3)
    add!(F -> ((c, g, a) -> copy(Mooncake.value_and_gradient!!(c, g, a...)[2][2]), (Mooncake.prepare_gradient_cache(f, arguments(F)...), f, arguments(F))), "$name, 1000 strikes, Mooncake"; tolerance = 1e-3)
    # the derivative in the spot with dual numbers on the whole smile
    add!(F -> ((g, a) -> ForwardDiff.derivative(s -> g(a[1], s, a[3:end]...), a[2]), (f, arguments(F))), "$name, 1000 strikes, ForwardDiff (S0)"; tolerance = 2e-3)
end
