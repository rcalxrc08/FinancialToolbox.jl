module FinancialToolboxTaylorDiffExt

using TaylorDiff: TaylorScalar, value
using FinancialToolbox
using FinancialToolbox: blimpv, blimpv_series_newton, lower_level
import FinancialToolbox: blimpv_impl

# normcdf needs no method here: TaylorDiff's own erfc (its SpecialFunctions extension, fixed in 0.3.6) is exact to the
# last bits, keeps Float32, does not allocate and runs in GPU kernels; it was 1.1-2.7 times faster than the
# coefficient recurrence this extension had up to TaylorDiff 0.3.5.

FinancialToolbox.PrimalValues.primal_value(x::TaylorScalar) = value(x)
FinancialToolbox.PrimalValues.lower_level(x::TaylorScalar) = value(x)
order(::TaylorScalar{T, P}) where {T, P} = P

# Implied volatility of TaylorScalar: Newton on the whole polynomial, started from the implied volatility of
# the constant terms (see blimpv_series_newton)
function blimpv_impl(::Type{<:TaylorScalar}, S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
    σ0 = blimpv(lower_level(S0), lower_level(K), lower_level(T), lower_level(price_d), FlagIsCall, xtol, n_iter_max)
    σ = σ0 + zero(S0) + zero(K) + zero(T) + zero(price_d)
    return blimpv_series_newton(σ, S0, K, T, price_d, FlagIsCall, order(σ))
end

end
