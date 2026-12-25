module FinancialToolboxDualNumbersExt

using DualNumbers
using FinancialToolbox: PrimalValues, blimpv_first_order, normpdf
import FinancialToolbox: blimpv_impl, blimpv_of_values, normcdf, internal_sqrt

# normcdf through erfc and sqrt would promote: DualNumbers takes their derivatives from Calculus.jl, with Float64
# constants (sqrt(pi), 0.5), so Dual{Float32} became Dual{Float64}. The derivative of normcdf is normpdf.
normcdf(x::Dual) = Dual(normcdf(DualNumbers.value(x)), normpdf(DualNumbers.value(x)) * DualNumbers.epsilon(x))
function internal_sqrt(x::Dual)
    root = sqrt(DualNumbers.value(x))
    return Dual(root, DualNumbers.epsilon(x) / (2 * root))
end

PrimalValues.primal_value(x::Dual) = DualNumbers.value(x)
# named arguments, not args...: with a splat Julia 1.10 infers Any for nested dual numbers (FinancialCalibrator.jl#100)
blimpv_impl(::Type{<:Dual}, S0, K, T, price, FlagIsCall, xtol, n_iter_max) = blimpv_first_order(S0, K, T, price, FlagIsCall, xtol, n_iter_max)
blimpv_of_values(::Type{<:Dual}, S0, K, T, price, FlagIsCall, xtol, n_iter_max) = blimpv_first_order(S0, K, T, price, FlagIsCall, xtol, n_iter_max)

end
