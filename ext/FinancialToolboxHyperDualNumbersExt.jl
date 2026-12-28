module FinancialToolboxHyperDualNumbersExt

using HyperDualNumbers
using FinancialToolbox: blimpv, blprice_diff_impl, blprice_impl, blvega_impl
import FinancialToolbox: blimpv_impl

import FinancialToolbox.PrimalValues: primal_value
primal_value(x::Hyper) = HyperDualNumbers.value(x)

# normcdf and sqrt go through HyperDualNumbers' own rules: since 4.2 (JuliaDiff/HyperDualNumbers.jl#45) their constants
# are Irrationals, so Hyper{Float32} stays Float32, and they are exact to the last bit of the methods this extension
# had for them (#118).

function blimpv_impl(::Type{<:Hyper}, S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
    S0_r = HyperDualNumbers.value(S0)
    K_r = HyperDualNumbers.value(K)
    T_r = HyperDualNumbers.value(T)
    pr_r = HyperDualNumbers.value(price_d)
    σ = blimpv(S0_r, K_r, T_r, pr_r, FlagIsCall, xtol, n_iter_max)
    vega = blvega_impl(S0_r, K_r, T_r, σ)
    σ_hyper = σ + blprice_diff_impl(S0, K, T, σ, price_d, FlagIsCall) / vega
    σ_hyper -= Hyper(0, 0, 0, HyperDualNumbers.epsilon12(σ_hyper))
    σ_hyper += (price_d - blprice_impl(S0, K, T, σ_hyper, FlagIsCall)) / vega
    return σ_hyper
end

end
