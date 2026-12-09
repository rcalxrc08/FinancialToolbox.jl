module FinancialToolboxMooncakeExt

using FinancialToolbox
using FinancialToolbox: blimpv, blprice_diff_impl, blvega_impl, BranchFreeMath
using Mooncake
using Mooncake: @from_chainrules, @zero_adjoint, DefaultCtx

# frule!! and rrule!! are derived from the ChainRulesCore rules of blimpv
@from_chainrules DefaultCtx Tuple{typeof(FinancialToolbox.blimpv), Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Bool, Base.IEEEFloat, Int}

# Domain checks and the sign of the option: no derivatives. Mooncake does not read the @non_differentiable of
# ChainRulesCore, and differentiating through them made the gradient of blsdownout twice as slow (4.2 μs, 1.9 μs)
@zero_adjoint DefaultCtx Tuple{typeof(FinancialToolbox.check_positive), Any, String}
@zero_adjoint DefaultCtx Tuple{typeof(FinancialToolbox.blcheck), Any, Any, Any}
@zero_adjoint DefaultCtx Tuple{typeof(FinancialToolbox.blcheck), Any, Any, Any, Any}
@zero_adjoint DefaultCtx Tuple{typeof(FinancialToolbox.call_put_sign), Bool}

# Same for the Black formula, whose derivatives are known in closed form
@from_chainrules DefaultCtx Tuple{typeof(FinancialToolbox.blprice_impl), Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Bool}

# The vectorized broadcasts (D-012): the branch-free versions of blimpv and of the Black formula have the rules of the
# scalar ones, the elementary functions of BranchFreeMath their exact derivatives, and the choice of the branch-free
# element function is a Bool of the values
@from_chainrules DefaultCtx Tuple{typeof(FinancialToolbox.blimpv_branch_free), Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Bool, Base.IEEEFloat, Int}
@from_chainrules DefaultCtx Tuple{typeof(FinancialToolbox.blprice_impl_branch_free), Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Base.IEEEFloat, Bool}
for f in (BranchFreeMath.exp, BranchFreeMath.log, BranchFreeMath.sqrt, BranchFreeMath.cbrt, BranchFreeMath.erfc, BranchFreeMath.erfcx)
    @eval @from_chainrules DefaultCtx Tuple{typeof($f), Union{Float32, Float64}}
end
@zero_adjoint DefaultCtx Tuple{typeof(FinancialToolbox.use_branch_free), Any, Any, Any}
# A whole vectorized broadcast: the values and the partials in one vectorized pass (stage 06), instead of a rule per
# element without SIMD. One signature per number of arguments, 5 to 9 (@from_chainrules does not take a Vararg)
for n_args = 5:9
    @eval @from_chainrules DefaultCtx Tuple{typeof(FinancialToolbox.branch_free_broadcast), Any, $(fill(:Any, n_args)...)}
end

# Inside GPU broadcasts Mooncake does not use the rules above: it evaluates the broadcast function on its own forward
# mode dual numbers (Nfwd.NDual, a subtype of AbstractFloat, defined from Mooncake 0.5.x on). Without this method they
# would run through the Let's Be Rational solver, which does not compile for the GPU with them. As for ForwardDiff:
# σ is solved on the values, and σ + (price - blprice(σ)) / vega carries its derivatives (implicit function theorem).
@static if isdefined(Mooncake, :Nfwd) && isdefined(Mooncake.Nfwd, :NDual)
    const NDual = Mooncake.Nfwd.NDual
    primal_value(x::NDual) = x.value
    primal_value(x) = x
    function FinancialToolbox.blimpv_impl(::Type{<:NDual}, S0, K, T, price_d, FlagIsCall, xtol, n_iter_max)
        S0_v, K_v, T_v = primal_value(S0), primal_value(K), primal_value(T)
        σ = blimpv(S0_v, K_v, T_v, primal_value(price_d), FlagIsCall, xtol, n_iter_max)
        return σ + blprice_diff_impl(S0, K, T, σ, price_d, FlagIsCall) / blvega_impl(S0_v, K_v, T_v, σ)
    end
end

end
