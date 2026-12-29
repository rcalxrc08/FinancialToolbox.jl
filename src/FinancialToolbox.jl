__precompile__()
module FinancialToolbox

using SpecialFunctions: erfc
using Dates, ChainRulesCore
# branch-free elementary functions of Float32 and Float64, self-contained (vectorized broadcasts, #95)
include("00_branch_free_math/BranchFreeMath.jl")
using .BranchFreeMath: BranchFreeMath, horner
# the value of a number without its derivatives, shared with the packages built on this one (#81)
include("07_primal_values/PrimalValues.jl")
using .PrimalValues: PrimalValues, primal_value, lower_level
include("01_dates/dates.jl")
include("02_pricing/financial.jl")
include("03_barriers/financial_barrier.jl")
include("04_implied_volatility/financial_implied_volatility.jl")
include("04_implied_volatility/financial_lets_be_rational_control.jl")
include("04_implied_volatility/financial_lets_be_rational.jl")
include("04_implied_volatility/financial_lets_be_rational_branch_free.jl")
include("05_value_and_partials/financial_value_and_partials.jl")
# vectorized broadcasts of the prices and implied volatilities of Float32 and Float64 on the CPU (#95, D-012)
include("06_broadcasts/financial_broadcasts.jl")
# the functions without a derivative, for the rules of the extensions of Enzyme and Mooncake (#130, D-020)
include("08_constants/constants.jl")
export normcdf,
    normpdf,
    blsprice,
    blsbin,
    blsdownout,
    blsdownin,
    blsupout,
    blsupin,
    blkprice,
    blsdelta,
    blsgamma,
    blsvega,
    blsrho,
    blstheta,
    blslambda,
    blsimpv,
    blkimpv,
    ##	ADDITIONAL Function
    blspsi,
    blsvanna,
    #Dates
    fromExcelNumberToDate,
    daysact,
    yearfrac

end#End Module
