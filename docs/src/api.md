```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Reference</span> Every exported name, and the switches of the broadcasts</p>
```

# API reference

```@raw html
</div>
```

## Pricing

```@docs
blsprice
blkprice
blsbin
```

## Barrier options

```@docs
blsdownout
blsdownin
blsupout
blsupin
```

## Sensitivities

```@docs
blsdelta
blsgamma
blsvega
blsrho
blstheta
blslambda
blspsi
blsvanna
```

## Implied volatility

```@docs
blsimpv
blkimpv
```

## Dates

Day counts with the conventions of the Matlab Financial Toolbox, on the `Date` type of the standard library Dates.

```@example dates
using FinancialToolbox, Dates
start, stop = Date(1996, 10, 12), Date(1998, 1, 10)
daysact(start, stop)
```

[`yearfrac`](@ref) takes the convention as an integer `basis`, from 0 to 7:

```@example dates
conventions = ["ACT/ACT", "30/360 SIA", "ACT/360", "ACT/365", "30/360 PSA", "30/360 ISDA", "30E/360", "ACT/365 JPN"]
[conventions[basis + 1] => yearfrac(start, stop, basis) for basis in 0:7]
```

Excel stores dates as serial numbers, converted by [`fromExcelNumberToDate`](@ref):

```@example dates
fromExcelNumberToDate(45000)
```

```@docs
yearfrac
daysact
fromExcelNumberToDate
```

## Gaussian distribution

```@docs
normcdf
normpdf
```

## Vectorized broadcasts

Not exported: the switches of the vectorized broadcasts of `blsprice`, `blkprice`, `blsimpv` and `blkimpv`, and the
module of their branch-free elementary functions (see [Performance](performance.md)).

```@docs
FinancialToolbox.VECTORIZED_BROADCASTS
FinancialToolbox.VECTORIZED_FLOAT64_SOLVER
FinancialToolbox.BranchFreeMath
FinancialToolbox.PrimalValues
FinancialToolbox.PrimalValues.primal_value
FinancialToolbox.PrimalValues.innermost_value
```

## Index

```@index
```
