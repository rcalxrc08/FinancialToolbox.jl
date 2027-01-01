# API reference

Every exported function, with all its arguments.

```@index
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

[Count days between dates](dates.md) has examples.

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

Not exported. The first two switch the fast broadcasts on and off, see [Make it faster](performance.md). The others are for a package that builds on this one.

```@docs
FinancialToolbox.VECTORIZED_BROADCASTS
FinancialToolbox.VECTORIZED_FLOAT64_SOLVER
FinancialToolbox.BranchFreeMath
FinancialToolbox.PrimalValues
FinancialToolbox.PrimalValues.primal_value
FinancialToolbox.PrimalValues.innermost_value
```
