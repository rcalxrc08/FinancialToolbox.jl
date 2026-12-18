```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Reference</span> Every exported name, and the switches of the broadcasts</p>
```

# API reference


```@raw html
<nav class="fc-toc">
<a href="#Pricing"><b>01</b>Pricing</a>
<a href="#Barrier-options"><b>02</b>Barrier options</a>
<a href="#Sensitivities"><b>03</b>Sensitivities</a>
<a href="#Implied-volatility"><b>04</b>Implied volatility</a>
<a href="#Dates"><b>05</b>Dates</a>
<a href="#Gaussian-distribution"><b>06</b>Gaussian distribution</a>
<a href="#Vectorized-broadcasts"><b>07</b>Vectorized broadcasts</a>
<a href="#Index"><b>08</b>Index</a>
</nav>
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
