# Count days between dates

Option formulas take the time to maturity in years. [`yearfrac`](@ref) computes it from two dates and a convention for counting the days:

```@example dates
using FinancialToolbox, Dates
today, maturity = Date(2024, 1, 15), Date(2024, 9, 20)
T = yearfrac(today, maturity, 0)
```

The conventions have the numbers of MATLAB, from 0 to 7:

```@example dates
conventions = ["ACT/ACT", "30/360 SIA", "ACT/360", "ACT/365", "30/360 PSA",
    "30/360 ISDA", "30E/360", "ACT/365 JPN"]
[(number, conventions[number + 1], yearfrac(today, maturity, number)) for number in 0:7]
```

[`daysact`](@ref) is the number of days:

```@example dates
daysact(today, maturity)
```

Excel stores a date as a number. [`fromExcelNumberToDate`](@ref) converts it:

```@example dates
fromExcelNumberToDate(45000)
```
