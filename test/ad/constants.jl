# The constants for differentiation (#130, D-020): the list of src/08_constants/constants.jl against the
# @non_differentiable marks and the rules that the extensions define from it. A function marked and not listed is a
# constant for Zygote alone: Enzyme and Mooncake would differentiate it, without a message. Then the day counts, whose
# results are constants inside a gradient.
include(joinpath(@__DIR__, "..", "setup.jl"))
using Dates, Enzyme, ForwardDiff, Mooncake, Zygote
import DifferentiationInterface as DI
using Enzyme: EnzymeRules

@testset "Constants for differentiation" begin
    constants = FinancialToolbox.CONSTANTS
    exceptions = (ChainRules = FinancialToolbox.NOT_CHAINRULES, Enzyme = FinancialToolbox.NOT_ENZYME, Mooncake = FinancialToolbox.NOT_MOONCAKE)
    @test allunique(constants)
    @testset "exceptions of $name" for (name, functions) in pairs(exceptions)
        @test isempty(setdiff(functions, constants))
    end
    # The functions of the package's own methods of a rule, from the type at the given position of the signature
    rule_function(method, position) = Base.unwrap_unionall(method.sig).parameters[position].instance
    marks = [m for m in methods(FinancialToolbox.ChainRulesCore.frule) if m.module in (FinancialToolbox, FinancialToolbox.PrimalValues)]
    # The frules that the package writes for its formulas are not marks: they come from src with their own derivatives
    formulas = (FinancialToolbox.blprice_impl, FinancialToolbox.blprice_impl_branch_free, FinancialToolbox.blimpv, FinancialToolbox.blimpv_branch_free, FinancialToolbox.branch_free_broadcast)
    marked = setdiff([rule_function(m, 3) for m in marks], formulas)
    @test Set(marked) == Set(setdiff(constants, exceptions.ChainRules))
    enzyme_extension = Base.get_extension(FinancialToolbox, :FinancialToolboxEnzymeCoreExt)
    inactive = [rule_function(m, 2) for m in methods(EnzymeRules.inactive) if m.module === enzyme_extension]
    @test Set(inactive) == Set(setdiff(constants, exceptions.Enzyme))
    # Enzyme asks whether a rule applies to the arguments and never calls it: called here, for any number and type of them
    @test all(f -> isnothing(EnzymeRules.inactive(f)) && isnothing(EnzymeRules.inactive(f, 1.0, [1.0], "")), inactive)
    is_primitive(f, mode) = Mooncake.is_primitive(Mooncake.MinimalCtx, mode, Tuple{typeof(f), Float64}, Base.get_world_counter())
    @testset "Mooncake, $mode" for mode in (Mooncake.ForwardMode, Mooncake.ReverseMode)
        @test Set(filter(f -> is_primitive(f, mode), constants)) == Set(setdiff(constants, exceptions.Mooncake))
    end
end

# The maturity from a day count, inside the gradient of a price: a constant, for one option and for a broadcast. Against
# ForwardDiff, whose dual numbers never meet the dates.
@testset "Day counts inside a gradient" begin
    start, maturities = Date(2026, 1, 5), [Date(2027, 3, 31), Date(2028, 1, 5)]
    option(x) = blsprice(x[1], 95.0, 0.02, yearfrac(start, maturities[1], 0), x[2], 0.01)
    excel(x) = blsprice(x[1], 95.0, 0.02, daysact(start, fromExcelNumberToDate(47000)) / 365, x[2], 0.01)
    strip(x) = sum(blsprice.(x[1], 95.0, 0.02, yearfrac.(start, maturities, 1), x[2], 0.01))
    x = [100.0, 0.25]
    for f in (option, excel, strip)
        g = ForwardDiff.gradient(f, x)
        @test Zygote.gradient(f, x)[1] ≈ g
        @test DI.gradient(f, DI.AutoMooncake(), x) ≈ g
        @test DI.gradient(f, DI.AutoMooncakeForward(), x) ≈ g
        @test Enzyme.gradient(Enzyme.Reverse, Const(f), x)[1] ≈ g
        @test collect(Enzyme.gradient(Enzyme.Forward, Const(f), x)[1]) ≈ g
    end
end
