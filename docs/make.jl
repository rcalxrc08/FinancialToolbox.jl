using Documenter, FinancialToolbox
# Documenter takes the logo and the favicon from the assets: etc/ holds the only copies, and git keeps no empty folder.
assets = mkpath(joinpath(@__DIR__, "src", "assets"))
for asset in ("logo.png", "favicon.ico")
    cp(joinpath(@__DIR__, "..", "etc", asset), joinpath(assets, asset), force = true)
end
# The figures are computed with the package, in a light and a dark variant (see figures.jl and assets/figures.css), in
# a module of their own.
module DocumentationFigures
include(joinpath(@__DIR__, "figures.jl"))
end
# The derived formulas are generated with Symbolics (formulas.jl, called by the @eval blocks of the pages), in a module
# of their own too.
module DocumentationFormulas
include(joinpath(@__DIR__, "formulas.jl"))
end
DocMeta.setdocmeta!(FinancialToolbox, :DocTestSetup, :(using FinancialToolbox); recursive = true)
makedocs(format = Documenter.HTML(prettyurls = get(ENV, "CI", nothing) == "true", canonical = "https://rcalxrc08.github.io/FinancialToolbox.jl/", assets = ["assets/favicon.ico", "assets/figures.css", "assets/style.css", "assets/site.css", "assets/home.css", "assets/theme.js", "assets/page.js"], edit_link = "master"), repo = Remotes.GitHub("rcalxrc08", "FinancialToolbox.jl"), sitename = "FinancialToolbox.jl", modules = [FinancialToolbox], checkdocs = :exports, pages = [
    "Home" => "index.md",
    "Guides" => ["Compute prices and Greeks" => "pricing.md", "Compute implied volatilities" => "implied_volatility.md", "Price barrier options" => "barriers.md", "Differentiate a price or a volatility" => "ad.md", "Make it faster" => "performance.md", "Use a GPU or Reactant" => "gpu.md", "Count days between dates" => "dates.md"],
    "Explanation" => ["The Black–Scholes formula" => "black_scholes.md", "Implied volatility: the inverse" => "implied_volatility_theory.md"],
    "Reference" => ["API" => "api.md", "References" => "references.md"],
])
