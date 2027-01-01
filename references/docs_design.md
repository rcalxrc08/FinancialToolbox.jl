# Documentation design

_The Documenter site: who reads it, what each page is for, how it looks._ (Layer 3 reference: stable facts, loaded only when a stage CONTEXT.md lists it.)

## The reader

A quant or a Julia programmer who needs a Black–Scholes price, a Greek or an implied volatility: one of them, or a million inside another program. Many come from MATLAB. In the first minute they want the name of the function and the order of its arguments.

What the package does and similar ones do not, in the order the home page shows it, each with code and its result:

1. The implied volatility has all the digits that the price allows, and a whole surface is one line.
2. Every function can be differentiated, and the derivatives of the implied volatility do not go through the solver.
3. The same call works in `Float32`, `BigFloat`, complex numbers and on a GPU.

## The pages

One job for each page ([Diataxis](https://diataxis.fr)): how-to guides, explanations, a reference. `make.jl` has their order. There is no tutorial: each guide starts from nothing, and the home page is the first example.

| Page | The question it answers |
|:--|:--|
| `index.md` | What is it, and is it for me? |
| `pricing.md` | Which function gives this price or this Greek? |
| `implied_volatility.md` | How do I go from quotes to volatilities, and how accurate are they? |
| `barriers.md` | How do I price a barrier option? |
| `ad.md` | Which differentiation package? |
| `performance.md` | How do I make a broadcast fast? |
| `gpu.md` | A GPU or Reactant? |
| `dates.md` | How do I get years from two dates? |
| `black_scholes.md`, `implied_volatility_theory.md` | Why does it work? All the mathematics, with its proofs |
| `api.md`, `references.md` | Reference |

An address never disappears: `make.jl` writes a page that leads to the new place when one goes.

## Rules for the content and the look

They are those of FinancialCalibrator.jl, in its `references/docs_design.md`: the answer first, plain English, no internal names nor issue numbers, a table only for a lookup with two or three columns, a chart for a comparison of numbers, one picture of a result on the home page. Here the home page also has the fractal of Newton's method, which the author wants to keep: it is the face of the package.

- No example needs a Julia later than 1.10.
- In top-level loops of `@example` blocks update globals in place (Documenter's soft scope).

## How it is built

- `figures.jl` draws the fractal of the home page (a JPEG inside an SVG, 5 points for each pixel on the boundaries), the smiles of the home page (an SVG written by hand, from the variables of its `@example` block), the figures of the guides and of the theory, and the charts of times, in a light and a dark variant.
- The chart of the gradients (`ad.md`) and that of the broadcasts (`performance.md`) are timed when the site is built, and each gradient is compared with that of ForwardDiff. The note under them says on which machine. The chart of the GPU (`gpu.md`) comes from `docs/src/assets/measurements.toml`, copied by hand from `benchmark/gpu/run.jl`.
- The formulas of the Greeks are derived with Symbolics at build time (`formulas.jl`, called by an `@eval` block) and compared with the functions of the package: no derived formula is typed by hand.
- `style.css`, `site.css`, `home.css`, `figures.css`, `theme.js` and `page.js` are identical in the docs of all the rcalxrc08 packages: edit them together.
- The logo and the favicon live in `etc/` and are copied by `make.jl`.
