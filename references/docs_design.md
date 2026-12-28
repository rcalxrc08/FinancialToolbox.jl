# Documentation design

_The site, its shared design and the examples run at build time._ (Layer 3 reference.)

- Documenter; the pages are Guides, Theory and Reference.
- The design is shared by the docs of all the rcalxrc08 packages (identical copies of `src/assets/{style,site,home,figures}.css`, `theme.js` (the theme of the system, unless the reader picks one), `page.js`: edit them together). Its rules (2026-12-28): text at about 75 characters a
  line, code, tables, figures and formulas across the column (lines of code up to about 90 characters, or they scroll); one colour for links, inline code without colour; no numbers, chips or strips of links by hand (`page.js` lists the
  sections of a page on the right of a wide screen); table headers as they are written, never in capitals; statements as `!!! theorem "…"` or `!!! definition "…"`, a long proof or table as `!!! details "…"`; the home page is what it
  is, how to start, the mathematics in short, then the rest.
- `docs/figures.jl` computes the figures at build time, a light and a dark SVG each; the hero is `hero_figure`, the
  zoom of the Newton basins of the complex implied volatility. The home page's stat tiles are timed at build time by
  `hero_stats()` (called from a hidden `@example` block).
- The performance table is measured at build time; the GPU page (`gpu.md`) has a static table measured on an MX150,
  since CI has no GPU.
- The theory is on two pages, with proofs that fold: `black_scholes.md` (the price, the identity of the Greeks, their relations, the normalized price) and `implied_volatility_theory.md` (existence, the solver, the derivatives of any order,
  the complex plane). The guides say how to use the functions and link there. The calibration that `gpu.md` had was dropped (2026-12-28): it is the subject of FinancialCalibrator.jl.
- In top-level loops of `@example` blocks update globals in place (`θ .-= …`, Documenter's soft scope).
- `references.md` holds the bibliography; cite from the text with links to its sections.
- `barriers.md` (Guide 02) has the barrier figure (`barrier_figure`: prices and ForwardDiff deltas against the spot)
  and a Brownian bridge Monte Carlo check run at build time.
- The logo and favicon live in `etc/` and are copied by `make.jl`.
- Derived formulas are generated with Symbolics at build time (`docs/formulas.jl`, a module `DocumentationFormulas` of
  its own in `make.jl`, called by `@eval` blocks), from the package's own functions, and each is checked numerically
  against the package before it is shown (as in VibratoMonteCarlo.jl): no derived formula is typed by hand.
