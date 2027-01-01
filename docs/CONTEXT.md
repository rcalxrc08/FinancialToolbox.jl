# Documentation

The Documenter site, deployed by `DeployPage.yml` with GitHub Pages from Actions (no `gh-pages` branch).

## Inputs

| Load | Why |
|:--|:--|
| `make.jl` | pages (Guides, Explanation and Reference), assets copied from `etc/` |
| `figures.jl` | the fractal and the smiles of the home page, the figures and the charts of times (light and dark SVG) |
| `formulas.jl` | the closed forms of the call Greeks of `pricing.md`, derived with Symbolics from the Black and Scholes formula and checked against `blsdelta`, `blsgamma`, ... |
| `references/docs_design.md` | the shared design, what is static, citations |
| `references/public_api.md` | every exported name is documented |
| `references/workflows.md` | how to build the docs locally |

## Process

- The design files are identical copies across the rcalxrc08 packages: edit them together.
- The charts of `ad.md` and `performance.md` are timed at build time; that of `gpu.md` comes from `src/assets/measurements.toml` (CI has no
  GPU), measured with `benchmark/gpu/run.jl`.
- In top-level loops of `@example` blocks update globals in place (Documenter's soft scope).
- `make.jl` sets `canonical = "https://rcalxrc08.github.io/FinancialToolbox.jl/"` in `Documenter.HTML`, so search engines index one copy of each page; change it with the deployment.
- GR excludes 0.73.28 and 0.73.29 in `Project.toml` (`"0.73 - 0.73.27, 0.73.30"`): once a process has drawn a few
  figures, those two releases draw new colours with GR's colormap (purple, grey) instead of the theme's
  ([sciapp/gr#210](https://github.com/sciapp/gr/issues/210)). 0.73.30 draws like 0.73.27 (checked 2026-12-13 on the
  seven docs builds against the sites built with 0.73.27: the same colours on every page, but for the shades of
  FinancialMonteCarlo's hero gradient, within 10/255). Both stop drawing new colours after about 900 distinct colours
  in one process; the figures the docs draw with GR stay well below.

## Outputs

A site that builds with no warnings.

## Verify (Kaimon)

| Check | Expect |
|:--|:--|
| Docs build in a separate process: `julia --project=docs docs/make.jl` | builds, no warnings |
