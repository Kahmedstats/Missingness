# Missing Data Research Lab — Academic edition 1.3

Standalone, dependency-free HTML/CSS/JavaScript website for reproducible Monte Carlo estimation of a continuous marginal outcome mean under missingness.

## Preview privately (Windows)

Extract the website ZIP and double-click **index.html**. Keep all five web files together. No internet, Java, Node.js, installation, or hosting is required for interactive use.

Alternatively, open Command Prompt in the extracted directory and run:
`python -m http.server 8000 --bind 127.0.0.1`
Then visit http://localhost:8000. Stop with Ctrl+C.

## Upload to GitHub

The website-only ZIP contains exactly five files:
- index.html — dashboard and mathematical methodology
- style.css — academic navy/burgundy visual design
- engine.js — simulated data, estimation, inference and diagnostics
- app.js — interactive controls, plots, table and data exports
- research.js — paired comparisons, scenario grids, diagnostics and LaTeX table export

Extract first; upload the five files together at the same level, replacing older files of the same name. Do not upload the ZIP itself. When GitHub Pages is enabled for the personal repository, its normal site is public. To avoid exposing research files, use a separate docs folder containing ONLY these five website files and select main /docs as the Pages source. If using the existing root publishing source, ensure it contains no private research or credentials. The updated website can be tested locally without publishing. This package contains no personal or manuscript material.

## Reproducibility and testing (optional)

Node.js is required only for command-line tests. No npm dependencies.
Run in the extracted research source folder:
`node validate.cjs`
`node validate-ui.cjs`
`node run-experiment.cjs config.example.json`

The CLI writes experiment-summary.json and experiment-replications.csv (overwrites same names in current directory). The UI exports a LaTeX table fragment, summary/replication CSV and sample CSV. It also includes MCAR/MAR/MNAR comparisons, a four-model MAR grid, rate grid, paired errors, Wilson coverage intervals and overlap diagnostics.

The statistical audit and bibliography are separate research documentation. Results are illustrative for the specified data-generating model, with conditional successful-fit metrics and asymptotic Wald inference; not a peer-reviewed software guarantee. The test output reports the actual benchmark results. Browser visual QA was unavailable for this edition; inspect your local website before committing.

Optional independent cross-check: install NumPy/SciPy in your local Python environment and run `python crosscheck.py` with Node.js available. It fits the nuisance models independently in SciPy and finite-differences full stacked estimating equations to compare point estimates, sandwich SEs and weight diagnostics on five generated samples.
