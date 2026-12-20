# Missingness Lab — portable source edition 1.1

A dependency-free educational Monte Carlo dashboard for estimation of a continuous population mean with missing outcomes.

## Quick start (Windows, macOS, Linux)

1. Extract the ZIP archive into a folder.
2. Open `dist/index.html` in Chrome, Edge or Firefox. Keep the four files in `dist` together.
3. Adjust the experiment design and press **Run simulation**. Use the export buttons to save the replication-level CSV or first simulated sample.

No Java, Node.js, package installation, server, cloud account or external network is required to use the interactive website. The program is written in HTML, CSS and **JavaScript** (not Java). For local development using VS Code, open the whole extracted folder. Optionally, if Python is installed, run `python -m http.server 8000 --directory dist` from the project folder and visit http://localhost:8000.

## Source map

| File | Purpose |
|---|---|
| dist/index.html | Semantic interface and mathematical explanations |
| dist/style.css | Responsive academic dashboard styling |
| dist/app.js | Form controls, plots, table, CSV downloads, browser rendering |
| dist/engine.js | Seeded RNG, calibrated selection, logit and OLS fitting, estimators, uncertainty and performance metrics |
| validate.cjs | Automated Node.js computational and statistical benchmark assertions |
| run-experiment.cjs | Command-line independent reproducible execution using the same engine |
| config.example.json | Sample experiment configuration |
| STATISTICAL_AUDIT.md | Detailed methods, limitations and benchmark interpretation |
| references.bib | Verified literature for scholarly documentation |
| VALIDATION_RESULTS.txt | Actual output from the supplied test run |

## Command-line reproducibility

Install a supported version of Node.js if needed for command-line work. No npm packages are needed. Run the following in the project folder:

```sh
node validate.cjs
node run-experiment.cjs config.example.json
```

The second command writes `experiment-summary.json` and `experiment-replications.csv` to your current directory. It overwrites those output files if they already exist. Choose a separate output folder for each experiment or rename previous results.

The same configuration and seed reproduce results on the same JS engine. Tiny floating-point differences between implementations may occur. The science and numerical audit apply only to the stated simulation family, not every possible missing-data design.

## What changed relative to the hosted edition

This is a separate downloadable source revision; it does **not** automatically update the hosted website. Improvements include strict engine-level configuration validation, delta-method Monte Carlo SE for RMSE, explicit failed-fit denominator caveats, clarification of the AIPW population bias identity and the all-observed convention, a verified reference list, CLI reproduction, and additional tests for masking missing outcomes, calibration and batch invariance.

## Research development

Use the same pseudo-randomly generated dataset for all competing estimators within a replication. Do not tune method hyperparameters after examining simulation outcomes without reporting that procedure. For a manuscript, define the estimand, nuisance models, regularity conditions, simulation scenarios and Monte Carlo precision before running the experiment (ADEMP framework). See STATISTICAL_AUDIT.md for a proposed roadmap.

The package contains only synthetic demonstration source and outputs. It contains no private manuscript, real dataset, credentials or third-party tracking libraries.
