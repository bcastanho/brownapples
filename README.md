# brownApples

A regression playground for AfD vote share across 400 German districts (Bundestag 2013–2025) and the 16 states (Bundestag and Landtag elections). Pick a main predictor, controls, fixed effects and standard errors, watch the counter of specifications tried, and get a mock abstract whenever the main predictor comes out significant. For teaching regression and p-hacking. English and German.

Everything runs in the browser: `engine.js` is a small weighted OLS engine with multi-way fixed effects (alternating projections), HC1 and CR1 standard errors with fixest-style small-sample corrections, checked against pyfixest.

## Files

- `index.html`, `engine.js`: the site
- `data.json`: district panel (400 districts × 4 federal elections)
- `state.json`: state panel (Bundestag and Landtag elections)
- `scripts/`: the Python scripts that built the panels, and a node test against pyfixest

## Replicate in R

`replicate.R` loads the two datasets (from this folder, or from the live site), documents where every variable comes from and how the panels were built, and defines `fa_model()`, which re-estimates any playground model with fixest. Each result on the page shows the matching call.

```r
install.packages(c("fixest", "jsonlite"))  # once
source("replicate.R")
fa_model("sf_apples", level = "BTW", fe = c("st", "year"), se = "cl_st")
```

## Deploy

Pushing to `main` deploys to GitHub Pages through `.github/workflows/pages.yml`. In the repository settings, under Pages, set the source to "GitHub Actions" once.

The site is then at https://bcastanho.github.io/brownapples/ (a project repository; it does not need to go inside the bcastanho.github.io repository).

To preview locally: `python3 -m http.server` in this folder, then open http://localhost:8000.

## Data and licences

- Election results: GERDA (Heddesheimer, Hilbig, Sichart and Wiedemann 2025, *Scientific Data* 12: 618), CC0 1.0.
- Regional and state statistics: Regionaldatenbank Deutschland and GENESIS-Online, © Statistische Ämter des Bundes und der Länder, Datenlizenz Deutschland – Namensnennung – Version 2.0.
- Covariates: INKAR 2025, © BBSR Bonn, via the gerda R package.

Only derived district- and state-level aggregates are included.
