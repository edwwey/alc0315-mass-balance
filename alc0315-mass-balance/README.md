# Provenance-tracked mass balance of five literature routes to ALC-0315

Code and data for: "Provenance-tracked mass-balance and throughput comparison of five literature routes to the ionizable lipid ALC-0315: batch versus telescoped flow, uncertainty, and the system boundary" (manuscript; citation and DOI to be added).

## What is here
- `data/constants.json` molecular weights, solvent densities and CHEM21 classes, each with a status (reported, calculated, assumed).
- `data/build_routes.py` builds `data/routes.json`: every amount, volume and yield for routes R1-R5, tagged reported / calculated / assumed with its source (Acuitas patent WO2018081480; Saadati et al. SI; Boldyrev et al.; Wolf et al.; Atwood et al. main text).
- `src/metrics.py` mass-balance engine (PMI, E-factor, AE*, RME, solvent intensity, occupancy).
- `analysis/run_all.py` sensitivity sweeps, Monte Carlo (seed 42, 10,000 draws), break-even, boundary and work-up scenarios; writes `results.json`.
- `analysis/tornado_schemes.py`, `analysis/make_figures.py` figures.
- `make_plain.py` builds a plain-text copy of the manuscript.

## Reproduce
```
pip install -r requirements.txt
python3 data/build_routes.py
python3 analysis/run_all.py
python3 analysis/tornado_schemes.py
python3 analysis/make_figures.py
```
Run from this folder. Figures are written to `../figures`.

## Limitations
Literature-based, no experiments. R5 steps 1-2 use assumed concentrations (the Atwood ESI was not available). See the manuscript, Section 6.

## Licence
Code: MIT (see `LICENSE`). Data files and figures: CC BY 4.0 (suggested).
