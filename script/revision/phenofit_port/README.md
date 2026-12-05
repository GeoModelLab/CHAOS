# Port of the phenofit steps used by the web application

The web application computes the sonified transition dates with a JavaScript port of the phenofit steps used in
`script/revision/sonified_dates_phenofit.R`: `check_input`, the double-logistic function of Klosterman fitted by BFGS
(a line-by-line port of the optimiser of R's `optim`) from the five starting points of `init_Klos`, two iterations of
`wBisquare`, and the dates of Gu (`PhenoGu`). The only difference is that the fit uses the whole year instead of the
window returned by `season()`.

- `phenofit_port.js`: the functions embedded in the page.
- `phenofit_port.py`: the same steps in Python, used to develop the port.
- `phenofit_reference_dates.R`: dates from phenofit (R) for a table of per-slice RMS values.
- `run_page_port.js`: runs the page functions on the same tables (Node.js).
- `phenofit_port_validation.csv`: dates from phenofit 0.3.11 and from the port for 27 encodings x 15 sites x 4 dates.

Result (1,620 dates): 58% identical, 93% within one day, 99% within five days. The published dates are those of the R package.
