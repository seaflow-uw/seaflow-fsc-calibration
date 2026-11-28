# SeaFlow forward-scatter calibration: cell diameter and carbon quota

This repository converts SeaFlow forward light scatter to **equivalent spherical
diameter** (µm) and **carbon quota** (Qc, pgC cell⁻¹) for the four SeaFlow
instruments **#740, #751, #989 and #130**. The conversion uses Mie theory,
**trained on polystyrene beads** of known size and refractive index and
**tested on phytoplankton cultures**. The method follows
[Ribalet et al. (2019) *Scientific Data*](https://doi.org/10.1038/s41597-019-0292-2)
and replaces the earlier
[fsc-size-calibration](https://github.com/armbrustlab/fsc-size-calibration) and
[fsc-poc-calibration](https://github.com/armbrustlab/fsc-poc-calibration)
lookup tables with polynomials that can be evaluated anywhere.

![Calibration curves](output/figures/calibration_curves.png)

## Quick start: converting your data

Coefficients are in [`output/polynomial_coefficients.csv`](output/polynomial_coefficients.csv),
one row per `variable` (`diameter` or `Qc`) × `instrument` × refractive `index`.

1. Convert SeaFlow forward scatter (`fsc_small`, 16-bit log scale) to linear:
   `fsc_lin = 10^((fsc_small / 2^16) * 3.5)`.
2. Normalize by the linear forward scatter of **1 µm beads** run on the same
   instrument with the same settings: `s = fsc_lin / fsc_lin_1um_beads`.
3. Evaluate the polynomial: `log10(y) = a0 + a1·x + a2·x² + a3·x³`, with
   `x = log10(s)`, and `y` the diameter (µm) or Qc (pgC cell⁻¹).

The polynomials are valid for `0.0005 ≤ s ≤ 20` (`scatter_min`, `scatter_max`).

| `index` | refractive index of cells | meaning |
|---|---|---|
| `mid` | 1.38 | best estimate (validated with cultures) |
| `upr` | 1.36 | upper bound of diameter / Qc |
| `lwr` | 1.41 | lower bound of diameter / Qc |

In R, without any package:

```r
source("R/apply_calibration.R")
coefs <- read_calibration("output/polynomial_coefficients.csv")
fsc_to_diameter(c(0.05, 1, 3), instrument = "740", index = "mid", coefs = coefs)
fsc_to_qc(c(0.05, 1, 3), instrument = "740", index = "mid", coefs = coefs)
```

## Method

**Optical model.** These parameters are shared by all instruments (`R/calibration_functions.R`):
laser wavelength 457 nm, numerical aperture 0.55 (collection angles 24.3° to
5.7°, where the scatter bar starts), refractive index 1.3371 for seawater and
1.603 for polystyrene beads. Mie intensities are computed with the R
translation of the Mie scattering code
([fribalet/mie-theory](https://github.com/fribalet/mie-theory), commit
`1d967e3`), copied without changes into [`R/mie_theory.R`](R/mie_theory.R).

**Beads** ([notebook 1](notebooks/01_bead_normalization.Rmd)). This uses the median forward
scatter (`fsc.med`) of each bead population: 0.35, 0.53, 0.75, 1, 1.83, 3.1
and 5.7 µm. (On #740, #751 and #989 the two smallest beads are labelled 0.3 and
0.5 µm in the file names; they are the same beads as on #130.) On #740, #751 and #989 the beads were run in
*oligo* and *coastal* mode. Coastal runs are brought onto the oligo gain by a
constant offset in channel units (the mean oligo − coastal difference across
bead sizes run in both modes). Data are then linearized and normalized to
1 µm beads. For #130, the two bead runs of 2021-04-28 and 2021-05-26 are used. The 0.18 µm beads (#751 only, at the detection limit) are excluded.

**Calibration** ([notebook 2](notebooks/02_mie_calibration.Rmd)). For each instrument,
the Mie intensity *I* is linked to the normalized scatter *s* by
`s = (I / c)^b`. *c* and *b* minimize the squared log error on the beads, which
reduces to a linear regression of `log(s)` on `log(I)`: the fit is exact and
deterministic.

| SeaFlow | c | b | R² | RMSE (log10 scatter) | bead runs |
|---|---|---|---|---|---|
| 740 | 803 | 0.812 | 0.981 | 0.108 | 13 |
| 751 | 973 | 0.678 | 0.971 | 0.127 | 14 |
| 989 | 918 | 0.722 | 0.973 | 0.130 | 14 |
| 130 | 904 | 0.802 | 0.989 | 0.091 | 14 |

The calibrated Mie curves for cells (n = 1.36, 1.38, 1.41) are summarized by
degree-3 polynomials in log–log space. Degree 3 keeps the nearly constant
log–log slope of the Mie curve for small particles (*Prochlorococcus* and
*Synechococcus*): within ~5 % of the Mie curve for normalized scatter < 0.2.
Degree 4 fits the whole range slightly better, but it bends at the low end (up
to ~10 % from the Mie curve). Over the whole range, the degree-3 RMSE is
0.024–0.049 log10 diameter (≈ 6–12 %), small compared with the spread between
refractive indices. AIC and BIC were compared for degrees 2–10 but keep
decreasing up to degree 10. The curve is exact and noise-free, so they always
reward fitting more of the Mie resonances (see notebook 2 and
`output/figures/polynomial_degree3_vs_4.png`). Qc follows
from diameter assuming spheres and Menden-Deuer & Lessard (2000) for protists
< 3000 µm³: `Qc = 0.261 × V^0.860`. The Qc polynomial is an exact linear
transform of the diameter polynomial.

**Testing** ([notebook 3](notebooks/03_culture_validation.Rmd)). The calibration was
not fitted to cultures. Cell diameters (Coulter Counter) were tested on #740,
and carbon quotas (CHN analysis) on #740 and #751. *Phaeodactylum
tricornutum* (not spherical) is excluded.

| test | SeaFlow | cultures | predicted/observed (geometric mean) | RMSE (log10) | r (log) | within n = 1.36–1.41 band |
|---|---|---|---|---|---|---|
| diameter | 740 | 9 | 0.80 | 0.14 | 0.99 | 8 / 9 |
| diameter, ≤ 6 µm | 740 | 6 | 0.91 | 0.07 | 0.98 | 6 / 6 |
| Qc | 740 | 10 | 0.81 | 0.17 | 0.99 | 9 / 10 |
| Qc | 751 | 10 | 0.89 | 0.18 | 0.99 | 10 / 10 |

![Diameter validation](output/figures/culture_diameter_740.png)
![Qc validation](output/figures/culture_qc_740_751.png)

**#989 and #130.** No cultures were run on these instruments, so their
calibration can't be tested directly. Instead, their bead fits are compared with
those of #740 and #751 (notebook 2). Residuals follow the same pattern on all
four instruments (see `output/figures/bead_residuals.png`). #989 performs like
#751 (RMSE 0.130 vs 0.127), and #130 fits the beads at least as well as #740
(0.091 vs 0.108). Mean bead-diameter retrieval errors are 14 % (#130, #740),
16 % (#989) and 19 % (#751).

## Known limitations

* Beads span 0.3–5.7 µm. Diameters above ~6 µm are extrapolated, and the two
  largest cultures (11.5 and 15.8 µm) are underestimated by ~35–50 %.
* The polynomial smooths the first Mie resonance step (normalized scatter
  ≈ 1–3, cells of ≈ 3–6 µm), where it differs from the raw Mie curve by up to
  ~20 %.

## Reproducing the analysis

Requires R (developed with R 4.6.1) and pandoc. Package versions are recorded
with [renv](https://rstudio.github.io/renv/) in `renv.lock`:

```r
install.packages("renv")
renv::restore()     # installs the exact package versions used
source("run_all.R") # renders notebooks 1-3 and regenerates output/
```

## Repository layout

```
data/
  beads/            bead summaries per instrument (+ gating cytograms)
  cultures/         culture diameter, scatter and carbon data
  processed/        normalized bead data (generated by notebook 1)
  README.md         provenance and column descriptions
notebooks/          01 beads → 02 Mie calibration + polynomials → 03 culture tests
R/
  mie_theory.R           Mie scattering (vendored from fribalet/mie-theory)
  calibration_functions.R  optical constants and fitting helpers
  apply_calibration.R    stand-alone conversion functions for users
output/
  calibration_parameters.csv   c, b and fit statistics per instrument
  polynomial_coefficients.csv  diameter and Qc polynomials
  bead_fit_residuals.csv, culture_validation.csv, coastal_offsets.csv
  figures/
run_all.R
```

## References

* Ribalet F. et al. (2019) SeaFlow data v1, high-resolution abundance, size and
  biomass of small phytoplankton in the North Pacific. *Scientific Data* 6, 277.
* Menden-Deuer S. & Lessard E. J. (2000) Carbon to volume relationships for
  dinoflagellates, diatoms, and other protist plankton. *Limnol. Oceanogr.* 45, 569–579.
* Lehmuskero A. et al. (2018) Light and photosynthetic microalgae: a review of
  cellular- and molecular-scale optical processes. *Prog. Oceanogr.* 168, 43–56.

***François Ribalet, Megan Schatz, Jarred Swalwell, Katie Watkins-Brandt,
Rhonda Morales and Angelicque White contributed to the data used here.***
