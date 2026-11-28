# -----------------------------------------------------------------------------
# Helper functions for the SeaFlow forward-scatter calibration.
# Sourced by the notebooks in notebooks/. All shared constants live here so the
# optical model is defined in exactly one place.
# -----------------------------------------------------------------------------

# ---- Optical model (shared by all SeaFlow instruments) ----------------------
MIE <- list(
  wl       = 457,     # laser wavelength (nm)
  na       = 0.55,    # numerical aperture of the forward-scatter collection optics
  nm       = 1.3371,  # refractive index of the medium (seawater)
  np_beads = 1.603    # refractive index of polystyrene beads
)

# Refractive index of phytoplankton cells (Lehmuskero et al. 2018).
# A LOWER index gives a LARGER diameter for the same scatter, hence the names.
NP_CELLS <- c(upr = 1.36, mid = 1.38, lwr = 1.41)

# Carbon-to-volume conversion, Menden-Deuer & Lessard (2000), protists < 3000 um3:
#   Qc (pgC cell-1) = 0.261 * V^0.860, V in um3
QC <- list(a = 0.261, b = 0.860)

# Range of normalized scatter over which polynomials are fitted and valid
SCATTER_RANGE <- c(0.0005, 20)

# Diameter grid (um) used to compute Mie curves for cells
D_GRID <- 10^seq(log10(0.1), log10(50), length.out = 2000)

INSTRUMENTS <- c("740", "751", "989", "130")

# ---- Data transforms --------------------------------------------------------

#' SeaFlow stores 3.5 decades of log data on a 16-bit linear scale.
#' Convert to linear scale (1 to 10^3.5), as popcycle::transformData().
seaflow_linear <- function(x) 10^((x / 2^16) * 3.5)

# ---- Mie theory -------------------------------------------------------------

#' Mie forward-scatter intensity (parallel component averaged over the
#' collection angles) for particles of diameter d (um) and refractive index np.
mie_fsc <- function(d, np) {
  FiniteAngleCalc(np = np, nm = MIE$nm, wl = MIE$wl, na = MIE$na,
                  d = d, fsc = TRUE)$AvgIpara
}

#' Calibrated scatter: power-law link between Mie intensity and the normalized
#' SeaFlow forward scatter, scatter = (I / c)^b.
calibrated_scatter <- function(I, c, b) (I / c)^b

# ---- Calibration fit --------------------------------------------------------

#' Fit the two calibration parameters (c, b) for one instrument.
#'
#' Minimizing the squared error in log space,
#'   sum( log(obs) - b * log(I) + b * log(c) )^2,
#' is an ordinary least-squares problem: log(obs) = b * log(I) + a with
#' a = -b * log(c). The solution is therefore exact and deterministic.
#'
#' @param norm_fsc normalized forward scatter of the beads
#' @param I Mie intensity at the nominal bead diameters
#' @return list with c, b, the lm object and fit statistics
fit_calibration <- function(norm_fsc, I) {
  fit <- lm(log(norm_fsc) ~ log(I))
  a <- unname(coef(fit)[1])
  b <- unname(coef(fit)[2])
  c <- exp(-a / b)
  res <- log10(norm_fsc) - log10(calibrated_scatter(I, c, b))
  list(
    c = c, b = b,
    b_se = summary(fit)$coefficients[2, 2],
    r_squared = summary(fit)$r.squared,
    rmse_log10 = sqrt(mean(res^2)),
    n = length(norm_fsc),
    fit = fit
  )
}

# ---- Polynomial conversion --------------------------------------------------

#' Fit log10(diameter) as a raw polynomial of log10(normalized scatter).
#' Raw (not orthogonal) coefficients are returned so the polynomial can be
#' evaluated anywhere without R:  log10(d) = sum_k coef[k] * log10(s)^(k-1)
fit_polynomial <- function(scatter, diameter, degree) {
  x <- log10(scatter); y <- log10(diameter)
  fit <- lm(y ~ poly(x, degree, raw = TRUE))
  coef <- unname(coef(fit))
  list(coef = coef,
       rmse_log10 = sqrt(mean(residuals(fit)^2)),
       max_abs_log10 = max(abs(residuals(fit))))
}

#' Evaluate polynomial coefficients (intercept first) at x.
eval_poly <- function(coef, x) {
  vapply(x, function(xi) sum(coef * xi^(seq_along(coef) - 1)), numeric(1))
}

#' Carbon quota (pgC cell-1) of a sphere of diameter d (um).
diameter_to_qc <- function(d) QC$a * (pi / 6 * d^3)^QC$b

#' Convert diameter polynomial coefficients into carbon-quota coefficients.
#' Because log10(Qc) = log10(a) + b * (log10(pi/6) + 3 * log10(d)),
#' the Qc polynomial is an exact affine transform of the diameter polynomial.
qc_coef_from_diameter_coef <- function(coef) {
  out <- 3 * QC$b * coef
  out[1] <- out[1] + log10(QC$a) + QC$b * log10(pi / 6)
  out
}

# ---- Plot theme -------------------------------------------------------------

theme_calib <- function() {
  ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "grey95"))
}

log_breaks <- c(0.001, 0.01, 0.1, 1, 10)

plain_labels <- function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)

scale_x_scatter <- function(...) {
  ggplot2::scale_x_log10(breaks = log_breaks, labels = plain_labels, ...)
}
