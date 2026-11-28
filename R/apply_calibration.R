# -----------------------------------------------------------------------------
# Convert SeaFlow forward scatter to equivalent spherical diameter (um) and
# carbon quota (pgC cell-1) using output/polynomial_coefficients.csv.
#
# Stand-alone: needs only base R. Example:
#   source("R/apply_calibration.R")
#   coefs <- read_calibration("output/polynomial_coefficients.csv")
#   fsc_to_diameter(c(0.05, 1, 3), instrument = "740", coefs = coefs)
#   fsc_to_qc(c(0.05, 1, 3), instrument = "740", index = "upr", coefs = coefs)
#
# `norm_fsc` is forward scatter on LINEAR scale, normalized to the forward
# scatter of 1 um beads measured on the same instrument with the same settings.
# For raw SeaFlow data (16-bit log scale) use 10^((fsc_small / 2^16) * 3.5)
# before dividing by the bead value.
# -----------------------------------------------------------------------------

read_calibration <- function(path = "output/polynomial_coefficients.csv") {
  read.csv(path, colClasses = c(instrument = "character"))
}

.apply_poly <- function(norm_fsc, instrument, index, variable, coefs) {
  row <- coefs[coefs$instrument == instrument & coefs$index == index &
                 coefs$variable == variable, ]
  if (nrow(row) != 1) {
    stop("No calibration for instrument '", instrument, "', index '", index,
         "', variable '", variable, "'")
  }
  a <- unlist(row[, grep("^a[0-9]+$", names(row))])
  out_of_range <- !is.na(norm_fsc) &
    (norm_fsc < row$scatter_min | norm_fsc > row$scatter_max)
  if (any(out_of_range)) {
    warning(sum(out_of_range), " value(s) outside the calibrated scatter range [",
            row$scatter_min, ", ", row$scatter_max, "] set to NA")
  }
  x <- log10(norm_fsc)
  y <- vapply(x, function(xi) sum(a * xi^(seq_along(a) - 1)), numeric(1))
  y[out_of_range] <- NA
  10^y
}

#' @param index "mid" (n = 1.38), "lwr" (n = 1.41) or "upr" (n = 1.36)
fsc_to_diameter <- function(norm_fsc, instrument, index = "mid", coefs) {
  .apply_poly(norm_fsc, instrument, index, "diameter", coefs)
}

fsc_to_qc <- function(norm_fsc, instrument, index = "mid", coefs) {
  .apply_poly(norm_fsc, instrument, index, "Qc", coefs)
}
