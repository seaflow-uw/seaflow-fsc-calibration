# Render all notebooks in order. Run from the repository root:
#   Rscript run_all.R
notebooks <- c("notebooks/01_bead_normalization.Rmd",
               "notebooks/02_mie_calibration.Rmd",
               "notebooks/03_culture_validation.Rmd")
for (nb in notebooks) {
  message("Rendering ", nb)
  rmarkdown::render(nb, envir = new.env(), quiet = TRUE)
}
