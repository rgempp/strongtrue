# Shared helpers for the F4 tests (csem, reliability, true_score, lengthen,
# bootstrap).
fx <- function(f) testthat::test_path("fixtures", f)

expect_abs <- function(object, expected, tolerance = 1e-8, info = NULL) {
  testthat::expect_lt(max(abs(as.numeric(object) - as.numeric(expected))),
                      tolerance, label = info)
}

gp_scale_map <- c(Extraversion = "Extraversion", Neuroticismo = "Neuroticism",
                  Psicoticismo = "Psychoticism", Veracidad = "Lie")

# Moment fit of case i (row of gempp2007_params.csv), as in Gempp (2007).
gp_fit_case <- function(i, model = "4PCB") {
  gp <- read.csv(fx("gempp2007_params.csv"), stringsAsFactors = FALSE)
  r <- gp[i, ]
  d <- strongtrue::epqr
  d <- d[d$scale == gp_scale_map[[r$subscale]] & d$sex == r$sex, ]
  stst_fit(d[, c("score", "freq")], n_items = r$n_items, model = model,
           reliability = r$reliability_input)
}

# New-form conversion table of case i.
gp_table_case <- function(i) {
  gp <- read.csv(fx("gempp2007_params.csv"), stringsAsFactors = FALSE)
  r <- gp[i, ]
  tb <- strongtrue::epqr_scale
  tb[tb$scale == gp_scale_map[[r$subscale]] & tb$sex == r$sex &
       tb$form == "new", c("raw", "scale_score")]
}
