# Tests for the graphics and the Excel export.

obj <- local({
  data(testdata, package = "QBGVAR")
  f <- suppressWarnings(qbgvar(Data = testdata, W = W.test, plag = 1, tau = c(0.1, 0.9), draws = 150, burnin = 100,
                               chains = 2, seed = 5, verbose = FALSE,
                               mean.args = list(draws = 100, burnin = 100, prior = "NG", SV = FALSE, eigen = FALSE)))
  f <- qbgvar_global(f, draws = 30, eigen = FALSE, verbose = FALSE)
  si <- get_shockinfo("girf"); si$shock <- "US.stir"
  list(f = f, ir = irf(f, n.ahead = 6, shockinfo = si, verbose = FALSE), g = gfevd(f, n.ahead = 6, verbose = FALSE))
})

test_that("plots return ggplot objects", {
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(obj$ir, responses = c("US.y", "EA.y")), "ggplot")
  expect_s3_class(plot(obj$ir, responses = "US.y", layout = "grid", bands = "90"), "ggplot")
  expect_error(plot(obj$ir, responses = "XX.y"), "Unknown")
  cn <- connectedness(obj$g, by = "country")
  expect_s3_class(plot_spillover(cn, "q0.10"), "ggplot")
  s <- qsimulate(obj$f, "US.stir", theta = 0.9, responses = "US.y", n.ahead = 3, draws = 5, paths = 5)
  expect_s3_class(plot(s), "ggplot")
  q <- qq_surface(obj$f, "US.stir", "US.y", theta = c(0.2, 0.8), tau = c(0.2, 0.8), horizon = 2, draws = 5, paths = 10)
  expect_s3_class(plot_qq_surface(q), "ggplot")
})

test_that("Excel export: sheets, GFEVD by country equal to the country spillover tables", {
  skip_if_not_installed("readxl")
  skip_if_not(requireNamespace("openxlsx", quietly = TRUE) || requireNamespace("writexl", quietly = TRUE))
  cn <- connectedness(obj$g, by = "country", horizon = 6)
  file <- tempfile(fileext = ".xlsx")
  sh <- export_excel(irf = obj$ir, gfevd = obj$g, spill = cn, file = file)
  expect_true(all(c("irf_long", "irf_median_mean", "gfevd_long", "gfevd_by_country", "gfevd_by_country_wide",
                    "spill_summary", "spill_table_q0.10") %in% sh))
  bc <- as.data.frame(readxl::read_excel(file, "gfevd_by_country"))
  tot <- stats::aggregate(share ~ model + horizon + response_country, data = bc, FUN = sum)
  expect_equal(tot$share, rep(100, nrow(tot)), tolerance = 1e-8)
  for(m in c("mean", "q0.10")){
    b <- bc[bc$model == m & bc$horizon == 6, ]
    tab <- cn$tables[[m]]
    for(r in seq_len(nrow(b)))
      expect_equal(b$share[r], tab[b$response_country[r], b$shock_country[r]], tolerance = 1e-8)
  }
  wide <- as.data.frame(readxl::read_excel(file, "gfevd_by_country_wide"))
  expect_equal(nrow(wide), 3 * 3 * 6)      # 3 models x 3 countries x 6 horizons
  expect_true(all(is.na(wide$tau[wide$model == "mean"])))
  med <- as.data.frame(readxl::read_excel(file, "irf_median_q0.90"))
  d <- obj$ir$data; v <- d$value[d$model == "q0.90" & d$stat == "Q50" & d$response == "EA.y" & d$horizon == 3]
  expect_equal(med$EA.y[med$horizon == 3], v, tolerance = 1e-10)
  expect_error(export_excel(list(1), file = file), "Don't know")
})

test_that("sheet names are valid and unique", {
  expect_equal(QBGVAR:::.qb_sheet_name("a/b:c*d?", character(0)), "a_b_c_d_")
  long <- paste(rep("x", 40), collapse = "")
  n1 <- QBGVAR:::.qb_sheet_name(long, character(0))
  expect_equal(nchar(n1), 31)
  expect_false(QBGVAR:::.qb_sheet_name(long, n1) == n1)
})
