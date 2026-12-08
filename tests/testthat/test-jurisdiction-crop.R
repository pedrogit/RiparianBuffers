testthat::test_that("jurisdictions are cropped near the study area without changing the result", {
  f <- sol_fixture(20, lake = TRUE)
  # A jurisdiction much larger than the study area, as in the real data.
  f$jurisdiction <- sol_rect(-5000, 5000, -5000, 5000)
  f$jurisdiction$jurisdiction_code <- "ON"
  f$jurisdiction$NAME_En <- "Ontario"
  f$jurisdiction$COUNTRY <- "Canada"
  full <- sol_prepared(f, jurisdictionMargin_m = 1e9)
  cropped <- sol_prepared(f, jurisdictionMargin_m = 200)
  testthat::expect_lt(
    sum(terra::expanse(cropped$jurisdiction, transform = FALSE)),
    sum(terra::expanse(full$jurisdiction, transform = FALSE))
  )
  a <- suppressMessages(sol_run(full, tile = 1L))
  b <- suppressMessages(sol_run(cropped, tile = 1L))
  testthat::expect_identical(sol_vals(a$riparianFraction), sol_vals(b$riparianFraction))
  # cropToRegion keeps the box and tolerates other CRSs and empty input.
  region <- sol_rect(0, 100)
  testthat::expect_equal(unname(as.vector(terra::ext(cropToRegion(f$jurisdiction, region)))), c(0, 100, 0, 100))
  testthat::expect_identical(cropToRegion(f$jurisdiction, NULL), f$jurisdiction)
  testthat::expect_equal(nrow(cropToRegion(f$jurisdiction[FALSE, ], region)), 0L)
  geo <- terra::project(f$jurisdiction, "EPSG:4326")
  testthat::expect_gt(nrow(cropToRegion(geo, region)), 0L)
})
