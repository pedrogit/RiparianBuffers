testthat::test_that("study clipping bypasses fringe assignment and preserves inputs", {
  f <- sol_fixture(20)
  f$jurisdiction <- sol_rect(0, 40)
  f$jurisdiction$jurisdiction_code <- "ON"
  before <- lapply(f, sol_signature)
  prepare <- prepareRiparianInputs
  scope <- new.env(parent = environment(prepare))
  scope$assignFringeToNeighbour <- function(...) {
    stop("Fringe assignment must be skipped")
  }
  environment(prepare) <- scope
  p <- do.call(
    prepare,
    c(
      f,
      list(
        cacheDir = sol_dir("cache"),
        moduleDir = sol_module,
        clipStudyAreaToJurisdiction = TRUE
      )
    )
  )
  testthat::expect_identical(p$clipStudyAreaToJurisdiction, TRUE)
  testthat::expect_null(p$fringeAssigned)
  testthat::expect_equal(
    sum(terra::expanse(p$studyArea, transform = FALSE)),
    4000
  )
  testthat::expect_identical(lapply(f, sol_signature), before)
  testthat::expect_equal(
    terra::compareGeom(f$targetRasterGrid, p$targetRasterGrid),
    TRUE
  )
  # The source line at x=50 remains available to buffer into x=30..40.
  testthat::expect_equal(
    sol_vals(sol_run(p)$riparianFraction),
    0.1,
    tolerance = 1e-8
  )
})

testthat::test_that("clipped raster and vector use full cells and remove uncovered water", {
  for (lakeInterior in c(TRUE, FALSE)) {
    f <- sol_fixture(0)
    f$studyArea <- sol_rect(0, 300)
    f$targetRasterGrid <- terra::rast(
      terra::ext(f$studyArea),
      nrows = 1,
      ncols = 3,
      crs = terra::crs(f$studyArea)
    )
    f$jurisdiction <- sol_rect(0, 150)
    f$jurisdiction$jurisdiction_code <- "ON"
    f$lakes <- sol_rect(-100, 400, -100, 200)
    f$lakes$Lake_area <- 1
    p <- sol_prepared(f, clipStudyAreaToJurisdiction = TRUE)
    result <- sol_run(p, export = TRUE, setLakeInteriorTo1 = lakeInterior)
    expected <- if (lakeInterior) c(1, 0.5, NA) else c(0, 0, NA)
    testthat::expect_equal(
      sol_vals(result$riparianFraction),
      expected,
      tolerance = 1e-9
    )
    shape <- terra::vect(result$vectorBufferFile)
    testthat::expect_equal(
      exactTileFractions(f$targetRasterGrid, shape)[1:2],
      expected[1:2],
      tolerance = 1e-9
    )
    testthat::expect_equal(
      terra::compareGeom(result$riparianFraction, f$targetRasterGrid),
      TRUE
    )
  }
})

testthat::test_that("study clipping rejects invalid flags, empty intersections and overlaps", {
  for (bad in list(NA, 1, "TRUE", logical(), c(TRUE, FALSE))) {
    sol_error(
      sol_prepared(clipStudyAreaToJurisdiction = bad),
      "clipStudyAreaToJurisdiction"
    )
  }
  f <- sol_fixture()
  for (jur in list(
    f$jurisdiction[FALSE, ],
    sol_rect(100, 200),
    sol_rect(200, 300)
  )) {
    jur$jurisdiction_code <- rep("ON", nrow(jur))
    f$jurisdiction <- jur
    sol_error(
      suppressWarnings(sol_prepared(f, clipStudyAreaToJurisdiction = TRUE)),
      "no positive-area"
    )
  }
  f$jurisdiction <- rbind(sol_rect(0, 60), sol_rect(40, 100))
  f$jurisdiction$jurisdiction_code <- c("ON", "QC")
  sol_error(sol_prepared(f, clipStudyAreaToJurisdiction = TRUE), "overlap")
})

testthat::test_that("default study handling remains unchanged", {
  f <- sol_fixture()
  f$jurisdiction <- sol_rect(0, 40)
  f$jurisdiction$jurisdiction_code <- "ON"
  sol_error(sol_prepared(f), "[Gg]ap|[Uu]ncovered|cover")
  p <- sol_prepared()
  testthat::expect_identical(p$clipStudyAreaToJurisdiction, FALSE)
  testthat::expect_equal(
    terra::geom(p$studyArea),
    terra::geom(sol_fixture()$studyArea)
  )
})
