sol_sim_objects <- function() {
  f <- sol_fixture(20, lake = TRUE)
  f$studyArea <- sol_rect(0, 400, 0, 400)
  f$jurisdiction <- terra::deepcopy(f$studyArea)
  f$jurisdiction$jurisdiction_code <- "ON"
  f$jurisdiction$NAME_En <- "Ontario"
  f$jurisdiction$COUNTRY <- "Canada"
  f$targetRasterGrid <- terra::rast(
    xmin = 0,
    xmax = 400,
    ymin = 0,
    ymax = 400,
    nrows = 2,
    ncols = 2,
    crs = "EPSG:5070"
  )
  terra::values(f$targetRasterGrid) <- seq_len(4)
  f$streams <- rbind(sol_line(100, -100, 500, 2), sol_line(300, -100, 500, 4))
  f$lakes <- rbind(sol_rect(125, 175, 125, 175), sol_rect(225, 275, 225, 275))
  f$lakes$Lake_area <- c(0.5, 1)
  map <- terra::rast(f$targetRasterGrid)
  terra::values(map) <- 1
  list(
    studyArea = f$studyArea,
    targetRasterGrid = f$targetRasterGrid,
    jurisdiction = f$jurisdiction,
    riparianBufferPolicy = f$policy,
    hydrologyStreams = f$streams,
    hydrologyLakes = f$lakes,
    jurisdictionMap = map,
    jurisdictionLookup = data.frame(
      ID = 1,
      jurisdiction = "Ontario",
      nation = "Canada"
    )
  )
}

sol_sim <- function(modules, modulePath, objects, export = FALSE) {
  root <- sol_dir("simulation")
  paths <- list(
    modulePath = modulePath,
    inputPath = file.path(root, "input"),
    outputPath = file.path(root, "output"),
    cachePath = file.path(root, "cache"),
    scratchPath = file.path(root, "scratch")
  )
  for (p in paths) {
    dir.create(p, recursive = TRUE, showWarnings = FALSE)
  }
  old <- options(
    reproducible.destinationPath = paths$inputPath,
    reproducible.useCache = FALSE,
    spades.checkModuleCode = FALSE
  )
  on.exit(options(old), add = TRUE)
  params <- list()
  if ("RiparianBuffers" %in% modules) {
    params$RiparianBuffers <-
      list(tileCells = 1L, exportVectorBuffer = export)
  }
  if ("RiparianBuffers" %in% modules) {
    params$RiparianBuffers <- list(hydroRaster_m = 20)
  }
  sim <- SpaDES.core::simInit(
    times = list(start = 1, end = 1),
    modules = modules,
    paths = paths,
    objects = objects,
    params = params
  )
  SpaDES.core::spades(sim, debug = FALSE)
}

testthat::test_that("actual simInit/spades produces isolated result and the vector export when requested", {
  objects <- sol_sim_objects()
  before <- lapply(objects, sol_signature)
  # Ask for the export explicitly: the metadata default is FALSE.
  root <- sol_dir("default_sim")
  paths <- list(
    modulePath = dirname(sol_module),
    inputPath = file.path(root, "input"),
    outputPath = file.path(root, "output"),
    cachePath = file.path(root, "cache"),
    scratchPath = file.path(root, "scratch")
  )
  for (p in paths) {
    dir.create(p, recursive = TRUE, showWarnings = FALSE)
  }
  sim <- SpaDES.core::simInit(
    times = list(start = 1, end = 1),
    modules = "RiparianBuffers",
    objects = objects,
    paths = paths,
    params = list(
      RiparianBuffers = list(tileCells = 1L, exportVectorBuffer = TRUE)
    )
  )
  sim <- SpaDES.core::spades(sim, debug = FALSE)
  r <- sim$Riparian
  testthat::expect_s4_class(r$riparianFraction, "SpatRaster")
  testthat::expect_equal(
    file.exists(c(r$rasterFile, r$vectorBufferFile)),
    c(TRUE, TRUE)
  )
  testthat::expect_identical(r$lakeInteriorsExcluded, FALSE)
  testthat::expect_identical(r$setLakeInteriorTo1, TRUE)
  testthat::expect_identical(r$exportVectorBuffer, TRUE)
  testthat::expect_null(r$raster_m)
  testthat::expect_match(r$coverageConvention, "FULL grid-cell")
  testthat::expect_equal(
    terra::compareGeom(r$riparianFraction, objects$targetRasterGrid),
    TRUE
  )
  testthat::expect_equal(
    nrow(sf::st_read(r$vectorBufferFile, quiet = TRUE)) > 0,
    TRUE
  )
  testthat::expect_identical(lapply(objects, sol_signature), before)
  for (name in names(objects)) {
    testthat::expect_identical(sol_signature(sim[[name]]), before[[name]])
  }
  # The only object this module adds is Riparian. Prepared copies of the
  # inputs stay local and are not written under any name.
  testthat::expect_true("Riparian" %in% names(sim))
  testthat::expect_setequal(
    setdiff(ls(sim), names(objects)),
    "Riparian"
  )
  deps <- SpaDES.core::inputObjects(sim)[["RiparianBuffers"]]
  testthat::expect_equal(any(grepl("$", deps$objectName)), FALSE)
})

testthat::test_that("standalone default grid is 240 m and supplied 1000 m grid wins", {
  objects <- sol_sim_objects()
  objects$targetRasterGrid <- NULL
  sim <- sol_sim("RiparianBuffers", dirname(sol_module), objects)
  testthat::expect_equal(terra::res(sim$targetRasterGrid), c(240, 240))
  testthat::expect_equal(
    unname(as.vector(terra::ext(sim$targetRasterGrid))),
    c(0, 480, 0, 480)
  )
  objects <- sol_sim_objects()
  objects$targetRasterGrid <- terra::rast(
    xmin = 0,
    xmax = 1000,
    ymin = 0,
    ymax = 1000,
    nrows = 1,
    ncols = 1,
    crs = "EPSG:5070"
  )
  sim <- sol_sim("RiparianBuffers", dirname(sol_module), objects)
  testthat::expect_equal(terra::res(sim$targetRasterGrid), c(1000, 1000))
})

testthat::test_that("study clipping is passed through SpaDES without changing shared inputs", {
  objects <- sol_sim_objects()
  objects$jurisdiction <- sol_rect(0, 150, 0, 400)
  objects$jurisdiction$jurisdiction_code <- "ON"
  before <- lapply(objects, sol_signature)
  root <- sol_dir("clipped_sim")
  paths <- list(
    modulePath = dirname(sol_module),
    inputPath = file.path(root, "input"),
    outputPath = file.path(root, "output"),
    cachePath = file.path(root, "cache"),
    scratchPath = file.path(root, "scratch")
  )
  for (path in paths) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  sim <- SpaDES.core::simInit(
    times = list(start = 1, end = 1),
    modules = "RiparianBuffers",
    objects = objects,
    paths = paths,
    params = list(
      RiparianBuffers = list(
        clipStudyAreaToJurisdiction = TRUE,
        workers = 1L,
        tileCells = 1L
      )
    )
  )
  sim <- SpaDES.core::spades(sim, debug = FALSE)
  testthat::expect_identical(sim$Riparian$clipStudyAreaToJurisdiction, TRUE)
  testthat::expect_match(
    sim$Riparian$studyAreaConvention,
    "fringe assignment skipped"
  )
  testthat::expect_match(
    sim$Riparian$coverageConvention,
    "intersected with jurisdiction"
  )
  testthat::expect_null(sim$Riparian$fringeAssigned)
  testthat::expect_identical(
    is.na(sol_vals(sim$Riparian$riparianFraction)),
    c(FALSE, TRUE, FALSE, TRUE)
  )
  for (name in names(objects)) {
    testthat::expect_identical(sol_signature(sim[[name]]), before[[name]])
  }
  sim <- SpaDES.core::simInit(
    times = list(start = 1, end = 1),
    modules = "RiparianBuffers",
    objects = objects,
    paths = paths,
    params = list(RiparianBuffers = list(clipStudyAreaToJurisdiction = NA))
  )
  sol_error(
    SpaDES.core::spades(sim, debug = FALSE),
    "clipStudyAreaToJurisdiction"
  )
})

testthat::test_that("module parameters default as documented and invalid values are rejected", {
  mkpaths <- function() {
    list(
      modulePath = dirname(sol_module),
      inputPath = sol_dir("p_in"),
      outputPath = sol_dir("p_out"),
      cachePath = sol_dir("p_cache"),
      scratchPath = sol_dir("p_scr")
    )
  }
  defaults <- SpaDES.core::simInit(
    times = list(start = 1, end = 1),
    modules = "RiparianBuffers",
    objects = sol_sim_objects(),
    paths = mkpaths()
  )
  p <- SpaDES.core::P(defaults, module = "RiparianBuffers")
  testthat::expect_identical(p$jurisdictionMargin_m, 1e5)
  testthat::expect_identical(as.integer(p$workers), 4L)
  testthat::expect_true(p$resume)
  testthat::expect_false(p$exportVectorBuffer)
  testthat::expect_identical(p$setLakeInteriorTo1, TRUE)
  testthat::expect_identical(p$clipStudyAreaToJurisdiction, FALSE)
  excluded <- SpaDES.core::simInit(
    times = list(start = 1, end = 1),
    modules = "RiparianBuffers",
    objects = sol_sim_objects(),
    paths = mkpaths(),
    params = list(
      RiparianBuffers = list(setLakeInteriorTo1 = FALSE, workers = 1L)
    )
  )
  excluded <- SpaDES.core::spades(excluded, debug = FALSE)
  testthat::expect_identical(excluded$Riparian$lakeInteriorsExcluded, TRUE)
  testthat::expect_identical(excluded$Riparian$setLakeInteriorTo1, FALSE)
  testthat::expect_match(
    excluded$Riparian$coverageConvention,
    "interiors removed"
  )
  included <- SpaDES.core::spades(defaults, debug = FALSE)
  testthat::expect_equal(
    sol_vals(included$Riparian$riparianFraction) -
      sol_vals(excluded$Riparian$riparianFraction),
    c(0, 0.0625, 0.0625, 0),
    tolerance = 1e-8
  )
  invalid <- SpaDES.core::simInit(
    times = list(start = 1, end = 1),
    modules = "RiparianBuffers",
    objects = sol_sim_objects(),
    paths = mkpaths(),
    params = list(RiparianBuffers = list(setLakeInteriorTo1 = NA))
  )
  sol_error(
    suppressWarnings(SpaDES.core::spades(invalid, debug = FALSE)),
    "setLakeInteriorTo1"
  )
  for (bad in list(-1, NA_real_, c(1, 2), "a")) {
    sim <- SpaDES.core::simInit(
      times = list(start = 1, end = 1),
      modules = "RiparianBuffers",
      objects = sol_sim_objects(),
      paths = mkpaths(),
      params = list(RiparianBuffers = list(jurisdictionMargin_m = bad))
    )
    sol_error(
      suppressWarnings(SpaDES.core::spades(sim, debug = FALSE)),
      "jurisdictionMargin_m"
    )
  }
})
