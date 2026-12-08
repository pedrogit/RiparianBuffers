#' SpaDES `init` event: build the riparian coverage raster once
#'
#' Checks that `studyArea` and `targetRasterGrid` exist, refuses to continue if an
#' optional input was promised by another module but is missing, and validates
#' this module's parameters, including the logical `setLakeInteriorTo1`.
#' Then runs `prepareRiparianInputs` and `fractionalCoverage` and stores the
#' raster and its provenance in `sim$Riparian`. Files go to this module's
#' own folders so the original module's outputs are untouched.
#' setLakeInteriorTo1 defaults to TRUE; FALSE excludes all mapped lake interiors
#' from the buffer geometry, not whole mixed raster cells. The result records
#' this choice and lakeInteriorsExcluded = !setLakeInteriorTo1; full-cell area
#' remains the denominator in both modes.
riparianBuffersInit <- function(sim) {
  # Require spatial context before preparing any optional data or writing outputs.
  required <- c("studyArea", "targetRasterGrid")
  for (name in required) {
    if (is.null(sim[[name]])) {
      stop(
        "RiparianBuffers requires ",
        name,
        " before init; explicitly supply a common grid or configure one upstream provider/load order."
      )
    }
  }
  # An upstream promise must be fulfilled; downloading a competing fallback is unsafe.
  optional <- c(
    "jurisdiction",
    "riparianBufferPolicy",
    "hydrologyStreams",
    "hydrologyLakes"
  )
  for (name in optional) {
    if (is.null(sim[[name]]) && SpaDES.core::suppliedElsewhere(name, sim)) {
      stop(
        "Promised upstream input ",
        name,
        " is still missing at RiparianBuffers init. ",
        "Configure provider/load ordering or explicitly supply it; no competing fallback was downloaded."
      )
    }
  }
  # Read only this module's processing controls, not the original module's parameters.
  params <- SpaDES.core::P(sim, module = "RiparianBuffers")
  tile <- params$tileCells
  export <- params$exportVectorBuffer
  # Reject invalid tile sizes before coercion to integer or allocation of raster stripes.
  if (
    !is.numeric(tile) ||
      length(tile) != 1L ||
      is.na(tile) ||
      !is.finite(tile) ||
      tile < 1 ||
      tile != floor(tile) ||
      tile > .Machine$integer.max
  ) {
    stop("tileCells must be one finite positive integer.")
  }
  # Export is optional, but the decision must be one explicit TRUE or FALSE.
  if (!is.logical(export) || length(export) != 1L || is.na(export)) {
    stop("exportVectorBuffer must be one non-missing logical value.")
  }
  lakeInterior <- params$setLakeInteriorTo1
  clipStudy <- params$clipStudyAreaToJurisdiction
  if (!is.logical(clipStudy) || length(clipStudy) != 1L || is.na(clipStudy)) {
    stop("clipStudyAreaToJurisdiction must be one non-missing logical value.")
  }
  if (
    !is.logical(lakeInterior) ||
      length(lakeInterior) != 1L ||
      is.na(lakeInterior)
  ) {
    stop("setLakeInteriorTo1 must be one non-missing logical value.")
  }
  # Zero disables fringe assignment and keeps the strict check that all land has a jurisdiction.
  fringeMax <- params$fringeMaxArea_km2
  if (
    !is.numeric(fringeMax) ||
      length(fringeMax) != 1L ||
      is.na(fringeMax) ||
      !is.finite(fringeMax) ||
      fringeMax < 0
  ) {
    stop("fringeMaxArea_km2 must be one finite nonnegative number.")
  }
  margin <- params$jurisdictionMargin_m
  if (
    !is.numeric(margin) ||
      length(margin) != 1L ||
      is.na(margin) ||
      !is.finite(margin) ||
      margin < 0
  ) {
    stop("jurisdictionMargin_m must be one finite nonnegative number.")
  }
  workers <- params$workers
  if (
    !is.numeric(workers) ||
      length(workers) != 1L ||
      is.na(workers) ||
      workers < 1 ||
      workers != floor(workers)
  ) {
    stop("workers must be one positive integer.")
  }
  workers <- as.integer(workers)
  resume <- params$resume
  if (!is.logical(resume) || length(resume) != 1L || is.na(resume)) {
    stop("resume must be one non-missing logical value.")
  }
  # Isolate all writable products from the original module's files and caches.
  paths <- SpaDES.core::paths(sim)
  input <- SpaDES.core::inputPath(sim)
  output <- file.path(SpaDES.core::outputPath(sim), "RiparianBuffers")
  scratchRoot <- paths[["scratchPath"]]
  # Provide a module-specific temporary location when no scratch path was configured.
  if (is.null(scratchRoot) || !length(scratchRoot) || !nzchar(scratchRoot)) {
    scratchRoot <- file.path(output, "scratch")
  }
  scratch <- file.path(scratchRoot, "RiparianBuffers")
  cache <- file.path(input, "RiparianBuffers")
  moduleDir <- file.path(SpaDES.core::modulePath(sim), "RiparianBuffers")
  # Validate supplied inputs, obtain missing sources, and select whole streams and lakes within the margin.
  prepared <- prepareRiparianInputs(
    studyArea = sim$studyArea,
    targetRasterGrid = sim$targetRasterGrid,
    jurisdiction = sim$jurisdiction,
    policy = sim$riparianBufferPolicy,
    streams = sim$hydrologyStreams,
    lakes = sim$hydrologyLakes,
    cacheDir = cache,
    moduleDir = moduleDir,
    reuseDir = input,
    fringeMaxArea_km2 = fringeMax,
    workers = workers,
    workDir = scratch,
    jurisdictionMargin_m = margin,
    clipStudyAreaToJurisdiction = clipStudy
  )
  # Create the output folders only after the inputs have been checked.
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
  # Build and merge the lake-and-buffer areas, then calculate the tiled cell coverage.
  result <- fractionalCoverage(
    studyArea = prepared$studyArea,
    targetRasterGrid = prepared$targetRasterGrid,
    jurisdiction = prepared$jurisdiction,
    policy = prepared$policy,
    streams = prepared$streams,
    lakes = prepared$lakes,
    outputDir = output,
    scratchDir = scratch,
    tileCells = as.integer(tile),
    exportVector = export,
    workers = workers,
    resume = resume,
    setLakeInteriorTo1 = lakeInterior,
    clipStudyAreaToJurisdiction = clipStudy
  )
  # Prepared copies of the inputs stay local; common input objects are unchanged.
  # Attach scientific conventions and provenance to the raster and export paths.
  sim$Riparian <- c(
    result,
    list(
      policy = prepared$policy,
      method = "exactextractr projected polygon-cell coverage, grid-aligned sequential tiles",
      coverageTolerance = 1e-6,
      coverageConvention = paste(
        if (lakeInterior) {
          "Union of mapped lake interiors and buffers using the width of the jurisdiction they land in,"
        } else {
          "Buffers using the width of the jurisdiction they land in, with all mapped lake interiors removed,"
        },
        if (clipStudy) {
          "clipped to studyArea intersected with jurisdiction coverage, divided by FULL grid-cell area including water; outside cells NA."
        } else {
          "clipped to studyArea, divided by FULL grid-cell area including water; outside cells NA."
        },
        "This is polygon coverage, not a classification of harvestable land."
      ),
      lakeInteriorsExcluded = !lakeInterior,
      setLakeInteriorTo1 = lakeInterior,
      clipStudyAreaToJurisdiction = clipStudy,
      studyAreaConvention = if (clipStudy) {
        "Working copy of studyArea intersected with jurisdiction coverage; uncovered land and water removed; fringe assignment skipped"
      } else {
        "Supplied studyArea retained; non-lake jurisdiction gaps checked or assigned under fringeMaxArea_km2"
      },
      borderRule = "Width of the jurisdiction the buffer lands in; streams and lakes across borders are included through a margin as wide as the widest buffer",
      streamConvention = "Stream centrelines do not define explicit river water-surface polygons",
      sourceCRS = prepared$sourceCRS,
      policyFallback = prepared$policyFallback,
      fringeAssigned = prepared$fringeAssigned,
      fringeMaxArea_km2 = fringeMax,
      jurisdictionMargin_m = margin,
      geometryRepairs = prepared$repairs,
      sources = prepared$sources,
      marginWidth_m = prepared$marginWidth_m,
      marginExtent = prepared$marginExtent,
      policyAssumption = prepared$policySource,
      projectionConvention = "Areas and widths are planar in the study-area CRS; projection distortion is not corrected",
      tileCells = as.integer(tile),
      workers = workers,
      resume = resume,
      exportVectorBuffer = export
    )
  )
  # Return the updated simulation without printing its potentially large contents.
  invisible(sim)
}
