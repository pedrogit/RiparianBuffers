# Module setup lives here: riparianBuffersInit checks required simulation inputs
# and settings, prepares the data, and saves coverage and a record of its sources.
# Keeping these steps together separates SpaDES event handling and output folders
# from the spatial processing and input checks that other functions can reuse.

# -----------------------------------------------------------------------------
#' SpaDES `init` event: build the riparian coverage raster once
#'
#' Checks that `studyArea` and `targetRasterGrid` exist, refuses to continue if an
#' optional input was promised by another module but is missing, and validates
#' this module's parameters, including the logical `setLakeInteriorTo1`.
#' Then runs `prepareRiparianInputs` and `fractionalCoverage` and stores the
#' raster and a record of its sources in `sim$Riparian`. Files go to this module's
#' own folders so the original module's outputs are untouched.
#' setLakeInteriorTo1 defaults to TRUE; FALSE excludes all mapped lake interiors
#' from the buffer shapes, not whole cells containing both lake and buffer.
#' The result records this choice and lakeInteriorsExcluded = !setLakeInteriorTo1;
#' full-cell area is used to calculate the fraction in both modes.
#' clipStudyAreaToJurisdiction defaults to FALSE. TRUE clips the module's working
#' copy of the study area to the area covered by jurisdictions and skips assigning small
#' uncovered land pieces to neighbours. The shared studyArea and target raster
#' grid are never changed.
#'
#' @param sim A SpaDES.core simList (required; no default), containing studyArea,
#'   targetRasterGrid, RiparianBuffers parameters and paths, and any supplied
#'   jurisdiction, policy, stream and lake inputs. Receives the Riparian result;
#'   shared spatial inputs are not modified.
# -----------------------------------------------------------------------------
riparianBuffersInit <- function(sim) {
  # Overall sequence: check upstream objects and settings, prepare local inputs,
  # calculate coverage, then attach the result and its provenance to the simulation.
  # Require the study boundary and grid before preparing data or writing files.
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
  # If another module is meant to supply an input, do not download a replacement.
  optional <- c("jurisdiction", "riparianBufferPolicy", "hydrologyStreams", "hydrologyLakes")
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
  # Read this module's settings, not the original module's settings.
  # Validate them before passing sizes, choices or worker counts to later steps.
  params <- SpaDES.core::P(sim, module = "RiparianBuffers")
  tile <- params$tileCells
  export <- params$exportVectorBuffer
  # Check tile size before converting it to an integer or reserving raster memory.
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
  # Both switches change the meaning of the result, so reject ambiguous values.
  lakeInterior <- params$setLakeInteriorTo1
  clipStudy <- params$clipStudyAreaToJurisdiction
  if (!is.logical(clipStudy) || length(clipStudy) != 1L || is.na(clipStudy)) {
    stop("clipStudyAreaToJurisdiction must be one non-missing logical value.")
  }
  if (!is.logical(lakeInterior) || length(lakeInterior) != 1L || is.na(lakeInterior)) {
    stop("setLakeInteriorTo1 must be one non-missing logical value.")
  }
  # Check limits for assigning small uncovered land pieces and including nearby data.
  # A zero fringe limit requires all non-lake land to already have a jurisdiction.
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
  # The margin includes nearby features that can reach the study area even if
  # their original shapes lie outside it. Check execution and resume controls next.
  # Check how many workers to use and whether to reuse finished tiles.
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
  # Keep new output, working files and cached inputs separate from the original module.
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
  # Check inputs, obtain missing data, and select whole streams and lakes nearby.
  # Preparation checks jurisdiction overlaps in either mode. Clipping retains
  # only the local intersection with jurisdiction coverage and skips fringe
  # assignment; otherwise small non-lake gaps may be assigned to neighbours,
  # or checked strictly when the fringe limit is zero. Shared inputs stay intact.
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
  # Build and merge lake-and-buffer areas, then calculate cell coverage tile by tile.
  # The lake switch includes interiors or removes them from buffers; either way
  # fractions use the whole cell area, and cells outside the local study area are NA.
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
  # Save calculation choices and source details with the raster and export paths.
  # These records distinguish the two clipping and lake modes and explain the
  # policy, projection, source and repair choices behind the resulting fractions.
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
