# Calculate exact cell fractions and save raster and polygon files tile by tile.
# Calculation and output functions are grouped to keep fractions consistent while
# writing rows in order, collecting worker results and reusing saved tiles.
# Exact means measuring polygon areas inside cells in the grid's map coordinate
# system, divided by whole-cell area, even where studyArea covers only part of a cell.

# -----------------------------------------------------------------------------
#' Calculate the covered fraction of every cell in a tile
#'
#' Returns a numeric vector in raster cell order, with zero for uncovered cells.
#' Missing or infinite fractions, or overlaps larger than the allowed rounding
#' error, stop the calculation. Areas are measured on the flat map, not the globe.
#' @param template SpatRaster defining the tile in the shared map coordinate
#'   system. Cell values are ignored; fractions divide by each whole cell's area.
#' @param lakeBufferArea Polygon SpatVector in the template's map coordinate
#'   system, with overlaps merged by dissolve; NULL or no shapes returns all zeros.
# -----------------------------------------------------------------------------
exactTileFractions <- function(template, lakeBufferArea) {
  # Overall sequence: extract polygon coverage with cell numbers, add pieces
  # belonging to the same cell, then check and bound small rounding differences.
  # Start every cell at zero, including cells outside the lake-and-buffer area.
  answer <- numeric(terra::ncell(template))
  # Skip area calculations when this tile has no lake-and-buffer area.
  if (is.null(lakeBufferArea) || !nrow(lakeBufferArea)) {
    return(answer)
  }
  # Require exactextractr rather than substituting an approximate cell calculation.
  if (!requireNamespace("exactextractr", quietly = TRUE)) {
    stop("Exact planar polygon coverage requires package 'exactextractr'.")
  }
  # Use a fresh grid: fractions and cell numbers depend on shapes, not raster values.
  grid <- terra::rast(template)
  # Supply a non-missing dummy value so exact_extract returns each intersection.
  terra::values(grid) <- 1
  # Request cell numbers so calculated fractions can be returned in raster order.
  hits <- exactextractr::exact_extract(
    grid,
    sf::st_as_sf(lakeBufferArea),
    include_cell = TRUE,
    progress = FALSE
  )
  # Extraction returns a table per polygon; combine them before grouping by cell.
  hits <- do.call(rbind, hits)
  # Keep all zeros if no polygons overlap any cells.
  if (is.null(hits) || !nrow(hits)) {
    return(answer)
  }
  cellId <- hits$cell
  fraction <- hits$coverage_fraction
  # Ignore contacts with no area, but reject missing or infinite fractions.
  valid <- is.finite(fraction) & fraction > 0
  if (any(!is.finite(fraction))) {
    stop("Exact polygon coverage is outside [0,1]; non-finite intersection area.")
  }
  if (any(valid)) {
    # Add areas within each cell because a cell may overlap several polygons.
    # Row names identify original raster cells, not positions in the grouped table.
    area <- rowsum(fraction[valid], cellId[valid], reorder = FALSE)
    answer[as.integer(rownames(area))] <- area[, 1]
  }
  tolerance <- 1e-6
  # Overlaps should already be removed; allow only tiny computer rounding errors.
  if (any(!is.finite(answer)) || any(answer < -tolerance | answer > 1 + tolerance)) {
    stop("Exact polygon coverage is outside [0,1] by more than 1e-6; check geometry/overlaps.")
  }
  # Bring values just below zero or above one back into that range.
  pmin(1, pmax(0, answer))
}

# -----------------------------------------------------------------------------
#' Calculate and save combined lake-and-buffer cell fractions by tile
#'
#' The files are first built in a temporary folder and then copied to the output
#' folder, so the output folder never holds a half-written result.
#'
#' setLakeInteriorTo1 is a single non-missing logical, default TRUE. FALSE
#' removes mapped lake interiors from the combined buffer shapes before
#' calculating fractions and optionally saving polygons. Buffers outside
#' shorelines remain, so cells containing both lake and land can have positive
#' fractions. Both choices divide by whole-cell area, not just land area, and
#' keep NA outside studyArea.
#'
#' Flat-map cell fractions require exactextractr; sf saves polygons because
#' terra 1.9.27 cannot append to an existing file with writeVector(insert=TRUE),
#' while sf can also use GDAL to add shapes to files with empty layers. Polygons use a single
#' GeoPackage (`riparian_buffers.gpkg`, layer `riparian_buffers`), which has no
#' practical size limit, unlike a Shapefile (2 GiB per file).
#' Output polygons are separate tile pieces; edges between tiles come from processing.
#'
#' Tiles are independent, so with `workers > 1` they are computed in that many
#' separate R processes (see `runJobs`) while this process writes the raster in
#' row order. With `resume = TRUE`, every finished tile is also saved under
#' `scratchDir/riparian_progress`; after a failure or interruption, running again
#' with the same inputs skips those tiles. The saved tiles are deleted when the
#' final files are copied to the output folder. Resuming is off when polygons are
#' saved, since the lake-and-buffer areas are not kept for reuse. A failing tile is
#' reported by number, position and bounding coordinates.
#' Changing setLakeInteriorTo1 prevents reuse of saved tiles; saved copies of
#' original source data do not depend on this output choice.
#' clipStudyAreaToJurisdiction records the preparation choice for resume checks;
#' direct callers must supply the already-clipped studyArea when TRUE. This
#' function does not clip the boundary again or change the target raster grid.
#'
#' @param studyArea Polygon SpatVector of the prepared study boundary, in the
#'   shared map coordinate system, measured in metres, used by all input shapes.
#' @param targetRasterGrid Single-layer SpatRaster defining output boundaries,
#'   cell sizes, row and column counts and map coordinate system; cell values are ignored.
#' @param jurisdiction Polygon SpatVector with `jurisdiction_code` values
#'   matched to the prepared policy's jurisdiction values.
#' @param policy Data frame with unique, non-missing `jurisdiction` values and
#'   numeric widths in metres that are neither missing, infinite nor negative in
#'   `small_stream`, `large_stream`,
#'   `small_lake` and `large_lake` columns.
#' @param streams Line SpatVector with `hydro_class` values `small_stream` or
#'   `large_stream`, or NULL for no streams.
#' @param lakes Polygon SpatVector with `hydro_class` values `small_lake` or
#'   `large_lake`, or NULL for no lakes.
#' @param outputDir Nonempty folder path for final output files; created if needed.
#'   Existing output files and their related support files are protected.
#' @param scratchDir Nonempty folder path for temporary outputs, worker files and
#'   optional saved tile records; created if needed.
#' @param tileCells One positive integer giving the maximum tile side length in raster
#'   cells; default 128L. Edge tiles may have fewer rows or columns.
#' @param exportVector One non-missing TRUE/FALSE value; default FALSE. TRUE also
#'   saves the combined polygons as a tiled GeoPackage and disables resuming.
#' @param workers One positive integer giving the number of R worker processes;
#'   default 1L runs one job at a time through `runJobs`.
#' @param resume One non-missing TRUE/FALSE value; default TRUE. Reuses matching
#'   saved tile fractions under `scratchDir/riparian_progress` unless exporting
#'   polygons; saved records are removed after final files are successfully copied.
#' @param setLakeInteriorTo1 One non-missing TRUE/FALSE value; default TRUE includes
#'   mapped lake interiors. FALSE removes them before calculating fractions and
#'   saving polygons, while still dividing by whole-cell area rather than land area.
#' @param clipStudyAreaToJurisdiction One non-missing TRUE/FALSE value; default FALSE.
#'   Records the preparation choice for resume checks only; TRUE requires an
#'   already-clipped `studyArea` and does not change the supplied raster grid.
# -----------------------------------------------------------------------------
fractionalCoverage <- function(
  studyArea,
  targetRasterGrid,
  jurisdiction,
  policy,
  streams,
  lakes,
  outputDir,
  scratchDir,
  tileCells = 128L,
  exportVector = FALSE,
  workers = 1L,
  resume = TRUE,
  setLakeInteriorTo1 = TRUE,
  clipStudyAreaToJurisdiction = FALSE
) {
  # Overall sequence: validate inputs and protect outputs, set up tiles and saved
  # progress, collect worker results into ordered strips, then finish and copy files.
  # The local strip-writing function below is defined during setup and called later;
  # its definition does not write anything or restart fractionalCoverage().
  # Preparation already clipped the shapes; record that choice to check saved tiles.
  if (
    !is.logical(clipStudyAreaToJurisdiction) ||
      length(clipStudyAreaToJurisdiction) != 1L ||
      is.na(clipStudyAreaToJurisdiction)
  ) {
    stop("clipStudyAreaToJurisdiction must be one non-missing logical value.")
  }
  # Check the tile size before using it to divide the grid into tiles.
  if (
    length(tileCells) != 1L ||
      !is.numeric(tileCells) ||
      is.na(tileCells) ||
      !is.finite(tileCells) ||
      tileCells < 1 ||
      tileCells != floor(tileCells) ||
      tileCells > .Machine$integer.max
  ) {
    stop("tileCells must be one positive integer.")
  }
  # Require an explicit TRUE/FALSE choice for saving polygons.
  if (!is.logical(exportVector) || length(exportVector) != 1L || is.na(exportVector)) {
    stop("exportVector must be one non-missing logical value.")
  }
  # Check worker count and saved-tile and lake-interior choices before starting work.
  if (
    !is.numeric(workers) ||
      length(workers) != 1L ||
      is.na(workers) ||
      workers < 1 ||
      workers != floor(workers)
  ) {
    stop("workers must be one positive integer.")
  }
  if (!is.logical(resume) || length(resume) != 1L || is.na(resume)) {
    stop("resume must be one non-missing logical value.")
  }
  if (
    !is.logical(setLakeInteriorTo1) ||
      length(setLakeInteriorTo1) != 1L ||
      is.na(setLakeInteriorTo1)
  ) {
    stop("setLakeInteriorTo1 must be one non-missing logical value.")
  }
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop("Exact planar coverage requires package 'sf'; install it explicitly.")
  }
  # Require one raster layer defining the position and size of every output cell.
  if (!inherits(targetRasterGrid, "SpatRaster") || terra::nlyr(targetRasterGrid) != 1L) {
    stop("target raster grid must be a single-layer SpatRaster.")
  }
  widths <- c("small_stream", "large_stream", "small_lake", "large_lake")
  # Require distinct jurisdiction values and all four numeric width columns.
  if (
    !is.data.frame(policy) ||
      !all(c("jurisdiction", widths) %in% names(policy)) ||
      !nrow(policy) ||
      anyNA(policy$jurisdiction) ||
      anyDuplicated(policy$jurisdiction) ||
      !all(vapply(policy[, widths, drop = FALSE], is.numeric, logical(1)))
  ) {
    stop("policy must have unique non-missing jurisdiction keys and four numeric width columns.")
  }
  w <- as.matrix(policy[, widths, drop = FALSE])
  # Reject negative, missing or infinite buffer widths.
  if (any(!is.finite(w)) || any(w < 0)) {
    stop("Policy widths must be finite and nonnegative.")
  }
  # Every tile uses the same largest width to select nearby streams and lakes.
  maxWidth <- max(w)
  for (path in c(outputDir, scratchDir)) {
    # Ensure the output and temporary folders are usable before any processing begins.
    if (length(path) != 1L || is.na(path) || !nzchar(path)) {
      stop("Output/scratch paths must be nonempty.")
    }
    if (!dir.exists(path) && !dir.create(path, recursive = TRUE)) {
      stop("Cannot create directory: ", path)
    }
  }
  rasterName <- "riparian_fraction.tif"
  vectorName <- "riparian_buffers.gpkg"
  vectorLayer <- "riparian_buffers"
  # Use the same final filenames for overwrite checks and copying completed files.
  targets <- c(file.path(outputDir, rasterName), if (exportVector) file.path(outputDir, vectorName))
  existing <- list.files(outputDir, full.names = TRUE)
  # Protect matching filenames, including related files with different extensions.
  protected <- tools::file_path_sans_ext(basename(existing)) %in%
    tools::file_path_sans_ext(basename(targets))
  # Also protect raster support files such as .tif.aux.xml.
  protected <- protected |
    startsWith(basename(existing), paste0(rasterName, "."))
  if (any(protected)) {
    stop("Refusing to overwrite existing output: ", paste(existing[protected], collapse = ", "))
  }
  # Finish files in the temporary folder before copying them to the output folder.
  tempFolder <- tempfile(pattern = "riparian_temp_", tmpdir = scratchDir)
  if (!dir.create(tempFolder)) {
    stop("Cannot create temporary directory: ", tempFolder)
  }
  tempRaster <- file.path(tempFolder, rasterName)
  tempVector <- file.path(tempFolder, vectorName)
  completed <- FALSE
  opened <- FALSE
  # Copy the target grid's cell layout and name its single output layer.
  writer <- terra::rast(targetRasterGrid)
  names(writer) <- "riparianFraction"
  on.exit(
    {
      # Close the raster file if an error or interruption leaves it open.
      if (opened) {
        try(terra::writeStop(writer), silent = TRUE)
      }
      if (completed) {
        # Remove the temporary folder only after every final file has been copied.
        unlink(tempFolder, recursive = TRUE)
      } else {
        # Keep the unfinished output for diagnosis instead of silently deleting it.
        warning("Incomplete riparian export retained at: ", tempFolder, call. = FALSE)
      }
    },
    add = TRUE
  )
  # Open a double-precision raster with compression and support for large files.
  terra::writeStart(
    writer,
    tempRaster,
    overwrite = FALSE,
    datatype = "FLT8S",
    gdal = c("COMPRESS=DEFLATE", "BIGTIFF=IF_SAFER")
  )
  # Remember that on.exit must close this writer until writeStop succeeds.
  opened <- TRUE
  nr <- terra::nrow(targetRasterGrid)
  nc <- terra::ncol(targetRasterGrid)
  tileCells <- as.integer(tileCells)
  # One row per tile, numbered stripe by stripe (left to right, top to bottom).
  tiles <- do.call(
    rbind,
    lapply(seq.int(1L, nr, by = tileCells), function(row) {
      cols <- seq.int(1L, nc, by = tileCells)
      data.frame(
        row = row,
        col = cols,
        nrows = min(tileCells, nr - row + 1L),
        ncols = pmin(tileCells, nc - cols + 1L)
      )
    })
  )
  # Tile IDs identify jobs and saved results; stripe numbers group the tiles
  # sharing a starting row so the writer can assemble complete raster rows.
  tiles$id <- seq_len(nrow(tiles))
  tiles$stripe <- match(tiles$row, unique(tiles$row))
  totalTiles <- nrow(tiles)
  # This shared context describes the same grid and choices for every tile.
  # Gather the shapes, policy and grid settings shared by all tile workers.
  ctx <- list(
    studyArea = studyArea,
    jurisdiction = jurisdiction,
    policy = policy,
    streams = streams,
    lakes = lakes,
    maxWidth = maxWidth,
    gridExtent = as.vector(terra::ext(targetRasterGrid)),
    resolution = terra::res(targetRasterGrid),
    dim = c(nr, nc),
    crs = terra::crs(targetRasterGrid),
    exportVector = exportVector,
    setLakeInteriorTo1 = setLakeInteriorTo1,
    clipStudyAreaToJurisdiction = clipStudyAreaToJurisdiction
  )
  # Include these functions when checking whether saved tiles can be reused.
  tileFunctions <- list(
    processTile,
    buildLakeBufferArea,
    subtractLakeInteriors,
    exactTileFractions,
    clipToJurisdiction,
    selectIntersecting,
    intersectPolygons,
    unionPolygons,
    polygonOnly
  )
  # The lake-and-buffer areas are not saved, so a run that exports the vector
  # cannot resume.
  progressDir <- if (resume && !exportVector) {
    file.path(scratchDir, "riparian_progress")
  }
  if (resume && exportVector) {
    message(
      "resume = TRUE is ignored because exportVector = TRUE: tile lake-and-buffer areas are ",
      "not saved, so a failed run restarts from the first tile."
    )
  }
  # Reuse only saved tiles whose input and function checks match this run.
  saved <- integer()
  if (!is.null(progressDir)) {
    saved <- openTileProgress(progressDir, tileFingerprint(ctx, tileCells, tileFunctions))
    saved <- saved[saved %in% tiles$id]
    if (length(saved)) {
      message(
        "Resuming: ",
        length(saved),
        " of ",
        totalTiles,
        " tiles were finished by an earlier run."
      )
    }
  }
  # Saved IDs and newly returned IDs use the same positions in have. Tile data
  # are keyed by ID so completion order need not match raster order.
  # Hold tile results until a complete horizontal strip can be written in row order.
  stripeIds <- unique(tiles$stripe)
  stripeValues <- list()
  stripeAreas <- list()
  have <- logical(totalTiles)
  have[saved] <- TRUE
  nextStripe <- 1L
  vectorStarted <- FALSE
  done <- length(saved)
  # -----------------------------------------------------------------------------
  #' Write completed horizontal strips in order to the raster and optional polygon file
  #'
  #' Takes no arguments: reads tile results from the surrounding function or
  #' saved files, adds any polygons to the output file, frees stored results and
  #' advances `nextStripe`. Returns without printing a value when the next strip
  #' is incomplete or all strips are done.
  # -----------------------------------------------------------------------------
  # Define a local helper; it runs only when called below or by onResult. It
  # shares the surrounding result lists and nextStripe with the main function.
  writeReadyStripes <- function() {
    # Wait until every tile in the next horizontal strip is ready.
    while (nextStripe <= length(stripeIds)) {
      inStripe <- tiles[tiles$stripe == nextStripe, ]
      if (!all(have[inStripe$id])) {
        return(invisible())
      }
      # Fill a full-width strip from newly calculated or saved tile fractions.
      stripe <- matrix(NA_real_, nrow = inStripe$nrows[1], ncol = nc)
      for (i in seq_len(nrow(inStripe))) {
        id <- inStripe$id[i]
        values <- stripeValues[[as.character(id)]]
        # A missing in-memory value belongs to a saved tile; read it on demand
        # rather than loading all saved matrices at once.
        if (is.null(values)) {
          values <- readRDS(tileProgressFile(progressDir, id))
        }
        stripe[, seq.int(inStripe$col[i], length.out = inStripe$ncols[i])] <-
          values
        lakeBufferArea <- stripeAreas[[as.character(id)]]
        if (!is.null(lakeBufferArea)) {
          lakeBufferArea <- terra::unwrap(lakeBufferArea)
          lakeBufferArea$tile_id <- as.integer(id)
          # Add separate tile polygons, recording their tile and using one shape
          # type for the whole layer, whatever each tile produces.
          sf::st_write(
            sf::st_cast(sf::st_as_sf(lakeBufferArea), "MULTIPOLYGON"),
            tempVector,
            layer = vectorLayer,
            quiet = TRUE,
            append = vectorStarted
          )
          vectorStarted <<- TRUE
        }
        # Release each tile's stored results after adding them to the strip and file.
        stripeValues[[as.character(id)]] <<- NULL
        stripeAreas[[as.character(id)]] <<- NULL
      }
      # Write cells row by row, then move to the next horizontal strip.
      # R matrices are stored column-first; transpose before flattening so the
      # raster writer receives each full row from left to right.
      terra::writeValues(
        writer,
        as.vector(t(stripe)),
        start = inStripe$row[1],
        nrows = inStripe$nrows[1]
      )
      nextStripe <<- nextStripe + 1L
    }
    invisible()
  }
  # End of the local helper definition. This first call drains any complete
  # saved strips before jobs are submitted; later calls follow each result.
  # Write any complete saved strips, then calculate only the remaining tiles.
  writeReadyStripes()
  todo <- tiles[!have, ]
  runJobs(
    jobs = lapply(seq_len(nrow(todo)), function(i) as.list(todo[i, ])),
    run = processTile,
    ctx = ctx,
    helpers = c(
      "buildLakeBufferArea",
      "subtractLakeInteriors",
      "exactTileFractions",
      "clipToJurisdiction",
      "selectIntersecting",
      "intersectPolygons",
      "unionPolygons",
      "polygonOnly"
    ),
    workers = workers,
    tmpDir = scratchDir,
    what = "tile",
    # This callback runs in the main process as results are collected, not in
    # the workers. With multiple workers, results can arrive out of tile order.
    onResult = function(i, res) {
      # Keep each worker result, optionally save it, and write newly complete strips.
      # i is the job position in todo, not necessarily its tile ID. Use the ID
      # to store the result in the correct stripe regardless of completion order.
      id <- todo$id[i]
      key <- as.character(id)
      stripeValues[[key]] <<- res$values
      if (!is.null(res$lakeBufferArea)) {
        stripeAreas[[key]] <<- res$lakeBufferArea
      }
      if (!is.null(progressDir)) {
        saveTileProgress(progressDir, id, res$values)
      }
      have[id] <<- TRUE
      done <<- done + 1L
      message("riparian tile ", done, "/", totalTiles, " (tile ", id, ")")
      # This call writes only consecutive complete strips; a later stripe waits
      # if an earlier stripe still has an unfinished tile.
      writeReadyStripes()
    }
  )
  # Finish the raster before checking and copying output files.
  terra::writeStop(writer)
  opened <- FALSE
  if (exportVector) {
    if (!vectorStarted) {
      # Write a valid empty layer when no tile produced a lake-and-buffer area.
      empty <- sf::st_sf(
        tile_id = integer(),
        geometry = sf::st_sfc(sf::st_multipolygon(), crs = terra::crs(targetRasterGrid))[FALSE]
      )
      sf::st_write(empty, tempVector, layer = vectorLayer, quiet = TRUE)
    }
    # Confirm that GDAL produced the polygon file before copying it.
    if (!file.exists(tempVector)) {
      stop("Temporary GeoPackage was not created.")
    }
    # Check the layer names without reading all the polygons back into memory.
    info <- sf::st_layers(tempVector)
    if (!(vectorLayer %in% info$name)) {
      stop("Temporary GeoPackage is not readable.")
    }
  }
  # Only after the writer is closed and the optional layer checked do temporary
  # files become candidates for copying to their final names.
  tempFiles <- list.files(tempFolder, full.names = TRUE)
  # Map every temporary raster/vector file into the requested output directory.
  outputFiles <- file.path(outputDir, basename(tempFiles))
  if (any(file.exists(outputFiles))) {
    stop("Outputs appeared during processing; refusing to overwrite them.")
  }
  copied <- character()
  for (i in seq_along(tempFiles)) {
    # Never overwrite; remove files copied in this run if a later copy fails.
    if (!file.copy(tempFiles[i], outputFiles[i], overwrite = FALSE)) {
      unlink(copied)
      stop("Copying to the output folder failed; the completed files are kept at: ", tempFolder)
    }
    copied <- c(copied, outputFiles[i])
  }
  result <- tryCatch(
    terra::rast(file.path(outputDir, rasterName)),
    error = function(e) {
      # Do not leave a copied but unreadable raster if validation fails.
      unlink(copied)
      stop(e)
    }
  )
  completed <- TRUE
  # Saved tiles are only useful until the final files exist.
  if (!is.null(progressDir)) {
    unlink(progressDir, recursive = TRUE)
  }
  # Return the opened raster and output paths for later use.
  list(
    riparianFraction = result,
    rasterFile = file.path(outputDir, rasterName),
    vectorBufferFile = if (exportVector) {
      file.path(outputDir, vectorName)
    } else {
      NULL
    }
  )
}
