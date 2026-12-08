# Tile processing and saved progress are grouped here: processTile handles one
# tile; signatures and fingerprints check whether saved work can be reused;
# progress helpers find, start and save finished tiles. Keeping these together
# shows how processing and reuse fit together, separate from writing the raster
# in tile order in fractionalCoverage.

# -----------------------------------------------------------------------------
#' Compute one tile: exact coverage values and, optionally, its lake-and-buffer area
#'
#' One unit of work for `fractionalCoverage`. `job` gives the tile (`id`, first
#' `row` and `col`, size `nrows` x `ncols`); `ctx` holds the prepared layers and
#' grid description. Returns list(values, lakeBufferArea): a `nrows` x `ncols`
#' matrix (NA outside the study area) and the tile's lake-and-buffer area as a
#' packed vector (NULL when there is none or when `ctx$exportVector` is FALSE).
#' Any error is reported again with the tile number, position and bounds so the
#' failing tile can be found and re-run alone.
#' ctx$setLakeInteriorTo1 is the validated lake-interior choice: TRUE includes
#' mapped lake interiors; FALSE removes them from all buffers before coverage
#' and packing the vector for transfer. Fractions still use the full cell area,
#' and cells outside the study area still receive NA.
#'
#' @param ctx A required list (no default) containing projected-metre SpatVector
#'   studyArea, jurisdiction, streams and lakes; the policy data frame; maxWidth
#'   in metres; gridExtent, resolution and crs; and logical exportVector and
#'   setLakeInteriorTo1 controls, as prepared by fractionalCoverage.
#' @param job A required list (no default) with numeric/integer tile id, one-based
#'   starting row and col, and positive nrows and ncols in raster cells.
# -----------------------------------------------------------------------------
processTile <- function(ctx, job) {
  # Overall sequence: locate the grid tile, intersect it with the study area,
  # build its lake-and-buffer shapes, calculate fractions and optionally pack shapes.
  # Locate this tile's bounds from its row, column and the shared grid spacing.
  ex <- terra::ext(
    ctx$gridExtent[1] + (job$col - 1) * ctx$resolution[1],
    ctx$gridExtent[1] + (job$col - 1 + job$ncols) * ctx$resolution[1],
    ctx$gridExtent[4] - (job$row - 1 + job$nrows) * ctx$resolution[2],
    ctx$gridExtent[4] - (job$row - 1) * ctx$resolution[2]
  )
  tryCatch(
    {
      # Recreate this tile's grid with the same CRS and cell size as the full grid.
      template <- terra::rast(nrows = job$nrows, ncols = job$ncols, extent = ex, crs = ctx$crs)
      # Convert the tile rectangle to a polygon, to clip it to the study area.
      tileBox <- terra::as.polygons(ex, crs = ctx$crs)
      tileInStudy <- intersectPolygons(tileBox, ctx$studyArea)
      # Start outside the study area as NA; a tile with no intersection stays NA.
      values <- matrix(NA_real_, nrow = job$nrows, ncol = job$ncols)
      lakeBufferArea <- NULL
      if (!is.null(tileInStudy)) {
        # Build the buffers only where this tile intersects the study area.
        lakeBufferArea <- buildLakeBufferArea(
          tileBox,
          ctx$studyArea,
          ctx$jurisdiction,
          ctx$policy,
          ctx$streams,
          ctx$lakes,
          tileInStudy = tileInStudy,
          maxWidth = ctx$maxWidth,
          setLakeInteriorTo1 = ctx$setLakeInteriorTo1
        )
        # Buffer shapes are clipped to the study area, but their area is divided
        # by the full cell area, not just the portion of a cell inside the study.
        # An empty lake-and-buffer shape gives zero for every cell before masking.
        fractions <- exactTileFractions(template, lakeBufferArea)
        # Mark cells outside the study area as NoData, even if a buffer reaches them.
        inStudy <- exactTileFractions(template, unionPolygons(list(tileInStudy))) > 0
        # Any positive study-area intersection keeps the fraction, including zero;
        # cells with no positive intersection become NA rather than uncovered zero.
        fractions[!inStudy] <- NA_real_
        # Raster cell order runs across rows; restore that order in the tile matrix.
        values <- matrix(fractions, nrow = job$nrows, ncol = job$ncols, byrow = TRUE)
      }
      # Pack the vector for transfer only when a vector export was requested.
      list(
        values = values,
        lakeBufferArea = if (isTRUE(ctx$exportVector) && !is.null(lakeBufferArea)) {
          terra::wrap(lakeBufferArea)
        }
      )
    },
    error = function(e) {
      # Include the tile location so a failed tile can be found and run again.
      stop(
        "tile ",
        job$id,
        " (row ",
        job$row,
        ", column ",
        job$col,
        ", extent ",
        paste(signif(as.vector(ex), 10), collapse = " "),
        "): ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
}

# -----------------------------------------------------------------------------
#' Summarise a vector layer so a changed input can be detected
#'
#' Feature count, bounds and total area (polygons) or length (lines).
#'
#' @param x A required SpatVector or NULL (no default). NULL and zero-feature
#'   vectors return only a zero feature count; otherwise bounds and summed flat-map
#'   polygon area (square metres in the working CRS) or line length (metres) are
#'   recorded. This summary does not check every coordinate or attribute.
# -----------------------------------------------------------------------------
layerSignature <- function(x) {
  # Treat absent or empty layers alike; otherwise measure their area or length.
  # This is a compact change check, not a hash of coordinates or attributes:
  # different layers can share the same count, bounds and total size.
  if (is.null(x) || !nrow(x)) {
    return(list(n = 0L))
  }
  size <- if (identical(terra::geomtype(x), "polygons")) {
    sum(terra::expanse(x, transform = FALSE))
  } else {
    sum(terra::perim(x))
  }
  list(n = nrow(x), extent = as.vector(terra::ext(x)), size = size)
}

# -----------------------------------------------------------------------------
#' Hash of the code that computes a tile
#'
#' Part of the saved-work check: progress saved by different code is not reused.
#'
#' @param functions A required list of R function objects (no default), in stable
#'   order. Their definitions are converted to text, written and checked with MD5.
# -----------------------------------------------------------------------------
codeSignature <- function(functions) {
  # Write function definitions in a fixed order so MD5 can detect code changes.
  # The temporary file exists only to calculate the hash and is removed on exit.
  text <- vapply(functions, function(f) paste(deparse(f), collapse = "\n"), character(1))
  file <- tempfile("codesig_")
  on.exit(unlink(file))
  writeLines(text, file)
  unname(tools::md5sum(file))
}

# -----------------------------------------------------------------------------
#' Describe everything that determines the tile values
#'
#' Saved progress is reused only when this description is identical.
#' Include setLakeInteriorTo1 so tiles from the other lake-interior mode cannot
#' be reused, even when the source layers, widths and code are unchanged.
#' Also record clipStudyAreaToJurisdiction separately from layer summaries.
#'
#' @param ctx A required list (no default) with gridExtent, resolution, dim and
#'   crs; policy widths and maxWidth in metres; logical setLakeInteriorTo1 and
#'   clipStudyAreaToJurisdiction; and studyArea, jurisdiction, streams and lakes
#'   SpatVectors. Layers are compared by summaries, not every coordinate and attribute.
#' @param tileCells A required positive whole number (no default), giving the
#'   maximum tile side length in raster cells; stored as an integer.
#' @param functions A required ordered list of R function objects (no default)
#'   passed to codeSignature to detect changes in tile-processing code.
# -----------------------------------------------------------------------------
tileFingerprint <- function(ctx, tileCells, functions) {
  # Record the grid, settings, input summaries and code used to calculate tiles.
  # The policy and both mode switches distinguish calculations even when the
  # summarized shapes match. Layer summaries are not complete content hashes,
  # so changes preserving their count, extent and size may not be detected.
  list(
    grid = list(extent = ctx$gridExtent, resolution = ctx$resolution, dim = ctx$dim, crs = ctx$crs),
    tileCells = as.integer(tileCells),
    policy = ctx$policy,
    maxWidth = ctx$maxWidth,
    setLakeInteriorTo1 = ctx$setLakeInteriorTo1,
    clipStudyAreaToJurisdiction = ctx$clipStudyAreaToJurisdiction,
    layers = lapply(ctx[c("studyArea", "jurisdiction", "streams", "lakes")], layerSignature),
    code = codeSignature(functions)
  )
}

# -----------------------------------------------------------------------------
#' Open (or start) the folder where finished tiles are saved
#'
#' Returns the set of tile numbers already saved. A folder made with a different
#' fingerprint is emptied first, so tiles from an earlier setup are never mixed in.
#'
#' @param dir A required character directory path (no default) for tile RDS files
#'   and fingerprint.rds. The entire directory is recursively removed if its
#'   saved fingerprint is missing or differs, then recreated as needed.
#' @param fingerprint A required object that R can save (normally the list returned
#'   by tileFingerprint; no default), compared with the saved object by identical.
# -----------------------------------------------------------------------------
openTileProgress <- function(dir, fingerprint) {
  # Compare the complete saved fingerprint before looking for reusable tiles.
  # A missing or different fingerprint means the directory cannot be mixed with
  # this run; layer-summary limitations still apply to an identical fingerprint.
  # Remove saved tiles if their inputs or processing code no longer match.
  file <- file.path(dir, "fingerprint.rds")
  if (dir.exists(dir)) {
    same <- file.exists(file) && identical(readRDS(file), fingerprint)
    if (!same) {
      message("Saved riparian progress does not match these inputs; starting over.")
      unlink(dir, recursive = TRUE)
    }
  }
  # Create the progress folder and record its setup before finding finished tiles.
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(file)) {
    saveRDS(fingerprint, file)
  }
  # Only completed tile filenames count; partial writes do not match this pattern.
  saved <- list.files(dir, pattern = "^tile_[0-9]+[.]rds$")
  as.integer(sub("^tile_([0-9]+)[.]rds$", "\\1", saved))
}

# -----------------------------------------------------------------------------
#' Build the RDS path for a finished tile
#'
#' @param dir A required character directory path (no default); this helper does
#'   not create it or check whether it exists.
#' @param id A required numeric/integer tile number (no default), converted to
#'   integer and formatted with at least six zero-padded digits.
# -----------------------------------------------------------------------------
tileProgressFile <- function(dir, id) {
  file.path(dir, sprintf("tile_%06d.rds", as.integer(id)))
}

# -----------------------------------------------------------------------------
#' Save one finished tile; rename it only after writing is complete
#'
#' @param dir A required character path to an existing progress directory (no
#'   default), normally created by openTileProgress.
#' @param id A required numeric/integer tile number (no default), passed to
#'   tileProgressFile for integer conversion and filename formatting.
#' @param values A required numeric matrix (no default) of nrows by ncols tile
#'   coverage fractions in [0, 1], with NA outside the study area, saved as RDS.
# -----------------------------------------------------------------------------
saveTileProgress <- function(dir, id, values) {
  # Write under a temporary name so unfinished files are not treated as saved tiles.
  # Renaming after the RDS write makes the final filename the completion marker.
  target <- tileProgressFile(dir, id)
  partial <- paste0(target, ".partial")
  saveRDS(values, partial)
  file.rename(partial, target)
  invisible(target)
}
