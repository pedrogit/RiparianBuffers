# Spatial input checks are grouped here: CRS, vector and grid checks and stream
# and lake classification prepare the shapes used in calculations. Land-area,
# uncovered-land and small-piece assignment helpers check jurisdiction overlap
# and coverage; cropToRegion limits preparation to nearby data. Keeping these
# checks and their local area helpers together ensures that coverage calculations
# consistently use flat-map metres and land outside lakes.

# -----------------------------------------------------------------------------
#' Require a projected CRS measured in metres
#'
#' Buffer widths and areas are measured on a flat map, so geographic
#' (degree) and foot-based CRSs are rejected rather than silently reprojected.
#' `label` names the input in the error message. Returns TRUE invisibly.
#'
#' @param x A required terra SpatVector or SpatRaster (no default) whose CRS must
#'   be projected with Cartesian metre/meter units of scale one.
#' @param label A required character input label (no default) for error messages.
# -----------------------------------------------------------------------------
validateMetreCRS <- function(x, label) {
  # First require a projected CRS, then check its Cartesian units. This validates
  # the input rather than silently changing the projection used for distances.
  # Inspect the CRS WKT because buffer widths and areas in this module are
  # interpreted in projected Cartesian metres.
  wkt <- terra::crs(x)
  # Reject missing, geographic and non-projected CRSs rather than changing them;
  # the target raster grid sets the projection used for calculations.
  if (!nzchar(wkt) || terra::is.lonlat(x) || !grepl("PROJCRS\\[|PROJCS\\[", wkt)) {
    stop(label, " must have a projected metre-based CRS; no implicit output-grid reprojection.")
  }
  # WKT2 also contains angular units; test the Cartesian coordinate-system units.
  cartesian <- sub(".*CS\\[Cartesian,[0-9]+\\]", "", wkt)
  # Accept metre/meter units with scale one, while explicitly rejecting feet.
  if (
    !grepl(
      '(LENGTHUNIT|UNIT)\\["(metre|meter)",[[:space:]]*1([,.]|\\])',
      cartesian,
      ignore.case = TRUE
    ) ||
      grepl('(LENGTHUNIT|UNIT)\\["[^\"]*(foot|feet)', cartesian, ignore.case = TRUE)
  ) {
    stop(label, " CRS must use metres, not feet or degrees.")
  }
  invisible(TRUE)
}

# -----------------------------------------------------------------------------
#' Validate, repair and optionally project a vector input
#'
#' Works on a private copy so the caller's object is never changed. Checks the
#' class, CRS and shape type (`type` is "polygons" or "lines"), repairs
#' invalid shapes (reporting how many), rejects empty shapes, and
#' projects to `targetCRS` when given. With `cropTo` (a polygon in the working
#' CRS) the features are first cropped to its surrounding box, before repair.
#' Returns list(vector, repaired), where `repaired` counts shapes needing repair.
#'
#' @param x A required SpatVector, sf or sfc object (no default) with an explicit
#'   CRS. Inputs with no features are allowed; nonempty invalid shapes are repaired
#'   on a private copy and empty shapes are rejected.
#' @param label A required character input label (no default) for error messages.
#' @param type A required character shape type (no default), "polygons" or
#'   "lines", checked against nonempty input before cropping.
#' @param targetCRS A CRS description accepted by terra (normally character WKT),
#'   default NULL for no projection. Nonempty data are projected when needed;
#'   zero-feature vectors receive the CRS declaration directly.
#' @param cropTo A polygon SpatVector defining the nearby area to keep, default
#'   NULL for no crop. Its CRS is used to make a box in x's CRS large enough to
#'   include that area before shape repair and optional projection.
# -----------------------------------------------------------------------------
validateVector <- function(x, label, type, targetCRS = NULL, cropTo = NULL) {
  # Overall sequence: copy and check the input, crop nearby data, repair shapes,
  # then project if needed and check again. Return both the copy and repair count.
  # Accept only in-memory vector formats that terra can safely copy and inspect.
  if (!inherits(x, c("SpatVector", "sf", "sfc"))) {
    stop(label, " must be a SpatVector or sf object.")
  }
  # terra::deepcopy is essential: SpatVectors hold external pointers.
  x <- if (inherits(x, "SpatVector")) terra::deepcopy(x) else terra::vect(x)
  # Spatial operations require an explicit coordinate reference system.
  if (!nzchar(terra::crs(x))) {
    stop(label, " has no CRS.")
  }
  # Check that features are the expected shapes; an empty input can deliberately
  # represent no streams or lakes, for example.
  if (nrow(x) && !identical(terra::geomtype(x), type)) {
    stop(label, " must contain ", type, ".")
  }
  # Crop before repair: repairing a continental layer costs minutes, and only
  # the part near the study area is ever used.
  x <- cropToRegion(x, cropTo)
  repaired <- 0L
  if (nrow(x)) {
    # Repair invalid shapes on the private copy and report how many needed repair,
    # leaving the caller's original object unchanged.
    valid <- terra::is.valid(x)
    if (anyNA(valid) || any(!valid)) {
      repaired <- sum(is.na(valid) | !valid)
      message(label, ": explicitly repairing ", repaired, " invalid geometries on a local copy.")
      x <- terra::makeValid(x)
      if (anyNA(terra::is.valid(x)) || any(!terra::is.valid(x))) {
        stop(label, " remains invalid after geometry repair.")
      }
    }
    # Features with empty shapes cannot be used; they differ from a valid layer
    # containing no features.
    if (any(terra::is.empty(x))) {
      stop(label, " contains empty geometries; supply a valid zero-feature vector instead.")
    }
  }
  if (!is.null(targetCRS) && !terra::same.crs(x, targetCRS)) {
    # Transform nonempty features into the specified working CRS only after
    # validity checks; empty vectors receive the CRS declaration directly.
    if (nrow(x)) {
      x <- terra::project(x, targetCRS)
    } else {
      # There are no coordinates to transform; project() can reject empty vectors.
      terra::crs(x) <- targetCRS
    }
    # Changing projection can damage shapes, so check that they remain valid.
    if (nrow(x) && (anyNA(terra::is.valid(x)) || any(!terra::is.valid(x)))) {
      stop(label, " became invalid during projection.")
    }
  }
  # Return the checked vector and the number of shapes that needed repair.
  list(vector = x, repaired = repaired)
}

# -----------------------------------------------------------------------------
#' Add the `hydro_class` column that selects the buffer width
#'
#' `kind` is "streams" or "lakes". Streams are classed by Strahler order
#' (`ORD_STRA`): below 4 is "small_stream", 4 or more "large_stream". Lakes are
#' classed by whole-lake area (`Lake_area`, km2): below 1 is "small_lake", 1 or
#' more "large_lake". If the source attribute is absent, a complete
#' `hydro_class` supplied by the caller is accepted instead. Stops on missing,
#' negative or conflicting values.
#'
#' @param x A required SpatVector (no default) of stream lines or lake polygons,
#'   with finite nonnegative numeric ORD_STRA (dimensionless stream order) or
#'   Lake_area (whole-lake square kilometres), or a complete hydro_class column.
#'   Zero-feature vectors receive an empty character hydro_class column.
#' @param kind A required character scalar (no default), "streams" or "lakes",
#'   selecting the source measurement, threshold and permitted class labels.
# -----------------------------------------------------------------------------
classifyHydrology <- function(x, kind) {
  # Turn each feature's source measurement into a policy class, or check a
  # supplied class when the measurement is absent. Width lookup happens later.
  # Select the source measurement to use and the two policy classes for
  # streams (order) or lakes (area).
  stream <- identical(kind, "streams")
  inputName <- if (stream) "hydrologyStreams" else "hydrologyLakes"
  field <- if (stream) "ORD_STRA" else "Lake_area"
  classes <- if (stream) {
    c("small_stream", "large_stream")
  } else {
    c("small_lake", "large_lake")
  }
  # Empty supplied data are valid and never trigger a download.
  if (!nrow(x)) {
    x$hydro_class <- character(0)
    return(x)
  }
  if (field %in% names(x)) {
    # Use the source measurement when present; finite, nonnegative values let
    # every feature be placed on one side of the class threshold.
    value <- x[[field]][, 1]
    if (!is.numeric(value) || any(!is.finite(value)) || any(value < 0)) {
      stop(inputName, "$", field, " must be finite, nonnegative numeric values (no NA).")
    }
    # Stream order >= 4 and lake area >= 1 receive the corresponding large
    # class; values below those thresholds are small.
    cls <- ifelse(value >= if (stream) 4 else 1, classes[2], classes[1])
    # If both forms are supplied, they must describe the same class; silently
    # choosing one could apply a different policy width to the feature.
    if (
      "hydro_class" %in%
        names(x) &&
        (anyNA(x$hydro_class) || any(as.character(x$hydro_class) != cls))
    ) {
      stop(inputName, "$hydro_class conflicts with ", field, " classification.")
    }
    # Store the class so later steps can look up its buffer width.
    x$hydro_class <- cls
  } else {
    # Without the source measurement, require a complete caller-provided class
    # using one of the same allowed class names.
    if (
      !"hydro_class" %in% names(x) ||
        anyNA(x$hydro_class) ||
        any(!as.character(x$hydro_class) %in% classes)
    ) {
      stop(
        inputName,
        " requires valid ",
        field,
        " or hydro_class (",
        paste(classes, collapse = ", "),
        ")."
      )
    }
  }
  x
}

# -----------------------------------------------------------------------------
#' Check that the output grid is usable for this study area
#'
#' `grid` must be a non-empty single-layer raster with positive resolution, a
#' metre CRS identical to `area`'s, and an extent covering the whole study area
#' (within a tiny rounding tolerance). Stops otherwise; returns TRUE invisibly.
#'
#' @param grid A required nonempty, single-layer SpatRaster (no default) with
#'   finite positive cell resolution in metres; its values are not inspected.
#' @param area A required study-area polygon SpatVector (no default) in the same
#'   projected metre CRS as grid. Its extent must fit within grid's extent with
#'   tolerance max(grid resolution) * 1e-8 metres.
# -----------------------------------------------------------------------------
validateTargetRasterGrid <- function(grid, area) {
  # Check grid structure and units first, then its relationship to the study area.
  # The raster values are not inputs to the coverage calculation.
  # The output grid must be a usable single layer with finite, positive cell
  # dimensions before it can set the projection and bounds for calculations.
  if (
    !inherits(grid, "SpatRaster") ||
      terra::nlyr(grid) != 1L ||
      terra::ncell(grid) < 1 ||
      any(!is.finite(terra::res(grid))) ||
      any(terra::res(grid) <= 0)
  ) {
    stop(
      "target raster grid must be a nonempty single-layer SpatRaster with positive finite resolution."
    )
  }
  # Require metre units because all buffer widths are expressed in metres.
  validateMetreCRS(grid, "targetRasterGrid")
  # The study CRS is the specified working projection; do not silently select another.
  if (!terra::same.crs(grid, area)) {
    stop("target raster grid and studyArea must share their projected metre CRS.")
  }
  # Require every study-area edge to lie within the grid, allowing a small
  # rounding difference based on the cell size.
  e <- as.vector(terra::ext(grid))
  a <- as.vector(terra::ext(area))
  tol <- max(terra::res(grid)) * 1e-8
  if (e[1] > a[1] + tol || e[2] < a[2] - tol || e[3] > a[3] + tol || e[4] < a[4] - tol) {
    stop("target raster grid extent must cover the entire studyArea.")
  }
  invisible(TRUE)
}

# -----------------------------------------------------------------------------
#' Area of study-area land that is not lake, in square metres
#'
#' Used to scale the coverage tolerance. Done tile by tile (`tileSize` metres)
#' because dissolving all lakes at once is very slow; the tiles divide up the
#' study area, so the total is the same for any tile size.
#'
#' @param studyArea A required polygon SpatVector (no default) in a projected
#'   metre CRS; overlapping study features are dissolved before measuring area.
#' @param lakes A required polygon SpatVector (no default) in the study-area CRS;
#'   zero features mean no lake exclusion. Nearby overlapping lakes are dissolved.
#' @param tileSize A positive numeric tile side length in metres, default 128000;
#'   controls how much is dissolved at once, not which land is measured.
# -----------------------------------------------------------------------------
nonLakeLandArea <- function(studyArea, lakes, tileSize = 128000) {
  # Define a small local area helper first; defining it does not measure anything.
  # Then dissolve the study, subtract nearby lakes in tiles and add the land areas.
  # Measure studyArea minus lakes in square metres. Dissolving all lakes at once
  # is slow (about 46 min for ~440k lakes); dissolve small groups instead.
  # Tiles divide up the study area without overlap, so their areas add to the
  # same total for any tileSize. Use flat-map area, as in the checks below.
  # -----------------------------------------------------------------------------
  #' Sum flat-map polygon area for the local land-outside-lakes calculation
  #'
  #' @param x A required polygon SpatVector or NULL (no default) in the working
  #'   projected metre CRS. NULL and zero-feature vectors return zero; otherwise
  #'   summed feature area is returned in square metres without dissolving.
  # -----------------------------------------------------------------------------
  area <- function(x) {
    if (is.null(x) || !nrow(x)) 0 else sum(terra::expanse(x, transform = FALSE))
  }
  # End of the helper definition; begin the land-area calculation.
  # Dissolve study features so a point shared by two features is counted once.
  study <- terra::aggregate(studyArea)
  # With no lakes, all study-area land is non-lake land; no tiling is needed.
  if (!nrow(lakes)) {
    return(area(study))
  }
  # Build tile edge coordinates from the study extent, stepping by tileSize.
  e <- as.vector(terra::ext(study))
  xs <- seq(e[1], e[2], by = tileSize)
  ys <- seq(e[3], e[4], by = tileSize)
  # seq() stops at the last full step; append the extent edge so the final
  # partial column/row of tiles still covers the whole study area.
  if (tail(xs, 1) < e[2]) {
    xs <- c(xs, e[2])
  }
  if (tail(ys, 1) < e[4]) {
    ys <- c(ys, e[4])
  }
  total <- 0
  for (i in seq_len(length(xs) - 1L)) {
    for (j in seq_len(length(ys) - 1L)) {
      # One rectangular tile in the study-area CRS.
      tile <- terra::as.polygons(
        terra::ext(xs[i], xs[i + 1L], ys[j], ys[j + 1L]),
        crs = terra::crs(study)
      )
      # Skip tiles outside the study area; intersect() warns on empty results,
      # and irregular study areas leave many bounding-box tiles empty.
      if (!any(as.vector(terra::relate(study, tile, "intersects")))) {
        next
      }
      # Keep the study-area piece inside this tile; tiles do not overlap.
      piece <- terra::intersect(study, tile)
      if (!nrow(piece)) {
        next
      }
      # Only lakes touching the piece can change its non-lake area, so the
      # dissolve below sees a small subset instead of every lake in the region.
      near <- lakes[which(as.vector(terra::relate(lakes, piece, "intersects"))), ]
      # Dissolving the nearby lakes before erasing removes double counting where
      # lakes overlap; the erase also clips lakes that extend past the tile.
      total <- total +
        if (nrow(near)) {
          area(terra::erase(piece, terra::aggregate(near)))
        } else {
          area(piece)
        }
    }
  }
  total
}

# -----------------------------------------------------------------------------
#' Non-lake land that no jurisdiction polygon covers
#'
#' Returns the part of `study` (already dissolved) left after removing all
#' jurisdictions and then all lakes that touch what remains. This is the "gap"
#' used by the jurisdiction check and the fringe assignment. The remainder is split
#' into connected pieces so that lake matching can look up nearby shapes instead
#' of testing every lake against one polygon with millions of vertices.
#'
#' @param jurisdiction A required polygon SpatVector (no default) in the working
#'   projected metre CRS; zero features leave all study land initially uncovered.
#' @param study A required already-dissolved study polygon SpatVector (no default)
#'   in the same CRS, from which jurisdictions and touching lakes are erased.
#' @param lakes A required lake polygon SpatVector (no default) in the same CRS;
#'   zero features leave the jurisdiction remainder unchanged.
# -----------------------------------------------------------------------------
uncoveredNonLakeLand <- function(jurisdiction, study, lakes) {
  # Find where jurisdiction coverage is absent, then exclude lake water. The
  # remaining land is used both for fringe assignment and for strict gap checks.
  # Remove jurisdictions first, then lakes. Removing them in either order gives
  # the same land, but this order compares lakes with only the smaller remainder.
  # `study` must already be dissolved. With no jurisdictions, start with all of it.
  uncovered <- if (nrow(jurisdiction)) {
    terra::erase(study, terra::aggregate(jurisdiction))
  } else {
    study
  }
  if (!nrow(uncovered) || !nrow(lakes)) {
    return(uncovered)
  }
  # The remainder is usually one multipart polygon with millions of vertices
  # (every coastline and boundary). Testing each lake against that single shape
  # costs seconds per lake, hours for a continental layer. Split it into connected
  # pieces; sf uses a spatial index to look up nearby lakes for each small piece.
  pieces <- terra::disagg(uncovered)
  hits <- sf::st_intersects(
    sf::st_geometry(sf::st_as_sf(pieces)),
    sf::st_geometry(sf::st_as_sf(lakes))
  )
  # Lakes not touching any piece cannot reduce the remainder, so only touching
  # lakes are dissolved and erased. Lakes lying wholly inside jurisdictions are
  # cannot change the uncovered land.
  touching <- sort(unique(unlist(hits)))
  if (!length(touching)) {
    return(pieces)
  }
  terra::erase(pieces, terra::aggregate(lakes[touching, ]))
}


# -----------------------------------------------------------------------------
#' Give small uncovered land pieces their neighbour's policy
#'
#' Coastlines and boundary mismatches leave many tiny pieces of land that no
#' jurisdiction polygon covers. Pieces smaller than `maxArea_km2` are assigned to
#' a neighbouring jurisdiction (see `assignPiecesToJurisdiction`) and added to
#' the jurisdiction layer as extra multipart features, one per receiving code,
#' flagged `fringe_assigned`. Any piece at or above the limit stops the run, as
#' a gap that needs fixing. `maxArea_km2 = 0` disables the step. Returns
#' list(jurisdiction, timing, fringe), where `fringe` summarises pieces and area
#' per jurisdiction (NULL when nothing was assigned).
#'
#' @param jurisdiction A required polygon SpatVector (no default) with
#'   jurisdiction_code and policy attributes in the working projected metre CRS.
#'   An empty layer is returned unchanged; assigned pieces copy receiving rows.
#' @param studyArea A required study polygon SpatVector (no default) in the same
#'   CRS, dissolved here only if study is NULL.
#' @param lakes A required lake polygon SpatVector (no default) in the same CRS;
#'   zero features are allowed. Lakes are excluded from uncovered land.
#' @param maxArea_km2 A required nonnegative numeric scalar (no default) in square
#'   kilometres. Zero disables assignment; pieces at or above a positive limit
#'   cause an error rather than being assigned.
#' @param vertexSpacing_m A positive numeric spacing in metres for adding vertices
#'   along edges, default 1000, passed to the neighbouring-jurisdiction search.
#' @param areaTolerance A nonnegative numeric absolute area tolerance in square
#'   metres, default 1e-6. Gaps no larger than this are ignored; also used as the
#'   minimum allowed rounding difference when checking area after combining pieces.
#' @param workers A positive whole-number worker count, default 1L, passed to
#'   assignPiecesToJurisdiction for parallel neighbour searches.
#' @param workDir A character path for neighbour-search working files, default
#'   tempdir(), passed to assignPiecesToJurisdiction.
#' @param study An already-dissolved study polygon SpatVector in the working CRS,
#'   default NULL to aggregate studyArea locally and avoid repeated dissolving.
# -----------------------------------------------------------------------------
assignFringeToNeighbour <- function(
  jurisdiction,
  studyArea,
  lakes,
  maxArea_km2,
  vertexSpacing_m = 1000,
  areaTolerance = 1e-6,
  workers = 1L,
  workDir = tempdir(),
  study = NULL
) {
  # Overall sequence: find non-lake gaps, reject large pieces, choose a neighbour
  # for each small piece, then append grouped shapes and report their areas.
  # This assigns policy to uncovered land; it does not clip the study area.
  # Shoreline and boundary-mismatch fringes are many tiny pieces of non-lake
  # land that no jurisdiction polygon covers. Each piece smaller than
  # maxArea_km2 receives the policy of its neighbouring jurisdiction (the one
  # sharing the longest border when several touch it, otherwise the nearest).
  # Any piece at or above the limit is treated as a gap to fix and stops the
  # run. maxArea_km2 = 0 disables this step and keeps the strict check.
  unchanged <- list(jurisdiction = jurisdiction, fringe = NULL)
  if (maxArea_km2 <= 0 || !nrow(jurisdiction)) {
    return(unchanged)
  }
  # Find uncovered land, split it into pieces and ignore a negligible total area.
  if (is.null(study)) {
    study <- terra::aggregate(studyArea)
  }
  gap <- uncoveredNonLakeLand(jurisdiction, study, lakes)
  if (!nrow(gap)) {
    return(unchanged)
  }
  pieces <- terra::disagg(gap)
  areas <- terra::expanse(pieces, transform = FALSE)
  if (sum(areas) <= areaTolerance) {
    return(unchanged)
  }
  # Reject pieces too large to assign automatically to a neighbour.
  large <- areas / 1e6 >= maxArea_km2
  if (any(large)) {
    stop(
      "jurisdiction polygons leave ",
      sum(large),
      " uncovered non-lake land piece(s) of at least ",
      maxArea_km2,
      " km2 (largest ",
      signif(max(areas) / 1e6, 5),
      " km2); supply complete polygon boundaries."
    )
  }
  # Search for neighbours tile by tile to avoid loading all jurisdiction vertices
  # into one search (doing that exhausted memory).
  timing <- NULL
  assignment <- assignPiecesToJurisdiction(
    pieces,
    jurisdiction,
    vertexSpacing_m = vertexSpacing_m,
    workers = workers,
    workDir = workDir
  )
  # Row numbers refer to the original jurisdiction layer, so each piece inherits
  # its receiving jurisdiction's code and attributes.
  chosen <- assignment$row
  timing <- assignment$timing
  ps <- sf::st_geometry(sf::st_as_sf(pieces))
  code <- as.character(jurisdiction$jurisdiction_code)[chosen]
  # One multipart feature per receiving code keeps the lake-and-buffer builder's
  # per-feature loop short even with very many fringe pieces. The pieces come
  # from splitting one layer, so they do not overlap. Combining them without a
  # dissolve keeps the same shapes and is much faster. Each new feature copies
  # the receiving jurisdiction's attributes so the layer has consistent columns.
  codes <- sort(unique(code))
  extra <- jurisdiction[match(codes, jurisdiction$jurisdiction_code), ]
  geometry <- do.call(c, lapply(codes, function(k) sf::st_combine(ps[code == k])))
  extra <- terra::vect(sf::st_sf(
    as.data.frame(extra),
    geometry = geometry,
    crs = sf::st_crs(terra::crs(jurisdiction))
  ))
  # Check that combining pieces through sf did not lose or change their total area.
  extraArea <- sum(terra::expanse(extra, transform = FALSE))
  totalArea <- sum(areas)
  if (abs(extraArea - totalArea) > max(areaTolerance, totalArea * 1e-9)) {
    stop(
      "Fringe polygon combination changed total area (",
      signif(extraArea, 8),
      " vs ",
      signif(totalArea, 8),
      " m2)."
    )
  }
  # Mark the assigned pieces and return their counts and areas by jurisdiction.
  jurisdiction$fringe_assigned <- FALSE
  extra$fringe_assigned <- TRUE
  list(
    jurisdiction = rbind(jurisdiction, extra),
    timing = timing,
    fringe = data.frame(
      jurisdiction_code = codes,
      pieces = as.integer(table(code)[codes]),
      area_km2 = as.numeric(tapply(areas / 1e6, code, sum)[codes]),
      largest_km2 = as.numeric(tapply(areas / 1e6, code, max)[codes]),
      stringsAsFactors = FALSE
    )
  )
}

# -----------------------------------------------------------------------------
#' Require that jurisdiction polygons do not overlap inside the study area
#'
#' Stops when jurisdictions overlap inside `study` (already dissolved), or when
#' `jurisdiction` is empty while non-lake land exists. Running this before
#' assigning small uncovered pieces avoids dissolving hundreds of thousands of
#' separate fringe polygons afterwards. Returns TRUE invisibly.
#'
#' @param jurisdiction A required polygon SpatVector (no default) in the working
#'   projected metre CRS; an empty layer is allowed only if non-lake land area
#'   does not exceed areaTolerance.
#' @param study A required already-dissolved study polygon SpatVector (no default)
#'   in the same CRS, used to clip jurisdictions before overlap measurement.
#' @param studyArea A required original study polygon SpatVector (no default) in
#'   the same CRS, used to calculate non-lake land when jurisdiction is empty.
#' @param lakes A required lake polygon SpatVector (no default) in the same CRS;
#'   zero features are allowed, and lake area is excluded from that land check.
#' @param areaTolerance A nonnegative numeric absolute area tolerance in square
#'   metres, default 1e-6. Overlap fails above the larger of this value and
#'   1e-10 times the summed clipped jurisdiction area.
# -----------------------------------------------------------------------------
validateJurisdictionOverlap <- function(
  jurisdiction,
  study,
  studyArea,
  lakes,
  areaTolerance = 1e-6
) {
  # Define the local area helper first; it is called only in the checks below.
  # Check empty coverage, then compare summed and dissolved areas inside the
  # study boundary to detect overlapping jurisdiction polygons.
  # Measure flat-map area, not the curved-Earth area expanse uses by default.
  # Treat NULL and vectors with no features as zero area for the checks below.
  # -----------------------------------------------------------------------------
  #' Sum flat-map feature area for the local overlap check
  #'
  #' @param x A required polygon SpatVector or NULL (no default) in the working
  #'   projected metre CRS. Returns zero for NULL or zero features, otherwise
  #'   summed feature area in square metres, retaining any overlap double counts.
  # -----------------------------------------------------------------------------
  area <- function(x) {
    if (is.null(x) || !nrow(x)) 0 else sum(terra::expanse(x, transform = FALSE))
  }
  # End of the helper definition; begin the overlap and empty-layer checks.
  if (!nrow(jurisdiction)) {
    # An empty jurisdiction layer is acceptable only when no non-lake land
    # remains, such as a study area wholly occupied by lakes. The tiled helper
    # gives the non-lake land area without a region-wide lake dissolve.
    if (nonLakeLandArea(studyArea, lakes) > areaTolerance) {
      stop("jurisdiction has no polygons covering study-area non-lake land.")
    }
    return(invisible(TRUE))
  }
  # Intersect with the study area before detecting overlaps, since overlaps
  # outside the area cannot affect the current analysis.
  clipped <- terra::intersect(jurisdiction, study)
  if (nrow(clipped)) {
    # Dissolving can only reduce summed area; a positive reduction identifies overlap.
    overlap <- area(clipped) - area(terra::aggregate(clipped))
    if (overlap > max(areaTolerance, area(clipped) * 1e-10)) {
      stop(
        "jurisdiction polygons overlap within studyArea (",
        signif(overlap, 8),
        " m2); resolve overlaps explicitly before running."
      )
    }
  }
  invisible(TRUE)
}

# -----------------------------------------------------------------------------
#' Require that a previously found gap in land outside lakes is negligible
#'
#' Stops when `gap` (from `uncoveredNonLakeLand`) exceeds
#' `max(areaTolerance, 1e-10 * land area)` square metres. Returns TRUE invisibly.
#'
#' @param gap A required polygon SpatVector or NULL (no default), normally from
#'   uncoveredNonLakeLand, in the working projected metre CRS. NULL or zero
#'   features have zero gap area.
#' @param studyArea A required study polygon SpatVector (no default) in the same
#'   CRS, used to scale the tolerance only if gap area exceeds areaTolerance.
#' @param lakes A required lake polygon SpatVector (no default) in the same CRS,
#'   possibly with no features, excluded from the land area used to set tolerance.
#' @param areaTolerance A nonnegative numeric minimum area tolerance in square
#'   metres, default 1e-6; the failure threshold also allows 1e-10 of non-lake land.
# -----------------------------------------------------------------------------
validateJurisdictionGap <- function(gap, studyArea, lakes, areaTolerance = 1e-6) {
  # Define the area helper first, then measure the gap and compare it with the
  # absolute and land-scaled tolerances. Defining the helper does not run it.
  # -----------------------------------------------------------------------------
  #' Sum flat-map feature area for the local uncovered-land check
  #'
  #' @param x A required polygon SpatVector or NULL (no default) in the working
  #'   projected metre CRS. NULL and zero-feature vectors yield zero; otherwise
  #'   feature areas are summed in square metres without dissolving.
  # -----------------------------------------------------------------------------
  area <- function(x) {
    if (is.null(x) || !nrow(x)) 0 else sum(terra::expanse(x, transform = FALSE))
  }
  # End of the helper definition; measure the gap before deciding if a land-area
  # calculation is needed. This check reports a gap; it does not assign or clip it.
  gapArea <- area(gap)
  # The failure threshold is max(areaTolerance, 1e-10 * land area), so it is
  # never below areaTolerance. The land area is therefore needed only when the
  # gap exceeds that minimum, which avoids the tiled calculation in the common
  # fully covered case.
  if (gapArea > areaTolerance) {
    landArea <- nonLakeLandArea(studyArea, lakes)
    if (gapArea > max(areaTolerance, landArea * 1e-10)) {
      stop(
        "jurisdiction polygons leave ",
        signif(gapArea, 8),
        " m2 of non-lake study-area land uncovered; supply complete polygon boundaries."
      )
    }
  }
  invisible(TRUE)
}

# -----------------------------------------------------------------------------
#' Require that jurisdictions cover all non-lake study-area land exactly once
#'
#' Stops when jurisdiction polygons overlap inside the study area, or when
#' non-lake land is left uncovered by more than `max(areaTolerance, 1e-10 *
#' land area)` square metres. An empty jurisdiction layer is accepted only when
#' no non-lake land exists. Returns TRUE invisibly.
#'
#' @param jurisdiction A required polygon SpatVector (no default) in the working
#'   projected metre CRS, checked for overlap and uncovered non-lake land.
#' @param studyArea A required study polygon SpatVector (no default) in the same
#'   CRS; dissolved once for both overlap checks and finding uncovered land.
#' @param lakes A required lake polygon SpatVector (no default) in the same CRS;
#'   zero features are allowed. Lakes are excluded from uncovered land and its
#'   area used to set tolerance, but not from the jurisdiction overlap check.
#' @param areaTolerance A nonnegative numeric absolute area tolerance in square
#'   metres, default 1e-6, passed to overlap and gap checks, each of which also
#'   allows a small difference based on the land or jurisdiction area.
# -----------------------------------------------------------------------------
validateJurisdictionCoverage <- function(jurisdiction, studyArea, lakes, areaTolerance = 1e-6) {
  # Check two separate conditions: jurisdiction overlaps anywhere in the study,
  # and uncovered land outside lakes. Neither check repairs the supplied layers.
  # Dissolve study polygons once for the overlap and gap checks. Leave lakes in
  # this shape; uncoveredNonLakeLand removes them only from the uncovered land.
  study <- terra::aggregate(studyArea)
  validateJurisdictionOverlap(jurisdiction, study, studyArea, lakes, areaTolerance = areaTolerance)
  # The overlap check already handled an empty jurisdiction layer against land.
  if (!nrow(jurisdiction)) {
    return(invisible(TRUE))
  }
  # Find land outside lakes that still has no jurisdiction, then check its area.
  gap <- uncoveredNonLakeLand(jurisdiction, study, lakes)
  validateJurisdictionGap(gap, studyArea, lakes, areaTolerance = areaTolerance)
}

# -----------------------------------------------------------------------------
#' Keep only the part of `x` near a region, using a surrounding box
#'
#' `region` is a polygon in the working CRS. When `x` uses another CRS the region
#' has vertices added along its edges, is projected, and is padded by 1% so the
#' crop box does not cut it too closely.
#' Used on the jurisdiction layer, whose parts far from the study area cannot
#' affect the result but make repair, dissolving and erasing very slow.
#' Returns `x` unchanged when `region` is NULL or `x` has no features.
#'
#' @param x A required SpatVector (no default) with an explicit CRS, cropped to
#'   a surrounding box in that CRS; vectors with no features pass through.
#' @param region A required polygon SpatVector or NULL (no default), normally in
#'   the working projected metre CRS. NULL disables cropping. A different CRS
#'   adds vertices along the boundary and projects it to x's CRS, then pads by
#'   1% of the larger projected extent dimension in x's coordinate units.
# -----------------------------------------------------------------------------
cropToRegion <- function(x, region) {
  # Construct a conservative box in the input CRS, then crop to that box. This
  # limits preparation work without treating the box as the exact study boundary.
  # Skip cropping when no region was requested or there are no features.
  if (is.null(region) || !nrow(x)) {
    return(x)
  }
  # Use the region's bounds directly when both layers use the same CRS.
  if (terra::same.crs(x, region)) {
    box <- terra::ext(region)
  } else {
    # Add vertices before projection to follow curved edges, then pad the bounds
    # to leave room for differences between the projected edge and its vertices.
    e <- as.vector(terra::ext(region))
    dense <- terra::densify(terra::deepcopy(region), interval = max(e[2] - e[1], e[4] - e[3]) / 256)
    b <- as.vector(terra::ext(terra::project(dense, terra::crs(x))))
    pad <- max(b[2] - b[1], b[4] - b[3]) / 100
    box <- terra::ext(b[1] - pad, b[2] + pad, b[3] - pad, b[4] + pad)
  }
  # Crop only to the box; exact study-area clipping happens in later steps.
  terra::crop(x, box)
}
