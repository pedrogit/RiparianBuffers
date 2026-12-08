# Prepare input layers: describe sources, check shapefiles and ZIPs, reuse or
# download files, and read features near the study area. These helpers support
# prepareRiparianInputs and its local prepare function. Keeping them together
# gives downloaded and supplied layers the same checks and source records before
# checking policies and jurisdiction coverage.

# -----------------------------------------------------------------------------
#' Describe one of the three downloadable source datasets
#'
#' `dataset` is "streams" (HydroRIVERS North America), "lakes" (HydroLAKES) or
#' "jurisdiction" (North American political divisions). Returns a list with the
#' name, download URL, archive and shapefile names, the attribute the module
#' relies on (`field`) and the expected geometry type. Stops for any other name.
#'
#' @param dataset Required character source key: "streams", "lakes", or
#'   "jurisdiction"; selects the fixed download details.
# -----------------------------------------------------------------------------
riparianSource <- function(dataset) {
  # Map each supported dataset to its fixed download details and the
  # required attribute and geometry type after extraction.
  switch(
    dataset,
    streams = list(
      name = "HydroRIVERS North America",
      url = "https://data.hydrosheds.org/file/HydroRIVERS/HydroRIVERS_v10_na_shp.zip",
      archive = "HydroRIVERS_v10_na_shp.zip",
      shape = "HydroRIVERS_v10_na.shp",
      field = "ORD_STRA",
      type = "lines"
    ),
    lakes = list(
      name = "HydroLAKES global",
      url = "https://data.hydrosheds.org/file/hydrolakes/HydroLAKES_polys_v10_shp.zip",
      archive = "HydroLAKES_polys_v10_shp.zip",
      shape = "HydroLAKES_polys_v10.shp",
      field = "Lake_area",
      type = "polygons"
    ),
    jurisdiction = list(
      name = "North American political divisions 2021 v3",
      url = "https://drive.google.com/uc?export=download&id=1rJQCUJXN3m0pGBGo-bmf4qDfiZbCAg1p",
      archive = "politicalboundaries.zip",
      shape = "boundaries_p_2021_v3.shp",
      field = "NAME_En",
      type = "polygons"
    ),
    stop("Unknown riparian source: ", dataset)
  )
}

# -----------------------------------------------------------------------------
#' Check that a cached shapefile is complete and matches its source rules
#'
#' Requires non-empty .shp, .shx, .dbf and .prj files, a declared CRS, the
#' source's key attribute and the expected geometry type. Only the header is
#' read, so this is cheap even for continental files. Stops on any failure;
#' returns TRUE invisibly otherwise.
#'
#' @param path Required character path to the .shp file; required companion files are
#'   checked beside it using the same filename without its extension.
#'
#' @param source Required source-details list from riparianSource; name labels errors,
#'   field identifies the required attribute, and type the expected geometry.
# -----------------------------------------------------------------------------
validateShapefile <- function(path, source) {
  # A shapefile uses several files with the same name but different extensions.
  # Check the geometry, index, attributes, and projection files together.
  stem <- sub("\\.shp$", "", path, ignore.case = TRUE)
  sidecars <- paste0(stem, c(".shp", ".shx", ".dbf", ".prj"))
  # Report missing or empty files before trying to read the spatial data.
  if (!all(file.exists(sidecars)) || any(file.info(sidecars)$size <= 0)) {
    stop("Incomplete shapefile at ", path, "; require nonempty .shp/.shx/.dbf/.prj components.")
  }
  # Read only the header to check cached data without loading every feature.
  header <- terra::vect(path, proxy = TRUE)
  # Require a coordinate reference system (CRS), the source's classification
  # field, and the expected feature type before reusing cached data.
  if (
    !nzchar(terra::crs(header)) ||
      !source$field %in% names(header) ||
      !identical(terra::geomtype(header), source$type)
  ) {
    stop("Invalid ", source$name, " cache at ", path, ": missing CRS or ", source$field, ".")
  }
  invisible(TRUE)
}

# -----------------------------------------------------------------------------
#' Diagnose a ZIP archive's file listing before extracting it
#'
#' `contents` is the listing from `unzip(list = TRUE)`. Returns NULL when the
#' archive holds exactly one expected main shapefile with all four non-empty
#' components, otherwise a text message describing the problem. Returning a
#' message (rather than stopping) lets callers skip a bad candidate archive and
#' try another, while a fresh download can still fail loudly.
#'
#' @param contents Required data.frame from utils::unzip(list = TRUE), with Name
#'   file paths and Length uncompressed sizes in bytes.
#'
#' @param source Required source-details list from riparianSource; shape names the
#'   expected main shapefile and the paths of its required companion files.
#'
#' @param archive Required character archive path or label used in messages
#'   for missing or empty components; this function does not open the archive.
# -----------------------------------------------------------------------------
zipShapefileProblem <- function(contents, source, archive) {
  # Find the main shapefile, then check its required companion files.
  # Return a message so callers can skip bad archives or reject a new download.
  main <- contents$Name[basename(contents$Name) == source$shape]
  if (length(main) != 1L) {
    return(paste("Downloaded ZIP lacks expected shapefile", source$shape))
  }
  required <- paste0(sub("\\.shp$", "", main), c(".shp", ".shx", ".dbf", ".prj"))
  if (
    !all(required %in% contents$Name) ||
      any(contents$Length[match(required, contents$Name)] <= 0)
  ) {
    return(paste("Downloaded ZIP has missing or empty shapefile components:", archive))
  }
  NULL
}

# -----------------------------------------------------------------------------
#' Locate or download the raw (uncropped) source shapefile for a dataset
#'
#' Returns list(path, source, reused). In order: (1) reuse a previous extraction
#' recorded in a `complete_source.rds` marker if its URL matches; (2) use a
#' valid ZIP already in the cache or in `reuseDir`; (3) otherwise download to a
#' ".partial" file, verify it, and only then rename it into place. The ZIP is
#' checked for unsafe paths before extraction and the extracted shapefile is
#' validated. Failures are re-raised with the source name, URL and cache folder.
#' `download` can be replaced (for example in tests) to avoid network access.
#'
#' @param dataset Required character source key accepted by riparianSource:
#'   "streams", "lakes", or "jurisdiction".
#'
#' @param cacheDir Required character cache root; a dataset subdirectory holds
#'   the archive, raw extraction, and complete_source.rds source record.
#'
#' @param reuseDir Optional character directory searched, including subdirectories, for an
#'   exactly named source ZIP; defaults to NULL (no external archive search).
#'   Existing archives there are read without being moved or overwritten.
#'
#' @param download Download function, default utils::download.file, called with
#'   the URL, destfile, mode = "wb", and quiet = FALSE; must create the file and
#'   return a status that converts to integer zero on success.
# -----------------------------------------------------------------------------
obtainRiparianSource <- function(
  dataset,
  cacheDir,
  reuseDir = NULL,
  download = utils::download.file
) {
  # Overall sequence: try a validated extraction, then existing archives, then
  # a download. Check and extract the chosen archive before recording its path.
  # The source record refers to uncropped data, not a study-specific working layer.
  # Resolve the selected source once so all cache, archive, and validation work
  # uses the same source definition.
  source <- riparianSource(dataset)
  # Store each uncropped source in its own cache subdirectory.
  localDir <- file.path(cacheDir, dataset)
  dir.create(localDir, recursive = TRUE, showWarnings = FALSE)
  archive <- file.path(localDir, source$archive)
  extraction <- file.path(localDir, "raw")
  marker <- file.path(localDir, "complete_source.rds")
  # Include the source name, URL, and cache folder in any error below.
  context <- paste0(source$name, " [", source$url, "] at ", localDir)
  tryCatch(
    {
      # Reuse an extracted source only when its saved URL and uncropped status match.
      if (file.exists(marker)) {
        # A marker records a previously validated, uncropped extraction.
        manifest <- readRDS(marker)
        if (
          identical(manifest$url, source$url) &&
            isTRUE(manifest$rawUncropped) &&
            length(manifest$shape) == 1L &&
            file.exists(manifest$shape)
        ) {
          validateShapefile(manifest$shape, source)
          # A matching marker alone is not enough: the current files must still
          # pass validation before their path can be returned for reuse.
          return(list(path = manifest$shape, source = source, reused = TRUE))
        }
      }
      # Old-module archives are read-only sources, never old cropped working layers.
      # Prefer the local archive, then look for an exact matching archive in the
      # optional reuse directory; never reuse an extracted, modified layer.
      candidates <- unique(c(
        archive,
        if (!is.null(reuseDir) && dir.exists(reuseDir)) {
          list.files(
            reuseDir,
            pattern = paste0("^", gsub("\\.", "\\\\.", source$archive), "$"),
            recursive = TRUE,
            full.names = TRUE
          )
        }
      ))
      archiveToUse <- NULL
      contents <- NULL
      # Inspect the file listing of each ZIP so damaged or incomplete files
      # are not extracted into the working cache.
      # Candidates are considered in order; an unusable external archive can be
      # skipped, but a damaged local archive is not silently replaced by download.
      for (candidate in candidates[file.exists(candidates)]) {
        listing <- tryCatch(utils::unzip(candidate, list = TRUE), error = function(e) NULL)
        if (
          !is.null(listing) &&
            is.null(zipShapefileProblem(listing, source, candidate))
        ) {
          archiveToUse <- candidate
          contents <- listing
          break
        }
      }
      # Record whether an existing archive was reused.
      reused <- !is.null(archiveToUse)
      if (is.null(archiveToUse)) {
        # Never overwrite a damaged cache silently; leave it for diagnosis.
        if (file.exists(archive)) {
          stop("Cached archive is incomplete/corrupt; remove or replace it explicitly: ", archive)
        }
        # Download to a temporary name so a failed transfer cannot be mistaken
        # for a valid cached archive on a later run.
        partial <- paste0(archive, ".partial")
        message(
          "Downloading ",
          source$name,
          " (large archive; requires internet and local storage): ",
          source$url
        )
        status <- download(source$url, destfile = partial, mode = "wb", quiet = FALSE)
        if (!identical(as.integer(status), 0L) || !file.exists(partial)) {
          stop("Download did not complete: ", partial)
        }
        # Verify ZIP contents before moving the completed file into the cache.
        contents <- utils::unzip(partial, list = TRUE)
        problem <- zipShapefileProblem(contents, source, partial)
        if (!is.null(problem)) {
          stop(problem)
        }
        if (!file.rename(partial, archive)) {
          stop("Cannot move completed archive into the cache: ", archive)
        }
        archiveToUse <- archive
      }
      # Base-R unzip avoids the different extraction methods reproducible uses
      # on different operating systems. Reject paths starting at a drive or root
      # directory and paths containing ".." directory steps.
      if (
        any(grepl("(^|[/\\\\])\\.\\.([/\\\\]|$)|^[/\\\\]|^[A-Za-z]:", contents$Name))
      ) {
        stop("Unsafe path in source ZIP: ", archiveToUse)
      }
      # Extract only after checking required files and safe output paths.
      dir.create(extraction, recursive = TRUE, showWarnings = FALSE)
      utils::unzip(archiveToUse, exdir = extraction)
      shapes <- list.files(extraction, pattern = "\\.shp$", recursive = TRUE, full.names = TRUE)
      # The source rules permit exactly one main shapefile after extraction.
      shape <- shapes[basename(shapes) == source$shape]
      if (length(shape) != 1L) {
        stop("Expected exactly one ", source$shape, " in ", extraction)
      }
      # Check the extracted shapefile against the source requirements.
      validateShapefile(shape, source)
      # Save the source details and uncropped status for future reuse.
      # Write the marker only after extraction and validation succeed, so later
      # runs do not treat an interrupted extraction as a completed source.
      saveRDS(
        list(
          url = source$url,
          shape = normalizePath(shape, winslash = "/"),
          archive = normalizePath(archiveToUse, winslash = "/"),
          rawUncropped = TRUE
        ),
        marker
      )
      list(path = shape, source = source, reused = reused)
    },
    error = function(e) {
      stop("Input preparation failed for ", context, ": ", conditionMessage(e), call. = FALSE)
    }
  )
}

# -----------------------------------------------------------------------------
#' Read the source features that fall inside the study-area margin
#'
#' `raw` is the list from `obtainRiparianSource`, `marginBox` a polygon in the
#' working CRS, `targetCRS` the working projection. The margin is converted to the
#' file's own CRS (with extra vertices and a small extra allowance so curved
#' projections cannot shorten it) and used as a broad filter, so only nearby features are
#' read from a very large file. Features are kept whole; they are then validated,
#' repaired if needed and projected to `targetCRS`.
#'
#' @param raw Required list from obtainRiparianSource, with path to the raw
#'   shapefile and source details containing name and type for validation.
#'
#' @param marginBox Required polygon SpatVector in the working CRS; its extent
#'   defines a broad read filter with extra vertices and room around its edges.
#'
#' @param targetCRS Required CRS specification accepted by terra::project;
#'   normally the projected metre CRS of the target raster grid.
#'
#' @param cropTo Optional polygon SpatVector passed to validateVector for
#'   bounding-box cropping before repair and projection; defaults to NULL (no
#'   crop). Its CRS may differ from the source and is transformed by cropToRegion.
# -----------------------------------------------------------------------------
readRiparianMargin <- function(raw, marginBox, targetCRS, cropTo = NULL) {
  # First translate a generous study margin into the source CRS for a broad read;
  # validation and projection then prepare those features for precise selection.
  # Read whole source features so shorelines and stream endpoints are not cut off.
  header <- terra::vect(raw$path, proxy = TRUE)
  # Add vertices along the margin edges before changing CRS: four corners alone
  # may miss edges that curve in the source CRS. Use a slightly larger source
  # rectangle here; select features precisely in the working CRS later.
  interval <- max(
    diff(as.vector(terra::ext(marginBox))[1:2]),
    diff(as.vector(terra::ext(marginBox))[3:4])
  ) /
    256
  # Space the extra vertices along the margin, then convert it to the source CRS.
  dense <- terra::densify(terra::deepcopy(marginBox), interval = interval)
  native <- terra::project(dense, terra::crs(header))
  nativeExt <- terra::ext(native)
  # Expand the source rectangle by one vertex interval to allow for curved edges
  # and rounding when selecting features to read.
  margin <- max(nativeExt[2] - nativeExt[1], nativeExt[4] - nativeExt[3]) / 256
  filter <- terra::as.polygons(
    terra::ext(
      nativeExt[1] - margin,
      nativeExt[2] + margin,
      nativeExt[3] - margin,
      nativeExt[4] + margin
    ),
    crs = terra::crs(header)
  )
  # Read nearby whole features in the source CRS, then validate and project them.
  v <- terra::vect(raw$path, filter = filter)
  validateVector(v, raw$source$name, raw$source$type, targetCRS, cropTo)
}

# -----------------------------------------------------------------------------
#' Precise margin selection in the working CRS
#'
#' Second, precise step after the broad filter in `readRiparianMargin` (and also
#' applied to user-supplied layers): keeps the whole features of `x` that
#' intersect the margin (`marginBox`). An empty `x` is returned unchanged.
#'
#' @param x Required SpatVector of whole features in the same CRS as marginBox;
#'   vectors with no features are allowed and returned without an intersection test.
#'
#' @param marginBox Required polygon SpatVector defining the selection margin;
#'   features intersecting it are retained whole, not clipped to its boundary.
# -----------------------------------------------------------------------------
selectRiparianMargin <- function(x, marginBox) {
  # Return empty vectors without an intersection test, which may need features.
  if (!nrow(x)) {
    return(x)
  }
  # Keep whole features that intersect the rectangular study-area margin.
  index <- which(as.vector(terra::relate(x, marginBox, "intersects")))
  x[index, ]
}

# -----------------------------------------------------------------------------
#' Validate and prepare every input the lake-and-buffer builder needs
#'
#' The stage-2 "preparation" step. Validates the study area and the target
#' reference raster, loads the policy table (bundled default when none is supplied), computes the
#' margin from the widest buffer, then obtains or validates jurisdictions, streams
#' and lakes (downloading only what was not supplied). It then resolves a policy
#' for each jurisdiction, assigns small uncovered fringes to a neighbouring
#' jurisdiction (`fringeMaxArea_km2`, 0 = strict) and checks jurisdiction
#' coverage. Returns the prepared layers plus records of CRS, repairs,
#' sources, default policies used, margin and fringe summary.
#' clipStudyAreaToJurisdiction defaults to FALSE. TRUE intersects the local
#' study area with dissolved jurisdiction coverage after overlap validation,
#' removes uncovered land and water, and bypasses fringe assignment. A missing
#' positive-area intersection is an error. Original inputs/grid and the source
#' selection margins are unchanged; fringeMaxArea_km2 does not fill gaps here.
#'
#' @param studyArea Required nonempty polygon SpatVector, sf, or sfc object with
#'   a declared projected metre CRS; validated and repaired on a local copy.
#'
#' @param targetRasterGrid Required nonempty single-layer SpatRaster with finite
#'   positive resolution in metres, the same CRS as studyArea, and an extent
#'   covering the original study area; returned unchanged.
#'
#' @param jurisdiction Polygon SpatVector, sf, or sfc with a recognised name/code
#'   attribute; defaults to NULL to obtain the raw jurisdiction source. Supplied
#'   vectors are copied, cropped near the study area, repaired, and projected.
#'
#' @param policy data.frame with jurisdiction keys, one default row, and finite
#'   nonnegative numeric small_stream, large_stream, small_lake, and large_lake
#'   widths in metres. Defaults to NULL to read the bundled analytical CSV under
#'   moduleDir/data; neither source is independently verified legal policy.
#'
#' @param streams Line SpatVector, sf, or sfc; defaults to NULL to obtain the raw
#'   stream source. ORD_STRA selects small (< 4) or large (>= 4) streams; when
#'   absent, a complete hydro_class is required. Zero-feature inputs are allowed.
#'
#' @param lakes Polygon SpatVector, sf, or sfc; defaults to NULL to obtain the raw
#'   lake source. Lake_area in km2 selects small (< 1) or large (>= 1) lakes; when
#'   absent, a complete hydro_class is required. Zero-feature inputs are allowed.
#'
#' @param cacheDir Required character cache root passed to obtainSource for
#'   missing datasets; supplied layers do not trigger downloads or cache searches.
#'
#' @param moduleDir Required character module root; used to locate
#'   data/riparianBufferPolicy.csv when policy is NULL.
#'
#' @param reuseDir Optional character directory for reusable raw source ZIPs;
#'   defaults to NULL and is passed unchanged to obtainSource.
#'
#' @param obtainSource Function to find or download sources, default obtainRiparianSource;
#'   called with (dataset, cacheDir, reuseDir) and must return path, source
#'   details, and reused status as in obtainRiparianSource.
#'
#' @param fringeMaxArea_km2 Numeric per-piece area limit in square kilometres;
#'   defaults to 0 for strict coverage. A positive limit permits assigning only
#'   smaller uncovered non-lake pieces to neighbours; pieces at or above it fail.
#'   Ignored when clipStudyAreaToJurisdiction is TRUE.
#'
#' @param workers Worker count for fringe neighbour assignment, default 1L
#'   (one job at a time); larger counts use background processes through runJobs.
#'
#' @param workDir Character directory for fringe-assignment intermediate files;
#'   defaults to tempdir() and is passed to assignFringeToNeighbour.
#'
#' @param jurisdictionMargin_m Numeric expansion of the study extent in metres
#'   for jurisdiction cropping before repair; defaults to 1e5 (100 km), keeping
#'   artificial crop edges away from uncovered pieces.
#'
#' @param clipStudyAreaToJurisdiction Single non-missing logical, default FALSE.
#'   TRUE clips only the local study area to dissolved jurisdiction coverage
#'   after overlap checks, requires positive intersection area, and skips fringe
#'   assignment; original input objects, grid, and selection margins stay intact.
# -----------------------------------------------------------------------------
prepareRiparianInputs <- function(
  studyArea,
  targetRasterGrid,
  jurisdiction = NULL,
  policy = NULL,
  streams = NULL,
  lakes = NULL,
  cacheDir,
  moduleDir,
  reuseDir = NULL,
  obtainSource = obtainRiparianSource,
  fringeMaxArea_km2 = 0,
  workers = 1L,
  workDir = tempdir(),
  jurisdictionMargin_m = 1e5,
  clipStudyAreaToJurisdiction = FALSE
) {
  # Overall sequence: validate the area and grid, check policy and derive its
  # widest margin, prepare jurisdiction and hydrology layers, then check coverage.
  # The local prepare helper defined below is called separately for each layer;
  # defining it does not fetch or process any data by itself.
  if (
    !is.logical(clipStudyAreaToJurisdiction) ||
      length(clipStudyAreaToJurisdiction) != 1L ||
      is.na(clipStudyAreaToJurisdiction)
  ) {
    stop("clipStudyAreaToJurisdiction must be one non-missing logical value.")
  }
  # Record the original CRS for checking later, before inputs are copied,
  # repaired, or projected to the target raster grid working CRS.
  sourceCRS <- list(
    studyArea = terra::crs(
      if (inherits(studyArea, "SpatVector")) {
        studyArea
      } else {
        terra::vect(studyArea)
      }
    ),
    targetRasterGrid = terra::crs(targetRasterGrid)
  )
  # Check and repair a local copy of the study boundary before finding its extent.
  a <- validateVector(studyArea, "studyArea", "polygons")
  area <- a$vector
  if (!nrow(area)) {
    stop("studyArea must contain at least one polygon.")
  }
  # Buffer widths are distance-based, so both study area and output grid must
  # use the same projected metre CRS.
  validateMetreCRS(area, "studyArea")
  validateTargetRasterGrid(targetRasterGrid, area)
  target <- terra::crs(targetRasterGrid)
  # State whether assumptions came from bundled analytical defaults or caller
  # input; neither source represents independently verified legal policy.
  policySource <- if (is.null(policy)) {
    "bundled simplified analytical assumptions (not legal US/Canadian policy)"
  } else {
    "supplied policy table (not independently legally verified)"
  }
  if (is.null(policy)) {
    # Load the module's default policy only when no policy table was supplied.
    file <- file.path(moduleDir, "data", "riparianBufferPolicy.csv")
    if (!file.exists(file)) {
      stop("Bundled analytical policy not found: ", file)
    }
    policy <- utils::read.csv(file, stringsAsFactors = FALSE)
  }
  # Validate policy before using any widths to prepare geographic input data.
  # Use a temporary default jurisdiction to check the required columns and widths
  # even when jurisdiction boundary data are not yet available.
  dummy <- terra::deepcopy(area)
  dummy$jurisdiction_code <- rep("default", nrow(dummy))
  checked <- resolveRiparianPolicy(policy, dummy)$policy
  # This first policy call checks widths before any source is fetched. The real
  # jurisdiction-to-policy mapping is resolved after its layer is prepared.
  # The largest stream or lake width defines a safe margin in metres
  # around the study extent for all stream and lake reads.
  marginWidth <- max(as.matrix(checked[, c(
    "small_stream",
    "large_stream",
    "small_lake",
    "large_lake"
  )]))
  box <- terra::ext(area)
  # Construct the rectangular margin in the target raster grid CRS and metre units.
  marginBox <- terra::as.polygons(
    terra::ext(
      box[1] - marginWidth,
      box[2] + marginWidth,
      box[3] - marginWidth,
      box[4] + marginWidth
    ),
    crs = target
  )
  repairs <- list(studyArea = a$repaired)
  provenance <- list()
  # Define a local helper to check and project one downloaded or supplied layer.
  # It shares the margin and records with this preparation, but is not run yet.
  # -----------------------------------------------------------------------------
  #' Prepare one supplied or downloaded layer and record where it came from
  #'
  #' @param x Required SpatVector, sf, or sfc input, or NULL to find or download the raw
  #'   source; validation works on a local copy of supplied data.
  #'
  #' @param dataset Required character key, "jurisdiction", "streams", or "lakes";
  #'   selects the source, source records, and stream or lake classification.
  #'
  #' @param type Required geometry type, "polygons" or "lines", used to validate
  #'   supplied layers; downloaded layers use their source details' type.
  #'
  #' @param cropTo Optional polygon SpatVector for bounding-box cropping before
  #'   repair and projection; defaults to NULL (no crop). The enclosing function's
  #'   marginBox is used separately to select whole features that intersect it.
  # -----------------------------------------------------------------------------
  prepare <- function(x, dataset, type, cropTo = NULL) {
    # Both branches lead to the same repair record, classification and precise
    # margin selection; only the source and initial read differ.
    if (is.null(x)) {
      # Find or download the uncropped source, then read nearby whole features.
      raw <- obtainSource(dataset, cacheDir, reuseDir)
      sourceCRS[[dataset]] <<- terra::crs(terra::vect(raw$path, proxy = TRUE))
      prepared <- readRiparianMargin(raw, marginBox, target, cropTo)
      # Record the raw source and reuse decision, not a claim that the source
      # maps every feature in the requested margin.
      provenance[[dataset]] <<- list(
        origin = raw$source$name,
        url = raw$source$url,
        rawFile = raw$path,
        cacheReused = raw$reused,
        coverage = "raw source spatially filtered to the margin; source mapping completeness not guaranteed"
      )
    } else {
      # Caller-supplied data remain read-only: validation operates on a copy.
      sourceCRS[[dataset]] <<- terra::crs(if (inherits(x, "SpatVector")) x else terra::vect(x))
      prepared <- validateVector(x, paste0("supplied ", dataset), type, target, cropTo)
      # A supplied layer avoids the cache and download path, but its geographic
      # completeness cannot be inferred merely from the features present.
      provenance[[dataset]] <<- list(
        origin = "supplied read-only input",
        coverage = "unknown; complete margin coverage cannot be guaranteed from feature extents alone"
      )
    }
    # Record any local geometry repairs performed during validation.
    repairs[[dataset]] <<- prepared$repaired
    v <- prepared$vector
    if (dataset %in% c("streams", "lakes")) {
      # Assign the two policy classes from source attributes or supplied class.
      v <- classifyHydrology(v, dataset)
    }
    # Select whole features precisely in the working CRS after the broad read filter.
    selectRiparianMargin(v, marginBox)
  }
  # End of the helper definition. The calls below now prepare the actual layers.
  # Jurisdictions establish applicable policy before streams and lakes are prepared.
  # Only jurisdiction land near the study area matters; a wide margin keeps
  # artificial crop edges far from every uncovered piece.
  b <- as.vector(terra::ext(area))
  jurisdictionCrop <- terra::as.polygons(
    terra::ext(
      b[1] - jurisdictionMargin_m,
      b[2] + jurisdictionMargin_m,
      b[3] - jurisdictionMargin_m,
      b[4] + jurisdictionMargin_m
    ),
    crs = target
  )
  j <- prepare(jurisdiction, "jurisdiction", "polygons", jurisdictionCrop)
  # Match actual jurisdiction labels to policy keys and retain fallback records.
  resolved <- resolveRiparianPolicy(policy, j)
  # Prepare both feature types needed to generate stream and lake buffers.
  s <- prepare(streams, "streams", "lines")
  l <- prepare(lakes, "lakes", "polygons")
  # Dissolve studyArea once for overlap checking, fringe extraction and gap checks.
  study <- terra::aggregate(area)
  # Check supplied jurisdictions for overlaps (and empty coverage) BEFORE fringe
  # assignment: checking the original provinces is fast, whereas re-checking
  # after appending tens of thousands of disjoint fringe pieces re-dissolves
  # every piece.
  if (clipStudyAreaToJurisdiction && !nrow(resolved$jurisdiction)) {
    stop("clipStudyAreaToJurisdiction leaves no positive-area intersection with jurisdictions.")
  }
  validateJurisdictionOverlap(resolved$jurisdiction, study, area, l)
  assigned <- list(jurisdiction = resolved$jurisdiction, fringe = NULL)
  # Choose either clipping or fringe assignment, not both. Both choices follow
  # the overlap check on the original prepared jurisdiction polygons.
  if (clipStudyAreaToJurisdiction) {
    # Check overlaps before dissolving jurisdictions so clipping cannot hide them.
    # Keep the original margins: features outside the clipped area may reach it.
    area <- intersectPolygons(study, unionPolygons(list(resolved$jurisdiction)))
    if (is.null(area) || sum(terra::expanse(area, transform = FALSE)) <= 0) {
      stop("clipStudyAreaToJurisdiction leaves no positive-area intersection with jurisdictions.")
    }
    area <- validateVector(area, "clipped studyArea", "polygons")$vector
  } else if (nrow(resolved$jurisdiction)) {
    # Small uncovered fringes (shoreline or boundary mismatch) receive their
    # neighbour's policy; any piece at or above fringeMaxArea_km2 stops here.
    assigned <- assignFringeToNeighbour(
      resolved$jurisdiction,
      area,
      l,
      maxArea_km2 = fringeMaxArea_km2,
      workers = workers,
      workDir = workDir,
      study = study
    )
    resolved$jurisdiction <- assigned$jurisdiction
    # Carry the updated polygons forward; the fringe summary is reported and
    # returned separately from the policy fallback diagnostics.
    if (!is.null(assigned$fringe)) {
      message(
        "Assigned ",
        sum(assigned$fringe$pieces),
        " uncovered non-lake fringe piece(s) (",
        signif(sum(assigned$fringe$area_km2), 5),
        " km2, largest ",
        signif(max(assigned$fringe$largest_km2), 4),
        " km2) to their neighbouring jurisdiction."
      )
    } else if (fringeMaxArea_km2 <= 0) {
      # Fringe assignment was disabled, so require strict coverage directly.
      # When fringeMaxArea_km2 > 0, assignFringeToNeighbour already checked the
      # gap and either found <= areaTolerance or assigned every disjoint piece.
      gap <- uncoveredNonLakeLand(resolved$jurisdiction, study, l)
      validateJurisdictionGap(gap, area, l)
    }
  }
  # Return checked inputs with records of policies, CRSs, repairs, and sources.
  # The grid remains the caller's original grid; the margin and provenance
  # describe how the working layers were selected, including any clipping choice.
  list(
    studyArea = area,
    targetRasterGrid = targetRasterGrid,
    jurisdiction = resolved$jurisdiction,
    policy = resolved$policy,
    streams = s,
    lakes = l,
    policyFallback = resolved$diagnostics,
    sourceCRS = sourceCRS,
    repairs = repairs,
    sources = provenance,
    marginWidth_m = marginWidth,
    marginExtent = as.vector(terra::ext(marginBox)),
    policySource = policySource,
    fringeAssigned = assigned$fringe,
    clipStudyAreaToJurisdiction = clipStudyAreaToJurisdiction
  )
}
