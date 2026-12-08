# Build lake-and-buffer shapes for each tile using shared helpers to select,
# intersect, dissolve and subtract areas. These functions are grouped so
# buffer construction consistently handles empty areas and avoids double counting.
# Shape helpers keep the original streams and lakes; buffers use a trimmed copy only.
# NULL means an empty lake-and-buffer area; supplied shapes are never modified.

# -----------------------------------------------------------------------------
#' Remove data columns from a nonempty set of shapes
#'
#' Despite its name, this helper does not select only polygons.
#' @param x SpatVector of any shape type, or NULL. NULL and inputs with no shapes
#'   return NULL; otherwise the shapes are returned without data columns.
# -----------------------------------------------------------------------------
polygonOnly <- function(x) {
  # Use NULL for missing inputs and inputs with no shapes.
  if (is.null(x) || !nrow(x)) {
    return(NULL)
  }
  # Remove data columns so later shape operations do not carry unneeded values.
  x[, 0]
}

# -----------------------------------------------------------------------------
#' Find the area shared by two sets of polygons
#'
#' Returns the area shared by `x` and `y` as shapes only (no data columns), or
#' NULL when either input is NULL/empty or they do not overlap. The NULL result
#' means "no polygon here" throughout this module.
#'
#' @param x Polygon SpatVector, or NULL, using the same map coordinate system as `y`.
#' @param y Polygon SpatVector, or NULL, using the same map coordinate system as `x`.
# -----------------------------------------------------------------------------
intersectPolygons <- function(x, y) {
  # Return early for empty inputs because terra needs actual shapes to intersect.
  if (is.null(x) || is.null(y) || !nrow(x) || !nrow(y)) {
    return(NULL)
  }
  # Remove data columns from both inputs and from their shared area.
  polygonOnly(terra::intersect(polygonOnly(x), polygonOnly(y)))
}

# -----------------------------------------------------------------------------
#' Dissolve a list of polygons so no area is counted twice
#'
#' `parts` is a list whose elements may be NULL or empty (they are dropped).
#' Overlapping pieces are merged so that no area is counted twice when cell
#' cell fractions are later calculated. Returns shapes only, or NULL if nothing remains.
#'
#' @param parts List of polygon SpatVectors using the same map coordinate system;
#'   NULL entries and entries with no shapes are discarded.
# -----------------------------------------------------------------------------
unionPolygons <- function(parts) {
  # Remove absent pieces collected from empty classes, tiles, or intersections.
  parts <- Filter(function(x) !is.null(x) && nrow(x) > 0L, parts)
  if (!length(parts)) {
    return(NULL)
  }
  # Dissolve overlaps by merging them, so cell fractions cannot count an area twice.
  polygonOnly(terra::aggregate(do.call(rbind, parts), dissolve = TRUE))
}

# -----------------------------------------------------------------------------
#' Clip buffers to one jurisdiction
#'
#' Returns the part of `buffered` (a SpatVector of buffer polygons) that lies
#' inside `jurisdiction` (one jurisdiction polygon, already trimmed to the tile), or
#' NULL if nothing remains. The result is not dissolved: overlapping pieces are
#' merged later by `unionPolygons`.
#'
#' Why it exists: a precise polygon intersection is the most expensive step in a
#' tile when the jurisdiction has a detailed boundary (hundreds of thousands of
#' vertices). Most buffers lie entirely inside the jurisdiction, and for those the
#' intersection returns the buffer unchanged. Testing "within" first is cheap
#' and lets those buffers skip the costly operation, with an identical result.
#'
#' @param buffered Polygon SpatVector of buffers, or NULL, using the same map coordinate system as
#'   `jurisdiction`; overlaps are allowed and are not dissolved here.
#' @param jurisdiction Polygon SpatVector representing one jurisdiction clipped
#'   to the tile, or NULL, using the same map coordinate system as `buffered`.
# -----------------------------------------------------------------------------
clipToJurisdiction <- function(buffered, jurisdiction) {
  # Overall sequence: keep buffers already inside, precisely clip the others,
  # then combine the pieces. Dissolving overlaps is deferred to unionPolygons().
  # Nothing to clip: either no buffers or no jurisdiction area in this tile.
  if (is.null(buffered) || is.null(jurisdiction)) {
    return(NULL)
  }
  # One TRUE/FALSE per buffer: is it wholly inside the jurisdiction polygon?
  inside <- terra::is.related(buffered, jurisdiction, "within")
  parts <- Filter(
    Negate(is.null),
    list(
      # Keep buffers wholly inside as they are, without data columns.
      if (any(inside)) polygonOnly(buffered[inside, ]),
      # Buffers that cross the boundary, or lie outside it, get the precise clip.
      # Outside buffers simply produce no piece here.
      if (!all(inside)) intersectPolygons(buffered[!inside, ], jurisdiction)
    )
  )
  # Every buffer fell outside the jurisdiction, so there is no contribution.
  if (!length(parts)) {
    return(NULL)
  }
  # Combine the kept and clipped shapes; unname avoids rbind
  # treating the list names as extra arguments.
  do.call(rbind, unname(parts))
}

# -----------------------------------------------------------------------------
#' Keep whole shapes of `x` that overlap or touch `region`
#'
#' Whole shapes are returned with their data columns (hydro_class is needed
#' later); nothing is trimmed. Returns NULL when `x` or `region` is empty or no
#' shape overlaps or touches. Used to pick streams and lakes that could affect a tile.
#'
#' @param x Candidate SpatVector, or NULL; whole shapes that overlap or touch and
#'   their data columns are kept, including `hydro_class` when present.
#' @param region Polygon SpatVector defining the selection region, or NULL,
#'   using the same map coordinate system as `x`.
# -----------------------------------------------------------------------------
selectIntersecting <- function(x, region) {
  # Empty inputs leave no shapes to select.
  if (is.null(x) || !nrow(x) || is.null(region) || !nrow(region)) {
    return(NULL)
  }
  # Test which shapes overlap or touch, without cutting them to the region.
  keep <- terra::is.related(x, region, "intersects")
  if (!any(keep)) {
    return(NULL)
  }
  # Keep original data columns because later steps need hydro_class.
  x[keep, ]
}

# -----------------------------------------------------------------------------
#' Remove mapped water and check that the resulting shapes are valid
#'
#' GEOS can return polygon outlines wrongly nested inside one another when
#' subtracting complicated valid shapes. Retry the same subtraction in smaller
#' rectangles without rounding coordinates or changing buffer widths. Only invalid
#' results cause this splitting; failure after eight levels stops with an error.
#'
#' @param area Polygon SpatVector to subtract from, or NULL, using the same map
#'   coordinate system as `water`; invalid inputs are repaired before subtraction.
#' @param water Polygon SpatVector of mapped lake interiors to remove, or NULL.
#'   If either input is NULL, `area` is returned unchanged.
#' @param depth Integer number of times the area has been split; default 0L.
#'   An invalid result at depth 8L stops; earlier failures split the area into
#'   four rectangles and retry.
# -----------------------------------------------------------------------------
subtractLakeInteriors <- function(area, water, depth = 0L) {
  # Overall sequence: repair invalid inputs, subtract water, and check the result.
  # If the result is invalid, retry smaller portions and check their merged result.
  # Without both inputs, there is nothing to subtract.
  if (is.null(area) || is.null(water)) {
    return(area)
  }
  # Intersections can also create wrongly nested outlines. Repair the inputs,
  # not the subtraction result: repairing only the result can put lake water back.
  if (!all(terra::is.valid(area))) {
    area <- terra::makeValid(area)
  }
  if (!all(terra::is.valid(water))) {
    water <- terra::makeValid(water)
  }
  # Remove water and accept only an empty result or valid shapes.
  result <- polygonOnly(terra::erase(area, water))
  if (is.null(result) || all(terra::is.valid(result))) {
    return(result)
  }
  if (depth >= 8L) {
    stop("Lake-interior subtraction remains invalid after subdivision.")
  }
  # Retry invalid results separately in four rectangles, up to eight levels deep.
  boxes <- terra::as.polygons(terra::rast(
    terra::ext(area),
    nrows = 2L,
    ncols = 2L,
    crs = terra::crs(area)
  ))
  # Each retry receives only the area and water in its rectangle. This is a
  # recursive call, not a new helper definition; splitting preserves coordinates
  # but costs extra intersections and may require several levels.
  parts <- lapply(seq_len(nrow(boxes)), function(i) {
    subtractLakeInteriors(
      intersectPolygons(area, boxes[i, ]),
      suppressWarnings(intersectPolygons(water, boxes[i, ])),
      depth = depth + 1L
    )
  })
  # Dissolve the four results and check that merging did not create invalid shapes.
  result <- unionPolygons(parts)
  if (!is.null(result) && !all(terra::is.valid(result))) {
    stop("Lake-interior subtraction is invalid after merging subdivisions.")
  }
  result
}

# -----------------------------------------------------------------------------
#' Build the lake-and-buffer area of one tile
#'
#' tileBox follows the raster grid edges. Inputs use the same map coordinate
#' system, measured in metres. jurisdiction has jurisdiction_code; policy has
#' jurisdiction and the four hydro_class columns. Classes may be empty; any
#' missing-policy choices must already be resolved during preparation.
#' GEOS builds buffer curves from straight edges (30 per quarter circle), not
#' distances stored in raster cells. "Exact" coverage uses these resulting polygons.
#'
#' setLakeInteriorTo1 must be one non-missing logical value (default TRUE).
#' TRUE combines all mapped lake interiors with the buffers, regardless of lake
#' buffer width or water-surface jurisdiction coverage. FALSE subtracts the
#' combined area of all mapped lake interiors from every buffer, including stream
#' overlaps, while keeping buffers outside shorelines. This changes shapes,
#' not whole raster-cell values. Returns dissolved shapes only, or NULL when
#' no area remains; inputs are unchanged. Dissolve merges overlapping areas.
#'
#' @param tileBox Polygon SpatVector following the tile's raster grid edges,
#'   using the same metre-based map coordinate system as all other shapes.
#' @param studyArea Polygon SpatVector defining the study boundary.
#' @param jurisdiction Polygon SpatVector with `jurisdiction_code` values
#'   matching the prepared policy's `jurisdiction` values.
#' @param policy Data frame with prepared `jurisdiction` values and numeric,
#'   nonnegative widths in metres in `small_stream`, `large_stream`,
#'   `small_lake` and `large_lake` columns.
#' @param streams Line SpatVector with `hydro_class` equal to `small_stream`
#'   or `large_stream`, or NULL when no streams are present.
#' @param lakes Polygon SpatVector with `hydro_class` equal to `small_lake`
#'   or `large_lake`, or NULL when no lakes are present.
#' @param tileInStudy Polygon SpatVector of the tile inside the study boundary,
#'   or NULL for no area; defaults to `intersectPolygons(tileBox, studyArea)`.
#' @param maxWidth One number giving the largest buffer width in metres; defaults
#'   to the maximum of the four policy width columns. Used to select nearby shapes.
#' @param setLakeInteriorTo1 One non-missing TRUE/FALSE value; default TRUE includes
#'   all mapped lake interiors. FALSE removes them from the combined buffers.
# -----------------------------------------------------------------------------
buildLakeBufferArea <- function(
  tileBox,
  studyArea,
  jurisdiction,
  policy,
  streams,
  lakes,
  tileInStudy = intersectPolygons(tileBox, studyArea),
  maxWidth = max(as.matrix(policy[, c(
    "small_stream",
    "large_stream",
    "small_lake",
    "large_lake"
  )])),
  setLakeInteriorTo1 = TRUE
) {
  # Overall sequence: find nearby sources and receiving jurisdictions, build
  # buffers by class and width, clip them to the receiving areas, then combine
  # them with or subtract mapped lake water and return the dissolved result.
  # Check the lake-interior choice before building any shapes.
  if (
    !is.logical(setLakeInteriorTo1) ||
      length(setLakeInteriorTo1) != 1L ||
      is.na(setLakeInteriorTo1)
  ) {
    stop("setLakeInteriorTo1 must be one non-missing logical value.")
  }
  # Stop early if this tile has no area inside the study boundary.
  if (is.null(tileInStudy)) {
    return(NULL)
  }
  # Find jurisdictions that overlap or touch this tile's study area.
  # This helper selects whole jurisdiction shapes; the later intersections
  # cut them to the tile before any buffer is assigned.
  receiving <- selectIntersecting(jurisdiction, tileInStudy)
  # These names pair policy columns with the corresponding stream and lake classes.
  widths <- c("small_stream", "large_stream", "small_lake", "large_lake")
  # A margin around the tile's enclosing rectangle selects whole shapes.
  # Buffering later uses a trimmed copy
  # confined to the area around the jurisdictions (see below); the trim edge is
  # always beyond the buffer reach of every jurisdiction, so it cannot leave an
  # artificial shoreline or line endpoint inside a jurisdiction.
  e <- as.vector(terra::ext(tileBox)) +
    c(-maxWidth, maxWidth, -maxWidth, maxWidth)
  marginBox <- terra::as.polygons(terra::ext(e), crs = terra::crs(tileBox))
  # Keep all streams and lakes that could reach the tile after the widest buffer.
  nearStreams <- selectIntersecting(streams, marginBox)
  nearLakes <- selectIntersecting(lakes, marginBox)
  # Collect contributions as separate pieces until all classes and widths are
  # processed; unionPolygons() later merges overlaps rather than counting them twice.
  pieces <- list()
  if (!is.null(receiving)) {
    # Match each receiving jurisdiction to its unique policy row by jurisdiction code.
    keys <- as.character(receiving$jurisdiction_code)
    # Each position in rows corresponds to the same position in receiving, so
    # class widths and clipped jurisdiction shapes stay aligned in the loops.
    rows <- match(keys, as.character(policy$jurisdiction))
    if (anyNA(rows)) {
      stop(
        "Unresolved jurisdiction policy in lake-and-buffer builder: ",
        paste(unique(keys[is.na(rows)]), collapse = ", ")
      )
    }
    # One entry per receiving jurisdiction polygon, trimmed to this tile.
    # Clipping to each jurisdiction makes the width depend on where the buffer lands.
    tileJurisdictions <- lapply(seq_len(nrow(receiving)), function(j) {
      intersectPolygons(receiving[j, ], tileInStudy)
    })
    # Work class by class (small/large stream, small/large lake).
    for (cl in widths) {
      # The class name selects both a policy column and the matching source layer.
      source <- if (grepl("stream$", cl)) nearStreams else nearLakes
      # Select the requested class without altering the original streams and lakes.
      source <- if (is.null(source)) {
        NULL
      } else {
        source[source$hydro_class == cl, ]
      }
      if (is.null(source) || !nrow(source)) {
        next
      }
      # Width of this class in each jurisdiction. Jurisdictions that share a width
      # share one buffer, because buffering is the same whichever jurisdiction
      # the result is later assigned to. With uncovered edge pieces, a province can
      # appear as several jurisdictions, so sharing avoids repeating the work.
      classWidths <- policy[[cl]][rows]
      # A zero width contributes no buffered band for this class and jurisdiction.
      for (width in unique(classWidths[classWidths > 0])) {
        # Jurisdictions that use this width and have area in the tile.
        sameWidth <- which(classWidths == width & !vapply(tileJurisdictions, is.null, NA))
        if (!length(sameWidth)) {
          next
        }
        # Step 1, select: keep only shapes that overlap or touch a jurisdiction's
        # enclosing rectangle enlarged by the width. Shapes outside all these
        # rectangles cannot reach a jurisdiction and are never buffered.
        # Add margins to plain coordinate vectors: adding numbers directly to a
        # terra extent moves its box rather than enlarging it.
        reachable <- Reduce(
          `|`,
          lapply(sameWidth, function(j) {
            reach <- terra::as.polygons(
              terra::ext(
                as.vector(terra::ext(tileJurisdictions[[j]])) +
                  c(-width, width, -width, width)
              ),
              crs = terra::crs(tileInStudy)
            )
            terra::is.related(source, reach, "intersects")
          })
        )
        if (!any(reachable)) {
          next
        }
        # Step 2, trim: very large lakes (such as the Great Lakes) have hundreds of
        # thousands of vertices, and buffering cost grows with vertex count. Trim
        # the selected shapes to the enclosing rectangle of jurisdictions that use
        # this width, grown by twice the width, then buffer the trimmed copy.
        # Why the result inside the jurisdictions is unchanged: a buffer at a point
        # depends only on streams or lakes within one width of that point. The
        # trim edge lies at least two widths beyond every jurisdiction, so it
        # cannot change a buffer inside one. The extra width is a safety margin.
        sameWidthExtents <- do.call(
          rbind,
          lapply(sameWidth, function(j) { as.vector(terra::ext(tileJurisdictions[[j]])) })
        )
        trimBox <- terra::ext(
          min(sameWidthExtents[, 1]) - 2 * width,
          max(sameWidthExtents[, 2]) + 2 * width,
          min(sameWidthExtents[, 3]) - 2 * width,
          max(sameWidthExtents[, 4]) + 2 * width
        )
        trimmed <- terra::crop(polygonOnly(source[reachable, ]), trimBox)
        # Step 3, buffer once per class and width, shared by all the
        # jurisdictions in sameWidth below.
        # Buffer curves are polygon approximations: more segments cost more work,
        # while exact cell coverage later measures these constructed polygons.
        buffered <- terra::buffer(trimmed, width = width, quadsegs = 30)
        # Step 4, clip: assign the buffered area to each jurisdiction (see
        # clipToJurisdiction for why most buffers skip the precise clip).
        for (j in sameWidth) {
          piece <- clipToJurisdiction(buffered, tileJurisdictions[[j]])
          # Keep only the buffered area assigned to this jurisdiction.
          if (!is.null(piece)) pieces[[length(pieces) + 1L]] <- piece
        }
      }
    }
  }
  # Use all mapped water, regardless of policy or shoreline distance, for either mode.
  # Use the selected original lake shapes, not the trimmed copies used to buffer.
  # This keeps mapped interiors independent of jurisdiction widths and coverage.
  water <- intersectPolygons(nearLakes, tileInStudy)
  if (setLakeInteriorTo1 && !is.null(water)) {
    pieces[[length(pieces) + 1L]] <- water
  }
  # Dissolve before subtraction so overlapping buffers and lakes count only once.
  area <- unionPolygons(pieces)
  # Polygon buffers already include their lake interiors; stream buffers may overlap them too.
  if (!setLakeInteriorTo1 && !is.null(area) && !is.null(water)) {
    area <- subtractLakeInteriors(area, unionPolygons(list(water)))
  }
  area
}
