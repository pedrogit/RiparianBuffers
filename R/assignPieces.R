# Assign uncovered land pieces to neighbouring jurisdictions. Memory reporting,
# work on tile groups and coordination are kept together because they support
# the same choice based on nearby vertices and shared borders, with worker timings.

# -----------------------------------------------------------------------------
#' Report memory held in RAM by this R process
#'
#' Returns rounded bytes divided by 2^20 (MiB, labelled MB in reports), or NA
#' when package `ps` is unavailable.
# -----------------------------------------------------------------------------
residentMemoryMB <- function() {
  # Read memory use only when ps is available; otherwise report a missing value.
  if (requireNamespace("ps", quietly = TRUE)) {
    round(unname(ps::ps_memory_info()[["rss"]]) / 2^20)
  } else {
    NA_real_
  }
}

# -----------------------------------------------------------------------------
#' Find the neighbouring jurisdiction of one group of uncovered pieces
#'
#' One job for `assignPiecesToJurisdiction`: `job$k` holds the row
#' numbers (in `ctx$pieces`) of the pieces in one tile. `ctx` holds
#' `pieces`, `rows` (jurisdictions with a `.row` row number), `vertexSpacing_m`,
#' `margin` and `borderTolerance`. Returns list(k, pick, how, clock): the chosen
#' jurisdiction row and the deciding method for every piece, plus the time and
#' memory recorded per step.
#'
#' @param ctx Named list containing polygon SpatVectors `pieces` and `rows`
#'   (jurisdiction row numbers stored in `.row`), and numeric `vertexSpacing_m`,
#'   `margin` and `borderTolerance` distances. All shapes use the same map
#'   coordinate system, measured in metres.
#' @param job List with integer vector `k`, the piece row numbers in this group,
#'   counting from 1.
# -----------------------------------------------------------------------------
processPieceGroup <- function(ctx, job) {
  # Overall sequence: read this group's pieces, find nearby jurisdiction outline
  # points, choose a jurisdiction by votes, then check shared borders where needed.
  # The two functions defined below are local tools used later in this sequence;
  # defining them does not run them or restart processPieceGroup().
  # Read the shapes and distance settings shared by all groups.
  k <- job$k
  pieces <- ctx$pieces
  rows <- ctx$rows
  vertexSpacing_m <- ctx$vertexSpacing_m
  borderTolerance <- ctx$borderTolerance
  clock <- list()
  # -----------------------------------------------------------------------------
  #' Add time and record the highest observed memory use for a step
  #'
  #' Updates `clock` in the surrounding function and returns the current time
  #' from `proc.time()[["elapsed"]]`.
  #' @param name One text value naming the step in `clock`.
  #' @param since One number from `proc.time()[["elapsed"]]`, in seconds,
  #'   marking when this interval started.
  # -----------------------------------------------------------------------------
  tick <- function(name, since) {
    # Add this interval to earlier intervals and keep the largest memory reading.
    clock[[name]] <<- c(
      seconds = sum(clock[[name]][["seconds"]], proc.time()[["elapsed"]] - since),
      rssMB = max(clock[[name]][["rssMB"]], residentMemoryMB(), na.rm = TRUE)
    )
    proc.time()[["elapsed"]]
  }
  # -----------------------------------------------------------------------------
  #' Read polygon vertices and the row number each belongs to
  #'
  #' Returns a data frame with `x`, `y` and polygon row number `id`.
  #' @param g Polygon shapes accepted by `sf::st_cast`; coordinates keep
  #'   the input map units.
  # -----------------------------------------------------------------------------
  vertices <- function(g) {
    # Give every coordinate the row number of its original polygon.
    # A polygon can have several parts and holes. After conversion to
    # MULTIPOLYGON, the last coordinate-table column identifies its original row.
    # Keep that row number so each outline point can be traced back to its shape.
    xy <- sf::st_coordinates(sf::st_cast(g, "MULTIPOLYGON"))
    data.frame(x = xy[, 1], y = xy[, 2], id = xy[, ncol(xy)])
  }
  # End of the local helper definitions. Continue the main group-processing work.
  # Add vertices along long edges, then use these outline points for voting.
  pt <- pieces[k]
  pg <- sf::st_geometry(sf::st_as_sf(pt))
  # This is the first call to the local vertices() helper. Adding points keeps
  # long, sparsely mapped edges from being represented by their endpoints alone.
  pv <- vertices(sf::st_segmentize(pg, vertexSpacing_m))
  pp <- sf::st_as_sf(pv, coords = c("x", "y"), crs = sf::st_crs(pg))
  # Start with a small search area to avoid reading every jurisdiction outline.
  reach <- ctx$margin
  repeat {
    # Cut the jurisdictions to a box around this group's pieces. Widen the box
    # if necessary so its artificial edges are far from the pieces.
    t0 <- proc.time()[["elapsed"]]
    jc <- terra::crop(rows, terra::ext(pt) + reach)
    t0 <- tick("crop jurisdictions to tile", t0)
    if (nrow(jc)) {
      jg <- sf::st_geometry(sf::st_as_sf(jc))
      # Second call to vertices(): prepare jurisdiction points in the same way
      # as the piece points. This is a helper call, not a call to itself.
      jv <- vertices(sf::st_segmentize(jg, vertexSpacing_m))
      jp <- sf::st_as_sf(jv, coords = c("x", "y"), crs = sf::st_crs(jg))
      nn <- sf::st_nearest_feature(pp, jp)
      # nn pairs each piece point with its closest jurisdiction outline point.
      # For each piece, find its smallest such distance; then take the largest
      # of those distances to check whether every piece has a nearby candidate.
      gap <- as.numeric(sf::st_distance(pp, jp[nn, ], by_element = TRUE))
      worst <- max(tapply(gap, pv$id, min))
    } else {
      # No candidate in this search box: force another pass with a wider box.
      worst <- Inf
    }
    t0 <- tick("find nearest jurisdiction for each outline point", t0)
    if (worst <= reach / 2 || reach > 1e7) {
      # Stop widening once every piece has a close candidate, or the search
      # margin exceeds the safety limit. No candidates at all causes an error below.
      break
    }
    reach <- reach * 5
  }
  if (!nrow(jc)) {
    stop("No jurisdiction polygon found near uncovered land pieces.")
  }
  # Each piece vertex votes for the jurisdiction with the nearest outline vertex.
  # Choose the most votes; tied counts use the first jurisdiction in the table.
  owner <- jc$.row[jv$id[nn]]
  # Translate nearest-point positions into original jurisdiction row numbers.
  # One row in votes represents a piece; one column represents a jurisdiction.
  votes <- table(factor(pv$id, seq_along(k)), factor(owner, unique(owner)))
  pick <- as.integer(colnames(votes)[max.col(votes, ties.method = "first")])
  how <- rep("vote", length(k))
  # If votes name several jurisdictions, compare shared border lengths only
  # when at least two jurisdictions are within borderTolerance of the piece.
  multi <- which(rowSums(votes > 0) > 1L)
  if (length(multi)) {
    near <- sf::st_is_within_distance(pg[multi], jg, dist = borderTolerance)
    for (m in seq_along(multi)) {
      cand <- near[[m]]
      if (length(cand) < 2L) {
        # Keep the vote result when fewer than two jurisdictions are close
        # enough for a meaningful shared-border comparison.
        next
      }
      # Measure the piece outline inside each candidate's narrow border buffer.
      edge <- sf::st_boundary(pg[multi[m]])
      shared <- vapply(
        cand,
        function(j) {
          sum(as.numeric(sf::st_length(sf::st_intersection(
            edge,
            sf::st_buffer(jg[j], borderTolerance)
          ))))
        },
        numeric(1)
      )
      total <- tapply(shared, jc$.row[cand], sum)
      # Cropping may leave several parts belonging to one jurisdiction. Add
      # their border lengths before replacing the vote with the longest-border choice.
      pick[multi[m]] <- as.integer(names(total)[which.max(total)])
      how[multi[m]] <- "border length"
    }
  }
  # Return choices in the group's row order, together with step measurements.
  # k lets the caller put these answers back in the complete list of pieces,
  # even when workers finish their groups in a different order.
  tick("exact border length", t0)
  list(k = k, pick = pick, how = how, clock = clock)
}

# -----------------------------------------------------------------------------
#' Find the neighbouring jurisdiction of each uncovered piece
#'
#' `pieces` are the small uncovered polygons. Returns list(row, method, timing):
#' `row` is the row number of the chosen jurisdiction for each piece, `method`
#' says whether it was decided by "vote" or by "border length", and `timing`
#' gives time and memory per step. Pieces are grouped into tiles (128 km wide
#' by default), and each group is compared with jurisdictions cut to a nearby
#' box, rather than the whole map. Each point on a piece's outline picks the
#' jurisdiction owning the
#' nearest jurisdiction outline point (its "vote"); the jurisdiction picked most
#' often wins. If votes name several jurisdictions and at least two are within
#' `borderTolerance`, choose the largest border length measured using that tolerance.
#' The groups are independent, so they are spread over `workers` R processes
#' (see `runJobs`); the answer does not depend on the number of workers. In the
#' timing table the seconds are summed over all workers, so they can exceed the
#' elapsed time.
#'
#' @param pieces Polygon SpatVector of uncovered land pieces to assign, using
#'   the same map coordinate system as `jurisdiction`, measured in metres.
#' @param jurisdiction Polygon SpatVector whose row numbers, counting from 1, identify
#'   candidate jurisdictions; data columns are not needed for assignment.
#' @param tileSize One number giving tile side length in metres; default 128000
#'   (128 km). Each piece's centre determines its tile.
#' @param margin One number giving the starting search margin in metres; default
#'   2000. Multiply it by five until each piece has a nearby outline point
#'   within half the margin, or the margin exceeds 1e7 metres.
#' @param vertexSpacing_m One number giving the longest allowed edge section in
#'   metres when adding vertices to piece and jurisdiction outlines; default 1000.
#' @param borderTolerance One number giving the search and jurisdiction-buffer
#'   distance in metres for shared-border comparisons; default 1.
#' @param log One TRUE/FALSE value; default FALSE. If TRUE, report completed groups,
#'   piece counts and current memory held in RAM.
#' @param workers Positive integer number of R worker processes; default 1L
#'   runs one job at a time through `runJobs`.
#' @param workDir Folder path for worker job files; defaults to
#'   the current R session's `tempdir()`.
# -----------------------------------------------------------------------------
assignPiecesToJurisdiction <- function(
  pieces,
  jurisdiction,
  tileSize = 128000,
  margin = 2000,
  vertexSpacing_m = 1000,
  borderTolerance = 1,
  log = FALSE,
  workers = 1L,
  workDir = tempdir()
) {
  # Keep jurisdiction row numbers and group pieces by the tile containing their centre.
  t0 <- proc.time()[["elapsed"]]
  rows <- jurisdiction[, 0]
  rows$.row <- seq_len(nrow(jurisdiction))
  centres <- terra::crds(terra::centroids(pieces))
  # Grouping only controls which pieces are processed together. The complete
  # polygon, not just its centre, is used to choose its jurisdiction.
  key <- paste(floor(centres[, 1] / tileSize), floor(centres[, 2] / tileSize))
  groups <- split(seq_len(nrow(pieces)), key)
  clock <- list(
    "setup (centroids, tile keys)" = c(
      seconds = proc.time()[["elapsed"]] - t0,
      rssMB = residentMemoryMB()
    )
  )
  # Reserve a choice and method for every piece before starting the worker jobs.
  row <- rep(NA_integer_, nrow(pieces))
  method <- rep(NA_character_, nrow(pieces))
  done <- 0L
  # Send independent groups to workers and collect their answers in original row order.
  runJobs(
    jobs = lapply(groups, function(k) list(k = k)),
    run = processPieceGroup,
    ctx = list(
      pieces = pieces,
      rows = rows,
      vertexSpacing_m = vertexSpacing_m,
      margin = margin,
      borderTolerance = borderTolerance
    ),
    helpers = "residentMemoryMB",
    workers = workers,
    tmpDir = workDir,
    what = "piece group",
    onResult = function(i, res) {
      # Combine group choices, summed worker times and largest memory readings.
      # Write into the original piece positions rather than appending in finish order.
      row[res$k] <<- res$pick
      method[res$k] <<- res$how
      for (name in names(res$clock)) {
        old <- clock[[name]]
        clock[[name]] <<- c(
          seconds = sum(old[["seconds"]], res$clock[[name]][["seconds"]]),
          rssMB = max(old[["rssMB"]], res$clock[[name]][["rssMB"]], na.rm = TRUE)
        )
      }
      done <<- done + 1L
      if (log) {
        message(
          "tile ",
          done,
          "/",
          length(groups),
          ": ",
          length(res$k),
          " pieces, rss ",
          residentMemoryMB(),
          " MB"
        )
      }
    }
  )
  # Put the step measurements in a table alongside the completed assignments.
  timing <- data.frame(
    component = names(clock),
    seconds = vapply(clock, function(x) x[["seconds"]], numeric(1)),
    peak_rss_MB = vapply(clock, function(x) x[["rssMB"]], numeric(1)),
    row.names = NULL
  )
  list(row = row, method = method, timing = timing)
}
