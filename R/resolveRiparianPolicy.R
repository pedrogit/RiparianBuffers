# Match policies to jurisdictions: resolveRiparianPolicy checks the table,
# converts jurisdiction names to codes, and copies default widths where needed.
# These steps stay together so buffer-building functions receive widths for each
# code and a record of every use of defaults, rather than unreported replacements.

# -----------------------------------------------------------------------------
#' Attach a policy key to each jurisdiction and fill in missing policies
#'
#' `policy` is a table with a `jurisdiction` column and four widths in metres
#' (small/large stream, small/large lake), including one "default" row.
#' `jurisdiction` is a polygon vector with a recognised name or code column.
#' Province names (for example "Ontario", "Québec") are translated to codes
#' (ON, QC). Jurisdictions without a policy row get a copy of the default row
#' under their own code, and are listed in `diagnostics`. Returns list(policy,
#' jurisdiction, diagnostics); the `jurisdiction` copy gains `jurisdiction_code`.
#'
#' @param policy Required data.frame containing jurisdiction and numeric
#'   small_stream, large_stream, small_lake, and large_lake columns in metres.
#'   Widths must be finite and nonnegative; keys, after removing outer spaces and
#'   using consistent letter case, must be nonempty, non-missing, and unique,
#'   with exactly one default row. Other
#'   columns are discarded from the returned table; the input is unchanged.
#'
#' @param jurisdiction Required polygon SpatVector with a nonempty, non-missing
#'   name/code column. The first available of jurisdiction_code, jurisdiction,
#'   NAME_En, NAME_EN, name_en, name, NAME, postal, or postal_code is used.
#'   Recognised province names are mapped to codes; unmatched codes retain their
#'   original codes and receive default widths. The returned vector gains or replaces
#'   jurisdiction_code; no geometry validation or projection is performed here.
# -----------------------------------------------------------------------------
resolveRiparianPolicy <- function(policy, jurisdiction) {
  # Overall sequence: validate and standardise policy rows, translate each
  # polygon's label to a key, then add and report default rows for missing keys.
  # Returned polygon codes and policy keys can then be matched by buffer builders.
  # Require a jurisdiction key and widths in metres for small/large streams and lakes.
  fields <- c("small_stream", "large_stream", "small_lake", "large_lake")
  required <- c("jurisdiction", fields)
  if (!is.data.frame(policy) || !all(required %in% names(policy))) {
    stop(
      "riparianBufferPolicy must be a data.frame with columns: ",
      paste(required, collapse = ", ")
    )
  }
  # Copy the required columns and standardise spaces and letter case in the keys.
  policy <- as.data.frame(policy[, required], stringsAsFactors = FALSE)
  policy$jurisdiction <- trimws(as.character(policy$jurisdiction))
  policy$jurisdiction[tolower(policy$jurisdiction) == "default"] <- "default"
  policy$jurisdiction[policy$jurisdiction != "default"] <-
    toupper(policy$jurisdiction[policy$jurisdiction != "default"])
  # Duplicate or missing keys would make policy matching ambiguous.
  # This check happens after normalisation, so keys differing only in case or
  # surrounding spaces cannot accidentally select different policy rows.
  if (
    anyNA(policy$jurisdiction) ||
      any(!nzchar(policy$jurisdiction)) ||
      anyDuplicated(policy$jurisdiction)
  ) {
    stop("Policy jurisdiction keys must be nonempty, non-missing and unique.")
  }
  # Require default widths for jurisdictions not listed in the table.
  if (!"default" %in% policy$jurisdiction) {
    stop("Policy must contain one default row.")
  }
  # Width zero is valid; negative, missing or infinite distances are not.
  for (field in fields) {
    if (
      !is.numeric(policy[[field]]) ||
        any(!is.finite(policy[[field]])) ||
        any(policy[[field]] < 0)
    ) {
      stop("Policy ", field, " must contain finite nonnegative numeric widths in metres.")
    }
  }
  # Use the first recognised jurisdiction code or name column, not raster IDs.
  # The order in this list is the preference order when several columns exist;
  # the selected labels are used for every polygon in the supplied vector.
  key <- intersect(
    c(
      "jurisdiction_code",
      "jurisdiction",
      "NAME_En",
      "NAME_EN",
      "name_en",
      "name",
      "NAME",
      "postal",
      "postal_code"
    ),
    names(jurisdiction)
  )
  if (!length(key)) {
    stop(
      "jurisdiction requires jurisdiction_code, jurisdiction, NAME_En or a recognized name field."
    )
  }
  # Keep original jurisdiction labels to report which ones use default widths.
  original <- trimws(as.character(jurisdiction[[key[1]]][, 1]))
  if (anyNA(original) || any(!nzchar(original))) {
    stop("jurisdiction names/codes must not be missing or empty.")
  }
  # Translate recognized province names, including accented Quebec, to CSV keys.
  mapping <- c(
    "Ontario" = "ON",
    "Quebec" = "QC",
    "Qu\u00e9bec" = "QC",
    "New Brunswick" = "NB",
    "Nova Scotia" = "NS",
    "Prince Edward Island" = "PE",
    "Newfoundland and Labrador" = "NL"
  )
  # Keep supplied codes and replace recognised names with the matching codes.
  # Name matching ignores case, while an unrecognised label becomes an uppercase
  # key. The special default label remains lowercase to match the policy row.
  code <- toupper(original)
  mapped <- match(tolower(original), tolower(names(mapping)))
  code[!is.na(mapped)] <- unname(mapping[mapped[!is.na(mapped)]])
  code[tolower(original) == "default"] <- "default"
  # Record jurisdictions without a matching policy before copying default widths.
  # Keep the original label alongside its requested key, so users can see which
  # input names relied on analytical defaults even after rows are added below.
  fallback <- !code %in% policy$jurisdiction
  diagnostics <- unique(data.frame(
    jurisdiction = original[fallback],
    requested_code = code[fallback],
    policy_used = rep("default", sum(fallback)),
    stringsAsFactors = FALSE
  ))
  # Add a default-width row under each unmatched code so buffer builders can
  # match jurisdiction_code directly without losing jurisdiction names.
  # Repeated polygons with the same missing key need only one new policy row;
  # existing matching rows and the original default row remain unchanged.
  for (missingCode in unique(code[fallback])) {
    row <- policy[policy$jurisdiction == "default", , drop = FALSE]
    row$jurisdiction <- missingCode
    policy <- rbind(policy, row)
  }
  # Add the matching codes to the local polygon copy returned to the caller.
  jurisdiction$jurisdiction_code <- code
  # Make analytical defaults visible rather than silently treating them as legal policy.
  if (nrow(diagnostics)) {
    message(
      "Default analytical policy used for: ",
      paste(diagnostics$jurisdiction, collapse = ", ")
    )
  }
  # Return the expanded policy, polygons with codes, and record of defaults together.
  list(policy = policy, jurisdiction = jurisdiction, diagnostics = diagnostics)
}
