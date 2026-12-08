# RiparianBuffers

A **riparian buffer** is a strip of land alongside a stream or lake where
vegetation is retained or activities are restricted to help protect water
quality, shorelines and habitat. Here, that strip is represented by a band of
a specified width drawn around mapped streams and lakes.

`RiparianBuffers` is a SpaDES module that calculates **the fraction of each
raster cell covered by these bands, optionally including lake interiors**.
It returns a single-layer raster, `sim$Riparian$riparianFraction`, aligned
with the supplied target raster grid (`targetRasterGrid`). The module does
not change its inputs.

The `riparianBufferPolicy` table sets separate widths for small and large
streams and lakes in each province or state. Each part of a buffer uses the
width of the jurisdiction it falls in, even when the waterbody is across the
border. Supply your own policy table when different widths are needed.

Overlapping areas are counted only once: if two
buffers cover 10 hectares each and share 3 hectares, their combined covered
area is 17 hectares, not 20. The same rule applies where stream buffers overlap
lake buffers or included lake interiors.

By default the supplied study area is used. Set the
`clipStudyAreaToJurisdiction` parameter to `TRUE` to restrict the module's effective study
area to its intersection with the union of the original validated jurisdictions.
This changes the area reported, not the input `studyArea` or `targetRasterGrid`.

## Contents

1. [Some definitions](#some-definitions)
2. [How to interpret the coverage fraction in each raster cell](#how-to-interpret-the-coverage-fraction-in-each-raster-cell)
3. [Inputs](#inputs)
4. [How it works](#how-it-works)
5. [Outputs](#outputs)
6. [Using it in a simulation](#using-it-in-a-simulation)
7. [Validation and resource limits](#validation-and-resource-limits)

## Some definitions

| Word | Definition |
|---|---|
| Study area | The region you want results for (a polygon). |
| Target raster grid | The grid of square cells the result is reported on. |
| jurisdiction | A province or state. Each one has its own buffer widths. |
| Buffer | A band drawn around a stream or lake, a set distance wide. |
| River/lake buffer area | The selected lake interiors and buffer area together, with overlaps counted once. |
| Fraction | The part of one grid cell covered by the river/lake buffer area, from 0 to 1. |
| Margin | A strip around the study area, as wide as the widest buffer, so features just outside it still count. |
| Tile | A block of grid cells (128 x 128 by default) processed one at a time. |
| Fringe | A tiny piece of land that no jurisdiction polygon covers, usually along a coast. |

## How to interpret the coverage fraction in each raster cell

Each value in the final `riparianFraction` raster is the area covered by riparian buffers inside a cell and the study
area, divided by the **full area of that cell**. A value of `0.25` means that
25% of the cell is covered; `0` means none is covered, and `1` means the whole
cell is covered. Overlapping buffers contribute their shared area only once.

What counts as covered depends on the `setLakeInteriorTo1` parameter:

| Setting | Area counted inside each cell |
|---|---|
| `TRUE` (default) | Stream and lake buffers, plus mapped lake interiors. A cell entirely inside a lake and the study area has a value of `1`. |
| `FALSE` | Stream and lake buffers with all mapped lake interiors removed, including places where stream buffers cross lakes. Buffers outside the lake shoreline remain. A cell entirely inside a lake and the study area has a value of `0`. |

This setting changes the area counted, not whole cells that touch a lake. A
cell containing both lake water and buffered land can still have a positive
value when lake interiors are excluded. Neither setting divides by the area
of dry land alone. Streams are represented by lines, so the module does not
add a separate river water surface.

For example, consider a 100-hectare cell entirely inside the study area, with
10 hectares of buffered land outside lakes and 5 hectares of mapped lake water.
The fraction is `(10 + 5) / 100 = 0.15` with lake interiors included, or
`10 / 100 = 0.10` with lake interiors excluded.

![From streams and lakes to cell fractions, with lake interiors included](docs/fig_coverage.png)

At the study-area boundary, only covered area **inside the study area** counts,
but the divisor is still the full cell area. For example, if 40 hectares of a
100-hectare cell lie inside the study area and all 40 are covered, its value is
`0.40`, not `1`. Cells with no area inside the study boundary are set to `NA`, meaning
outside the analysis—not zero coverage.

![Cells at the study-area edge](docs/fig_study_edge.png)

With the `clipStudyAreaToJurisdiction` parameter set to `TRUE`, these rules apply to the working copy
of the study area clipped to jurisdiction coverage. Uncovered land and water
are left out, even when lake interiors are included. The target raster grid
does not change; cells outside the clipped boundary become `NA`.

The fractions are calculated from polygon–cell overlaps in the target raster
grid's projected coordinate system, with a numerical tolerance of `1e-6`.
They are not corrected for map-projection distortion. Their accuracy also
depends on the input mapping and chosen buffer widths: the values do not
establish that those inputs are complete or legally correct, or identify
which land is harvestable.

## Inputs

### Data inputs

Everything the module reads from the `simList`. Only `studyArea` and
`targetRasterGrid` (the target raster grid) must be supplied.

| Input | Required | Type | What it is | If missing |
|---|---|---|---|---|
| `studyArea` | **Yes** | `SpatVector` or `sf` polygons, projected CRS in metres | The region to compute. | Stops with an error. |
| `targetRasterGrid` | Practically yes | single-layer `SpatRaster`, same CRS as `studyArea`, extent covering it | The target raster grid: the grid of cells the result is reported on. A supplied raster is used as is and never modified. | A 240 m grid over `studyArea` is built, only if no other module promises one. |
| `jurisdiction` | No | `SpatVector` or `sf` polygons | Provinces or states. Must carry a name or code column (`jurisdiction_code`, `jurisdiction`, `NAME_En`, `name`, `postal`, ...). Must not overlap; by default, must cover all non-lake land of the study area apart from small fringes (see below). | North American political divisions 2021 v3 is downloaded. |
| `riparianBufferPolicy` | No | `data.frame` | Buffer widths in metres per jurisdiction (columns below). Needs one `default` row. | The bundled `data/riparianBufferPolicy.csv` is used. |
| `hydrologyStreams` | No | `SpatVector` or `sf` lines | Stream lines with `ORD_STRA` (Strahler order) or a `hydro_class` column. | HydroRIVERS North America is downloaded. |
| `hydrologyLakes` | No | `SpatVector` or `sf` polygons | Lake polygons with `Lake_area` (km2) or a `hydro_class` column. | Global HydroLAKES is downloaded. |

An empty spatial layer (`SpatVector` or `sf`) with a valid CRS counts as
"supplied": for example, an empty `hydrologyStreams` layer means "no streams"
and does not trigger a download. If another module promises one of these inputs but has
not produced it by `init`, the module stops instead of downloading a competing
copy.

### Policy table (`riparianBufferPolicy`)

The policy table defines how wide the riparian buffers should be for small and
large streams and lakes in each jurisdiction. Supply it as a `data.frame` through
the `riparianBufferPolicy` input to choose the widths for a run; otherwise, the module uses
the bundled table shown below. Where a buffer crosses a jurisdiction boundary,
each part uses the widths of the jurisdiction it falls within, not necessarily
the jurisdiction containing the stream or lake.

One row per jurisdiction, all widths in metres. Column names are fixed.

| Column | Description |
|---|---|
| `jurisdiction` | Code such as `ON`, or `default`. Province names are translated to codes. |
| `small_stream` | Width around streams of Strahler order below 4. |
| `large_stream` | Width around streams of Strahler order 4 or more. |
| `small_lake` | Width around lakes with `Lake_area` below 1 km2. |
| `large_lake` | Width around lakes with `Lake_area` of 1 km2 or more. |

The bundled table holds simplified analytical assumptions, **not legal
US/Canadian policy**:

| `jurisdiction` | `small_stream` | `large_stream` | `small_lake` | `large_lake` |
|---|---|---|---|---|
| `default` | 30 | 50 | 30 | 50 |
| `ON` | 30 | 50 | 30 | 50 |
| `QC` | 20 | 40 | 20 | 40 |
| `NB` | 30 | 50 | 30 | 50 |
| `NS` | 30 | 50 | 30 | 50 |
| `PE` | 30 | 50 | 30 | 50 |
| `NL` | 30 | 50 | 30 | 50 |

A jurisdiction with no row uses the `default` row. Each such case is reported in
the `policyFallback` output object. A width of 0 means no buffer for that class.

### Module Parameters

| Parameter | Default | Description |
|---|---|---|
| `setLakeInteriorTo1` | `TRUE` | Logical. Include lake interiors in the union when `TRUE`; when `FALSE`, remove all mapped lake interiors from the combined buffers, retaining exterior shoreline buffers. |
| `clipStudyAreaToJurisdiction` | `FALSE` | Must be either `TRUE` or `FALSE`. If `TRUE`, use the intersection of the study area and the union of original validated jurisdictions; bypass fringe assignment and gap filling. No positive-area intersection is an error. |
| `tileCells` | `128` | Number of target raster grid cells along each side of a processing tile (e.g. `128` means up to 128 × 128 cells). Tiles divide the study area into smaller sections so buffers and cell coverage can be calculated without processing the whole area at once, and separate tiles can be processed in parallel. This setting does not change the raster cell size or buffer widths. Larger tiles need more memory. |
| `fringeMaxArea_km2` | `50` | Land areas within the study area not covered by any jurisdiction polygon, excluding mapped lakes, take a neighbouring jurisdiction's policy if each connected area is smaller than this limit in km2; an area at or above the limit stops the run. `0` disables assignment and stops the run if any non-lake land lacks jurisdiction coverage, apart from numerical tolerance. When `clipStudyAreaToJurisdiction = TRUE`, areas outside jurisdiction coverage are excluded from the analysis instead, so this assignment and gap check are skipped; the parameter must still be a single finite number greater than or equal to zero. |
| `exportVectorBuffer` | `FALSE` | `TRUE` also writes the river/lake buffer area vector layer as a GeoPackage (`riparian_buffers.gpkg`); the raster is unchanged. When enabled, `resume = TRUE` is ignored: the buffer and lake polygons calculated for each tile are not saved for reuse after a failure, so rerunning an interrupted run processes all tiles again rather than skipping completed tiles. |
| `jurisdictionMargin_m` | `100000` | Jurisdiction polygons are cropped to the study extent plus this margin (by default 100km) before correcting invalid polygon geometry, such as self-intersecting boundaries. This correction does not fill gaps between jurisdictions or verify boundary accuracy. Too small a margin can create artificial uncovered land with the `clipStudyAreaToJurisdiction` parameter set to `FALSE` or exclude area with the parameter set to `TRUE`. |
| `workers` | `4` | Number of R processes used for the fringe assignment and processing the tiles. `1` runs everything in the main process. Changing the number of workers should not change the coverage fractions in the final raster (`riparian_fraction.tif`, returned as `Riparian$riparianFraction`), apart from possible numerical rounding differences. Each worker holds its own copy of the prepared inputs, so memory grows with the number of workers. |
| `resume` | `TRUE` | Save each processed raster tile in the scratch folder so a rerun after a failure skips it. Ignored, with a message, when `exportVectorBuffer` is `TRUE`. |

### Folders and packages

| Item | Where |
|---|---|
| Downloaded and cached input data sources | `inputPath/RiparianBuffers/` |
| Result files | `outputPath/RiparianBuffers/` |
| Temporary files | `scratchPath/RiparianBuffers/` (inside the output folder if no scratch path is set) |
| Packages | `SpaDES.core`, `terra`, `sf`, `exactextractr` |

Downloads are large, need internet access and disk space, and are cached for
reuse. A failed download or validation stops with the input data source's name, its URL and
the local folder.

### How streams and lakes are classified

| Feature | Rule | Class |
|---|---|---|
| Stream | `ORD_STRA` below 4 | `small_stream` |
| Stream | `ORD_STRA` 4 or more | `large_stream` |
| Lake | whole-lake `Lake_area` below 1 km2 | `small_lake` |
| Lake | whole-lake `Lake_area` 1 km2 or more | `large_lake` |

Attributes are checked, not invented: a missing, negative or conflicting value
stops the run.

## How it works

The module runs once, in the SpaDES `init` event. The work is done by the
functions in `R/`. This section explains the idea first, with drawings, then
shows how the functions are organised.

### The four main stages

| Stage | Main function | In plain words |
|---|---|---|
| 1. Input check | `riparianBuffersInit` | Check that the study area, grid and parameters make sense. |
| 2. Preparation | `prepareRiparianInputs` | Load stream lines, lake polygons and jurisdiction polygons; correct invalid geometry and classify streams and lakes by size. Check jurisdiction coverage and assign small uncovered land areas to neighbours by default, or clip the study area to jurisdiction coverage when requested. |
| 3. River/lake buffer area | `buildLakeBufferArea` | For one tile, draw and merge the buffers, then include or exclude lake interiors as configured. |
| 4. Fractions and output | `fractionalCoverage` | Measure how much of each raster cell the river/lake buffer area covers, and write the files. |

### Some detailed steps: How are things processed

The following explanations describe selected parts of the workflow, rather than
an additional sequence of stages.

#### Take only the data that can matter (the margin)

Reading a continent's worth of streams and lakes would be slow and wasteful.
The module draws a box around the study area, makes it bigger by the widest
buffer width, and keeps only features that touch that larger box (the margin).
Features are kept **whole**: a stream that crosses the edge of the margin is not trimmed
there, so no artificial endpoints are created.

![The margin](docs/fig_margin.png)

Functions used: `readRiparianMargin`, `selectRiparianMargin`.

#### The buffer width depends on where the buffer lands

Each jurisdiction has its own widths. A stream that crosses a border does not
get one width for its whole length: the part that lands in jurisdiction A is
buffered with A's width, and the part that lands in B with B's width. So the
width is chosen by the jurisdiction **the buffer lands in**, not by the one the
stream itself lies in.

![Width by jurisdiction](docs/fig_jurisdiction_width.png)

Functions used: `resolveRiparianPolicy`, `classifyHydrology`.

#### Small land areas not covered by any jurisdiction (fringes)

With the **`clipStudyAreaToJurisdiction` parameter set to `TRUE`**, the module keeps only the parts
of the input study area covered by at least one jurisdiction. Uncovered land
and water are clipped and hence do not have to be assigned to a neighbour: the fringe assignment and gap
filling steps are skipped, and the `fringeMaxArea_km2` parameter is ignored. The run stops with an
error if the remaining study area is 0 m²; touching a jurisdiction only along a border
or at a point is not enough to produce a positive area.

With the **`clipStudyAreaToJurisdiction` parameter set to `FALSE`** (the default), the module keeps
the input study area unchanged. It checks for land not covered by a jurisdiction,
excluding lakes from this gap check. Each uncovered land piece smaller than the
limit set by the `fringeMaxArea_km2` parameter is assigned to a neighbouring jurisdiction; a piece at or
above that limit stops the run with an error. Setting the limit to 0 disables
fringe assignment and requires all non-lake land to be covered, apart from
numerical tolerance.

**In both modes**, the module first checks the supplied jurisdiction polygons
for overlaps within the input study area. Sharing a border is allowed. The run
stops if the overlap area exceeds the larger of 0.000001 m² and one
ten-billionth of the summed jurisdiction areas inside the study boundary. This
tolerance allows for numerical rounding errors, not conflicting boundaries.

The rest of this section describes fringe assignment when the **`clipStudyAreaToJurisdiction` parameter is set to `FALSE`**.

Jurisdiction outlines rarely match coastlines exactly, leaving thin slivers of
land with no jurisdiction. Those slivers are named fringes. For each fringe below the limit set by the `fringeMaxArea_km2` parameter, the
neighbouring jurisdiction whose policy it receives is chosen like this:

1. If it touches one jurisdiction, that one is used.
2. If it touches several, the one sharing the **longest border** wins.
3. If it touches none, the nearest one is used.

The limit prevents large gaps, such as a missing province, from silently receiving
a neighbouring jurisdiction's buffer rules. Pieces at or above the limit stop the run so the input
boundaries can be checked; smaller pieces are not guaranteed to be harmless, so
choose the limit to reflect the accuracy of the boundary data.

![Coastal and inland fringe examples and assignment rules when clipping is FALSE](docs/fig_fringe.png)

**Fringe detection and assignment when clipping is FALSE**

```mermaid
%%{init: {"themeVariables": {"fontSize": "24px"}, "flowchart": {"wrappingWidth": 450, "padding": 10}}}%%
flowchart TD
    A["Start with the jurisdiction boundaries, study area and mapped lakes"] --> O["Check that jurisdiction polygons do not cover the same area inside the study boundary; stop with an error if they overlap beyond tolerance"]
    O --> B["Find land inside the study area that no jurisdiction covers; exclude mapped lake interiors from this check"]
    B --> C{"Does any uncovered land piece have an area at or above the limit set by the fringeMaxArea_km2 parameter?"}
    C -- Yes --> X["Stop with an error so the input boundaries can be checked; do not silently assign a large missing area to a neighbour"]
    C -- No --> D["Group the small uncovered pieces into 128 km tiles so each search uses only nearby jurisdiction boundaries"]
    D --> E["For each point along a piece's outline, find the nearest jurisdiction"]
    E --> G{"Does the uncovered piece share a border with more than one jurisdiction?"}
    G -- Yes --> H["Assign the piece to the jurisdiction with the longest shared border"]
    G -- No --> I["Assign the piece to the jurisdiction selected most often by the outline points; this also handles isolated pieces"]
    H --> J["Add the assigned pieces to the jurisdiction boundaries so they receive that jurisdiction's buffer rules; mark them as fringe_assigned for reporting"]
    I --> J
```

Jurisdiction boundaries can contain millions of points. Comparing every uncovered
land piece with all of those boundaries exhausted the available memory in a
large-area run. To reduce memory use, the module groups the pieces into tiles
and searches only nearby jurisdiction boundaries for each group. It checks for
overlapping jurisdictions before assigning the pieces, avoiding an expensive
repeat check after the extra shapes have been added. The number of assigned
pieces, their combined area and the area of the largest piece are reported in a
message and stored in `Riparian$fringeAssigned`.

Functions used: `validateJurisdictionOverlap`, `assignFringeToNeighbour`,
`assignPiecesToJurisdiction`, `uncoveredNonLakeLand`, `nonLakeLandArea`,
`validateJurisdictionGap`, `validateJurisdictionCoverage`.

#### Preparation, end to end

```mermaid
%%{init: {"themeVariables": {"fontSize": "24px"}, "flowchart": {"wrappingWidth": 450, "padding": 10}}}%%
flowchart TD
    S["Start with the study boundary and the grid for the output raster"] --> V1["Repair invalid boundary shapes and check their coordinate reference system"]
    V1 --> V2["Check that coordinates use metres and that the grid has the required resolution, extent and coordinate system"]
    P["Read the buffer-policy table supplied by the user, or use the table bundled with the module"] --> W["Find the widest buffer in the policy table; use that distance to expand the data-selection area"]
    V2 --> W
    W --> J["Load jurisdiction boundaries from supplied files, or obtain them from the configured input data source"]
    W --> HS["Load streams and lakes from supplied files, or obtain them from the configured input data sources"]
    J --> R["Match jurisdiction names to policy codes and apply the configured fallback rules where needed"]
    HS --> C["Classify streams and lakes as small or large to select the appropriate buffer widths"]
    R --> K["Check the supplied jurisdiction boundaries for overlaps inside the study area; stop if they exceed tolerance"]
    C --> K
    K --> Q{"Is the clipStudyAreaToJurisdiction parameter set to TRUE?"}
    Q -- FALSE --> F["Keep the original study area and assign uncovered land pieces below the size limit to a neighbour; stop for larger pieces. A limit of zero requires existing non-lake land coverage, apart from numerical tolerance."]
    Q -- TRUE --> I["Keep only study-area land and water covered by a jurisdiction; skip fringe assignment and stop if no area remains"]
    F --> O["Pass the prepared study boundary, jurisdiction boundaries, buffer policies, streams and lakes to tile processing"]
    I --> O
```

Missing input data sources are obtained by the `obtainRiparianSource()` function.
The `riparianSource()` function names the three datasets. The `validateShapefile()`
function and the `zipShapefileProblem()` function check cached and downloaded files
before they are trusted.

#### Produce the raster one tile at a time

The grid can have millions of cells, so it is split into square tiles with the
number of cells along each side set by the `tileCells` parameter. Tiles do not
depend on each other, so the `workers` parameter sets the number of separate R
processes computing them at the same time, while the main process writes the
raster one row of tiles at a time, in order. Tiles outside the study area are
skipped. A tile still uses features that start just outside it, because a nearby
stream's buffer reaches into the tile.

If a tile fails, the error names the tile, its row and column and its extent, so
it can be rerun alone. With the `resume` parameter set to `TRUE`, each finished tile is also saved in
`<scratch>/RiparianBuffers/riparian_progress`. Running again with the same
inputs and code skips those tiles; if anything that affects the result has
changed, the saved tiles are discarded and the run starts over. The folder is
deleted once the final files are written. The resume fingerprint explicitly
includes the `clipStudyAreaToJurisdiction` parameter; changing it invalidates saved tiles.

![Tiles](docs/fig_tiles.png)

**Calculate cell coverage and write the output, one tile at a time**

```mermaid
%%{init: {"themeVariables": {"fontSize": "24px"}, "flowchart": {"wrappingWidth": 450, "padding": 10}}}%%
flowchart TD
    T["Take the next tile from the output grid"] --> Q{"Does the tile touch the study area?"}
    Q -- No --> N["Mark every cell in this tile as missing data, or NA"]
    Q -- Yes --> B["Build the combined river/lake buffer area inside the tile, including or excluding lake interiors as configured"]
    B --> X["Measure the fraction of each raster cell covered by the combined area, using exact area extraction"]
    X --> M["Mark cells outside the study area as missing data, or NA"]
    M --> W["Write completed tiles to the raster one row of tiles at a time, in grid order"]
    B --> V["If vector output was requested, also save the combined river/lake buffer shapes to a GeoPackage"]
    N --> W
    W --> P["After the last tile, copy the finished files to the output folder without overwriting existing files"]
```

Functions used: `fractionalCoverage`, `exactTileFractions`.

#### Build buffers and apply jurisdiction rules within each tile

For each tile, the `buildLakeBufferArea()` function creates the **river/lake buffer area** used
to calculate cell coverage. This is the combined riparian buffer area, with
mapped lake interiors either included or removed according to the
`setLakeInteriorTo1` parameter. The result is limited to the part of the tile inside the
effective study area. The module then measures the fraction of each raster cell
covered by that result (see “Produce the raster one tile at a time”).

Buffer widths follow the rules of the jurisdiction the buffer **lands in**, not
necessarily the jurisdiction containing the stream or lake. In this section, a
“jurisdiction polygon” means one piece of a jurisdiction boundary, trimmed to
the tile and study area. A province can have several such pieces, including
small uncovered land areas added during fringe assignment. These pieces retain
the same province's buffer policy; they are not separate administrative areas.

Building buffers can be expensive because detailed stream lines and lake
outlines contain many vertexes. The steps below reduce the number of
features and points processed, and reuse buffers wherever the same width applies.

Before the four steps, the function sets up the tile:

- **The tile, limited to the study area.** The tile's box, clipped to the study
  area, so nothing outside the study area is counted.
- **The jurisdictions in the tile.** The jurisdictions that touch the tile,
  each trimmed to the tile. Each one is matched to its row of the policy table.
- **Nearby streams and lakes.** All streams and lakes that touch the tile's box
  grown by the widest width in the policy. Anything farther away cannot reach
  the tile.

The module works through four classes: small streams, large streams, small
lakes and large lakes. For each class, it groups jurisdiction polygons by their
required buffer width and performs the following four steps for each positive
width. A width of zero contributes no buffer and is skipped.

![The four steps inside one tile](docs/fig_tile_steps.png)

1. **Select features that could matter.** Keep streams and lakes that touch a
   box around at least one jurisdiction polygon using this width, expanded by
   one buffer width. Features outside all these boxes cannot contribute to those
   jurisdictions and are not buffered (grey in the diagram). This quick check
   may keep some unnecessary features, but does not discard features whose
   buffers could reach the receiving area.
2. **Trim working copies before buffering.** Cut the selected features to a box
   around the relevant jurisdiction polygons, expanded by **twice the buffer
   width** (red dashed line). The original input data sources are unchanged.
   This removes distant parts of detailed features, such as a large lake whose
   shoreline is only partly near the tile. Cutting creates artificial edges,
   but the two-width margin keeps those edges and their buffers outside the
   receiving jurisdiction polygons. The extra width is a safety margin.
3. **Build one shared buffer for this width.** Buffer the trimmed features once,
   then reuse the result for every jurisdiction polygon requiring that width
   for this class. For example, several pieces of the same province do not each
   need a separate buffer calculation. Jurisdictions with different widths use
   separately calculated buffers.
4. **Keep the part belonging to each jurisdiction.** Retain only the buffer
   area inside each receiving jurisdiction polygon. This applies the local
   policy: jurisdiction A keeps the result made with A's width, and jurisdiction
   B keeps the result made with B's width. Buffers already wholly inside a
   receiving polygon are kept unchanged; only those crossing its boundary need
   a precise intersection calculation, which can be costly for detailed borders.

**Build the river/lake buffer area inside one tile**

```mermaid
%%{init: {"themeVariables": {"fontSize": "24px"}, "flowchart": {"wrappingWidth": 450, "padding": 10}}}%%
flowchart TD
    A["Keep only the part of the tile inside the study area"] --> B["Find jurisdiction polygons that touch this tile"]
    A --> H["Find streams and lakes within the tile or within the widest buffer distance outside it"]
    B --> D["Trim each selected jurisdiction polygon to the tile and look up its buffer policy"]
    D --> L["Repeat the following steps for each stream or lake size class and each distinct buffer width used for that class"]
    H --> L
    L --> S["1. Select only streams and lakes whose buffers could reach a jurisdiction that uses this width"]
    S --> CU["2. Trim working copies of those features to a box around the relevant jurisdictions, expanded by twice the buffer width"]
    CU --> BU["3. Create the buffers once at this width and share the result among all jurisdictions that use the same width"]
    BU --> CL["4. Keep each jurisdiction's part of the buffers; precisely trim only buffers that cross its boundary"]
    CL --> U["After all classes and widths are processed, merge the buffer pieces so overlapping areas count only once"]
    H --> LW["Identify the mapped lake interiors within the tile and the effective study area"]
    U --> Q{"Is the setLakeInteriorTo1 parameter set to TRUE?"}
    LW --> Q
    Q -- TRUE --> Z["Combine the mapped lake interiors with the buffers, counting any overlaps only once"]
    Q -- FALSE --> X["Remove all mapped lake interiors from the combined buffers; keep the buffer areas outside the mapped lakes"]
```

After all classes and widths are processed, the module merges the buffer pieces
so overlapping areas count only once. With the `setLakeInteriorTo1` parameter set to `TRUE`, it adds
all mapped lake interiors within the tile and effective study area, even where
the lake-buffer width is zero. When the `clipStudyAreaToJurisdiction` parameter is set to `FALSE`, this
can include lake water outside jurisdiction coverage. When this parameter is set to
`TRUE`, that uncovered water is outside the effective study area and is excluded.
With the `setLakeInteriorTo1` parameter set to `FALSE`, the module instead removes all mapped lake
interiors from the combined buffers, including any stream buffers over lake
water. Buffer areas outside the mapped lakes remain.

Functions used: `buildLakeBufferArea`, `clipToJurisdiction`, `selectIntersecting`,
`intersectPolygons`, `unionPolygons`, `polygonOnly`.

### Function map

| File | Functions | Role |
|---|---|---|
| `RiparianBuffers.R` | module definition | Parameters, inputs, outputs. |
| `riparianBuffersInit.R` | `riparianBuffersInit` | Stage 1; calls stages 2 and 4; stores `Riparian`. |
| `prepareRiparianInputs.R` | `prepareRiparianInputs`, `obtainRiparianSource`, `riparianSource`, `validateShapefile`, `zipShapefileProblem`, `readRiparianMargin`, `selectRiparianMargin` | Stage 2: obtain, read and select inputs. |
| `validateRiparianInputs.R` | `validateVector`, `validateMetreCRS`, `validateTargetRasterGrid`, `classifyHydrology` | Stage 2: validation and classes. |
| `validateRiparianInputs.R` | `uncoveredNonLakeLand`, `assignFringeToNeighbour`, `nonLakeLandArea`, `validateJurisdictionOverlap`, `validateJurisdictionGap`, `validateJurisdictionCoverage` | Fringes and the jurisdiction check. |
| `resolveRiparianPolicy.R` | `resolveRiparianPolicy` | Maps jurisdictions to policy rows, with default fallback. |
| `buildLakeBufferArea.R` | `buildLakeBufferArea`, `clipToJurisdiction`, `selectIntersecting`, `intersectPolygons`, `unionPolygons`, `polygonOnly` | Stage 3: the river/lake buffer area of a tile. |
| `fractionalCoverage.R` | `fractionalCoverage`, `exactTileFractions` | Stage 4: processing the tiles, cell fractions, writing the files. |

The pictures are drawn by `scripts/make_readme_figures.R` from invented shapes
(nothing there reads real data) and saved in `docs/`.

### Precision notes

- Buffer edges are polygons with 30 segments per quarter circle, not ideal
  arcs. Exact coverage applies to those polygons.
- The tolerance for comparing results is an absolute difference of **1e-6** in
  the fraction (about 1 m2 in a 1000 m cell). It is recorded as
  `coverageTolerance`.
- Areas and widths are planar, in the grid's projected CRS.

## Outputs

`sim$Riparian` is a list:

| Element | Content |
|---|---|
| `riparianFraction` | The raster described above. |
| `rasterFile` | Path to `riparian_fraction.tif`. |
| `vectorBufferFile` | Path to `riparian_buffers.gpkg`, or `NULL` when export is off. |
| `policy` | The widths actually used, including filled-in defaults. |
| `policyFallback` | Jurisdictions that had no policy row and used `default`. |
| `fringeAssigned` | Pieces, area and largest piece assigned to each jurisdiction (or `NULL`). |
| `fringeMaxArea_km2`, `tileCells`, `exportVectorBuffer` | Parameters used. |
| `clipStudyAreaToJurisdiction` | Logical flag recording whether the effective study area was clipped. |
| `studyAreaConvention` | Provenance describing the effective study-area convention. |
| `method`, `coverageConvention`, `coverageTolerance`, `projectionConvention`, `borderRule`, `streamConvention` | Description of what was computed. |
| `lakeInteriorsExcluded` | Logical provenance flag: `!setLakeInteriorTo1`. |
| `sourceCRS`, `geometryRepairs`, `sources`, `marginWidth_m`, `marginExtent`, `policyAssumption` | Provenance: input coordinate systems, repairs, where data came from, and the margin. |

The `riparian_buffers.gpkg` GeoPackage is the final river/lake buffer area, with lake interiors included or
excluded according to the `setLakeInteriorTo1` parameter, in the output CRS. It
is not raw stream and lake data and not a ecological habitat boundary. Its `tile_id` field names the
tile each piece came from. Neighbouring pieces may visibly meet at tile edges;
those are processing seams, not ecological boundaries, and no area is
duplicated. It is a single file with one layer, `riparian_buffers`, and has no
practical size limit, so the full study area can be exported (a Shapefile would
have a limit of 2 GiB).

Existing output names are protected: the module will not overwrite them. Files
are built in a temporary folder and copied to the output folder only when complete.

## Using it in a simulation

Put the module in the module path and supply `studyArea` and, ideally,
`targetRasterGrid` (the target raster grid). The module outputs only `Riparian`. Any stream, lake or
jurisdiction data it downloads stay inside the module, and the objects you
supplied are never altered.

See `scripts/demo_RiparianBuffers.R` for an offline synthetic run.

## Validation and resource limits

Run the automated tests by sourcing `tests/unitTests.R` and calling the
`unitTests()` function with `moduleDir` and an explicit `scratchDir` folder. Tests cover
synthetic analytical fractions, mocked downloads, lake interiors, cross-border
policies, tile equivalence and file exports.

Setting the `clipStudyAreaToJurisdiction` parameter to `TRUE` avoids fringe assignment
and gap filling and may speed up preparation. This potential speedup has not been
benchmarked; the timings below do not measure it.

On an earlier version of the module, a 200 km Ottawa/Ontario-Quebec test at
1000 m resolution with vector export took 106.71 seconds using the exactextractr package,
versus 846.89 seconds with the earlier sf cell-intersection engine. The maximum
fraction difference across that test was 1.09e-7, with identical outside-study
masks and no cells above 1e-6. This was a single run and has not been re-timed
on the current code.

A full run over the Eastern Canada study area (6 features, about
3.7 million km2, 8.4 million cells at 1000 m, 544 tiles, no vector export) was
timed with 1, 4 and 8 workers before the `clipStudyAreaToJurisdiction` parameter was introduced. The machine was an Intel
i9-9940X (14 cores, 28 logical) with about 128 GB of RAM. Each configuration
was run once, in a fresh scratch folder, one after the other.

| Workers | Preparation | Worker start-up | Processing the tiles and writing files | Module total | Whole script |
|--------:|------------:|----------------:|--------------------------:|-------------:|-------------:|
| 1 | 12.8 min | 0.1 min | 53.1 min | 66.0 min | 68.5 min |
| 4 | 10.8 min | 1.5 min | 13.0 min | 25.3 min | 32.5 min |
| 8 | 10.8 min | 1.5 min | 7.4 min | 19.7 min | 25.2 min |

"Preparation" covers repairing the jurisdictions, preparing the streams and lakes, the
overlap check and the fringe assignment (136,649 uncovered non-lake pieces,
1,817.6 km2). "Module total" is the sum of the three stages, measured from the
start of the simulation. "Whole script" also includes reading the input data source
shapefiles before the simulation starts, which took 2.6, 7.2 and 5.4 minutes in
these runs; that time is outside the module and varies with disk caching. Processing
the tiles sped up about 4.1 times with 4 workers and 7.2 times with 8, while the
preparation barely changed, so it becomes the largest share of the run once there
are several workers. Fringe assignment and processing the tiles use the workers; the rest
of the preparation does not. Adding vector export (4 workers) took 33.4 minutes
for the whole script in a single run, and wrote a 2.5 GB GeoPackage.

The three rasters have the same grid, the same `NA` cells and identical values
(maximum absolute difference 0), and match an earlier 4-worker run made before
the jurisdiction check was moved ahead of the fringe assignment. An older comparison
of the output before and after the buffer optimisations (about 157 and 110.5
minutes) found that 454 of 3,719,184 valid cells differ by more than 1e-9, and
two by slightly more than the 1e-6 tolerance (1.9e-6 and 1.6e-6); those two cells
have not been investigated, and the comparison was not repeated with the current
rasters. The output was not compared against an independent reference.

Timings depend on the machine. On the first attempt, the 4-worker and the
8-worker runs each stopped with a geometry error (GEOS "Points of LinearRing do
not form a closed linestring" in a worker, and "ParseException: Invalid HEX char"
in the main process). Repeating them unchanged completed with the identical
raster, and the cause was not isolated. Earlier attempts to repeat a full run also
ended in R session crashes while another process held most of the machine's
memory. Treat a failed full run as possibly transient; rerunning with the
`resume` parameter set to its default of `TRUE` and the same scratch folder continues from the tiles already saved.

Start with a representative subset when trying new data.

The `tileCells` parameter defaults to 128 cells per tile side. Larger tiles can need more
memory and more complex geometry operations. Before any repair, jurisdictions
are cropped to the study extent plus the margin set by the `jurisdictionMargin_m` parameter (100 km by default), because the continental layer has millions of
vertices and only the part near the study area is used. On the ON/QC 200 km test
this took preparation from 278 s to 4.8 s with an identical raster. A margin that
is too small can leave an artificial edge: with the `clipStudyAreaToJurisdiction`
parameter set to `FALSE`, the run can stop with an uncovered-land error; with the
parameter set to `TRUE`, area beyond that edge can be excluded.
The `workers` parameter (default 4) speeds up the
fringe assignment and processing the tiles, but not the other preparation steps
(repairing and validating the jurisdictions, and finding the uncovered land),
which run in the main process. Every worker keeps its own copy of the prepared
inputs, so check memory before raising it on a large area. With the
`exportVectorBuffer` parameter set to `TRUE` (not the default), the river/lake buffer areas are written by the main process, in
tile order, and the run cannot be resumed.
Per-tile cost is dominated by buffering and clipping near very large lakes and by
jurisdictions with very detailed boundaries.
