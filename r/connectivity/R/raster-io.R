# Raster preparation stays in R; numerical aggregation and routing stay in Rust.
# A `single` raster is reduced to one layer; see .select_layer().
.as_raster <- function(x, name, single = TRUE, values = TRUE, band = NULL) {
    if (is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)) {
        x <- terra::rast(x)
    }
    if (!inherits(x, "SpatRaster")) {
        stop(name, " must be a SpatRaster or a raster filename", call. = FALSE)
    }
    if (any(terra::is.rotated(x))) {
        stop(name, " has a rotated grid; rectify it before analysis", call. = FALSE)
    }
    if (single) x <- .select_layer(x, name, band)
    if (values && !terra::hasValues(x)) {
        stop(name, " has no raster values", call. = FALSE)
    }
    return(x)
}

# One layer of a raster, as Python's _select_band(). `band` is a layer of
# condition_file, which needs it in range when it has several layers. Every
# other single raster, such as pa_file or resistance_file, is read with
# `band = NULL` and must have one layer, whatever layer of condition_file is
# used.
.select_layer <- function(x, name, band) {
    layers <- terra::nlyr(x)
    if (is.null(band)) {
        if (layers == 1L) return(x)
        if (name == "condition_file") {
            stop(name, " must have exactly one layer; choose one with band", call. = FALSE)
        }
        stop(name, " must have exactly one layer, but it has ", layers, "; band selects a layer ",
             "of condition_file only, so write the layer to use to a single-band raster first",
             call. = FALSE)
    }
    if (band > layers) {
        stop("band must be between 1 and ", layers, ", the number of layers in ", name,
             call. = FALSE)
    }
    return(if (layers == 1L) x else x[[band]])
}

.as_polygons <- function(x, reference, name = "polygon_mask") {
    if (!inherits(x, "SpatVector")) x <- terra::vect(x)
    # There are no coordinates to transform for an empty vector. terra also
    # drops its geometry type when all features are removed.
    if (!nrow(x)) return(x)
    if (terra::geomtype(x) != "polygons") {
        stop(name, " must contain polygon geometries", call. = FALSE)
    }
    if (!all(terra::is.valid(x))) {
        stop(name, " contains invalid polygons; repair them before analysis", call. = FALSE)
    }
    has_source <- nzchar(terra::crs(x))
    has_target <- nzchar(terra::crs(reference))
    if (has_source != has_target) {
        stop(name, " and the raster must both have a CRS, or both omit one", call. = FALSE)
    }
    if (has_source && !terra::same.crs(x, reference)) {
        x <- terra::project(x, terra::crs(reference))
    }
    return(x)
}

.affine <- function(raster) {
    return(c(
        terra::res(raster)[1], 0, terra::xmin(raster),
        0, -terra::res(raster)[2], terra::ymax(raster)
    ))
}

.coordinate_info <- function(raster) {
    transform <- .affine(raster)
    if (!nzchar(terra::crs(raster))) {
        resolution <- terra::res(raster)
        bounds <- as.vector(terra::ext(raster))
        geographic <- if (all(resolution < 1)) TRUE else if (all(resolution > 1)) FALSE else {
            all(bounds[1:2] >= -180 & bounds[1:2] <= 180) &&
                all(bounds[3:4] >= -90 & bounds[3:4] <= 90)
        }
        warning("Raster CRS is missing; assuming ",
                if (geographic) "longitude/latitude degrees" else "projected metres",
                call. = FALSE)
    } else {
        geographic <- terra::is.lonlat(raster)
        if (!geographic) {
            units <- terra::linearUnits(raster)
            if (!is.finite(units) || units <= 0) {
                stop("Cannot determine the projected CRS units in metres", call. = FALSE)
            }
            transform <- transform * units
        }
    }
    return(list(transform = transform, is_geo = geographic))
}

# Round inputs and post-processing to float32, the engine's precision. R itself
# stores numeric vectors as doubles, so convert through a four-byte binary buffer.
.float32 <- function(x) {
    out <- readBin(writeBin(as.double(x), raw(), size = 4L), "double",
                   n = length(x), size = 4L)
    attributes(out) <- attributes(x)
    return(out)
}

.check_scale <- function(scale, name = "scale") {
    if (!is.null(scale)) .check_numbers(scale, name, length = 1L, minimum = 0)
    return(scale)
}

.condition_scales <- function(scale) {
    if (is.null(scale)) return(list(NULL, NULL))
    if ((!is.numeric(scale) && !is.list(scale)) || !length(scale) || length(scale) > 2L) {
        stop("scale must be a number or a pair of condition and protected-area scales", call. = FALSE)
    }
    scales <- as.list(scale)
    if (length(scales) == 1L) scales <- c(scales, list(NULL))
    return(lapply(scales, .check_scale))
}

# Arguments that connectedness() and beri() received in `...`: every argument
# after condition_file must be named in full, as Python's keyword-only ones, so
# a positional call of 0.1.0 or a misspelt name fails instead of being ignored.
.check_named <- function(...) {
    if (!...length()) return(invisible(NULL))
    given <- ...names()
    if (is.null(given)) given <- rep("", ...length())
    given[is.na(given) | !nzchar(given)] <- "<unnamed>"
    stop("Arguments after condition_file must be named; unknown: ",
         paste(given, collapse = ", "), call. = FALSE)
}

# The defaults of crossing_width (km) and crossing_cost, as in Python; the width
# is wider than the core's Config::default(), 0.5 km.
.CROSSING_WIDTH <- 1
.CROSSING_COST <- 4

# An argument as a message shows it
.shown <- function(x) return(paste(deparse(x, width.cutoff = 60L, nlines = 1L), collapse = ""))

# The NoData crossing settings, after checking them: `nodata_crossing` is
# "strict", "landmass" or NULL (the legacy handling of 0.1.0), the width is in
# kilometres. Under NULL the width and cost are ignored, with a message when
# they are changed and `notice` is TRUE. Messages match Python's.
.normalise_crossing <- function(nodata_crossing, crossing_width, crossing_cost, notice = TRUE) {
    mode_error <- "nodata_crossing must be 'strict', 'landmass' or NULL"
    if (!is.null(nodata_crossing)) {
        if (!is.character(nodata_crossing) || length(nodata_crossing) != 1L ||
            is.na(nodata_crossing)) {
            stop(mode_error, call. = FALSE)
        }
        nodata_crossing <- tolower(trimws(nodata_crossing))
        if (!nodata_crossing %in% c("strict", "landmass")) stop(mode_error, call. = FALSE)
    }
    number <- function(x, minimum) {
        return(is.numeric(x) && length(x) == 1L && is.finite(x) && x >= minimum)
    }
    if (!number(crossing_width, 0)) {
        stop("crossing_width must be a finite number of kilometres >= 0, got ",
             .shown(crossing_width), call. = FALSE)
    }
    if (!number(crossing_cost, 1)) {
        stop("crossing_cost must be a finite number >= 1, got ", .shown(crossing_cost),
             call. = FALSE)
    }
    if (notice && is.null(nodata_crossing) &&
        (crossing_width != .CROSSING_WIDTH || crossing_cost != .CROSSING_COST)) {
        message("crossing_width and crossing_cost are ignored because nodata_crossing is ",
                "NULL (legacy NoData handling)")
    }
    return(list(nodata_crossing = nodata_crossing,
                crossing_width = as.double(crossing_width),
                crossing_cost = as.double(crossing_cost)))
}

# Coarsest-level cells to add to an open-border read so that NoData gaps up to
# `width` km wide near the edge of the analysed cells are judged as in the
# whole raster: the width in the raster's narrowest cells, plus one cell, as
# Python's _crossing_pad(). `transform` is in metres or degrees.
.crossing_pad <- function(reference, width, transform, is_geo, max_level) {
    if (width <= 0) return(0)
    a <- abs(transform[1])
    e <- abs(transform[5])
    if (is_geo) {
        # Arc lengths on the engine's 6371 km sphere; cells are narrowest nearest a pole
        km <- 6371 * pi / 180
        lat <- min(max(abs(terra::ymax(reference)), abs(terra::ymin(reference))), 89)
        cell <- min(e * km, a * km * cos(lat * pi / 180))
    } else {
        cell <- min(a, e) / 1000
    }
    return(ceiling((ceiling(width / cell) + 1) / max_level))
}

# Checks radius_km, unless it is NULL; the message matches Python's.
.check_radius <- function(radius_km) {
    if (!is.null(radius_km) && (!is.numeric(radius_km) || length(radius_km) != 1L ||
                                !is.finite(radius_km) || radius_km <= 0)) {
        stop("radius_km must be a finite number of kilometres > 0, got ", .shown(radius_km),
             call. = FALSE)
    }
    return(invisible(NULL))
}

# Whether `levels` is "auto", which needs a radius; other text fails.
.auto_wanted <- function(levels, radius_km) {
    if (!is.character(levels)) return(FALSE)
    if (length(levels) != 1L || !identical(tolower(trimws(levels)), "auto")) {
        stop("levels must be integers or \"auto\"", call. = FALSE)
    }
    if (is.null(radius_km)) {
        stop("levels = \"auto\" needs radius_km, the distance that the levels must reach",
             call. = FALSE)
    }
    return(TRUE)
}

# Checked method settings of connectedness() and beri(), passed on to
# connectivity_matrix() by .run_connectivity() once .outer_reach() has
# resolved levels = "auto" and lat_correction for the raster.
.normalise_settings <- function(levels, lambdas, max_cost, window_size,
                                outer_window, radius_km, lat_correction,
                                window_mode, n_threads,
                                nodata_crossing, crossing_width, crossing_cost) {
    if (is.null(levels)) stop("levels must be provided", call. = FALSE)
    .check_radius(radius_km)
    if (.auto_wanted(levels, radius_km)) {
        levels <- "auto"
    } else {
        if (length(levels)) .check_integers(levels, "levels", minimum = 1L)
        lower <- 2^floor(log2(levels))
        rounded <- ifelse(levels - lower <= 2 * lower - levels, lower, 2 * lower)
        levels <- sort(unique(c(1, rounded)))
        .check_integers(levels, "levels", minimum = 1L)
        if (any(diff(log2(levels)) != 1)) {
            stop("levels must form a continuous power-of-two sequence", call. = FALSE)
        }
        levels <- as.integer(levels)
    }
    .check_numbers(lambdas, "lambdas", minimum = 0, strict = TRUE)
    .check_numbers(max_cost, "max_cost", length = 1L, minimum = 1)
    .check_integers(window_size, "window_size", length = 1L, minimum = 1L)
    .check_flag(lat_correction, "lat_correction")
    if (!is.null(radius_km)) {
        if (!isTRUE(outer_window == 9)) {
            message("outer_window is ignored because radius_km is set")
        }
        outer_window <- window_size
    }
    .check_integers(outer_window, "outer_window", length = 1L, minimum = 1L)
    if (outer_window < window_size) {
        message("outer_window increased to window_size (", window_size, ")")
        outer_window <- window_size
    }
    if (window_size %% 2 != 1 || outer_window %% 2 != 1) {
        stop("window sizes must be odd", call. = FALSE)
    }
    if (!is.character(window_mode) || length(window_mode) != 1L || is.na(window_mode)) {
        stop("window_mode must be 'circular' or 'square'", call. = FALSE)
    }
    window_mode <- tolower(trimws(window_mode))
    if (!window_mode %in% c("circular", "square")) {
        stop("window_mode must be 'circular' or 'square'", call. = FALSE)
    }
    if (!is.null(n_threads)) .check_integers(n_threads, "n_threads", length = 1L, minimum = 1L)
    return(c(list(
        levels = levels, lambdas = lambdas, max_cost = max_cost,
        window_size = window_size, outer_window = outer_window,
        radius_km = radius_km, lat_correction = lat_correction,
        window_mode = window_mode, n_threads = n_threads
    ), .normalise_crossing(nodata_crossing, crossing_width, crossing_cost)))
}

# Height and width of a raster's cells in kilometres, and their least width
# over the focal cells: those touched by polygons with `bounds`, or all. On
# geographic grids the width is that at the equator. As Python's _cell_km().
.cell_km <- function(raster, coordinates, bounds = NULL) {
    # Arc lengths on the engine's 6371 km sphere, or metres
    unit <- if (coordinates$is_geo) 6371 * pi / 180 else 1 / 1000
    height <- abs(coordinates$transform[5]) * unit
    width <- abs(coordinates$transform[1]) * unit
    if (!coordinates$is_geo) return(list(height = height, width = width, least = width))
    latitude <- max(abs(c(terra::ymin(raster), terra::ymax(raster))))
    if (!is.null(bounds)) {
        latitude <- min(latitude, max(abs(bounds[3:4])) + abs(coordinates$transform[5]))
    }
    # The engine corrects for latitude up to 85 degrees
    return(list(height = height, width = width,
                least = width * cos(min(latitude, 85) * pi / 180)))
}

# The levels of levels = "auto" for cells of `cell` km: up to the first whose
# window reaches the radius. The margin is that by which the engine requires a
# radius to pass the window of the level before the coarsest.
.auto_levels <- function(radius_km, window_size, cell) {
    levels <- 1L
    while (max(levels) < radius_km / (window_size * cell * (1 + 1e-6))) {
        levels <- c(levels, 2L * max(levels))
    }
    return(levels)
}

# Area, in cells of the coarsest `level`, of its part of a window that reaches
# `rows` and `cols` of them: beyond the window of the level before it.
.band_cells <- function(level, rows, cols, window_size, window_mode = "circular") {
    inner <- ifelse(level == 1, 0, window_size / 2)
    return((if (window_mode == "circular") pi else 4) * (rows * cols - inner^2))
}

# As the engine's message; it checks these settings too, but only once the
# rasters are read
.NEEDS_CORRECTION <- paste("radius_km needs lat_correction = TRUE on geographic rasters,",
                           "whose cells narrow towards the poles")

# The settings of a run with levels = "auto" resolved and latitude correction
# only where it applies, and how many cells of the coarsest level the window
# reaches along rows and columns, at most, as Python's _outer_reach().
.outer_reach <- function(settings, reference, coordinates, bounds = NULL) {
    if (settings$lat_correction && !coordinates$is_geo) {
        message("lat_correction is ignored because the raster has projected coordinates")
        settings$lat_correction <- FALSE
    }
    radius <- settings$radius_km
    if (is.null(radius) && !settings$lat_correction) {
        return(list(settings = settings, reach = rep(settings$outer_window, 2L)))
    }
    if (coordinates$is_geo && !settings$lat_correction) stop(.NEEDS_CORRECTION, call. = FALSE)
    km <- .cell_km(reference, coordinates, bounds)
    if (is.null(radius)) {
        widest <- ceiling(settings$outer_window * max(1, km$height / km$least))
        return(list(settings = settings, reach = c(settings$outer_window, widest)))
    }

    cell <- max(km$height, km$width)
    auto <- .auto_levels(radius, settings$window_size, cell)
    if (identical(settings$levels, "auto")) {
        settings$levels <- auto
        message("levels = \"auto\" uses levels up to ", max(auto), " for a radius of ",
                format(radius), " km")
    }
    top <- max(settings$levels)
    if (top > max(auto)) {
        stop("radius_km = ", format(radius), " leaves level ", top,
             " without cells, since the window of level ", top / 2, " already reaches ",
             sprintf("%.4g", top / 2 * settings$window_size * cell),
             " km: use a larger radius, levels up to ", max(auto), ", or levels = \"auto\"",
             call. = FALSE)
    }
    reach <- radius / (top * c(km$height, km$least))
    cells <- .band_cells(top, reach[1], reach[2], settings$window_size, settings$window_mode)
    if (top < max(auto) && cells > 1000) {
        message("radius_km = ", format(radius), " adds about ",
                formatC(cells, format = "f", digits = 0, big.mark = ","), " cells of level ", top,
                " per focal cell, which is slow; levels = \"auto\" would use coarser cells far",
                " away, with levels up to ", max(auto))
    }
    return(list(settings = settings, reach = ceiling(reach)))
}

# Bounds are converted to half-open, zero-based pixel windows on the full grid.
# `padding` is one distance, or one along rows and one along columns.
.pixel_window <- function(bounds, raster, padding = 0, snap = 1) {
    resolution <- terra::res(raster)
    padding <- rep_len(padding, 2L)
    cols <- c(floor((bounds[1] - padding[2] - terra::xmin(raster)) / resolution[1] + 1e-9),
              ceiling((bounds[2] + padding[2] - terra::xmin(raster)) / resolution[1] - 1e-9))
    rows <- c(floor((terra::ymax(raster) - bounds[4] - padding[1]) / resolution[2] + 1e-9),
              ceiling((terra::ymax(raster) - bounds[3] + padding[1]) / resolution[2] - 1e-9))
    cols <- c(max(0, floor(cols[1] / snap) * snap),
              min(ncol(raster), ceiling(cols[2] / snap) * snap))
    rows <- c(max(0, floor(rows[1] / snap) * snap),
              min(nrow(raster), ceiling(rows[2] / snap) * snap))
    if (rows[2] <= rows[1] || cols[2] <= cols[1]) {
        stop("polygon_mask does not overlap the raster", call. = FALSE)
    }
    return(list(
        offsets = as.integer(c(rows[1], cols[1])),
        extent = terra::ext(c(
            terra::xmin(raster) + cols * resolution[1],
            rev(terra::ymax(raster) - rows * resolution[2])
        ))
    ))
}

.polygon_cells <- function(polygons, template) {
    covered <- terra::rasterize(polygons, terra::rast(template),
                                field = 1, background = 0, touches = TRUE)
    return(matrix(terra::as.array(covered)[, , 1L] != 0, nrow(template), ncol(template)))
}

# Open borders read context around the polygon, with NoData crossing also its
# gap width; only cells touched by the polygon are evaluated and returned.
# Closed borders also remove the outside landscape from paths and habitat. The
# result's `settings` are those the run uses, resolved by .outer_reach().
.prepare_landscape <- function(condition_file, polygon_mask, closed_border,
                               settings, scale, band = NULL) {
    if (!is.null(band)) .check_integers(band, "band", length = 1L, minimum = 1L)
    reference <- .as_raster(condition_file, "condition_file", band = band)
    .check_flag(closed_border, "closed_border")
    .check_scale(scale)
    coordinates <- .coordinate_info(reference)
    polygons <- NULL
    bounds <- NULL
    outside <- NULL
    offsets <- c(0L, 0L)
    output_extent <- terra::ext(reference)
    template <- reference
    if (!is.null(polygon_mask)) {
        polygons <- .as_polygons(polygon_mask, reference)
        if (!nrow(polygons) || !nrow(terra::geom(polygons))) {
            stop("polygon_mask has no polygon area", call. = FALSE)
        }
        bounds <- as.vector(terra::ext(polygons))
    }
    outer <- .outer_reach(settings, reference, coordinates, bounds)
    settings <- outer$settings
    if (!is.null(polygons)) {
        output_extent <- .pixel_window(bounds, reference)$extent
        padding <- 0
        if (!closed_border) {
            # Along rows and columns
            context <- (outer$reach + 3) * max(settings$levels)
            # NoData crossing judges gaps up to its width beyond the analysed cells
            if (!is.null(settings$nodata_crossing)) {
                context <- context + max(settings$levels) * .crossing_pad(
                    reference, settings$crossing_width, coordinates$transform,
                    coordinates$is_geo, max(settings$levels))
            }
            padding <- (context + 0.5) * max(terra::res(reference))
        }
        window <- .pixel_window(bounds, reference, padding,
                                snap = if (closed_border) 1 else max(settings$levels))
        offsets <- window$offsets
        template <- terra::crop(reference, window$extent, snap = "near")
        outside <- !.polygon_cells(polygons, template)
    }
    prepared <- list(reference = reference, template = template, polygons = polygons,
                     outside = outside, offsets = offsets, output_extent = output_extent,
                     transform = coordinates$transform, is_geo = coordinates$is_geo,
                     closed_border = closed_border, band = band, settings = settings)
    condition <- .read_window(reference, prepared, "condition_file", scale = scale)
    mask <- is.na(condition)
    if (!is.null(outside)) mask <- mask | outside
    prepared$condition <- condition
    prepared$mask <- mask
    return(prepared)
}

.read_window <- function(x, prepared, name, scale = NULL, single = TRUE) {
    # Only condition_file has layers to select; it is read as its selected layer
    raster <- .as_raster(x, name, single = single)
    target <- prepared$template
    tolerance <- terra::res(target) * 1e-8
    if (!terra::same.crs(raster, target) ||
        any(abs(terra::res(raster) - terra::res(target)) > tolerance)) {
        stop(name, " must have the same CRS, resolution and grid alignment as condition_file", call. = FALSE)
    }
    cropped <- terra::crop(raster, terra::ext(target), snap = "near")
    if (!identical(c(nrow(cropped), ncol(cropped)), c(nrow(target), ncol(target))) ||
        any(abs(as.vector(terra::ext(cropped)) - as.vector(terra::ext(target))) > rep(tolerance, each = 2))) {
        stop(name, " must cover the analysis window on the same grid as condition_file", call. = FALSE)
    }
    values <- .float32(terra::as.array(cropped))
    if (single) values <- matrix(values[, , 1L], nrow(target), ncol(target))
    if (!is.null(scale) && !scale %in% c(0, 1)) values <- .float32(values / scale)
    if (prepared$closed_border && !is.null(prepared$outside)) {
        # Recycle the cell mask over every band.
        values[rep_len(prepared$outside, length(values))] <- NA_real_
    }
    return(values)
}

.make_traversal <- function(condition, resistance_file, resistance_scale, prepared) {
    .check_scale(resistance_scale, "resistance_scale")
    if (is.null(resistance_file)) return(NULL)
    resistance <- .read_window(resistance_file, prepared, "resistance_file", scale = resistance_scale)
    # Infinite resistance clips to zero traversal (impassable).
    traversal <- .float32(1 - resistance)
    traversal[] <- pmin(1, pmax(0, traversal))
    gaps <- is.na(resistance) & !is.na(condition)
    if (any(gaps)) {
        warning(sum(gaps), " cell(s) have valid condition but missing resistance; using condition for path traversal there",
                call. = FALSE)
        traversal[gaps] <- condition[gaps]
    }
    traversal[is.na(condition)] <- NA_real_
    return(traversal)
}

.run_connectivity <- function(prepared, settings, traversal, transgrids = NULL, pa_to_pa = FALSE) {
    return(do.call(connectivity_matrix, c(list(
        condition = prepared$condition, transform = prepared$transform,
        mask = prepared$mask, traversal = traversal, transgrids = transgrids,
        is_geo = prepared$is_geo, offsets = prepared$offsets, pa_to_pa = pa_to_pa
    ), settings)))
}

.raster_result <- function(score, template, name, filename, overwrite, wopt,
                           polygons = NULL, output_extent = NULL) {
    if (!is.character(filename) || length(filename) != 1L || is.na(filename)) {
        stop("filename must be a single string", call. = FALSE)
    }
    .check_flag(overwrite, "overwrite")
    if (!is.list(wopt) || (length(wopt) && (is.null(names(wopt)) || any(!nzchar(names(wopt)))))) {
        stop("wopt must be a named list of terra write options", call. = FALSE)
    }
    out <- terra::rast(template[[1L]])
    terra::values(out) <- as.vector(t(score))
    names(out) <- name
    if (!is.null(polygons)) {
        out <- terra::crop(out, output_extent, snap = "near")
        out <- terra::mask(out, polygons, touches = TRUE)
    }
    if (nzchar(filename)) {
        options <- utils::modifyList(list(datatype = "FLT4S"), wopt)
        out <- terra::writeRaster(out, filename, overwrite = overwrite, wopt = options)
    }
    return(out)
}
