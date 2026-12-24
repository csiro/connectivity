#' Preview raster aggregation levels and search reach
#'
#' A planning helper that reports raster metadata, candidate grid dimensions,
#' resolutions, cell counts, approximate search reach and small-grid flags
#' without reading raster values.
#'
#' @param file_path Raster filename or `terra::SpatRaster`. Multiple layers and
#'   rasters without values are supported; only grid metadata are used.
#' @param levels Positive integer aggregation factors. `NULL` uses powers of two
#'   from 1 to 512. Candidates are sorted and deduplicated, without rounding or
#'   inserting intermediate levels. Indicator functions normalise levels separately.
#'   `"auto"` lists the levels that they use for `radius_km`.
#' @param min_dimension Integer small-grid threshold, clamped to at least 1.
#' @param outer_window Integer search-window size, clamped to at least 1.
#' @param window_size Positive odd window size of the finer levels, used with
#'   `radius_km` or `lat_correction` only.
#' @param radius_km,lat_correction As in [connectedness()]; see Details.
#' @return Invisibly, a data frame with `level`, `width`, `height`, `cells`,
#'   `percent_base`, `x_resolution`, `y_resolution`, `reach`, `reach_km` and
#'   `note`. Resolutions and `reach` use native CRS units (also stored in the
#'   `unit` attribute). `reach_km` is `NA` when CRS units are unknown. With
#'   `radius_km` or `lat_correction` it also has `start_ns_km`, `start_ew_km`,
#'   `reach_ew_km` and `band_cells`, before `note`.
#' @details Dimensions round up after division by each candidate level. Search
#'   reach is `outer_window * level * max(x_resolution, y_resolution)` using base
#'   resolutions. It is an approximate planning span, not a dispersal bandwidth.
#'   Geographic distances are those of the calculation, on a sphere of 6371 km
#'   radius, with the cosine adjustment for longitude at the raster's centre
#'   latitude. Projected units are converted using the CRS conversion factor.
#'   Small grids are labelled when either dimension is strictly below
#'   `min_dimension`.
#'
#'   With `radius_km` or `lat_correction`, each level is shown as the coarsest
#'   of a run. Its band of the window starts where the finer levels end,
#'   `start_ns_km` north-south and `start_ew_km` east-west, and ends at
#'   `reach_km` and `reach_ew_km`. `band_cells` is about how many cells of the
#'   level that takes for each focal cell, with a circular window. East-west
#'   distances and cells are those at the raster's latitude nearest a pole, where
#'   windows are widest. They are `NA` for levels too coarse for a run over the
#'   whole raster with that radius, and `note` marks the coarsest level of
#'   `levels = "auto"`. Settings that such a run refuses are errors here too.
#' @export
#' @examples
#' grid <- terra::rast(nrows = 65, ncols = 129, xmin = 0, xmax = 12900,
#'                     ymin = 0, ymax = 6500, crs = "EPSG:3857")
#' plan <- resolution_info(grid, levels = c(1, 2, 4, 8), outer_window = 7)
#'
#' # The levels that levels = "auto" uses for a radius of 3 km
#' plan <- resolution_info(grid, levels = "auto", radius_km = 3)
resolution_info <- function(file_path, levels = NULL, min_dimension = 16L,
                            outer_window = 5L, window_size = 5L,
                            radius_km = NULL, lat_correction = FALSE) {
    .check_radius(radius_km)
    .check_flag(lat_correction, "lat_correction")
    outer <- NULL
    if (!is.null(radius_km) || lat_correction) {
        outer <- .outer_plan(file_path, window_size, radius_km, lat_correction)
    }
    if (.auto_wanted(levels, radius_km)) levels <- outer$auto
    if (is.null(levels)) levels <- 2^(0:9)
    .check_integers(levels, "levels", minimum = 1L)
    .check_integers(min_dimension, "min_dimension", length = 1L, minimum = -Inf)
    .check_integers(outer_window, "outer_window", length = 1L, minimum = -Inf)
    levels <- sort(unique(as.integer(levels)))
    min_dimension <- max(1, min_dimension)
    outer_window <- max(1, outer_window)
    raster <- .as_raster(file_path, "file_path", single = FALSE, values = FALSE)
    resolution <- abs(terra::res(raster))
    distances <- .resolution_distances(raster, resolution)
    width <- ceiling(ncol(raster) / levels)
    height <- ceiling(nrow(raster) / levels)
    cells <- width * height
    plan <- data.frame(
        level = levels, width = width, height = height, cells = cells,
        percent_base = 100 * cells / terra::ncell(raster),
        x_resolution = resolution[1] * levels,
        y_resolution = resolution[2] * levels,
        reach = outer_window * levels * max(resolution),
        reach_km = outer_window * levels * max(distances$km),
        note = ifelse(pmin(width, height) < min_dimension, "small grid; review", "")
    )
    attr(plan, "unit") <- distances$unit
    if (!is.null(outer)) {
        outer_window <- max(outer_window, window_size)
        plan <- .band_plan(plan, outer, outer_window, window_size, radius_km, resolution[2])
        if (outer$is_geo) {
            distances$note <- sprintf(paste(
                "east-west distances and band cells are at %.1f degrees latitude,",
                "where windows are widest"), outer$latitude)
        }
    }

    crs <- terra::crs(raster, describe = TRUE)
    crs_label <- crs$name[1]
    if (!is.na(crs$authority[1]) && !is.na(crs$code[1])) {
        crs_label <- paste0(crs$authority[1], ":", crs$code[1], " (", crs_label, ")")
    }
    datatype <- unique(terra::datatype(raster))
    datatype[!nzchar(datatype)] <- "unknown (in memory)"
    cat("\nFile: ", if (is.character(file_path)) file_path else "<SpatRaster>",
        "\nBase raster: ", ncol(raster), " x ", nrow(raster), " cells (",
        .format_compact(terra::ncell(raster)), " total)",
        "\nBase resolution: ", .format_resolution(resolution[1], resolution[2], distances$unit),
        "\nCRS: ", crs_label,
        "\nBands: ", terra::nlyr(raster),
        "\nData type(s): ", paste(datatype, collapse = ", "),
        "\nNodata: ", .resolution_nodata(raster),
        "\nOuter window: ",
        if (is.null(radius_km)) outer_window else paste("radius of", format(radius_km), "km"),
        if (isTRUE(outer$is_geo)) ", corrected for latitude",
        if (!is.null(outer)) paste0("\nWindow size: ", window_size),
        "\nSmall-dimension warning threshold: < ", min_dimension, " cells\n", sep = "")
    if (!is.null(distances$note)) cat("Distance note: ", distances$note, "\n", sep = "")
    cat(if (is.null(outer)) "\nCandidate levels" else "\nCandidate coarsest levels",
        if (length(outer$auto)) paste0(' (levels="auto" selects ', max(outer$auto), ')'),
        ":\n", sep = "")
    display <- data.frame(
        Level = levels, Width = width, Height = height,
        Cells = .format_compact(cells),
        `% base` = sprintf("%.3f%%", plan$percent_base),
        Resolution = .format_resolution(plan$x_resolution, plan$y_resolution, distances$unit),
        check.names = FALSE
    )
    if (is.null(outer)) {
        display$Reach <- if (tolower(distances$unit) %in% .METRE_UNITS) {
            sprintf("%g m", plan$reach)
        } else {
            paste(.format_compact(plan$reach), distances$unit)
        }
        display[["Reach km"]] <- ifelse(is.na(plan$reach_km), "-", paste(.format_compact(plan$reach_km), "km"))
    } else {
        span <- function(start, end) {
            return(ifelse(is.na(start), "-", paste0(.format_compact(start), "-",
                                                    .format_compact(end))))
        }
        ns <- span(plan$start_ns_km, plan$reach_km)
        if (!outer$is_geo && .square_cells(resolution[1], resolution[2])) {
            display[["Outer band (km)"]] <- ns
        } else {
            display[["Band N-S km"]] <- ns
            display[["Band E-W km"]] <- span(plan$start_ew_km, plan$reach_ew_km)
        }
        display[["Band cells"]] <- .format_compact(round(plan$band_cells))
    }
    columns <- lapply(names(display), function(name) {
        return(format(c(name, as.character(display[[name]])), justify = "right"))
    })
    notes <- sub('^coarsest of levels = "auto"', "auto", plan$note)
    cat(trimws(paste(do.call(paste, columns), c("Note", notes)), which = "right"), sep = "\n")
    return(invisible(plan))
}

# Cell sizes in kilometres, and with a radius the levels of levels = "auto", for
# .band_plan().
.outer_plan <- function(file_path, window_size, radius_km, lat_correction) {
    .check_integers(window_size, "window_size", length = 1L, minimum = 1L)
    if (window_size %% 2 != 1) stop("window sizes must be odd", call. = FALSE)
    raster <- .as_raster(file_path, "file_path", single = FALSE, values = FALSE)
    coordinates <- .coordinate_info(raster)
    if (coordinates$is_geo && !lat_correction) stop(.NEEDS_CORRECTION, call. = FALSE)
    km <- .cell_km(raster, coordinates)
    auto <- fits <- NULL
    if (!is.null(radius_km)) {
        # As .outer_reach() finds them for a run over the whole raster
        cell <- max(km$height, km$width)
        auto <- .auto_levels(radius_km, window_size, cell, .raster_span(raster))
        fits <- max(.auto_levels(radius_km, window_size, cell))
    }
    return(c(km, list(is_geo = coordinates$is_geo, auto = auto, fits = fits)))
}

# `plan` with each level's band of the window as the coarsest of a run.
.band_plan <- function(plan, outer, outer_window, window_size, radius_km, y_resolution) {
    level <- plan$level
    # Where the window of the level before it ends, in base cells
    start <- ifelse(level == 1, 0, level * window_size / 2)
    if (is.null(radius_km)) {
        rows <- level * outer_window * outer$height
        # Corrected windows reach at least as far along columns as along rows
        width <- if (outer$is_geo) max(outer$height, outer$least) else outer$least
        cols <- level * outer_window * width
    } else {
        rows <- cols <- rep(radius_km, length(level))
    }
    cells <- .band_cells(level, rows / (level * outer$height), cols / (level * outer$least),
                         window_size)
    coarse <- !is.null(radius_km) & level > max(outer$fits, 1)
    pick <- function(x) return(ifelse(coarse, NA_real_, x))
    note <- plan$note
    if (!is.null(radius_km)) {
        last <- level == max(outer$auto)
        note[last] <- sub("; $", "", paste0("coarsest of levels = \"auto\"; ", note[last]))
        note[coarse] <- "too coarse for the radius"
    }
    plan$reach <- pick(rows / outer$height * y_resolution)
    plan$reach_km <- pick(rows)
    plan$start_ns_km <- pick(start * outer$height)
    plan$start_ew_km <- pick(start * outer$least)
    plan$reach_ew_km <- pick(cols)
    plan$band_cells <- pick(cells)
    plan$note <- NULL
    plan$note <- note
    return(plan)
}

.resolution_nodata <- function(raster) {
    flags <- terra::NAflag(raster)
    if (any(!is.na(flags))) return(paste(flags, collapse = ", "))
    sources <- unique(terra::sources(raster))
    sources <- sources[nzchar(sources)]
    if (!length(sources)) return("NA (in memory)")
    # NAflag reports terra overrides, not the source file's native nodata value.
    nodata <- lapply(sources, function(source) {
        description <- terra::describe(source, options = c("nomd", "norat", "noct", "nofl"))
        values <- sub("^.*NoData Value=", "", description[grepl("NoData Value=", description)])
        return(if (length(values)) trimws(values) else "none")
    })
    return(paste(unique(unlist(nodata)), collapse = ", "))
}

.resolution_distances <- function(raster, resolution) {
    unit <- "map units"
    km <- c(NA_real_, NA_real_)
    note <- NULL
    crs <- terra::crs(raster)
    if (nzchar(crs)) {
        if (terra::is.lonlat(raster)) {
            unit <- "degrees"
            latitude <- (terra::ymin(raster) + terra::ymax(raster)) / 2
            km <- resolution * .DEGREE_KM * c(abs(cos(latitude * pi / 180)), 1)
            note <- sprintf("approximate km values use centre latitude %.3f", latitude)
        } else {
            # terra returns WKT2; the final LENGTHUNIT describes projected axes.
            units <- regmatches(crs, gregexpr('LENGTHUNIT[[]"[^"]+"', crs))[[1]]
            if (length(units)) unit <- sub('LENGTHUNIT[[]"([^"]+)"', '\\1', units[length(units)])
            factor <- terra::linearUnits(raster)
            if (is.finite(factor) && factor > 0) km <- resolution * factor / 1000
        }
    }
    return(list(unit = unit, km = km, note = note))
}

.format_compact <- function(x) {
    return(vapply(x, function(value) {
        if (is.na(value)) return("-")
        if (value >= 1e9) return(sprintf("%.2fB", value / 1e9))
        if (value >= 1e6) return(sprintf("%.2fM", value / 1e6))
        if (value >= 1e3) return(sprintf("%.2fK", value / 1e3))
        if (value == floor(value)) return(sprintf("%.0f", value))
        return(sprintf("%.4g", value))
    }, character(1), USE.NAMES = FALSE))
}

.METRE_UNITS <- c("metre", "meter", "metres", "meters", "m")
.KM_UNITS <- c("kilometre", "kilometer", "kilometres", "kilometers", "km")

.square_cells <- function(x, y) abs(x - y) <= 1e-8 + 1e-5 * abs(y)

.format_resolution <- function(x, y, unit) {
    equal <- .square_cells(x, y)
    if (tolower(unit) %in% c(.METRE_UNITS, .KM_UNITS)) {
        metres <- if (tolower(unit) %in% .KM_UNITS) 1000 else 1
        km <- ifelse(equal, x, pmax(x, y)) * metres >= 1000
        scale <- metres / ifelse(km, 1000, 1)
        return(paste(ifelse(equal, sprintf("%g", x * scale),
                            sprintf("%g x %g", x * scale, y * scale)), ifelse(km, "km", "m")))
    }
    return(paste(ifelse(equal, .format_compact(x),
                        paste(.format_compact(x), "x", .format_compact(y))), unit))
}
