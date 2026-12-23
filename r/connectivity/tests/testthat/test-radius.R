# radius_km, lat_correction and levels = "auto", as in the Python package.

# `workflow_settings`, changed by the arguments that follow `raster`
run_outer <- function(raster, ..., fun = connectedness) {
    settings <- list(...)
    kept <- workflow_settings[!names(workflow_settings) %in% names(settings)]
    if ("radius_km" %in% names(settings)) kept$outer_window <- NULL
    return(do.call(fun, c(list(condition_file = raster), kept, settings)))
}

test_that("radii and corrected windows match Python", {
    projected <- raster_fixture()
    expect_python_result(run_outer(projected$condition, option = 1, radius_km = 8.3), "radius")
    fixture <- geographic_fixture(projected)
    expect_python_result(run_outer(fixture$condition, option = 1, radius_km = 7.7,
                                   lat_correction = TRUE), "geographic_radius")
    expect_python_result(run_outer(fixture$condition, option = 1, levels = 2, outer_window = 3,
                                   lat_correction = TRUE), "geographic_corrected")
    climate <- run_outer(fixture$condition, current_file = fixture$current,
                         future_files = list(fixture$future), radius_km = 7.7,
                         lat_correction = TRUE, fun = beri)
    expect_python_result(climate, "geographic_beri_radius")
})

test_that("tiles with a radius or a corrected window equal the whole raster", {
    # At 60 degrees the window reaches twice as many columns as rows, further
    # than the padding along rows
    raster <- geographic_fixture(list(tile_fixture(64L, 240L)))[[1L]]
    raster <- terra::shift(raster, dy = 100)
    tiles <- make_tiles(raster, 2, 2, align_to = 4)
    plain <- values_of(run_outer(raster, option = 1))
    for (settings in list(list(), list(radius_km = 21.4),
                          list(radius_km = 21.4, window_mode = "square"))) {
        run <- function(polygon = NULL) {
            return(do.call(run_outer, c(list(raster, polygon_mask = polygon, option = 1,
                                             lat_correction = TRUE), settings)))
        }
        whole <- run()
        expect_false(identical(values_of(whole), plain))
        mosaic <- terra::merge(terra::sprc(lapply(seq_len(nrow(tiles)), function(i) {
            return(run(tiles[i]))
        })))
        expect_identical(is.na(values_of(mosaic)), is.na(values_of(whole)))
        expect_lte(max(abs(values_of(mosaic) - values_of(whole)), na.rm = TRUE), 1e-7)
    }
})

test_that("radius and correction settings are checked with Python's messages", {
    fixture <- raster_fixture()
    geographic <- geographic_fixture(fixture)
    for (radius in list(0, -1.5, Inf, NaN, NA_real_, "150", c(1, 2), TRUE)) {
        expect_error(run_outer(fixture$condition, radius_km = radius),
                     "^radius_km must be a finite number of kilometres > 0, got ")
    }
    expect_error(run_outer(fixture$condition, lat_correction = NA), "lat_correction must be")
    cases <- list(
        list(list(radius_km = 150), "radius_km needs lat_correction = TRUE on geographic rasters"),
        list(list(levels = "auto"), "levels = \"auto\" needs radius_km"),
        list(list(levels = "2", radius_km = 150), "levels must be integers or \"auto\"$"),
        list(list(levels = NULL, radius_km = 150), "levels must be provided"),
        list(list(levels = c(2, 4, 8), radius_km = 10, lat_correction = TRUE), paste(
            "radius_km = 10 leaves level 8 without cells, since the window of level 4 already",
            "reaches 11.12 km: use a larger radius, levels up to 4, or levels = \"auto\"$"))
    )
    for (case in cases) {
        expect_error(do.call(run_outer, c(list(geographic$condition), case[[1L]])),
                     paste0("^", case[[2L]]))
        expect_error(do.call(run_outer, c(list(geographic$condition, current_file = geographic$current,
                                               fun = beri), case[[1L]])),
                     paste0("^", case[[2L]]))
    }

    # Settings without effect, chosen levels and slow choices of levels are reported
    plain <- values_of(run_outer(fixture$condition))
    expect_message(same <- run_outer(fixture$condition, lat_correction = TRUE),
                   "lat_correction is ignored because the raster has projected coordinates")
    expect_identical(values_of(same), plain)
    expect_message(run_outer(fixture$condition, radius_km = 8, outer_window = 5),
                   "outer_window is ignored because radius_km is set")
    expect_message(auto <- run_outer(fixture$condition, levels = "auto", radius_km = 20),
                   "levels = \"auto\" uses levels up to 8 for a radius of 20 km")
    expect_no_message(chosen <- run_outer(fixture$condition, levels = c(2, 4, 8), radius_km = 20))
    expect_identical(values_of(auto), values_of(chosen))
    expect_message(run_outer(raster_fixture(45L, 45L)$condition, levels = 1, radius_km = 20),
                   "radius_km = 20 adds about 1,257 cells of level 1 per focal cell, which is slow")
})

test_that("levels = \"auto\" is the shortest hierarchy that reaches the radius", {
    run <- function(levels, cell, window, radius) {
        return(connectivity_matrix(matrix(1, 4, 4), c(1000 * cell, 0, 0, 0, -1000 * cell, 0),
                                   levels = levels, lambdas = 2, window_size = window,
                                   outer_window = window, radius_km = radius, n_threads = 1))
    }
    for (cell in c(0.09, 0.9266, 1)) {
        for (window in c(3, 5)) {
            # Radii typed as decimals, that end at or just beside a level's window
            exact <- round(window * cell * c(1, 2, 64), 6)
            for (radius in c(cell * 0.51, 33.3, 150, exact, exact * 1.00001)) {
                levels <- .auto_levels(radius, window, cell)
                expect_identical(as.numeric(levels), 2^(seq_along(levels) - 1))
                expect_true(all(is.finite(run(levels, cell, window, radius))))
                expect_error(run(c(levels, 2 * max(levels)), cell, window, radius),
                             paste("leaves level", 2 * max(levels), "without cells"))
            }
        }
    }
})

# `values` on a longitude/latitude grid of `dx` x `dy` degree cells from its
# north-west corner
cells_raster <- function(values, west, north, dx, dy = dx) {
    raster <- terra::rast(nrows = nrow(values), ncols = ncol(values), xmin = west,
                          xmax = west + ncol(values) * dx, ymin = north - nrow(values) * dy,
                          ymax = north, crs = "EPSG:4326")
    terra::values(raster) <- as.vector(t(values))
    return(raster)
}

# A polygon over some rows and columns, just inside their edges
cell_box <- function(raster, rows, cols) {
    r <- terra::res(raster) * 0.4
    x <- terra::xFromCol(raster, range(cols)) + c(-1, 1) * r[1]
    y <- terra::yFromRow(raster, rev(range(rows))) + c(-1, 1) * r[2]
    return(terra::as.polygons(terra::ext(c(x, y)), crs = terra::crs(raster)))
}

# The part of `whole` that `polygon` touches
expect_part <- function(tile, whole, polygon) {
    part <- terra::mask(terra::crop(whole, terra::ext(tile), snap = "near"), polygon, touches = TRUE)
    return(expect_identical(values_of(tile), values_of(part)))
}

test_that("the limit of 85 degrees is one of the focal cells", {
    # Row 41 is centred at 85 degrees
    pattern <- matrix((seq_len(90 * 120) * 7) %% 10, 90, 120)
    condition <- cells_raster(0.1 + 0.09 * pattern, 20, 85.405, 0.01)
    everywhere <- terra::init(condition, 0.05)
    south <- cells_raster(ifelse(row(pattern) > 40, 0.05, 0), 20, 85.405, 0.01)
    inside <- cell_box(condition, 41:60, 40:70)
    beyond <- cell_box(condition, 40:60, 40:70)
    run <- function(...) return(run_outer(condition, lat_correction = TRUE, option = 1, ...))
    message <- "lat_correction supports focal cells up to 85 degrees latitude"
    expect_true(all(is.finite(values_of(run(polygon_mask = inside)))))
    expect_error(run(polygon_mask = beyond), message)
    expect_error(run(), message)
    for (gated in c(FALSE, TRUE)) {
        expect_part(run(pa_file = south, pa_to_pa = gated, polygon_mask = inside),
                    run(pa_file = south, pa_to_pa = gated), inside)
    }
    # Protected cells beyond the limit are destinations, not focal cells
    expect_identical(values_of(run(pa_file = everywhere, pa_to_pa = TRUE, polygon_mask = inside)),
                     values_of(run(pa_file = everywhere, polygon_mask = inside)))
    expect_error(run(pa_file = everywhere, polygon_mask = beyond), message)
})

test_that("levels follow the width of cells on rectangular geographic grids", {
    # Cells twice as many degrees wide as high, up to 1.29 times as wide in km at 50 degrees
    raster <- cells_raster(matrix(0.1 + 0.09 * ((seq_len(160 * 120) * 7) %% 10), 160, 120),
                           10, 66, 0.2, 0.1)
    radius <- 3 * 0.2 * .DEGREE_KM * cos(50 * pi / 180) * 2 * 0.999
    run <- function(levels, polygon = NULL) {
        return(run_outer(raster, levels = levels, radius_km = radius, lat_correction = TRUE,
                         option = 1, polygon_mask = polygon))
    }
    expect_message(whole <- run("auto"), "uses levels up to 2 for")
    expect_identical(values_of(run(2)), values_of(whole))
    north <- cell_box(raster, 1:30, 21:60)
    expect_message(tile <- run("auto", north), "uses levels up to 2 for")
    expect_part(tile, whole, north)
    # Level 4 has cells within the radius of the northern rows only
    expect_true(all(is.finite(values_of(run(c(2, 4), north)))))
    for (polygon in list(NULL, cell_box(raster, 131:160, 21:60))) {
        expect_error(run(c(2, 4), polygon), "leaves level 4 without cells, since the window of level 2")
    }
})

test_that("automatic levels stop at the raster, and a radius reaches beyond a cell", {
    condition <- raster_fixture()$condition
    for (radius in c(500, 1e6, 1e300)) {
        expect_message(auto <- run_outer(condition, levels = "auto", radius_km = radius),
                       "uses levels up to 8 for")
    }
    longer <- run_outer(condition, levels = c(2, 4, 8, 16, 32), radius_km = 500)
    expect_identical(values_of(auto), values_of(longer))
    for (levels in list("auto", 1)) {
        expect_error(run_outer(condition, levels = levels, radius_km = 0.5),
                     "^radius_km = 0.5 does not reach beyond the focal cell: use a radius above 0.5 km$")
    }
    for (value in list("FALSE", 1, NULL, NA)) {
        expect_error(run_outer(condition, lat_correction = value), "lat_correction must be TRUE or FALSE")
    }
})

test_that("a run whose reach needs much memory says so", {
    settings <- list(levels = c(1, 2), window_size = 3, n_threads = 2)
    expect_no_message(.memory_notice(c(1000, 1000), c(5, 5), settings))
    # Level 1: 7 x 7 cells; level 2: 2001 x 3001; 430 bytes each on two threads
    expect_message(.memory_notice(c(6000, 8000), c(1000, 1500), settings),
                   "about 10 GB of memory: 5.3 GB for the 6,000 x 8,000 cells.* 5.2 GB for the graphs of 2 threads")
})
