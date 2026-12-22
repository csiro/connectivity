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
    expect_message(run_outer(fixture$condition, levels = 1, radius_km = 20),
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
