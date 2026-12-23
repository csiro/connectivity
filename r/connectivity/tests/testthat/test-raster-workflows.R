test_that("habitat options and window modes match frozen Python workflows", {
    fixture <- raster_fixture()
    for (option in 1:3) {
        actual <- do.call(connectedness, c(list(condition_file = fixture$condition, option = option), workflow_settings))
        expect_python_result(actual, paste0("option", option))
        expect_true(terra::compareGeom(actual, fixture$condition, stopOnError = FALSE))
    }
    square <- do.call(connectedness, c(list(condition_file = fixture$condition, window_mode = " SQUARE "), workflow_settings))
    expect_python_result(square, "square")
})

test_that("PARC preparation, protected targets and scales match Python", {
    fixture <- raster_fixture()
    for (gated in c(FALSE, TRUE)) {
        actual <- do.call(connectedness, c(list(condition_file = fixture$condition,
                                                pa_file = fixture$pa, pa_to_pa = gated, option = 2L), workflow_settings))
        expect_python_result(actual, if (gated) "parc_gated" else "parc")
    }
    scaled <- do.call(connectedness, c(list(condition_file = fixture$condition * 100,
                                            pa_file = fixture$pa * 100, scale = c(100, 100)), workflow_settings))
    expect_python_result(scaled, "parc")
    pa_only <- do.call(connectedness, c(list(condition_file = fixture$condition,
                                             pa_file = fixture$pa * 100, scale = list(NULL, 100)), workflow_settings))
    expect_python_result(pa_only, "parc")
    scaled_habitat <- do.call(connectedness, c(list(condition_file = fixture$condition * 100,
                                                    scale = 100, option = 1), workflow_settings))
    expect_python_result(scaled_habitat, "option1")
})

test_that("resistance fallback preserves condition nodata and warns", {
    fixture <- raster_fixture()
    expect_warning(actual <- do.call(connectedness, c(list(condition_file = fixture$condition,
                                                           resistance_file = fixture$resistance * 100, resistance_scale = 100, option = 1),
                                                      workflow_settings)), "valid condition but missing resistance")
    expect_python_result(actual, "resistance")
    blank <- fixture$resistance
    terra::values(blank) <- NA_real_
    expect_warning(fallback <- do.call(connectedness, c(list(condition_file = fixture$condition,
                                                             resistance_file = blank, option = 1), workflow_settings)), "missing resistance")
    expect_python_result(fallback, "option1")
})

test_that("positive infinite resistance has the maximum finite cost, as in Python", {
    fixture <- raster_fixture()
    resistance <- infinite_resistance(fixture)
    run <- function(surface) {
        return(do.call(connectedness, c(list(condition_file = fixture$condition,
                                             resistance_file = surface, option = 1), workflow_settings)))
    }
    expect_warning(actual <- run(resistance), "missing resistance")
    expect_python_result(actual, "resistance_inf")
    expect_warning(capped <- run(terra::clamp(resistance, upper = 1)), "missing resistance")
    expect_identical(terra::values(capped), terra::values(actual))
})

test_that("resistance on a 1 km pair distinguishes high cost from missing data", {
    land <- matrix(NA_real_, 4, 4)
    land[2, 2:3] <- 1
    condition <- fixture_raster(land)
    score <- function(value, scale = NULL, nodata = NULL) {
        surface <- matrix(-2, 4, 4)  # ignored outside habitat
        surface[2, 2:3] <- c(0, value)
        resistance <- fixture_raster(surface)
        if (!is.null(nodata)) {
            path <- tempfile(fileext = ".tif")
            on.exit(unlink(path))
            resistance <- terra::writeRaster(resistance, path, NAflag = nodata, datatype = "FLT4S")
        }
        out <- connectedness(condition, option = 1, resistance_file = resistance,
                             resistance_scale = scale, levels = 1, lambdas = 1, max_cost = 5,
                             nodata_crossing = NULL, n_threads = 1)
        return(values_of(out)[6])
    }
    expect_no_warning(top <- score(Inf))
    expect_equal(top, exp(-4), tolerance = 1e-7)
    expect_identical(top, score(1))
    expect_equal(score(50, scale = 100), exp(-2), tolerance = 1e-7)
    expect_warning(high <- score(2), "^1 cell.*resistance above 1")
    expect_identical(high, top)
    for (value in c(-0.25, -Inf)) {
        expect_error(score(value), "resistance_file values must not be negative")
    }
    for (sentinel in c(-9999, 999, Inf)) {
        expect_warning(fallback <- score(sentinel, nodata = sentinel), "^1 cell.*missing resistance")
        expect_equal(fallback, 1)
    }
})

test_that("BERI preserves scenario and band order and current-only results", {
    fixture <- raster_fixture()
    futures <- list(fixture$future)
    actual <- do.call(beri, c(list(condition_file = fixture$condition,
                                   current_file = fixture$current, future_files = futures), workflow_settings))
    expect_python_result(actual, "beri")
    expect_length(futures, 1L)
    current <- do.call(beri, c(list(condition_file = fixture$condition,
                                    current_file = fixture$current), workflow_settings))
    expect_python_result(current, "beri_current")
    expect_warning(resistance <- do.call(beri, c(list(condition_file = fixture$condition,
                                                      current_file = fixture$current, future_files = futures,
                                                      resistance_file = fixture$resistance), workflow_settings)), "missing resistance")
    expect_python_result(resistance, "beri_resistance")
    one_future <- do.call(beri, c(list(condition_file = fixture$condition,
                                       current_file = fixture$current, future_files = fixture$future), workflow_settings))
    expect_equal(terra::values(one_future), terra::values(actual))
    expect_error(do.call(beri, c(list(condition_file = fixture$condition,
                                      current_file = fixture$current, future_files = fixture$future[[1L]]), workflow_settings)), "band count")
})

test_that("geographic distances and polygon windows match Python", {
    fixture <- geographic_fixture(raster_fixture())
    actual <- do.call(connectedness, c(list(condition_file = fixture$condition, option = 1), workflow_settings))
    expect_python_result(actual, "geographic")
    large <- geographic_fixture(raster_fixture(93L, 101L))
    actual <- do.call(connectedness, c(list(condition_file = large$condition,
                                            polygon_mask = geographic_polygon(), option = 1), workflow_settings))
    expect_python_result(actual, "geographic_polygon")
})

test_that("projected units are converted and an absent CRS is diagnosed", {
    fixture <- raster_fixture()
    feet <- terra::deepcopy(fixture$condition)
    terra::ext(feet) <- terra::ext(as.vector(terra::ext(feet)) / (1200 / 3937))
    terra::crs(feet) <- "+proj=utm +zone=55 +datum=WGS84 +units=us-ft +no_defs"
    result <- do.call(connectedness, c(list(condition_file = feet, option = 1), workflow_settings))
    expect_python_result(result, "option1")
    expect_true(terra::same.crs(result, feet))
    unlabelled <- terra::deepcopy(fixture$condition)
    terra::crs(unlabelled) <- ""
    expect_warning(result <- do.call(connectedness, c(list(condition_file = unlabelled,
                                                           option = 1), workflow_settings)), "CRS is missing")
    expect_python_result(result, "option1")
})

test_that("single-band climate remains a 3D input to the matrix backend", {
    fixture <- raster_fixture()
    climate <- fixture$current[[1L]]
    actual <- do.call(beri, c(list(condition_file = fixture$condition,
                                   current_file = climate), workflow_settings))
    expected <- do.call(connectivity_matrix, c(list(
        condition = terra::as.array(fixture$condition)[, , 1L],
        transform = c(1000, 0, 500000, 0, -1000, 6000000),
        transgrids = list(terra::as.array(climate))), workflow_settings))
    expect_equal(terra::as.array(actual)[, , 1L], expected)
})

test_that("open and closed polygon analyses match non-zero-offset Python windows", {
    fixture <- raster_fixture(93L, 101L)
    polygon <- fixture_polygon()
    for (closed in c(FALSE, TRUE)) {
        actual <- do.call(connectedness, c(list(condition_file = fixture$condition,
                                                polygon_mask = polygon, closed_border = closed, option = 1), workflow_settings))
        expect_python_result(actual, if (closed) "polygon_closed" else "polygon_open")
        expect_equal(unname(as.vector(terra::ext(actual))), c(544000, 551000, 5955000, 5962000))
    }
    parc <- do.call(connectedness, c(list(condition_file = fixture$condition,
                                          pa_file = fixture$pa, pa_to_pa = TRUE, polygon_mask = polygon), workflow_settings))
    expect_python_result(parc, "polygon_parc")
    climate <- do.call(beri, c(list(condition_file = fixture$condition,
                                    current_file = fixture$current, future_files = list(fixture$future),
                                    polygon_mask = polygon), workflow_settings))
    expect_python_result(climate, "polygon_beri")
    closed <- do.call(beri, c(list(condition_file = fixture$condition,
                                   current_file = fixture$current, future_files = list(fixture$future),
                                   polygon_mask = polygon, closed_border = TRUE), workflow_settings))
    expect_python_result(closed, "polygon_beri_closed")
    geographic <- geographic_fixture(raster_fixture())
    climate <- do.call(beri, c(list(condition_file = geographic$condition,
                                    current_file = geographic$current,
                                    future_files = list(geographic$future)), workflow_settings))
    expect_python_result(climate, "geographic_beri")
})

test_that("polygon outputs keep every touched cell when bounds fall inside pixels", {
    fixture <- raster_fixture(93L, 101L)
    run <- function(closed) {
        return(do.call(connectedness, c(list(condition_file = fixture$condition,
                                             polygon_mask = offpixel_polygon(), closed_border = closed,
                                             option = 1), workflow_settings)))
    }
    closed <- run(TRUE)
    expect_python_result(closed, "offpixel_closed")
    # Python's open-border crop drops two touched rows and one touched column.
    open <- run(FALSE)
    expect_equal(unname(as.vector(terra::ext(open))), c(524000, 543000, 5960000, 5979000))
    expect_true(terra::compareGeom(open, closed, stopOnError = FALSE))
    expect_identical(is.na(terra::values(open)), is.na(terra::values(closed)))
})

test_that("terra file IO preserves values, metadata and nodata", {
    fixture <- raster_fixture()
    paths <- vapply(fixture[c("condition", "current", "future")], function(raster) {
        path <- tempfile(fileext = ".tif")
        terra::writeRaster(raster, path, datatype = "FLT4S", NAflag = -9999)
        return(path)
    }, character(1))
    filename <- tempfile(fileext = ".tif")
    result <- do.call(connectedness, c(list(condition_file = paths[["condition"]],
                                            option = 1, filename = filename), workflow_settings))
    expect_true(file.exists(filename))
    expect_python_result(result, "option1")
    expect_true(terra::compareGeom(result, fixture$condition, stopOnError = FALSE))
    expect_equal(terra::datatype(result), "FLT4S")
    expect_error(do.call(connectedness, c(list(condition_file = paths[["condition"]],
                                               filename = filename), workflow_settings)), "exist")
    climate <- do.call(beri, c(list(condition_file = paths[["condition"]],
                                    current_file = paths[["current"]], future_files = paths[["future"]]), workflow_settings))
    expect_python_result(climate, "beri")
})

test_that("band selects one layer of condition rasters only", {
    fixture <- raster_fixture(93L, 101L)
    series <- function(raster) return(c(raster^0.5, raster, raster^1.5))
    condition <- series(fixture$condition)
    pa <- series(fixture$pa)
    resistance <- series(fixture$resistance)
    k <- 3L
    path <- tempfile(fileext = ".tif")
    single <- tempfile(fileext = ".tif")
    terra::writeRaster(condition, path)
    terra::writeRaster(condition[[k]], single)
    climate <- list(current_file = fixture$current, future_files = list(fixture$future))
    analyse <- function(fun, ...) {
        # The fixture's resistance is missing at some valid condition cells.
        return(suppressWarnings(do.call(fun, c(list(...), workflow_settings))))
    }
    run <- function(fun, ...) return(terra::values(analyse(fun, ...)))
    polygon <- fixture_polygon()
    for (border in list(list(), list(polygon_mask = polygon),
                        list(polygon_mask = polygon, closed_border = TRUE))) {
        # Layer k of a series, a file or a SpatRaster, gives the result of layer k alone.
        expected <- do.call(run, c(list(connectedness, condition_file = condition[[k]], option = 1), border))
        for (input in list(condition, path, terra::rast(path))) {
            expect_identical(do.call(run, c(list(connectedness, condition_file = input, band = k,
                                                 option = 1), border)), expected)
        }
        expect_identical(do.call(run, c(list(connectedness, condition_file = single, option = 1), border)),
                         expected)
        # Transgrids keep all their layers.
        expect_identical(
            do.call(run, c(list(beri, condition_file = condition, resistance_file = resistance[[k]],
                                band = k), climate, border)),
            do.call(run, c(list(beri, condition_file = condition[[k]],
                                resistance_file = resistance[[k]]), climate, border)))
    }
    # Single-layer PA and resistance rasters are used with every layer.
    expect_identical(
        run(connectedness, condition_file = condition, pa_file = fixture$pa,
            resistance_file = fixture$resistance, band = k),
        run(connectedness, condition_file = condition[[k]], pa_file = fixture$pa,
            resistance_file = fixture$resistance))
    expect_identical(run(connectedness, condition_file = fixture$condition, band = 1),
                     run(connectedness, condition_file = fixture$condition))
    # Errors
    expect_error(analyse(connectedness, condition_file = condition),
                 "^condition_file must have exactly one layer; choose one with band$")
    # PA and resistance rasters must have one layer, whatever band is
    single_only <- paste0(" must have exactly one layer, but it has 3; band selects a layer of ",
                          "condition_file only, so write the layer to use to a single-band raster first$")
    expect_error(analyse(beri, condition_file = fixture$condition, current_file = fixture$current,
                         resistance_file = resistance),
                 paste0("^resistance_file", single_only))
    expect_error(analyse(connectedness, condition_file = condition[[k]], pa_file = pa),
                 paste0("^pa_file", single_only))
    expect_error(analyse(connectedness, condition_file = condition, pa_file = pa, band = k),
                 paste0("^pa_file", single_only))
    expect_error(analyse(connectedness, condition_file = condition, resistance_file = resistance,
                         band = k),
                 paste0("^resistance_file", single_only))
    expect_error(analyse(connectedness, condition_file = condition, band = 4),
                 "^band must be between 1 and 3, the number of layers in condition_file$")
    expect_error(analyse(connectedness, condition_file = fixture$condition, band = 2),
                 "^band must be between 1 and 1, the number of layers in condition_file$")
    for (band in list(0, -1, 1.5, TRUE, "1", c(1, 2), NA)) {
        expect_error(analyse(beri, condition_file = condition, current_file = fixture$current, band = band),
                     "^band must contain")
    }
})

test_that("empty domains and input validation have predictable results", {
    fixture <- raster_fixture()
    blank <- fixture$condition
    terra::values(blank) <- NA_real_
    actual <- do.call(connectedness, c(list(condition_file = blank), workflow_settings))
    expect_true(all(is.na(terra::values(actual))))
    none <- fixture$pa
    terra::values(none) <- 0
    actual <- do.call(connectedness, c(list(condition_file = fixture$condition,
                                            pa_file = none), workflow_settings))
    expect_true(all(is.na(terra::values(actual))))
    shifted <- terra::shift(fixture$pa, dx = 500)
    expect_error(do.call(connectedness, c(list(condition_file = fixture$condition,
                                               pa_file = shifted), workflow_settings)), "same grid")
    for (change in list(list(option = 4), list(scale = -1), list(scale = c(1, 2, 3)),
                        list(window_size = 4), list(levels = c(2, 8)))) {
        args <- utils::modifyList(c(list(condition_file = fixture$condition), workflow_settings), change)
        expect_error(do.call(connectedness, args))
    }
    adjusted <- utils::modifyList(workflow_settings, list(outer_window = 1))
    expect_message(do.call(connectedness, c(list(condition_file = fixture$condition), adjusted)), "increased")
})

test_that("PARC of a polygon is the whole raster's within it", {
    fixture <- raster_fixture(93L, 101L)
    for (gated in c(FALSE, TRUE)) {
        run <- function(polygon = NULL) {
            return(do.call(connectedness, c(list(condition_file = fixture$condition, pa_file = fixture$pa,
                                                 pa_to_pa = gated, polygon_mask = polygon), workflow_settings)))
        }
        tile <- run(fixture_polygon())
        whole <- terra::crop(run(), terra::ext(tile), snap = "near")
        expect_identical(values_of(tile), values_of(terra::mask(whole, fixture_polygon(), touches = TRUE)))
    }
})

test_that("condition, protected-area and resistance values are checked as in Python", {
    fixture <- raster_fixture()
    run <- function(condition = fixture$condition, ...) {
        return(do.call(connectedness, c(list(condition_file = condition, option = 1, ...), workflow_settings)))
    }
    top <- terra::ifel(fixture$condition == 1, 1 + 5e-7, fixture$condition)
    expect_identical(values_of(run(top)), values_of(run()))
    percent <- fixture$condition * 100
    message <- " values must be in \\[0, 1\\] once divided by .*, but they range from 10 to 100$"
    expect_error(run(percent), paste0("^condition_file", message))
    expect_error(run(pa_file = percent), paste0("^pa_file", message))
    expect_error(run(fixture$condition - 0.2), "^condition_file values .* range from -0.1 to 0.8$")
    expect_error(run(resistance_file = fixture$condition - 0.2),
                 "^resistance_file values must not be negative, but they go down to -0.1")
    high <- fixture$condition + 0.05
    expect_warning(actual <- run(resistance_file = high),
                   "^[0-9]+ cell\\(s\\) have resistance above 1, which costs as much as 1")
    expect_no_warning(capped <- run(resistance_file = terra::clamp(high, upper = 1)))
    expect_identical(values_of(actual), values_of(capped))
})
