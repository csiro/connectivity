test_that("R reaches the frozen Rust and Python results without transposing cells", {
    cases <- list(
        list("circular", FALSE, FALSE, c(0.035048712, 0.060955435, 0.057493471, 0.023422170)),
        list("circular", FALSE, TRUE, c(0.031024139, 0.051964313, 0.050155673, 0.017629460)),
        list("circular", TRUE, FALSE, c(0.287772715, 0.330885977, 0.336357504, 0.270324707)),
        list("square", FALSE, FALSE, c(0.036377102, 0.062731005, 0.057909112, 0.023474086)),
        list("square", FALSE, TRUE, c(0.032299470, 0.053579751, 0.050377980, 0.017691970)),
        list("square", TRUE, FALSE, c(0.288276345, 0.334530979, 0.339540899, 0.269483536))
    )
    for (case in cases) {
        args <- multilevel(case[[1]], case[[2]], case[[3]])
        score <- do.call(connectivity_matrix, args)
        expect_identical(dim(score), c(13L, 14L))
        expect_true(all(abs(score[fixture_cells] - case[[4]]) <= 1e-6))
        expect_identical(is.na(score), args$mask)
    }
})

test_that("pa_mask marks protected destinations beyond the focal cells", {
    args <- multilevel(pa_to_pa = TRUE)
    whole <- do.call(connectivity_matrix, args)
    args$pa_mask <- args$mask
    args$mask <- args$mask | row(args$mask) > 6
    expect_identical(do.call(connectivity_matrix, args)[1:6, ], whole[1:6, ])
    args$pa_mask <- NULL
    expect_false(identical(do.call(connectivity_matrix, args)[1:6, ], whole[1:6, ]))
    args$pa_mask <- matrix(FALSE, 2, 3)
    expect_error(do.call(connectivity_matrix, args), "^pa_mask must be NULL or a logical matrix")
})

test_that("thread counts preserve complete results, including BERI", {
    for (beri in c(FALSE, TRUE)) {
        args <- multilevel(beri = beri)
        one <- do.call(connectivity_matrix, args)
        args$n_threads <- 2L
        expect_identical(do.call(connectivity_matrix, args), one)
    }
})

test_that("R missing values, dimnames and integer matrices are handled", {
    args <- multilevel()
    dimnames(args$condition) <- list(paste0("r", 1:13), paste0("c", 1:14))
    args$condition[2, 3] <- NaN
    score <- do.call(connectivity_matrix, args)
    expect_identical(dimnames(score), dimnames(args$condition))
    expect_true(is.na(score[2, 3]))
    score <- connectivity_matrix(matrix(1L, 4, 5), c(1000, 0, 0, 0, -1000, 0),
                                 levels = 1, n_threads = 1)
    expect_true(all(is.finite(score)))
    args <- multilevel()
    args$condition[,] <- NA_real_
    expect_true(all(is.na(do.call(connectivity_matrix, args))))
})

test_that("level 1 is inserted and optional traversal can be omitted", {
    args <- multilevel()
    args$traversal <- NULL
    expected <- do.call(connectivity_matrix, args)
    args$levels <- c(4, 2, 2)
    expect_identical(do.call(connectivity_matrix, args), expected)
})

test_that("invalid arguments fail before entering the core", {
    cases <- list(
        list(levels = c(1, 4)), list(levels = c(1, 3)),
        list(window_size = 4), list(outer_window = 1),
        list(lambdas = 0), list(lambdas = Inf), list(lambdas = numeric()),
        list(max_cost = 0), list(max_cost = NA_real_),
        list(n_threads = 0), list(n_threads = 1.5), list(offsets = c(-1, 0)),
        list(transform = rep(0, 6)), list(transform = 1:5),
        list(is_geo = NA), list(pa_to_pa = 1), list(window_mode = "hexagon"),
        list(condition = matrix(2, 13, 14)), list(condition = matrix(Inf, 13, 14)),
        list(mask = matrix(NA, 13, 14)), list(mask = matrix(FALSE, 2, 3)),
        list(traversal = matrix(0.5, 2, 3)), list(transgrids = list()),
        list(transgrids = list(array(0, c(13, 14, 2)), array(0, c(13, 14, 3)))),
        list(transgrids = list(array(0, c(2, 3, 2)))),
        list(nodata_crossing = "none"), list(nodata_crossing = NA),
        list(crossing_width = -1), list(crossing_width = Inf),
        list(crossing_cost = 0.5), list(crossing_cost = NaN)
    )
    for (change in cases) {
        args <- multilevel()
        args[names(change)] <- change
        expect_error(do.call(connectivity_matrix, args))
    }
    expect_error(do.call(connectivity_matrix, multilevel(beri = TRUE, pa_to_pa = TRUE)),
                 "pa_to_pa is only supported")
    args <- multilevel()
    args$lambdas <- 1e100
    expect_error(do.call(connectivity_matrix, args), "float32")
})
