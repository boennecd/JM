test_that(desc = "the tensor rule integrates a correlated normal density", code = {
    # The upper triangular transform A maps z to b = A z.
    A <- matrix(data = c(2, 0, 0.5, 1.5), nrow = 2L)
    D <- tcrossprod(x = A)
    for (order in c(3L, 9L)) {
        grid <- gh_grid(control = list(GHk = order, typeGH = "simple",
            inv.chol.VC = A, det.inv.chol.VC = 3), dimension = 2L)
        expect_equal(object = nrow(x = grid$b), expected = order^2)
        conditional <- matrix(data = c(-1000, 0), nrow = 2L, ncol = order^2)
        result <- gh_integral(grid = grid, conditional = conditional, D = D,
                              moments = TRUE)
        expect_equal(object = result$logLik, expected = c(-1000, 0), tolerance = 1e-12)
        expect_equal(object = result$variance[1, ], expected = c(D), tolerance = 1e-12)
        expect_equal(object = result$mean, expected = matrix(data = 0, nrow = 2L,
                     ncol = 2L), tolerance = 1e-12)
    }
})

test_that(desc = "pseudo-adaptation gives the exact normal posterior", code = {
    # Prior N(0,1), observation y | b ~ N(b,s^2). The LME transformation
    # matches the posterior, so even three points suffice for two moments.
    y <- c(1, -3)
    s <- c(0.5, 2)
    mu <- y / (1 + s^2)
    sd <- s / sqrt(x = 1 + s^2)
    control <- list(GHk = 3L, typeGH = "adaptive", ranef = cbind(mu),
                    inv.chol.VCs = lapply(X = sd, FUN = as.matrix),
                    det.inv.chol.VCs = sd)
    grid <- gh_grid(control = control, dimension = 1L)
    value <- gh_predictor(grid = grid, Z = cbind(c(1, 1)), id = 1:2)
    ll <- dnorm(x = y, mean = value, sd = s, log = TRUE)
    result <- gh_integral(grid = grid, conditional = ll, D = 1, moments = TRUE)
    expect_equal(object = result$logLik,
                 expected = dnorm(x = y, sd = sqrt(x = 1 + s^2), log = TRUE))
    expect_equal(object = c(result$mean), expected = mu)
    expect_equal(object = c(result$variance), expected = sd^2)
    rows <- c(1L, 1L, 2L, 2L, 2L)
    expect_equal(object = gh_predictor(grid = grid, Z = cbind(rep(x = 1, times = 5)),
                                       id = rows), expected = value[rows, ])
})

test_that(desc = "the order is a positive integer per random effect", code = {
    for (order in list(0, -1, 2.5, NA, Inf, c(2, 3), "3"))
        expect_error(object = gh_rule(order = order, dimension = 2L), regexp = "GHk")
    for (order in c(1L, 65L)) {
        rule <- gh_rule(order = order, dimension = 1L)
        x <- c(rule$points)
        expect_equal(object = sum(rule$w * dnorm(x = x)), expected = 1)
        if (order > 1L)
            expect_equal(object = sum(rule$w * dnorm(x = x) * x^4), expected = 3)
    }
})

test_that(desc = "slope predictors select the same adaptive columns as a matrix", code = {
    # Two subjects per node, with a different slope for each subject.
    grid <- list(b = cbind(1:4, 5:8), w = c(1, 1), fixed = FALSE)
    Z <- cbind(c(2, 1))
    for (columns in list(2L, c(FALSE, TRUE), -1L)) {
        actual <- gh_predictor(grid = grid, Z = Z, id = 1:2, columns = columns)
        expect_equal(object = actual, expected = cbind(c(10, 6), c(14, 8)))
    }
})
