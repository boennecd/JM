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

test_that(desc = "tensor weights match the coordinates of each row across batches", code = {
    # 6^3 points require more than one quadLik batch. Reconstruct the
    # product from each row without assuming an order for the coordinates.
    rule <- tensor_rule(dimension = 3L, order = 6L)
    axis <- quadLik::hermite_rule(order = 6L)
    expect_identical(object = dim(x = rule$points), expected = c(216L, 3L))
    expect_null(object = dim(x = rule$w))
    expected <- rep(x = 1, times = 216L)
    for (j in 1:3) {
        index <- match(x = rule$points[, j], table = axis$x)
        expected <- expected * axis$w[index]
    }
    expect_equal(object = rule$w, expected = expected, tolerance = 1e-14)
})

test_that(desc = "sparse grid weights integrate mixed moments across batches", code = {
    rule <- genz_rule(dimension = 2L, level = 16L)
    expect_equal(object = nrow(x = rule$points), expected = 285L)
    expect_null(object = dim(x = rule$w))
    expect_true(object = any(rule$w < 0))
    x <- rule$points[, 1]
    y <- rule$points[, 2]
    expect_equal(object = sum(rule$w), expected = 1)
    expect_equal(object = sum(rule$w * x^4 * y^4), expected = 9)
    expect_equal(object = sum(rule$w * x^3 * y^2), expected = 0)
    grid <- gh_grid(control = list(typeGH = "simple", genz.level = 16L,
        inv.chol.VC = diag(x = 2L), det.inv.chol.VC = 1), dimension = 2L)
    # Concentrate the density at just one negative-weight point.
    conditional <- matrix(data = -1000, nrow = 1L, ncol = length(x = rule$w))
    conditional[1, which.min(x = rule$w)] <- 0
    expect_error(object = gh_integral(grid = grid, conditional = conditional,
                 D = diag(x = 2L), moments = TRUE), regexp = "Nonpositive")
    expect_equal(object = gh_integral(grid = grid, conditional = conditional,
                 D = diag(x = 2L), moments = FALSE), expected = -Inf)
})

test_that(desc = "full adaptation uses joint modes and curvature", code = {
    # log f(b) = r*b - b^2/2 - exp(b). Choose r to put each mode at m.
    m <- c(-1, 0.5)
    z <- c(-1, 0, 1)
    grid <- adaptive_nodes(points = cbind(z), linear = cbind(m + exp(x = m)),
        gram = cbind(c(0, 0)), prior = cbind(1), design = cbind(c(1, 1)),
        offset = c(0, 0), id = 1:2, a = c(0, 0), shape = 1)
    sd <- 1 / sqrt(x = 1 + exp(x = m))
    expect_equal(object = c(grid$b), expected = c(m + outer(X = sd, Y = z)),
                 tolerance = 1e-8)
    expect_equal(object = grid$log.jacobian, expected = log(x = sd),
                 tolerance = 1e-8)
})

test_that(desc = "only objective trials can reject a failed conditional mode", code = {
    # One subject with a random intercept. A trial log hazard of 1000
    # overflows at the initial mode and prevents construction of the grid.
    one <- cbind(1)
    x <- list(X = one, Z = one, Xtime = one, Ztime = one, Xs = one, Zs = one,
              WintF.vl = one, Ws.intF.vl = one)
    rule <- gh_grid(control = list(typeGH = "fully-adaptive", GHk = 3L), dimension = 1L)
    evaluate <- joint_kernel(rule = rule, x = x, y = 0, id = 1L, d = 0, gram = one,
        event = 1L, risk = 1L, derivForm = NULL, parameterization = "value",
        model = "weibull", log.weight = function(b) 0, log.event = function(b) 0,
        baseline.score = function(b, z) 0)
    trial <- function(gamma, moments)
        evaluate(betas = 0, sigma = 1, D = 1, gammas = gamma, alpha = 1,
                 Dalpha = NULL, baseline = 1, moments = moments)
    expect_equal(object = trial(gamma = 1000, moments = FALSE), expected = Inf)
    expect_error(object = trial(gamma = 1000, moments = TRUE), regexp = "conditional mode")
    expect_true(object = is.finite(x = trial(gamma = 0, moments = FALSE)))
})
