test_that(desc = "time integration gives the complete-data score for both Weibull models", code = {
    # Split the first record across two runs of time points and include
    # both zero and negative posterior masses.
    id <- c(1L, 2L)
    risk <- c(1L, 1L, 2L, 1L)
    d <- c(1, 0)
    mass <- rbind(c(-0.1, 0.6, 0.5), c(0.3, 0.7, 0))
    value <- list(matrix(data = seq_len(length.out = 6L) / 4, nrow = 2L),
                  matrix(data = seq_len(length.out = 12L) / 10, nrow = 4L))
    slope <- list(value[[1L]]^2, value[[2L]]^2)
    times <- c(1.2, 0.8)
    st <- c(0.2, 0.6, 0.4, 1)
    weights <- c(0.4, 0.4, 0.8, 0.4)
    par <- c(0.1, 0.5, -0.3, 0.2)
    for (aft in c(FALSE, TRUE)) {
        # Direct evaluation, independent of the compiled risk-set reduction.
        loss <- function(p) {
            b <- exp(x = p[4L])
            eta <- p[1L] + p[2L] * value[[1L]] + p[3L] * slope[[1L]]
            rate <- exp(x = p[1L] + p[2L] * value[[2L]] + p[3L] * slope[[2L]])
            if (!aft)
                rate <- rate * b * st^(b - 1)
            total <- rowsum(x = rate * weights, group = risk)
            log.time <- if (aft) log(x = total) else log(x = times)
            hazard <- eta + p[4L] + (b - 1) * log.time
            sum(mass * ((if (aft) total^b else total) - d * hazard))
        }
        shape <- exp(x = par[4L])
        event <- rep(x = par[1L], times = 2L)
        offset <- par[1L] + log(x = weights)
        if (!aft) {
            event <- event + par[4L] + (shape - 1) * log(x = times)
            offset <- offset + par[4L] + (shape - 1) * log(x = st)
        }
        z <- survival_terms(subject = id, risk = risk, d = d, event_offset = event,
                            risk_offset = offset, value = value, slope = slope,
                            alpha = rep(x = par[2L], times = 2L),
                            dalpha = rep(x = par[3L], times = 2L),
                            aft = aft, shape = shape, n = 2L, k = 3L, mass = mass)
        gradient <- c(sum(z$hazard) - sum(d), sum(z$risk.value) - sum(z$event.value),
                      sum(z$risk.slope) - sum(z$event.slope),
                      if (aft) z$log.shape else sum(z$hazard * (1 + shape * log(x = st))) -
                          sum(d * (1 + shape * log(x = times))))
        step <- 1e-5
        reference <- apply(X = diag(x = 4L) * step, MARGIN = 2L,
                           FUN = function(h) (loss(p = par + h) - loss(p = par - h)) / (2 * step))
        expect_equal(object = z$loss, expected = loss(p = par), tolerance = 1e-12)
        expect_equal(object = gradient, expected = reference, tolerance = 1e-8)
    }
})

test_that(desc = "posterior masses and moments agree across quadLik batches", code = {
    for (level in list(NULL, 16L)) {
        grid <- gh_grid(control = list(typeGH = "simple", GHk = 13L, genz.level = level,
            inv.chol.VC = diag(x = 2L), det.inv.chol.VC = 1), dimension = 2L)
        b <- grid$b
        conditional <- rbind(0.3 * b[, 1L] - 0.2 * b[, 2L] - 1200, -b[, 1L]^2)
        result <- gh_integral(grid = grid, conditional = conditional, D = diag(x = 2L),
                              moments = TRUE)
        # With the prior as the proposal, only the conditional term remains.
        weights <- t(x = exp(x = conditional + c(1200, 0))) * grid$w
        mass <- t(x = weights) / colSums(x = weights)
        expect_equal(object = result$mass, expected = mass, tolerance = 1e-12)
        expect_equal(object = result$mean, expected = mass %*% b, tolerance = 1e-12)
        expect_equal(object = result$second[, 2L], expected = c(mass %*% (b[, 1L] * b[, 2L])),
                     tolerance = 1e-12)
    }
})

test_that(desc = "accelerated time stays on the log scale for very small rates", code = {
    absent <- list(matrix(data = 0), matrix(data = 0))
    for (offset in c(-712, -749, -1000)) {
        z <- survival_terms(subject = 1L, risk = c(1L, 1L), d = 1,
            event_offset = offset, risk_offset = offset + log(x = c(0.25, 0.75)),
            value = absent, slope = absent, alpha = numeric(), dalpha = numeric(),
            aft = TRUE, shape = 1.3, n = 1L, k = 1L, mass = matrix(data = 1))
        expect_equal(object = z$loss, expected = -log(x = 1.3) - 1.3 * offset)
        expect_equal(object = z$hazard, expected = -0.3 * c(0.25, 0.75))
    }
})

test_that(desc = "Cox risk moments use each subject's signed posterior", code = {
    # Two nodes, three subjects. Subject 2 has no rows in the risk set.
    risk <- c(1L, 3L, 1L)
    Z <- cbind(1, c(0.5, 0.1, 0.7))
    fixed <- c(-1, 0, 0.5)
    offset <- c(-0.2, -0.5, 0.2)
    mass <- rbind(c(1.1, -0.1), c(0.5, 0.5), c(0.3, 0.7))
    for (stride in c(1L, 3L)) {
        b <- cbind(seq_len(length.out = 2L * stride) / 5,
                   -seq_len(length.out = 2L * stride) / 3)
        marker <- vapply(X = 0:1, FUN = function(j) {
            rows <- j * stride + if (stride == 1L) rep(x = 1L, times = 3L) else risk
            fixed + rowSums(x = Z * b[rows, , drop = FALSE])
        }, FUN.VALUE = numeric(length = 3L))
        rate <- exp(x = offset + 0.8 * marker)
        terms <- function(weights)
            cox_risk(b = b, Z = Z, risk = risk, fixed = fixed, offset = offset,
                     alpha = 0.8, n = 3L, k = 2L, mass = weights)
        ll <- terms(weights = matrix(data = numeric(), nrow = 0L, ncol = 0L))
        expect_equal(object = ll, expected = rbind(rate[1, ] + rate[3, ], 0, rate[2, ]))
        z <- terms(weights = mass)
        weighted <- rate * mass[risk, ]
        expect_equal(object = z$hazard, expected = rowSums(x = weighted))
        expect_equal(object = z$first, expected = rowSums(x = weighted * marker))
        expect_equal(object = z$second, expected = sum(weighted * marker^2))
    }
})

test_that(desc = "quadLik returns every distinct second moment across batches", code = {
    # Six points on each axis span two batches. An asymmetric likelihood
    # distinguishes all three off-diagonal entries and their signs.
    grid <- gh_grid(control = list(typeGH = "simple", GHk = 6L,
        inv.chol.VC = diag(x = 3L), det.inv.chol.VC = 1), dimension = 3L)
    loglik <- t(x = grid$b %*% c(0.3, -0.5, 0.8))
    fit <- gh_integral(grid = grid, conditional = loglik, D = diag(x = 3L),
                       moments = TRUE)
    w <- grid$w * exp(x = c(loglik))
    second <- crossprod(x = grid$b, y = grid$b * (w / sum(w)))
    expect_equal(object = c(fit$second), expected = c(second), tolerance = 1e-13)
    expect_equal(object = c(fit$variance), expected = c(second - crossprod(x = fit$mean)),
                 tolerance = 1e-13)
})

test_that(desc = "the Cox M-step uses the curvature of the frozen posterior", code = {
    # Two subjects, with one and two event times in their risk sets.
    risk <- c(1L, 2L, 2L)
    d <- c(1, 0)
    Z <- cbind(c(1, 1))
    X <- cbind(1, c(0, 1))
    Xr <- cbind(1, c(0, 0, 1))
    grid <- gh_grid(control = list(typeGH = "simple", GHk = 5L,
        inv.chol.VC = cbind(1), det.inv.chol.VC = 1), dimension = 1L)
    beta <- c(0.3, -0.5)
    y <- c(0.4, -0.1)
    alpha <- -0.8
    lambda <- c(0.1, 0.1, 0.2)
    for (W in list(NULL, cbind(c(1, 0), c(0, 2)))) {
        g <- if (!is.null(x = W)) c(0.1, 0.25) else numeric()
        x <- list(X = X, Z = Z, Xtime = X, Ztime = Z, Xtime2 = Xr, Ztime2 = Z[risk, , drop = FALSE],
                  W = W, WintF.vl = Z)
        evaluate <- joint_kernel(rule = grid, x = x, y = y, id = 1:2, d = d, gram = Z,
            event = 1:2, risk = risk, derivForm = NULL, parameterization = "value",
            model = "cox", log.weight = function(b) log(x = b),
            log.event = function(b) log(x = b[c(1, 3)]), baseline.score = function(b, z) NULL)
        summary <- evaluate(betas = beta, sigma = 1, D = 1, gammas = g,
                            alpha = alpha, Dalpha = NULL, baseline = lambda, cox.update = TRUE)
        expect_null(object = summary$mass)
        expect_false(object = any(vapply(X = summary, FUN = is.function,
                                         FUN.VALUE = logical(length = 1L))))

        # Independently enumerate the nodes and differentiate the expected
        # negative log likelihood with the posterior weights held fixed.
        node <- c(grid$b)
        offset <- function(gamma) if (is.null(x = W)) c(0, 0) else c(W %*% gamma)
        loss <- function(beta, gamma, a) {
            marker <- outer(X = c(X %*% beta), Y = node, FUN = "+")
            risk.marker <- outer(X = c(Xr %*% beta), Y = node, FUN = "+")
            rate <- lambda * exp(x = offset(gamma = gamma)[risk] + a * risk.marker)
            (y - marker)^2 / 2 + rowsum(x = rate, group = risk) -
                d * (offset(gamma = gamma) + a * marker)
        }
        w <- t(x = grid$w * t(x = exp(x = -loss(beta = beta, gamma = g, a = alpha))))
        w <- w / rowSums(x = w)
        p <- c(beta, g, alpha)
        objective <- function(par)
            sum(w * loss(beta = par[1:2], gamma = par[2L + seq_along(along.with = g)],
                         a = par[length(x = par)]))
        # Centered differences with a 1e-4 step have O(1e-8) truncation
        # error here. Allow for cancellation of nearby loss values.
        step <- 1e-4
        basis <- diag(x = length(x = p)) * step
        gradient <- function(par) apply(X = basis, MARGIN = 2L, FUN = function(h)
            (objective(par = par + h) - objective(par = par - h)) / (2 * step))
        H <- apply(X = basis, MARGIN = 2L, FUN = function(h)
            (gradient(par = p + h) - gradient(par = p - h)) / (2 * step))
        expect_equal(object = c(summary$beta, summary$survival$score),
                     expected = gradient(par = p), tolerance = 1e-7)
        expect_equal(object = summary$hessian, expected = H[1:2, 1:2], tolerance = 1e-7)
        expect_equal(object = summary$survival$hessian,
                     expected = H[-(1:2), -(1:2), drop = FALSE], tolerance = 1e-7)
    }
})
