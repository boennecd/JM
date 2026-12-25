test_that(desc = "time integration gives the complete-data score for both Weibull models", code = {
    # Two subjects, three nodes and unequal risk-set sizes. Include a
    # negative posterior mass, as can occur with Genz-Keister quadrature.
    id <- c(1L, 2L)
    risk <- c(1L, 1L, 2L)
    d <- c(1, 0)
    mass <- rbind(c(-0.1, 0.6, 0.5), c(0.3, 0.5, 0.2))
    value <- list(matrix(data = seq_len(length.out = 6L) / 4, nrow = 2L),
                  matrix(data = seq_len(length.out = 9L) / 10, nrow = 3L))
    slope <- list(value[[1L]]^2, value[[2L]]^2)
    times <- c(1.2, 0.8)
    st <- c(0.3, 0.9, 0.4)
    weights <- c(0.6, 0.6, 0.8)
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
