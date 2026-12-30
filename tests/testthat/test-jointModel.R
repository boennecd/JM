for (mode in c("adaptive", "fully-adaptive")) {
    test_that(desc = paste("Cox risk sets use each subject's nodes with", mode), code = {
        long <- subset(x = pbc2, subset = as.integer(x = id) <= 80L)
        event <- subset(x = pbc2.id, subset = as.integer(x = id) <= 80L)
        mixed <- lme(fixed = log(x = serBilir) ~ drug * year,
                     random = ~ 1 | id, data = long)
        formula <- if (mode == "adaptive")
            Surv(time = years, event = status2) ~ drug else Surv(time = years, event = status2) ~ 1
        cox <- coxph(formula = formula,
                     data = event, x = TRUE)
        control <- if (mode == "adaptive") list(GHk = 25L) else list(genz.level = 16L)
        control$typeGH <- mode
        # The first two steps update only the baseline. Exercise both
        # Newton updates before checking the likelihood by direct integration.
        control$iter.EM <- 3L
        fit <- jointModel(lmeObject = mixed, survObject = cox, timeVar = "year",
                          method = "Cox-PH-aGH",
                          control = control)
        par <- fit$coefficients
        jumps <- par$lambda0[, "basehaz"]
        times <- sort(x = unique(x = event$years[event$status2 == 1]))
        expect_equal(object = par$lambda0[, "time"], expected = times)
        expect_true(object = all(jumps > 0))

        # Integrate each subject's joint density directly over a random intercept.
        # All risk-set terms for a subject contain the same exp(alpha * b).
        residual <- fit$y$y - c(fit$x$X %*% par$betas)
        linear <- if (is.null(x = fit$x$W)) numeric(length = nrow(x = event)) else
            c(fit$x$W %*% par$gammas)
        rate <- linear + par$alpha * c(fit$x$Xtime %*% par$betas)
        risk <- linear[fit$x$indT] + par$alpha * c(fit$x$Xtime2 %*% par$betas)
        reference <- vapply(X = seq_along(along.with = event$years), FUN = function(i) {
            r <- residual[fit$id == i]
            hazard <- sum(jumps[times <= event$years[i]] * exp(x = risk[fit$x$indT == i]))
            log.event <- if (event$status2[i] == 1)
                log(x = jumps[times == event$years[i]]) + rate[i] else 0
            density <- function(b) {
                longitudinal <- (sum(r) * b - length(x = r) * b^2 / 2) / par$sigma^2
                survival <- event$status2[i] * par$alpha * b - hazard * exp(x = par$alpha * b)
                dnorm(x = b, sd = sqrt(x = par$D[1])) * exp(x = longitudinal + survival)
            }
            area <- integrate(f = density, lower = -Inf, upper = Inf,
                              rel.tol = 1e-10, abs.tol = 0)$value
            sum(dnorm(x = r, sd = par$sigma, log = TRUE)) + log.event + log(x = area)
        }, FUN.VALUE = numeric(length = 1L))
        expect_lt(object = abs(x = fit$logLik - sum(reference)), expected = 1e-7)
    })
}

test_that(desc = "fixed quadrature preserves the intercept and slope fit", code = {
    long <- subset(x = pbc2, subset = as.integer(x = id) <= 80L)
    event <- subset(x = pbc2.id, subset = as.integer(x = id) <= 80L)
    mixed <- lme(fixed = log(x = serBilir) ~ drug * year,
                 random = ~ year | id, data = long)
    cox <- coxph(formula = Surv(time = years, event = status2) ~ drug,
                 data = event, x = TRUE)
    fit <- jointModel(lmeObject = mixed, survObject = cox, timeVar = "year",
                      method = "weibull-PH-GH",
                      control = list(GHk = 5L, iter.EM = 3L, only.EM = TRUE))

    # JM 7ca2f68, survival 3.8-3. Review these three-step values if the
    # starting values or EM updates change. Allow for optimizer rounding.
    expect_equal(object = fit$logLik, expected = -762.088119115, tolerance = 1e-6)
    expect_equal(object = unname(obj = fit$coefficients$alpha),
                 expected = 1.116190092, tolerance = 1e-5)
})

for (mode in c("simple", "fully-adaptive")) {
    test_that(desc = paste(mode, "Genz-Keister fits use the selected level"), code = {
        long <- subset(x = pbc2, subset = as.integer(x = id) <= 80L)
        event <- subset(x = pbc2.id, subset = as.integer(x = id) <= 80L)
        mixed <- lme(fixed = log(x = serBilir) ~ drug * year,
                     random = ~ 1 | id, data = long)
        cox <- coxph(formula = Surv(time = years, event = status2) ~ drug,
                     data = event, x = TRUE)
        fit <- jointModel(lmeObject = mixed, survObject = cox, timeVar = "year",
                          control = list(typeGH = mode, GHk = 3L, genz.level = 16L))
        expect_true(object = fit$convergence == 0)
        expect_true(object = all(is.finite(x = fit$Score)))
        report <- capture.output(print(x = summary(object = fit)))
        expect_true(object = any(grepl(pattern = "Genz-Keister", x = report)))
        # A low-order tensor grid gives different estimates here. These
        # broad intervals allow for variation in the optimizer's stopping point.
        target <- if (mode == "simple") -781.173 else -776.030
        expect_lt(object = abs(x = fit$logLik - target), expected = 0.01)
    })
}

test_that(desc = "an intercept-only random effect has zero derivative", code = {
    long <- subset(x = pbc2, subset = as.integer(x = id) <= 80L)
    event <- subset(x = pbc2.id, subset = as.integer(x = id) <= 80L)
    mixed <- lme(fixed = log(x = serBilir) ~ drug * year + I(year^2),
                 random = ~ 1 | id, data = long)
    cox <- coxph(formula = Surv(time = years, event = status2) ~ 1, data = event, x = TRUE)
    deriv <- list(fixed = ~ 1 + drug + I(2 * year), indFixed = c(3, 5, 4),
                  random = ~ 1, indRandom = FALSE)
    for (model in c("weibull-PH-GH", "spline-PH-GH", "piecewise-PH-GH", "weibull-AFT-GH")) {
        fit <- jointModel(lmeObject = mixed, survObject = cox, timeVar = "year",
                          method = model, parameterization = "slope", derivForm = deriv,
                          control = list(typeGH = "fully-adaptive", GHk = 5L,
                                         iter.EM = 1L, only.EM = TRUE))
        expect_equal(object = fit$EB$Ztimeb.deriv, expected = numeric(length = nrow(x = event)))
        expect_true(object = all(is.finite(x = fit$Score)))
    }
})
