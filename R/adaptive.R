# Prepare time and subject indices once per fit. EM holds the resulting grid
# fixed during the M-step. Likelihood and score calls get their own grid.
grid_factory <- function(rule, x, y, id, d, gram, event, risk, derivForm,
                         parameterization, model, log.weight) {
    q <- ncol(x = x$Z)
    n <- nrow(x = gram)
    value <- parameterization != "slope"
    slope <- parameterization != "value"
    cox <- model == "cox"
    if (cox) {
        x$Zs <- x$Ztime2
        x$Xs <- x$Xtime2
    }
    subject <- event[risk]
    random <- seq_len(length.out = q)[derivForm$indRandom]
    if (slope) {
        # Embed the random slope design in all random-effect coordinates.
        slope_design <- function(z) {
            out <- matrix(data = 0, nrow = nrow(x = z), ncol = q)
            if (length(x = random))
                out[, random] <- z
            out
        }
        zt <- slope_design(z = x$Ztime.deriv)
        zs <- slope_design(z = x$Zs.deriv)
    }

    predictors <- function(grid) {
        grid$Ztb <- gh_predictor(grid = grid, Z = x$Z, id = id)
        if (value) {
            grid$Ztime.b <- gh_predictor(grid = grid, Z = x$Ztime, id = event)
            if (!cox)
                grid$Zsb <- gh_predictor(grid = grid, Z = x$Zs, id = subject)
        }
        if (slope) {
            grid$Ztime.b.deriv <- gh_predictor(grid = grid, Z = zt, id = event)
            grid$Zsb.deriv <- gh_predictor(grid = grid, Z = zs, id = subject)
        }
        grid
    }

    if (is.null(x = rule$points)) {
        prepared <- predictors(grid = rule)
        return(function(...) prepared)
    }

    function(betas, sigma, D, gammas, alpha, Dalpha, baseline) {
        # Terms in the conditional log density that vary with b. The
        # longitudinal data give a quadratic and events add a linear term.
        linear <- rowsum(x = x$Z * (y - c(x$X %*% betas)), group = id) / sigma^2
        event.design <- design <- marker <- 0
        if (value) {
            at.event <- if (cox) alpha else c(x$WintF.vl %*% alpha)
            at.risk <- if (cox) alpha else c(x$Ws.intF.vl %*% alpha)
            event.design <- at.event * x$Ztime
            design <- at.risk * x$Zs
            marker <- at.risk * c(x$Xs %*% betas)
        }
        if (slope) {
            at.event <- c(x$WintF.sl %*% Dalpha)
            at.risk <- c(x$Ws.intF.sl %*% Dalpha)
            event.design <- event.design + at.event * zt
            design <- design + at.risk * zs
            marker <- marker + at.risk * c(x$Xs.deriv %*% betas[derivForm$indFixed])
        }
        linear <- linear + rowsum(x = d * event.design, group = event)
        eta <- numeric(length = length(x = event))
        if (model %in% c("weibull", "aft")) {
            eta <- eta + gammas[1L]
            gammas <- gammas[-1L]
        }
        if (!is.null(x = x[["W"]]) && length(x = gammas))
            eta <- eta + c(x$W %*% gammas)
        offset <- marker + eta[risk] + log.weight(b = baseline)
        shape <- if (model == "aft") baseline else 1
        a <- if (model == "aft") (shape - 1) * d else numeric(length = n)
        prior <- if (is.matrix(x = D)) solve(a = D) else diag(x = 1 / D, nrow = q)
        grid <- adaptive_nodes(points = rule$points, linear = linear,
                               gram = gram / sigma^2, prior = prior,
                               design = design, offset = offset, id = subject,
                               a = a, shape = shape)
        if (is.null(x = grid))
            return(NULL)
        grid$fixed <- FALSE
        grid$w <- rule$w
        grid$order <- rule$order
        grid$level <- rule$level
        grid$correction <- rule$correction
        predictors(grid = grid)
    }
}
