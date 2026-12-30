# Prepare one set of design matrices and row indices per fit. A survival
# record i belongs to subject event[i]. Each time node refers to one record.
joint_kernel <- function(rule, x, y, id, d, gram, event, risk, derivForm,
                         parameterization, model, log.weight, log.event,
                         baseline.score, fixed.shape = NULL) {
    grid_for <- grid_factory(rule = rule, x = x, y = y, id = id, d = d, gram = gram,
        event = event, risk = risk, derivForm = derivForm,
        parameterization = parameterization, model = model, log.weight = log.weight)
    n <- nrow(x = gram)
    m <- length(x = event)
    event <- as.integer(x = event)
    risk <- as.integer(x = risk)
    value <- parameterization != "slope"
    slope <- parameterization != "value"
    aft <- model == "aft"
    cox <- model == "cox"
    W <- x[["W"]]
    if (model %in% c("weibull", "aft"))
        W <- if (is.null(x = W)) matrix(data = 1, nrow = m) else cbind(1, W)
    X <- x$X
    XtX <- crossprod(x = X)
    V <- x$WintF.vl
    S <- x$WintF.sl
    Xt <- x$Xtime
    Xs <- if (cox) x$Xtime2 else x$Xs
    if (slope) {
        expand <- function(z) {
            ans <- matrix(data = 0, nrow = nrow(x = z), ncol = ncol(x = X))
            ans[, derivForm$indFixed] <- z
            ans
        }
        Dt <- expand(z = x$Xtime.deriv)
        Ds <- expand(z = x$Xs.deriv)
    }
    empty <- matrix(data = numeric(), nrow = 0L, ncol = 0L)
    absent <- list(empty, empty)
    # Derivative of the negative log likelihood with respect to a set
    # of coefficients shared by the event and time-integration rows.
    difference <- function(A, B, at.event, at.risk)
        c(crossprod(x = B, y = at.risk) - crossprod(x = A, y = at.event))
    Wr <- if (!is.null(x = W)) W[risk, , drop = FALSE]
    if (value) Vr <- V[risk, , drop = FALSE]
    if (slope) Sr <- S[risk, , drop = FALSE]

    function(betas, sigma, D, gammas, alpha, Dalpha, baseline, moments = TRUE,
             cox.update = FALSE) {
        grid <- grid_for(betas = betas, sigma = sigma, D = D, gammas = gammas,
                         alpha = alpha, Dalpha = Dalpha, baseline = baseline)
        if (is.null(x = grid)) {
            # An optimizer can backtrack. Scores and E-steps require a valid grid.
            if (!moments)
                return(Inf)
            stop("Cannot find a conditional mode with positive definite information")
        }
        k <- length(x = grid$w)
        markers <- function(beta) {
            list(value = if (value) list(c(Xt %*% beta) + grid$Ztime.b,
                                         c(Xs %*% beta) + grid$Zsb) else absent,
                 slope = if (slope) list(c(Dt %*% beta) + grid$Ztime.b.deriv,
                                         c(Ds %*% beta) + grid$Zsb.deriv) else absent)
        }
        survival <- function(g, a, da, b, predictor, mass) {
            eta <- if (is.null(x = W)) numeric(length = m) else c(W %*% g)
            survival_terms(subject = event, risk = risk, d = d,
                event_offset = eta + log.event(b = b),
                risk_offset = eta[risk] + log.weight(b = b),
                value = predictor$value, slope = predictor$slope,
                alpha = if (value) c(V %*% a) else numeric(),
                dalpha = if (slope) c(S %*% da) else numeric(),
                aft = aft, shape = if (aft) b else 1, n = n, k = k, mass = mass)
        }
        if (cox) {
            eta <- if (is.null(x = W)) numeric(length = m) else c(W %*% gammas)
            offset <- eta[risk] + log.weight(b = baseline)
            fixed <- c(Xs %*% betas)
            rates <- function(mass)
                cox_risk(b = grid$b, Z = x$Ztime2, risk = risk, fixed = fixed,
                         offset = offset, alpha = alpha, n = n, k = k, mass = mass)
            event.marker <- c(Xt %*% betas) + grid$Ztime.b
            conditional <- d * (eta + log.event(b = baseline) + alpha * event.marker) -
                rates(mass = empty)
        } else {
            marker <- markers(beta = betas)
            conditional <- survival(g = gammas, a = alpha, da = Dalpha, b = baseline,
                                    predictor = marker, mass = empty)$conditional
        }
        residual <- y - c(X %*% betas)
        joint <- add_longitudinal(survival = conditional, residual = residual,
                                  random = grid$Ztb, id = id, sigma = sigma)
        posterior <- gh_integral(grid = grid, conditional = joint, D = D, moments = moments)
        if (!moments)
            return(-sum(posterior))

        # Only the survival optimizer can need the individual masses after
        # this evaluation. Do not retain the conditional likelihood matrices
        # in the environment of the M-step callbacks.
        conditional <- joint <- NULL
        mass <- posterior$mass
        posterior$mass <- NULL

        # Integrate the complete-data score against the same posterior.
        # The optimizer often asks for the gradient immediately after the
        # objective. Both come from one pass over the risk sets.
        expected <- function(g, a, da, b) {
            z <- survival(g = g, a = a, da = da, b = b, predictor = marker,
                          mass = mass)
            score <- c(if (!is.null(x = W))
                           difference(A = W, B = Wr, at.event = d, at.risk = z$hazard),
                       if (value) difference(A = V, B = Vr, at.event = z$event.value,
                                             at.risk = z$risk.value),
                       if (slope) difference(A = S, B = Sr, at.event = z$event.slope,
                                             at.risk = z$risk.slope),
                       if (is.null(x = fixed.shape)) baseline.score(b = b, z = z))
            list(loss = z$loss, score = score, hazard = z$hazard)
        }
        if (cox) {
            z <- rates(mass = mass)
            current <- cox_statistics(z = z, W = W, Wr = Wr, d = d,
                event.mean = rowSums(x = mass * event.marker), update = cox.update)
        } else {
            current <- expected(g = gammas, a = alpha, da = Dalpha, b = baseline)
        }
        zb <- rowSums(x = x$Z * posterior$mean[id, , drop = FALSE])
        rss <- sum((residual - zb)^2) + sum(gram * posterior$variance)
        # Derivatives of the marker predictor with respect to fixed effects.
        At <- Ar <- 0
        if (value) {
            a <- c(V %*% alpha)
            At <- a * Xt
            Ar <- a[risk] * Xs
        }
        if (slope) {
            da <- c(S %*% Dalpha)
            At <- At + da * Dt
            Ar <- Ar + da[risk] * Ds
        }
        beta_score <- function(beta) {
            hz <- if (identical(x = beta, y = betas)) current$hazard else
                survival(g = gammas, a = alpha, da = Dalpha, b = baseline,
                         predictor = markers(beta = beta), mass = mass)$hazard
            difference(A = At, B = Ar, at.event = d, at.risk = hz) -
                c(crossprod(x = X, y = y - c(X %*% beta) - zb)) / sigma^2
        }
        beta_hessian <- function() {
            if (aft)
                return(fd.vec(x = betas, f = beta_score))
            H <- XtX / sigma^2 + crossprod(x = Ar, y = Ar * current$hazard)
            unname(obj = (H + t(x = H)) / 2)
        }
        result <- c(posterior, list(rss = rss, beta = beta_score(beta = betas),
                                    survival = current))
        if (cox) {
            if (cox.update) result$hessian <- beta_hessian()
            return(result)
        }
        c(result, list(hessian = beta_hessian, expected = expected))
    }
}

# A Cox M-step takes one Newton step at the current coefficients. For
# each risk row the rate and rate times marker give the score and cross
# derivatives. Only the sum of rate times marker squared is needed.
cox_statistics <- function(z, W, Wr, d, event.mean, update) {
    score <- c(if (!is.null(x = W))
                   c(crossprod(x = Wr, y = z$hazard) - crossprod(x = W, y = d)),
               sum(z$first) - sum(d * event.mean))
    result <- list(hazard = z$hazard, score = score)
    if (update) {
        H <- matrix(data = z$second)
        if (!is.null(x = W)) {
            mixed <- crossprod(x = Wr, y = z$first)
            H <- rbind(cbind(crossprod(x = Wr, y = Wr * z$hazard), mixed),
                       cbind(t(x = mixed), H))
        }
        result$hessian <- unname(obj = (H + t(x = H)) / 2)
    }
    result
}

# Cache only within one M-step. A new posterior invalidates the objective
# even when the survival parameters do not change.
survival_update <- function(thetas, skeleton, posterior, baseline, control) {
    last <- thetas
    evaluation <- posterior$survival
    evaluate <- function(par) {
        if (!identical(x = last, y = par)) {
            p <- relist(flesh = par, skeleton = skeleton)
            b <- if (!is.null(x = p$log.sigma.t)) exp(x = p$log.sigma.t) else
                if (!is.null(x = p$log.xi)) exp(x = p$log.xi) else
                if (!is.null(x = p$gammas.bs)) p$gammas.bs else baseline
            evaluation <<- posterior$expected(g = p[["gammas"]], a = p$alpha,
                                               da = p$Dalpha, b = b)
            last <<- par
        }
        evaluation
    }
    optim(par = thetas, fn = function(par) evaluate(par = par)$loss,
          gr = function(par) evaluate(par = par)$score, method = "BFGS",
          control = control)
}

joint_score <- function(posterior, D, diag.D, sigma, N, return.fit) {
    n <- nrow(x = posterior$mean)
    q <- ncol(x = posterior$mean)
    second <- matrix(data = colSums(x = posterior$second), nrow = q)
    if (diag.D) {
        score.b <- 0.5 * (n - diag(x = second) / D)
    } else {
        inverse <- solve(a = D)
        gradient <- n * inverse - inverse %*% second %*% inverse
        dD <- deriv.D(D = D)
        entries <- vapply(X = dD, FUN = function(z) sum(z * gradient),
                          FUN.VALUE = numeric(length = 1L))
        score.b <- drop(x = 0.5 * entries %*% jacobian2(L = attr(x = D, which = "L"), ncz = q))
    }
    score <- c(posterior$beta, N - posterior$rss / sigma^2,
               posterior$survival$score, score.b)
    if (return.fit)
        return(list(score = score, logLik = sum(posterior$logLik),
                    mean = posterior$mean, variance = posterior$variance))
    score
}
