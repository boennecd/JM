# JM integrates a joint density with respect to db. Remove the standard
# normal density in quadLik's weights before applying the change of variables.
gh_rule <- function(order, dimension) {
    if (!is.numeric(x = order) || length(x = order) != 1L ||
        !is.finite(x = order) || order < 1 || order != floor(x = order) ||
        order^dimension > .Machine$integer.max)
        stop("'GHk' must be a positive integer with a representable grid size.")
    rule <- quadLik::hermite_rule(order = order)
    if (any(rule$w == 0))
        stop("Some Gauss-Hermite weights rounded to zero. Reduce 'GHk'.")
    # Keep the first coordinate fastest and the nodes in descending order.
    index <- rev(x = seq_len(length.out = order))
    weight <- exp(x = log(x = rule$w) - dnorm(x = rule$x, log = TRUE))
    points <- matrix(data = 0, nrow = order^dimension, ncol = dimension)
    w <- 1
    for (j in seq_len(length.out = dimension)) {
        i <- rep(x = index, each = order^(j - 1L), length.out = nrow(x = points))
        points[, j] <- rule$x[i]
        w <- w * weight[i]
    }
    list(points = points, w = w)
}

# Each row contains the entries of b %*% t(b) in column-major order.
gh_products <- function(b) {
    q <- ncol(x = b)
    j <- seq_len(length.out = q)
    b[, rep(x = j, times = q), drop = FALSE] *
        b[, rep(x = j, each = q), drop = FALSE]
}

gh_grid <- function(control, dimension) {
    if (is.null(x = control$genz.level)) {
        rule <- gh_rule(order = control$GHk, dimension = dimension)
    } else {
        rule <- genz_rule(dimension = dimension, level = control$genz.level)
        # Sparse weights can be negative. Remove only the normal density.
        rule$w <- rule$w * exp(x = dimension * log(x = 2 * pi) / 2 +
                               rowSums(x = rule$points^2) / 2)
    }
    if (control$typeGH == "fully-adaptive")
        return(rule)
    if (control$typeGH == "simple") {
        b <- tcrossprod(x = rule$points, y = control$inv.chol.VC)
        dimnames(b) <- NULL
        jacobian <- control$det.inv.chol.VC
    } else {
        # Stack subjects within each node, as in the likelihood matrices.
        n <- nrow(x = control$ranef)
        b <- matrix(data = 0, nrow = n * nrow(x = rule$points), ncol = dimension)
        for (i in seq_len(length.out = n)) {
            rows <- seq.int(from = i, to = nrow(x = b), by = n)
            b[rows, ] <- t(x = control$inv.chol.VCs[[i]] %*% t(x = rule$points) +
                               control$ranef[i, ])
        }
        jacobian <- control$det.inv.chol.VCs
    }
    list(b = b, products = gh_products(b = b), w = rule$w,
         log.jacobian = log(x = jacobian), fixed = control$typeGH == "simple")
}

gh_predictor <- function(grid, Z, id, columns = seq_len(length.out = ncol(x = Z))) {
    if (grid$fixed)
        return(tcrossprod(x = Z, y = grid$b[, columns, drop = FALSE]))
    columns <- seq_len(length.out = ncol(x = grid$b))[columns]
    out <- 0
    for (j in seq_along(along.with = columns)) {
        values <- matrix(data = grid$b[, columns[j]], ncol = length(x = grid$w))
        out <- out + Z[, j] * values[id, , drop = FALSE]
    }
    out
}

# Scale each subject separately so that small likelihoods still contribute
# to the objective. The M-step and score apply grid$w to the density.
gh_integral <- function(grid, conditional, D, moments) {
    n <- nrow(x = conditional)
    prior <- dmvnorm(x = grid$b, mu = numeric(length = ncol(x = grid$b)),
                     Sigma = D, log = TRUE)
    if (grid$fixed)
        prior <- rep(x = prior, each = n)
    joint <- conditional + c(prior)
    dimnames(joint) <- NULL
    peak <- joint[cbind(seq_len(length.out = n), max.col(m = joint, ties.method = "first"))]
    peak[is.infinite(x = peak)] <- 0
    scaled <- exp(x = joint - peak)
    total <- c(scaled %*% grid$w)
    if (any(!is.finite(x = total) | total <= 0)) {
        if (!moments)
            return(-Inf)
        stop("Nonpositive or nonfinite quadrature integral. ",
             "Check the starting values, use more points or change the rule.")
    }
    logLik <- peak + log(x = total) + grid$log.jacobian
    if (!moments)
        return(logLik)

    density <- scaled / total
    expectation <- function(values) {
        if (grid$fixed)
            return(density %*% (values * grid$w))
        result <- matrix(data = 0, nrow = n, ncol = ncol(x = values))
        for (j in seq_len(length.out = ncol(x = values)))
            result[, j] <- (density * values[, j]) %*% grid$w
        result
    }
    mean <- expectation(values = grid$b)
    second <- expectation(values = grid$products)
    variance <- second - gh_products(b = mean)
    if (grid$fixed && ncol(x = mean) == 1L)
        variance <- c(variance)
    list(logLik = logLik, density = density, mean = mean,
         second = second, variance = variance)
}
