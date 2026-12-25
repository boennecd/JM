check_order <- function(order, dimension) {
    if (!is.numeric(x = order) || length(x = order) != 1L ||
        !is.finite(x = order) || order < 1 || order != floor(x = order) ||
        order^dimension > .Machine$integer.max)
        stop("'GHk' must be a positive integer with a representable grid size.")
}

# JM integrates a joint density with respect to db. Remove the standard
# normal density in quadLik's weights before applying the change of variables.
gh_rule <- function(order, dimension) {
    check_order(order = order, dimension = dimension)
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

gh_grid <- function(control, dimension) {
    level <- control$genz.level
    if (is.null(x = level)) {
        order <- control$GHk
        check_order(order = order, dimension = dimension)
        rule <- tensor_rule(dimension = dimension, order = order)
        if (any(rule$w == 0))
            stop("Some Gauss-Hermite weights rounded to zero. Reduce 'GHk'.")
        level <- 0L
    } else {
        order <- 0L
        rule <- genz_rule(dimension = dimension, level = level)
    }
    # quadLik integrates against the standard normal measure. JM supplies
    # the current random-effects density, so cancel the reference density.
    rule$correction <- (dimension * log(x = 2 * pi) + rowSums(x = rule$points^2)) / 2
    rule$order <- order
    rule$level <- level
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
    rule$points <- NULL
    rule$b <- b
    rule$log.jacobian <- log(x = jacobian)
    rule$fixed <- control$typeGH == "simple"
    rule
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

gh_integral <- function(grid, conditional, D, moments) {
    prior <- dmvnorm(x = grid$b, mu = numeric(length = ncol(x = grid$b)),
                     Sigma = D, log = TRUE)
    result <- integrate_joint(b = grid$b, conditional = conditional, prior = c(prior),
        correction = grid$correction, jacobian = grid$log.jacobian, weights = grid$w,
        order = grid$order, level = grid$level, fixed = grid$fixed, moments = moments)
    if (moments && grid$fixed && ncol(x = grid$b) == 1L)
        result$variance <- c(result$variance)
    result
}
