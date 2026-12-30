# The Cox M-step only needs expectations at the current coefficients.
# Pass the grid transformation to C++ once for fixed and pseudo-adaptive
# rules. Fully adaptive fits locate the mode for each new parameter vector.
cox_kernel <- function(control, x, y, id, d, gram, risk, log.weight, log.event) {
    q <- ncol(x = x$Z)
    level <- control$genz.level
    if (is.null(x = level)) {
        order <- control$GHk
        check_order(order = order, dimension = q)
        level <- 0L
    } else {
        order <- 0L
    }
    fixed <- control$typeGH == "simple"
    transform <- if (fixed) {
        list(center = matrix(data = 0, nrow = 1L, ncol = q),
             spread = matrix(data = control$inv.chol.VC, nrow = q * q),
             jac = log(x = control$det.inv.chol.VC))
    } else if (control$typeGH == "adaptive") {
        list(center = control$ranef,
             spread = matrix(data = unlist(x = control$inv.chol.VCs, use.names = FALSE),
                             nrow = q * q),
             jac = log(x = control$det.inv.chol.VCs))
    } else {
        list()
    }
    data <- cox_design(x = x, y = y, d = d, gram = gram, id = as.integer(x = id),
                       risk = as.integer(x = risk), transform = transform,
                       order = order, level = level)
    function(betas, sigma, D, gammas, alpha, baseline, moments = TRUE, cox.update = FALSE) {
        if (!is.matrix(x = D))
            D <- diag(x = D, nrow = q)
        if (is.null(x = gammas))
            gammas <- numeric()
        ans <- cox_integrate(data = data, beta = betas, sigma = sigma, D = D,
            gamma = gammas, alpha = alpha, jump = log.weight(b = baseline),
            event = log.event(b = baseline),
            moments = moments, update = cox.update)
        if (!moments)
            return(-sum(ans))
        if (fixed && q == 1L)
            ans$variance <- c(ans$variance)
        ans
    }
}
