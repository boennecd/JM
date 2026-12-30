phGH.fit <-
function (x, y, id, initial.values, parameterization, derivForm, control) {
    # response vectors
    logT <- as.vector(y$logT)
    d <- as.vector(y$d)
    y <- as.vector(y$y)
    # Design matrices retained for coefficient names and fitted values.
    Z <- dropAttr(mat = x$Z)
    Ztime <- dropAttr(mat = x$Ztime)
    Ztime2 <- dropAttr(mat = x$Ztime2)
    WW <- x$W
    # sample size settings
    ncx <- ncol(x = x$X)
    ncz <- ncol(Z)
    ncww <- if (is.null(WW)) 0 else ncol(WW)
    n <- length(logT)
    N <- length(y)
    ni <- as.vector(tapply(id, id, length))
    # crossproducts and others
    ZtZ <- lapply(split(Z, id), function (x) crossprod(matrix(x, ncol = ncz)))
    names(ZtZ) <- NULL
    ZtZ <- matrix(unlist(ZtZ), n, ncz * ncz, TRUE)
    Time <- exp(logT)
    unqT <- sort(unique(Time[d == 1]))
    indT <- x$indT
    nk <- as.vector(sapply(split(indT, indT), length))
    ind.L1 <- unlist(lapply(nk, seq, from = 1))
    ind.L2 <- colSums(d * outer(Time, unqT, "=="))
    ind.T0 <- match(Time, unqT)
    # Random-effects quadrature
    rule <- gh_grid(control = control, dimension = ncz)
    log.weight <- function(b) log(x = b[ind.L1])
    evaluate <- joint_kernel(rule = rule, x = x, y = y, id = id, d = d, gram = ZtZ,
        event = seq_len(length.out = n), risk = indT, derivForm = derivForm,
        parameterization = parameterization, model = "cox",
        log.weight = log.weight, log.event = function(b) {
            result <- log(x = b[ind.T0])
            result[is.na(x = ind.T0)] <- 0
            result
        }, baseline.score = function(b, z) NULL)
    # initial values
    betas <- as.vector(initial.values$betas)
    sigma <- initial.values$sigma
    gammas <- as.vector(initial.values$gammas)
    alpha <- as.vector(initial.values$alpha)
    lambda0 <- initial.values$lambda0
    D <- initial.values$D
    diag.D <- !is.matrix(D)
    if (!diag.D) dimnames(D) <- NULL else names(D) <- NULL
    # fix environments for functions
    environment(LogLik.phGH) <- environment(Score.phGH) <- environment()
    old <- options(warn = (-1))
    on.exit(options(old))
    # EM iterations
    iter <- control$iter.EM
    Y.mat <- matrix(0, iter + 1, ncx + 1)
    T.mat <- matrix(0, iter + 1, ncww + 1)
    B.mat <- if (diag.D) matrix(0, iter + 1, ncz) else matrix(0, iter + 1, ncz * ncz)
    lgLik <- numeric(iter + 1)
    conv <- TRUE
    for (it in 1:iter) {
        # save parameter values in matrix
        Y.mat[it, ] <- c(betas, sigma)
        T.mat[it, ] <- c(gammas, alpha)
        B.mat[it,] <- D
        
        for (attempt in 1:2) {
            # E-step
            posterior <- evaluate(betas = betas, sigma = sigma, D = D, gammas = gammas,
                                  alpha = alpha, Dalpha = NULL, baseline = lambda0)
            lgLik[it] <- sum(posterior$logLik)
            if (it <= 5 || lgLik[it] > lgLik[it - 1] || attempt == 2L)
                break
            lambda0 <- lambda0.old
        }

        # print results if verbose
        if (control$verbose) {
            cat("\n\niter:", it, "\n")
            cat("log-likelihood:", lgLik[it], "\n")
            cat("betas:", round(betas, 4), "\n")
            cat("sigma:", round(sigma, 4), "\n")
            if (!is.null(WW))
                cat("gammas:", round(gammas, 4), "\n")
            cat("alpha:", round(alpha, 4), "\n")
            cat("D:", if (!diag.D) round(D[lower.tri(D, TRUE)], 4) else round(D, 4), "\n")
        }
        
        # check convergence
        if (it > 5 && attempt == 1L) {
            thets1 <- c(Y.mat[it - 1, ], T.mat[it - 1, ], B.mat[it - 1, ])
            thets2 <- c(Y.mat[it, ], T.mat[it, ], B.mat[it, ])
            check1 <- max(abs(thets2 - thets1) / (abs(thets1) + control$tol1)) < control$tol2
            check2 <- (lgLik[it] - lgLik[it - 1]) < control$tol3 * (abs(lgLik[it - 1]) + control$tol3)
            if (check1 || check2) {
                conv <- FALSE
                if (control$verbose)
                    cat("\n\nconverged!\n")
                break
            }
        }
        if (iter == 0) break
               
        # M-step
        if (it > 2) {
            sigman <- sqrt(x = posterior$rss / N)
            Dn <- matrix(data = colMeans(x = posterior$second, na.rm = TRUE),
                         nrow = ncz, ncol = ncz)
            Dn <- if (diag.D) diag(Dn) else 0.5 * (Dn + t(Dn))
            Hbetas <- nearPD(M = posterior$hessian())
            scbetas <- posterior$beta
            betasn <- betas - c(solve(Hbetas, scbetas))
            thetas <- c(gammas, alpha)
            gradient <- function(par)
                posterior$expected(g = par[seq_len(length.out = ncww)],
                                   a = par[ncww + 1L], da = NULL, b = lambda0)$score
            Hthetas <- nearPD(M = fd.vec(x = thetas, f = gradient))
            thetasn <- thetas - c(solve(a = Hthetas, b = posterior$survival$score))
        }
        ee <- posterior$survival$hazard / lambda0[ind.L1]
        lambda0n <- ind.L2 / as.vector(tapply(ee, ind.L1, sum, na.rm = TRUE))
        
        # update parameter values
        if (it > 2) {
            betas <- betasn
            sigma <- sigman
            D <- Dn
            gammas <- thetasn[seq_len(ncww)]
            alpha <- thetasn[ncww + 1]
        }
        lambda0.old <- lambda0
        lambda0 <- lambda0n
    }
    thetas <- c(betas, log(sigma), gammas, alpha, if (diag.D) log(D) else chol.transf(D))
    # The last M-step can change the parameters after the last E-step.
    final <- Score.phGH(thetas = thetas, return.fit = TRUE)
    Score <- final$score
    lgLik <- final$logLik
    post.b <- final$mean
    post.vb <- final$variance
    # calculate Hessian matrix
    if (control$verbose) cat("\ncalculating Hessian...\n")
    Hessian <- if (control$numeriDeriv == "fd") {
        fd.vec(thetas, Score.phGH, eps = control$eps.Hes)
    } else { 
        cd.vec(thetas, Score.phGH, eps = control$eps.Hes)
    }
    names(betas) <- names(initial.values$betas)
    if (!diag.D) dimnames(D) <- dimnames(initial.values$D) else names(D) <- names(initial.values$D)
    names(gammas) <- colnames(x$W)
    nams <- c(paste("Y.", c(names(betas), "sigma"), sep = ""), paste("T.", c(names(gammas), "alpha"), sep = ""),
        paste("B.", if (!diag.D) paste("D", seq(1, ncz * (ncz + 1) / 2), sep = "") else names(D), sep = ""))
    dimnames(Hessian) <- list(nams, nams)
    colnames(post.b) <- colnames(x$Z)
    list(coefficients = list(betas = betas, sigma = sigma, gammas = gammas, alpha = alpha, 
        lambda0 = cbind("basehaz" = lambda0, "time" = unqT), D = as.matrix(D)), Score = Score, Hessian = Hessian, 
        logLik = lgLik, EB = list(post.b = post.b, post.vb = post.vb, 
                                  Zb = rowSums(x = Z * post.b[id, ], na.rm = TRUE),
        Ztimeb = rowSums(Ztime * post.b), Ztime2b = rowSums(Ztime2 * post.b[indT, ])), 
        indexes = list(indT = indT, ind.L1 = ind.L1), iters = it, convergence = conv, 
        n = n, N = N, ni = ni, d = d, id = id)
}
