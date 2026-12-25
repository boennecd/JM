LogLik.splineGH <-
function (thetas) {
    thetas <- relist(thetas, skeleton = list.thetas)
    betas <- thetas$betas
    sigma <- exp(thetas$log.sigma)
    gammas <- thetas[["gammas"]]
    gammas.bs <- thetas$gammas.bs
    alpha <- thetas$alpha
    Dalpha <- thetas$Dalpha
    D <- thetas$D
    D <- if (diag.D) exp(D) else chol.transf(D)
    evaluate(betas = betas, sigma = sigma, D = D, gammas = gammas,
             alpha = alpha, Dalpha = Dalpha, baseline = gammas.bs, moments = FALSE)
}
