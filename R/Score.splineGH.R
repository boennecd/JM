Score.splineGH <-
function (thetas, return.fit = FALSE) {
    thetas <- relist(thetas, skeleton = list.thetas)
    betas <- thetas$betas
    sigma <- exp(thetas$log.sigma)
    gammas <- thetas[["gammas"]]
    gammas.bs <- thetas$gammas.bs
    alpha <- thetas$alpha
    Dalpha <- thetas$Dalpha
    D <- thetas$D
    D <- if (diag.D) exp(D) else chol.transf(D)
    posterior <- evaluate(betas = betas, sigma = sigma, D = D, gammas = gammas,
                          alpha = alpha, Dalpha = Dalpha, baseline = gammas.bs)
    joint_score(posterior = posterior, D = D, diag.D = diag.D, sigma = sigma,
                N = N, return.fit = return.fit)
}
