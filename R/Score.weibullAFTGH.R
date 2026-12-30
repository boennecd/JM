Score.weibullAFTGH <-
function (thetas, return.fit = FALSE) {
    thetas <- relist(thetas, skeleton = list.thetas)
    betas <- thetas$betas
    sigma <- exp(thetas$log.sigma)
    gammas <- thetas$gammas
    alpha <- thetas$alpha
    Dalpha <- thetas$Dalpha
    sigma.t <- if (is.null(scaleWB)) exp(thetas$log.sigma.t) else scaleWB
    D <- thetas$D
    D <- if (diag.D) exp(D) else chol.transf(D)
    posterior <- evaluate(betas = betas, sigma = sigma, D = D, gammas = gammas,
                          alpha = alpha, Dalpha = Dalpha, baseline = sigma.t)
    joint_score(posterior = posterior, D = D, diag.D = diag.D, sigma = sigma,
                N = N, return.fit = return.fit)
}
