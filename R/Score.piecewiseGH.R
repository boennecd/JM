Score.piecewiseGH <-
function (thetas, return.fit = FALSE) {
    thetas <- relist(thetas, skeleton = list.thetas)
    betas <- thetas$betas
    sigma <- exp(thetas$log.sigma)
    gammas <- thetas$gammas
    alpha <- thetas$alpha
    Dalpha <- thetas$Dalpha
    xi <- exp(thetas$log.xi)
    D <- thetas$D
    D <- if (diag.D) exp(D) else chol.transf(D)
    posterior <- evaluate(betas = betas, sigma = sigma, D = D, gammas = gammas,
                          alpha = alpha, Dalpha = Dalpha, baseline = xi)
    joint_score(posterior = posterior, D = D, diag.D = diag.D, sigma = sigma,
                N = N, return.fit = return.fit)
}
