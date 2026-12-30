LogLik.phGH <-
function (thetas, lambda0) {
    betas <- thetas[1:ncx]
    sigma <- exp(thetas[ncx + 1])
    gammas <- thetas[ncx + 1L + seq_len(length.out = ncww)]
    alpha <- thetas[ncx + ncww + 2]
    D <- thetas[seq(ncx + ncww + 3, length(thetas))]
    D <- if (diag.D) exp(D) else chol.transf(D)
    evaluate(betas = betas, sigma = sigma, D = D, gammas = gammas,
             alpha = alpha, Dalpha = NULL, baseline = lambda0, moments = FALSE)
}
