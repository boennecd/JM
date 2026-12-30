# Check whether the difference in the final scores is consistent with the
# optimizer stopping at slightly different parameters. Run first on master
# and pass its saved result to the second run as the third argument.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) %in% c(2L, 3L))
library(package = JM, lib.loc = args[1L])
long <- subset(x = pbc2, subset = as.integer(x = id) <= 80L)
event <- subset(x = pbc2.id, subset = as.integer(x = id) <= 80L)
mixed <- lme(fixed = log(x = serBilir) ~ drug * year,
             random = ~ 1 | id, data = long)
cox <- coxph(formula = Surv(time = years, event = status2) ~ drug,
             data = event, x = TRUE)
capture <- new.env()
trace(what = "fd.vec", where = asNamespace(ns = "JM"), print = FALSE,
      tracer = quote({
          capture$theta <- x
          capture$score <- f
          capture$fn <- environment(fun = f)$LogLik.weibullGH
      }))
fit <- jointModel(lmeObject = mixed, survObject = cox, timeVar = "year",
                  method = "weibull-PH-aGH", control = list(GHk = 5L))
untrace(what = "fd.vec", where = asNamespace(ns = "JM"))
theta <- capture$theta
reference <- if (length(x = args) == 3L) readRDS(file = args[3L]) else NULL
common <- if (is.null(x = reference)) theta else reference$theta
step <- 1e-5 * pmax(1, abs(x = common))
gradient <- vapply(X = seq_along(along.with = common), FUN = function(i) {
    h <- numeric(length = length(x = common))
    h[i] <- step[i]
    (capture$fn(thetas = common + h) - capture$fn(thetas = common - h)) / (2 * step[i])
}, FUN.VALUE = numeric(length = 1L))
ans <- list(theta = theta, gradient = gradient,
            at.ref = capture$score(thetas = common), at.fit = capture$score(thetas = theta),
            hessian = fit$Hessian, standard.errors = sqrt(x = diag(x = vcov(object = fit))))
saveRDS(object = ans, file = args[2L])
if (!is.null(x = reference)) {
    delta <- theta - common
    change <- ans$at.fit - reference$at.fit
    print(x = c(score.delta = max(abs(x = change)),
                score.common = max(abs(x = ans$at.ref - reference$at.ref)),
                fd = max(abs(x = gradient - ans$at.ref)),
                hessian.error = max(abs(x = c(ans$hessian %*% delta) - change))))
}
