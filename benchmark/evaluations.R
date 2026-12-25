# Time the optimizer callbacks at identical starting values. Run in a fresh
# process for each installation. The setup and Hessian are outside the timer.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 2L)
library(package = JM, lib.loc = args[1L])
surv <- coxph(formula = Surv(time = years, event = status2) ~ drug,
              data = pbc2.id, x = TRUE)
mixed <- lme(fixed = log(x = serBilir) ~ drug * year,
             random = ~ year | id, data = pbc2)

# JM binds the callbacks to a fit-specific environment. Capture them at
# the first Hessian call without instrumenting the timed functions.
capture <- new.env()
trace(what = "fd.vec", where = asNamespace(ns = "JM"), print = FALSE,
      tracer = quote({
          capture$par <- x
          capture$score <- f
          capture$objective <- environment(fun = f)$LogLik.weibullGH
      }))
measure <- function(callback, par, repetitions) {
    value <- callback(par)
    stopifnot(all(is.finite(x = value)))
    elapsed <- system.time(expr = {
        for (i in seq_len(length.out = repetitions))
            callback(par)
    })[["elapsed"]]
    list(value = value, seconds = elapsed / repetitions)
}
results <- list()
for (method in c("weibull-PH-GH", "weibull-PH-aGH")) {
    order <- if (method == "weibull-PH-GH") 9L else 5L
    fit <- jointModel(lmeObject = mixed, survObject = surv, timeVar = "year",
                      method = method, control = list(GHk = order, iter.EM = 0L,
                                                      only.EM = TRUE))
    fn <- measure(callback = capture$objective, par = capture$par, repetitions = 20L)
    gr <- measure(callback = capture$score, par = capture$par, repetitions = 20L)
    stopifnot(abs(x = fn$value + fit$logLik) < 1e-6,
              max(abs(x = gr$value - fit$Score)) < 1e-6)
    results[[method]] <- list(par = capture$par, fn = fn, gr = gr)
    cat(method, fit$n, order, fn$seconds, gr$seconds, "\n")
}
untrace(what = "fd.vec", where = asNamespace(ns = "JM"))
saveRDS(object = results, file = args[2L])
