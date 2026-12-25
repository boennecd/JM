# Time the optimizer callbacks at identical starting values. Run in a fresh
# process for each installation. The setup and Hessian are outside the timer.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 2L ||
          (length(x = args) == 3L && args[3L] == "--fully-adaptive"))
full <- length(x = args) == 3L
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
    })
    list(value = value, seconds = elapsed[["elapsed"]] / repetitions,
         cpu = (elapsed[["user.self"]] + elapsed[["sys.self"]]) / repetitions)
}
results <- list()
# Fully adaptive rules require a JM revision that supports these controls.
cases <- if (full) {
    list(GH9 = list(typeGH = "fully-adaptive", GHk = 9L),
         GK16 = list(typeGH = "fully-adaptive", genz.level = 16L))
} else {
    list(fixed = list(GHk = 9L), pseudo = list(GHk = 5L))
}
for (label in names(x = cases)) {
    method <- if (label == "pseudo") "weibull-PH-aGH" else "weibull-PH-GH"
    control <- c(cases[[label]], list(iter.EM = 0L, only.EM = TRUE))
    fit <- jointModel(lmeObject = mixed, survObject = surv, timeVar = "year",
                      method = method, control = control)
    reps <- if (full) 5L else 20L
    fn <- measure(callback = capture$objective, par = capture$par, repetitions = reps)
    gr <- measure(callback = capture$score, par = capture$par, repetitions = reps)
    stopifnot(abs(x = fn$value + fit$logLik) < 1e-6,
              max(abs(x = gr$value - fit$Score)) < 1e-6)
    results[[label]] <- list(par = capture$par, fn = fn, gr = gr)
    cat(label, fit$n, fn$seconds, gr$seconds, "\n")
}
untrace(what = "fd.vec", where = asNamespace(ns = "JM"))
saveRDS(object = results, file = args[2L])
