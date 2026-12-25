# Use a fresh process for each library, mode and workload. In "native"
# mode, start R under a sampling profiler. Keep instrumentation out of timings.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 4L)
library(package = JM, lib.loc = args[1L])
mode <- match.arg(arg = args[2L], choices = c("cpu", "allocations", "native"))
workload <- match.arg(arg = args[3L], choices = c("fixed", "pseudo", "sparse"))
path <- args[4L]
long <- subset(x = pbc2, subset = as.integer(x = id) <= 80L)
event <- subset(x = pbc2.id, subset = as.integer(x = id) <= 80L)
surv <- coxph(formula = Surv(time = years, event = status2) ~ drug,
              data = event, x = TRUE)
mixed <- lme(fixed = log(x = serBilir) ~ drug * year,
             random = ~ year | id, data = long)
control <- switch(workload, fixed = list(GHk = 9L), pseudo = list(GHk = 5L),
                  sparse = list(typeGH = "fully-adaptive", genz.level = 16L))
method <- if (workload == "pseudo") "weibull-PH-aGH" else "weibull-PH-GH"
run <- function() jointModel(lmeObject = mixed, survObject = surv,
                             timeVar = "year", method = method, control = control)
warm <- run()
stopifnot(warm$convergence == 0)
invisible(x = gc())
if (mode == "cpu") Rprof(filename = path, interval = 0.01)
if (mode == "allocations") Rprofmem(filename = path)
reps <- if (mode == "allocations") 1L else if (workload == "sparse") 4L else 12L
for (i in seq_len(length.out = reps)) {
    fit <- run()
    stopifnot(fit$convergence == 0, abs(x = warm$logLik - fit$logLik) < 1e-7)
}
if (mode == "cpu") Rprof(filename = NULL)
if (mode == "allocations") Rprofmem(filename = NULL)
cat(workload, warm$n, warm$logLik, warm$iters, reps, "\n")
