# Time just the Cox E-step, including both Newton blocks. This benchmark
# compares 27d1b93 and later revisions that have a separate E-step function.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 4L)
library(package = JM, lib.loc = args[1L])
n <- as.integer(x = args[2L])
mode <- args[3L]
long <- subset(x = pbc2, subset = as.integer(x = id) <= n)
event <- subset(x = pbc2.id, subset = as.integer(x = id) <= n)
mixed <- lme(fixed = log(x = serBilir) ~ drug * year, random = ~ year | id, data = long)
surv <- coxph(formula = Surv(time = years, event = status2) ~ drug, data = event, x = TRUE)

# Capture the same starting parameters before the EM loop in each build.
loop <- which(x = vapply(X = as.list(x = body(fun = JM:::phGH.fit)),
    FUN = function(expr) is.call(x = expr) && identical(x = expr[[1L]], y = as.name(x = "for")),
    FUN.VALUE = logical(length = 1L)))
stopifnot(length(x = loop) == 1L)
trace(what = "phGH.fit", where = asNamespace(ns = "JM"), print = FALSE, at = loop,
      tracer = quote({
          assign(x = "step", value = evaluate, envir = .GlobalEnv)
          assign(x = "pars", value = list(betas = betas, sigma = sigma, D = D,
                 gammas = gammas, alpha = alpha, baseline = lambda0, cox.update = TRUE),
                 envir = .GlobalEnv)
      }))
invisible(x = jointModel(lmeObject = mixed, survObject = surv, timeVar = "year",
    method = "Cox-PH-GH", control = list(iter.EM = 0L, GHk = 7L, typeGH = mode)))
untrace(what = "phGH.fit", where = asNamespace(ns = "JM"))
if ("Dalpha" %in% names(x = formals(fun = step)))
    pars <- c(pars, list(Dalpha = NULL))
run <- function() do.call(what = step, args = pars)
fields <- run()
count <- if (n == 312L) 12L else 60L
times <- replicate(n = 4L, expr = system.time(expr = {
    for (i in seq_len(length.out = count)) run()
})[1:3] / count)
print(x = times)
saveRDS(object = list(fields = fields, times = times), file = args[4L])
