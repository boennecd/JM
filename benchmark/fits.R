# Run in a fresh R process for each installation. See the PR for commands.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 2L ||
          (length(x = args) == 3L && args[3L] == "--large"))
large <- length(x = args) == 3L
library(package = JM, lib.loc = args[1L])

long <- if (large) pbc2 else subset(x = pbc2, subset = as.integer(x = id) <= 80L)
event <- if (large) pbc2.id else subset(x = pbc2.id, subset = as.integer(x = id) <= 80L)
surv <- coxph(formula = Surv(time = years, event = status2) ~ drug,
              data = event, x = TRUE)

results <- list()
for (q in (if (large) 2L else 1:2)) {
    mixed <- lme(fixed = log(x = serBilir) ~ drug * year,
                 random = if (q == 1L) ~ 1 | id else ~ year | id, data = long)
    for (method in c("weibull-PH-aGH", "weibull-PH-GH")) {
        order <- if (method == "weibull-PH-aGH") 5L else if (q == 1L) 15L else 9L
        run <- function() {
            jointModel(lmeObject = mixed, survObject = surv, timeVar = "year",
                       method = method, control = list(GHk = order))
        }
        invisible(x = run())
        elapsed <- system.time(expr = fit <- run())
        seconds <- elapsed[["elapsed"]]
        cpu <- elapsed[["user.self"]] + elapsed[["sys.self"]]
        name <- paste(q, method, order)
        results[[name]] <- list(seconds = seconds, cpu = cpu, logLik = fit$logLik,
            parameters = unlist(x = fit$coefficients), score = fit$Score,
            se = sqrt(x = diag(x = vcov(object = fit))), iterations = fit$iters,
            convergence = fit$convergence)
        cat(name, seconds, fit$logLik, fit$iters, fit$convergence, cpu, "\n")
    }
}
saveRDS(object = results, file = args[2L])
