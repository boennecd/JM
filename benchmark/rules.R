# Compare all rules on the same subjects. With iter.EM = 0, the parameters
# stay at the common starting values. Short runs can give Hessian warnings.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 2L)
library(package = JM, lib.loc = args[1L])

long <- subset(x = pbc2, subset = as.integer(x = id) <= 80L)
event <- subset(x = pbc2.id, subset = as.integer(x = id) <= 80L)
surv <- coxph(formula = Surv(time = years, event = status2) ~ drug,
              data = event, x = TRUE)

results <- list()
for (q in 1:2) {
    mixed <- lme(fixed = log(x = serBilir) ~ drug * year,
                 random = if (q == 1L) ~ 1 | id else ~ year | id, data = long)
    for (model in c("weibull-PH", "Cox-PH", "piecewise-PH", "weibull-AFT", "spline-PH")) {
        for (mode in c("simple", "adaptive", "fully-adaptive")) {
            for (rule in c("GH5", "GH13", "GK16")) {
                control <- switch(rule, GH5 = list(GHk = 5L), GH13 = list(GHk = 13L),
                                  GK16 = list(genz.level = 16L))
                control$typeGH <- mode
                control$only.EM <- TRUE
                control$iter.EM <- 0L
                fit <- jointModel(lmeObject = mixed, survObject = surv, timeVar = "year",
                                  method = paste0(model, "-GH"), control = control)
                name <- paste(q, model, mode, rule)
                results[[name]] <- fit[c("coefficients", "logLik", "Score", "EB")]
                cat(name, format(x = fit$logLik, digits = 14), "\n")
            }
        }
    }
}
saveRDS(object = results, file = args[2L])
