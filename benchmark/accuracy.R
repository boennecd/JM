# Check sensitivity to the rule at a common parameter vector. The highest
# order is a numerical reference. Its agreement with the preceding order
# indicates how much the result changed after adding more nodes.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 2L)
library(package = JM, lib.loc = args[1L])
surv <- coxph(formula = Surv(time = years, event = status2) ~ drug,
              data = pbc2.id, x = TRUE)
mixed <- lme(fixed = log(x = serBilir) ~ drug * year,
             random = ~ year | id, data = pbc2)
cases <- list(fixed9 = list(typeGH = "simple", GHk = 9L),
              pseudo5 = list(typeGH = "adaptive", GHk = 5L),
              pseudo9 = list(typeGH = "adaptive", GHk = 9L),
              sparse16 = list(typeGH = "fully-adaptive", genz.level = 16L))
for (order in c(5L, 9L, 13L, 17L, 21L, 29L, 37L, 45L))
    cases[[paste0("full", order)]] <- list(typeGH = "fully-adaptive", GHk = order)
results <- lapply(X = cases, FUN = function(control) {
    fit <- jointModel(lmeObject = mixed, survObject = surv, timeVar = "year",
                      method = "weibull-PH-GH",
                      control = c(control, list(iter.EM = 0L, only.EM = TRUE)))
    fit[c("coefficients", "logLik", "Score")]
})
ref <- results$full45
diagnostics <- lapply(X = results, FUN = function(x) {
    stopifnot(identical(x = x$coefficients, y = ref$coefficients))
    c(logLik = x$logLik, difference = x$logLik - ref$logLik,
      max.score.difference = max(abs(x = x$Score - ref$Score)))
})
print(x = do.call(what = rbind, args = diagnostics), digits = 12L)
saveRDS(object = results, file = args[2L])
