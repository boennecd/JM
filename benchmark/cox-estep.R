# Use a fresh process for each build and problem size. The timer includes
# setup, EM, the final score and the numerical Hessian of the log likelihood.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 4L)
library(package = JM, lib.loc = args[1L])
n <- as.integer(x = args[2L])
reps <- as.integer(x = args[3L])
long <- subset(x = pbc2, subset = as.integer(x = id) <= n)
event <- subset(x = pbc2.id, subset = as.integer(x = id) <= n)
mixed <- lme(fixed = log(x = serBilir) ~ drug * year, random = ~ year | id, data = long)
surv <- coxph(formula = Surv(time = years, event = status2) ~ drug, data = event, x = TRUE)
run <- function()
    jointModel(lmeObject = mixed, survObject = surv, timeVar = "year", method = "Cox-PH-aGH",
               control = list(iter.EM = 12L, GHk = 7L))
fit <- run()
times <- matrix(data = 0, nrow = reps, ncol = 2L)
for (i in seq_len(length.out = reps)) {
    elapsed <- system.time(expr = fit <- run())
    times[i, ] <- c(elapsed[["elapsed"]], sum(elapsed[c("user.self", "sys.self")]))
}
peak <- NA_real_
if (file.exists("/proc/self/status")) {
    line <- grep(pattern = "^VmHWM:", x = readLines(con = "/proc/self/status"), value = TRUE)
    if (length(x = line))
        peak <- as.numeric(x = gsub(pattern = "[^0-9]", replacement = "", x = line)) / 1024
}
# R allocation traffic is separate from the peak for the whole process.
allocated <- NA_real_
if (capabilities(what = "profmem")) {
    path <- tempfile()
    Rprofmem(filename = path)
    invisible(x = run())
    Rprofmem(filename = NULL)
    lines <- grep(pattern = "^[0-9]+ ", x = readLines(con = path), value = TRUE)
    allocated <- sum(as.numeric(x = sub(pattern = " .*", replacement = "", x = lines))) / 2^20
    unlink(x = path)
}
print(x = data.frame(elapsed = times[, 1L], cpu = times[, 2L],
                     peak.MiB = peak, allocated.MiB = allocated))
saveRDS(object = list(times = times, peak = peak, allocated = allocated,
    fit = fit[c("coefficients", "logLik", "Score", "Hessian", "EB", "iters", "convergence")]),
    file = args[4L])
