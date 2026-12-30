# Run from the package root with the output directory followed by the
# installed library paths for master, the current PR and the initial PR.
# Supply only the output directory to summarize previously saved results.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) %in% c(1L, 4L))
out <- args[1L]
if (!dir.exists(paths = out))
    dir.create(path = out, recursive = TRUE)
if (length(x = args) == 4L)
    libraries <- list(base = args[2L], checked = args[3L], last = args[4L])

run <- function(scenario, revision, pair) {
    filename <- paste(scenario, revision, pair, sep = "-")
    path <- file.path(out, paste0(filename, ".rds"))
    if (length(x = args) == 4L) {
        script <- if (scenario %in% c("fits", "large")) "fits.R" else "evaluations.R"
        extra <- switch(scenario, large = "--large", full = "--fully-adaptive", NULL)
        command <- c("--vanilla", file.path("benchmark", script),
                     libraries[[revision]], path, extra)
        status <- system2(command = file.path(R.home(component = "bin"), "Rscript"),
                          args = shQuote(string = command))
        stopifnot(status == 0L)
    }
    readRDS(file = path)
}

# Each row represents one pair, with the same data and controls on both
# sides. Keep the two original clocks and the maximum absolute differences.
compare <- function(a, b, scenario, pair, reference) {
    stopifnot(identical(x = names(x = a), y = names(x = b)))
    rows <- list()
    for (case in names(x = a)) {
        x <- a[[case]]
        y <- b[[case]]
        callbacks <- scenario %in% c("eval", "full")
        if (callbacks)
            stopifnot(identical(x = x$par, y = y$par))
        for (part in (if (callbacks) c("fn", "gr") else "fit")) {
            u <- if (callbacks) x[[part]] else x
            v <- if (callbacks) y[[part]] else y
            stopifnot(u$seconds > 0, v$seconds > 0)
            delta <- function(field) {
                lhs <- u[[field]]
                rhs <- v[[field]]
                stopifnot(length(x = lhs) == length(x = rhs),
                          all(is.finite(x = lhs)), all(is.finite(x = rhs)))
                if (length(x = lhs)) max(abs(x = lhs - rhs)) else NA_real_
            }
            rows[[paste(case, part)]] <- data.frame(
                scenario = scenario, reference = reference, pair = pair,
                model = case, operation = part, before = u$seconds, after = v$seconds,
                speedup = u$seconds / v$seconds, cpu.before = u$cpu, cpu.after = v$cpu,
                likelihood.diff = if (part == "fn") delta(field = "value") else delta(field = "logLik"),
                score.diff = if (part == "gr") delta(field = "value") else delta(field = "score"),
                parameter.diff = delta(field = "parameters"), se.diff = delta(field = "se"),
                iterations.before = if (callbacks) NA else unname(obj = u$iterations),
                iterations.after = if (callbacks) NA else unname(obj = v$iterations),
                convergence.before = if (callbacks) NA else as.integer(x = u$convergence),
                convergence.after = if (callbacks) NA else as.integer(x = v$convergence))
        }
    }
    do.call(what = rbind, args = unname(obj = rows))
}

results <- list()
for (scenario in c("fits", "eval", "full", "large")) {
    reference <- if (scenario == "full") "last" else "base"
    order <- c(FALSE, TRUE, TRUE, FALSE)
    if (scenario %in% c("fits", "eval")) order <- c(order, TRUE, FALSE)
    for (i in seq_along(along.with = order)) {
        revisions <- c(reference, "checked")
        if (order[i]) revisions <- rev(x = revisions)
        runs <- list()
        for (revision in revisions)
            runs[[revision]] <- run(scenario = scenario, revision = revision, pair = i)
        results[[paste(scenario, i)]] <- compare(a = runs[[reference]], b = runs$checked,
            scenario = scenario, pair = i, reference = reference)
    }
}
pairs <- do.call(what = rbind, args = unname(obj = results))
write.csv(x = pairs, file = file.path(out, "pairs.csv"), row.names = FALSE)
group <- paste(pairs$scenario, pairs$model, pairs$operation)
summary <- lapply(X = split(x = pairs, f = group), FUN = function(x) {
    bounds <- quantile(x = x$speedup, probs = c(0.25, 0.75), names = FALSE)
    data.frame(workload = paste(x$scenario[1L], x$model[1L], x$operation[1L]),
        pairs = nrow(x = x), before = median(x = x$before), after = median(x = x$after),
        speedup = median(x = x$speedup), q25 = bounds[1L], q75 = bounds[2L],
        min = min(x$speedup), max = max(x$speedup),
        cpu.speedup = median(x = x$cpu.before / x$cpu.after))
})
summary <- do.call(what = rbind, args = unname(obj = summary))
write.csv(x = summary, file = file.path(out, "summary.csv"), row.names = FALSE)
print(x = summary, digits = 4L)
