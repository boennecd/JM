# JM quadrature benchmarks

Run these scripts from the candidate checkout. Install each revision in a separate R library with the same versions of the other packages.

| Library | Revision | Purpose |
| --- | --- | --- |
| `base` | `7ca2f68` | Original JM |
| `checked` | `4e3fa0d` | Native likelihood, scores and posterior moments |
| `last` | `c91a893` | First implementation with all six quadrature choices and most calculations in R |

The original JM has no fully adaptive or Genz–Keister option. The fully adaptive comparison uses the first implementation as its reference. All other timing comparisons use original JM.

## Paired timings

Use a quiet machine. Set the same thread count for both libraries. On Linux, select an available CPU with `taskset`. For example, run the following with the three library paths in the order shown above.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
taskset -c 1 Rscript --vanilla benchmark/compare.R /tmp/jm-results /path/base /path/checked /path/last
```

The driver runs the same scripts in separate R sessions. It swaps the order within pairs to balance the number of times each implementation runs first. Supply a new output directory for each experiment. Supply only an existing output directory to recompute the summary. The RDS files retain the results of each fit and evaluation. The CSV files contain paired times in seconds, CPU times, numerical differences, iteration counts and summaries. Speedup is the reference time divided by the candidate time within a pair. The summary gives the median ratio, its quartiles and its range.

- `fits.R` measures complete calls to `jointModel()` with the first 80 subjects of `pbc2`. It uses a random intercept and then a random intercept and slope. The `--large` option uses all 312 subjects and two random effects. Each fit has one warm-up per worker. The timer includes JM setup, EM, quasi-Newton iterations if needed, the final score and finite-difference Hessian. It excludes the preliminary `lme()` and `coxph()` fits. There are six small and four large pairs.
- `evaluations.R` measures the optimizer callbacks at identical starting values on all 312 subjects with two random effects. It captures the fitted callbacks via the Hessian driver. It warms each callback and times 20 evaluations in each of six pairs. With `--fully-adaptive`, it times five evaluations in each of four pairs. These calls include grid updates for fully adaptive integration. They exclude one-time setup and the optimization loop. The score callback also computes posterior moments.
- `rules.R` compares the five families at common parameters. Run it on the first implementation and the candidate. At the starting values some Hessians are indefinite. These comparisons do not assess convergence.

```sh
Rscript --vanilla benchmark/rules.R /path/last /tmp/jm-results/rules-first.rds
Rscript --vanilla benchmark/rules.R /path/checked /tmp/jm-results/rules-current.rds
```

## Profiles

Run profiles separately from the timing comparisons. The workload uses the first 80 subjects, random intercept and slope, and Weibull PH. The fixed rule has 9 points per dimension. The pseudo-adaptive rule has 5. The fully adaptive sparse rule has level 16 and requires a revision that supports it.

```sh
Rscript --vanilla benchmark/profile.R /path/base cpu fixed base.cpu
Rscript --vanilla benchmark/profile.R /path/checked cpu fixed checked.cpu
Rscript --vanilla benchmark/profile.R /path/base allocations fixed base.alloc
Rscript --vanilla benchmark/profile.R /path/checked allocations fixed checked.alloc
```

The CPU profile samples 12 complete fits after one warm-up, or four fits for the sparse case. Inspect it with `summaryRprof(filename = "checked.cpu")`. Inclusive percentages can overlap. The allocation profile covers one warm fit. Sum the byte counts on lines that start with a number. This measures cumulative R allocations and omits native allocations outside R. Measure peak resident memory separately.

For native profiling, use an R installation with debug symbols in the package shared library. On Linux the following command samples the R process every 2 ms. Run it in an environment configured for the R executable, including `R_HOME`, the library paths and R's share, include and documentation paths.

```sh
for workload in fixed sparse
do
  gprofng collect app -p 2 -o "$workload.er" "$R_HOME/bin/exec/R" \
      --vanilla --slave -f benchmark/profile.R --args /path/checked native "$workload" -
  gprofng display text -functions "$workload.er"
done
```

The native profile includes process startup and warm-up. Check the inclusive CPU samples under the `_JM_` entry points. Compare numerical results and convergence codes before interpreting any timing differences.

## Accuracy and stopping points

Use `accuracy.R` to compare quadrature choices at the same parameters on all 312 subjects. The reference uses fully adaptive GH45. Compare GH37 with GH45 to check sensitivity to the reference order. Use `stopping.R` to compare the largest observed score discrepancy from the small fits at both the original and the returned parameters. This diagnostic also checks the gradient against central differences and the score change against the Hessian times the parameter change.

```sh
Rscript --vanilla benchmark/accuracy.R /path/checked /tmp/jm-results/accuracy.rds
Rscript --vanilla benchmark/stopping.R /path/base /tmp/jm-results/base-stop.rds
Rscript --vanilla benchmark/stopping.R /path/checked /tmp/jm-results/current-stop.rds /tmp/jm-results/base-stop.rds
```

## Cox E-step

Compare the current branch with the quadLik implementation at `5a4fe7a`.
Install each revision in a separate library with the same compiler flags
and the same quadLik headers. Set `before` and `after` to the library paths.
Run the following commands from the new checkout.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for n in 80 312; do
    Rscript --vanilla benchmark/cox-estep.R "$before" "$n" 2 "before-$n-1.rds"
    Rscript --vanilla benchmark/cox-estep.R "$after"  "$n" 2 "after-$n-1.rds"
    Rscript --vanilla benchmark/cox-estep.R "$after"  "$n" 2 "after-$n-2.rds"
    Rscript --vanilla benchmark/cox-estep.R "$before" "$n" 2 "before-$n-2.rds"
done
```

Each process fits a random intercept and slope on `pbc2`. It uses
pseudo-adaptive Gauss–Hermite quadrature with seven points per dimension.
The timer covers `jointModel()` with a limit of 12 EM steps, including the
final score and numerical Hessian. These runs measure a fixed workload.
They do not establish convergence.

The script warms up once before the timed fits. It reports peak process
memory on Linux and measures cumulative R allocations in a separate fit
if R supports memory profiling. The RDS file includes the last timed fit's
estimates, score, Hessian, empirical Bayes estimates and convergence status.

To isolate the effect of fusing the Cox integrand, set `before` to an
installation of `27d1b93`, the earlier version of this PR. Use that build
for both the fit comparison above and the E-step comparison below.

```sh
for n in 80 312; do
    Rscript --vanilla benchmark/cox-kernel.R "$before" "$n" adaptive "before-step-$n.rds"
    Rscript --vanilla benchmark/cox-kernel.R "$after" "$n" adaptive "after-step-$n.rds"
done
```

This script captures the E-step at the initial parameters and requests
both Newton blocks. Each of the four measurements averages 60 calls for
80 subjects or 12 calls for 312 subjects. Compare the median elapsed
seconds and check the returned summaries in the RDS files. Use
`fully-adaptive` in place of `adaptive` to include the posterior mode search.
