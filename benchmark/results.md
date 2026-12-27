# JM native quadrature benchmark

The speedup is largest when JM needs derivatives or a complete fit. The remaining bottleneck is the repeated evaluation of the survival term over time nodes and random effects. Summing the quadrature rule itself takes a small fraction of CPU time.

## Complete Weibull PH fits

These times include model preparation inside `jointModel()`, EM, any quasi-Newton iterations, the final score and finite-difference Hessian. The preliminary mixed model and Cox fits were outside the timer. Original JM is the reference.

| Subjects | Random effects | Grid | Original ms | Native ms | Paired speedup | Middle 50% | CPU speedup |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 80 | Intercept | Pseudo-adaptive GH5 | 404.50 | 103.50 | 3.98× | 3.57–4.21 | 3.95× |
| 80 | Intercept | Fixed GH15 | 614.00 | 172.50 | 3.56× | 3.34–3.72 | 3.58× |
| 80 | Intercept + slope | Pseudo-adaptive GH5 | 850.50 | 255.50 | 3.39× | 3.32–3.42 | 3.41× |
| 80 | Intercept + slope | Fixed GH9 | 1537.50 | 395.00 | 3.93× | 3.80–4.04 | 3.91× |
| 312 | Intercept + slope | Pseudo-adaptive GH5 | 3302.00 | 743.00 | 4.39× | 4.26–4.52 | 4.40× |
| 312 | Intercept + slope | Fixed GH9 | 8864.50 | 2531.00 | 3.55× | 3.52–3.56 | 3.55× |

## Individual evaluations

These measurements use all 312 subjects with random intercepts and slopes. Each pair uses identical parameter vectors. The likelihood and score are separate optimizer callbacks. Each fully adaptive call includes new conditional modes and curvature.

| Grid | Callback | Reference ms | Native ms | Paired speedup | Middle 50% | CPU speedup |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Fixed GH9 | Likelihood | 8.05 | 4.53 | 1.80× | 1.77–1.82 | 1.79× |
| Fixed GH9 | Score | 36.45 | 9.83 | 3.64× | 3.60–3.78 | 3.64× |
| Pseudo-adaptive GH5 | Likelihood | 3.03 | 1.55 | 1.95× | 1.88–2.00 | 1.92× |
| Pseudo-adaptive GH5 | Score | 11.48 | 3.45 | 3.27× | 3.17–3.29 | 3.27× |
| Fully adaptive GH9 | Likelihood | 16.70 | 10.30 | 1.63× | 1.60–1.65 | 1.64× |
| Fully adaptive GH9 | Score | 34.60 | 15.20 | 2.29× | 1.98–2.41 | 2.26× |
| Fully adaptive GK16 | Likelihood | 48.60 | 27.70 | 1.75× | 1.73–1.78 | 1.75× |
| Fully adaptive GK16 | Score | 178.20 | 44.20 | 4.04× | 3.97–4.10 | 4.01× |

Original JM provides the fixed and pseudo-adaptive reference. For fully adaptive quadrature, the reference is the first PR implementation with the same controls. It already used C++ to locate modes, with the density and score calculations in R. The results compare implementations at the same grid settings. They do not establish which rule achieves a given accuracy fastest.

## What the profiles show

- **Repeated survival calculations dominate.** In GNU gprofng, the native survival entry point accounted for 51.7% of sampled process CPU time on the fixed 9 × 9 fit and 43.2% on fully adaptive Genz–Keister level 16. The integration entry point accounted for 2.7% and 1.6%, respectively. On the sparse fit, the adaptive predictors took 10.4% and mode finding took 2.7%. These profiles include process startup and warm-up. Inclusive times can overlap.
- **The main gain extends beyond setup.** Across twelve fixed 9 × 9 fits, Rprof estimated 1,453 ms per fit inside `weibullPHGH.fit()` in original JM and 364 ms in the candidate. The remaining setup and return code took about 151 ms and 14 ms, respectively. Forced garbage collection accounted for about 139 ms in the original. Removing it helps small fits, and the time inside the fitter alone fell by about 75%.
- **Fewer temporary matrices reduce allocation traffic.** In one warm fixed fit, Rprofmem recorded 2,076 MiB of cumulative allocations in original JM and 79 MiB in the candidate, a 96% reduction. This counts R allocations only. Median peak resident memory for the entire four-case, 80-subject worker was 257 MiB and 260 MiB. The smaller allocation total did not reduce that peak. For the 312-subject worker with two full fits, peak memory fell from 312 to 277 MiB. For the fully adaptive evaluation worker it fell from 478 to 340 MiB.
- **The next optimization target is the survival term.** The current code evaluates the per-node rate for the conditional likelihood and again when it weights the derivatives by the posterior. Reusing rates across these two passes could reduce exponentials at the cost of more memory. Measure the trade-off on large risk sets before adopting it. A faster quadrature sum alone has little room to improve these two fits.

## Accuracy and limitations

All 32 paired full fits had matching iteration counts and successful convergence codes. The largest absolute differences were 5.8e-12 in log likelihood, 2.7e-8 in the parameter vector and 2.3e-8 in standard errors. At the same starting parameters the largest callback discrepancies were 1.4e-12 in the likelihood objective and 5.6e-11 in the score.

The largest final score difference was 2.82e-4 on the 80-subject pseudo-adaptive random-intercept fit. At the original fitted parameters this fell to 3.7e-13. Multiplying the Hessian by the parameter change predicted the score change to within 1.8e-10. This is consistent with the two optimizers stopping at slightly different parameter values. At the common point the native score agreed with centered differences of the negative log likelihood to 1.9e-7.

**Integration accuracy matters more than the last decimal of optimizer agreement here.** At the common starting values of the 312-subject model, fully adaptive GH45 gave a total log likelihood of −1980.78668817. Raising the order from 37 to 45 changed it by 1.63e-7. The following absolute differences use GH45 as a numerical reference.

| Rule | Nodes per subject | Log likelihood difference | Largest score difference |
| --- | ---: | ---: | ---: |
| Fixed GH9 | 81 | 252.43 | 767.49 |
| Pseudo-adaptive GH5 | 25 | 0.1245 | 1.325 |
| Pseudo-adaptive GH9 | 81 | 0.01373 | 0.6733 |
| Fully adaptive GH5 | 25 | 0.002244 | 0.5876 |
| Fully adaptive GH9 | 81 | 0.0001011 | 0.04263 |
| Fully adaptive GK16 | 285 | 0.00001525 | 0.002540 |
| Fully adaptive GH17 | 289 | 0.00003228 | 0.0005923 |

For this example, I would start with fully adaptive GH9 and increase the order until the estimates and score stabilize. GK16 gave a more accurate log likelihood than GH9 and took about 2.7 times as long per likelihood call. At similar node counts GH17 had the smaller score discrepancy. The reference checks one parameter vector and does not guarantee accuracy at convergence.

A fixed level-16 sparse rule produced a negative posterior variance on an 80-subject example. Signed weights can do this even with a positive likelihood. JM warns in this case. Check order or level sensitivity and compare with fully adaptive Hermite integration. In two dimensions the level-16 rule has 285 nodes versus 81 for GH9. It can cost more per evaluation. Neither node count nor the optimizer's convergence code establishes accuracy.

## Method

The [reproduction instructions](README.md) give the worker scripts and profiling commands. The comparison used original JM `7ca2f68`, first PR revision `c91a893` and native code `4e3fa0d`. All package changes were in the checked source archive. The benchmark directory is excluded from that archive.

- Debian 13, R 4.5.0, GCC 14.2 with the default R flags (`-O2`), reference BLAS 3.12.1, nlme 3.1-168, survival 3.8-3 and quadLik 0.1.0 at `130e430`. Each process ran on the same AMD EPYC 9V74 logical CPU with a single BLAS thread.
- Each revision ran in a separate R process. A pair ran sequentially with the same input. The first revision alternated in balanced blocks. Each case had one warm-up per worker. The 80-subject fits and original JM callback comparisons used six pairs. The 312-subject fits and fully adaptive callbacks used four pairs. Each callback timing averaged 20 calls, or five for fully adaptive rules.
- Times are medians. Speedups are medians of the within-pair ratios, so they can differ from ratios of the displayed times. The middle 50% gives the 25th and 75th percentiles of these ratios. These describe run-to-run variation on one machine. They are not confidence intervals.
- Profiles ran separately from timed comparisons. Rprof sampled at 10 ms after warm-up. GNU gprofng sampled at 2 ms over 12 fixed fits or four sparse fits plus warm-up. Peak RSS came from Linux process resource accounting. CPU time is user plus system time.
- The timing study uses the `pbc2` data and Weibull PH. The correctness comparisons also cover Cox PH, piecewise PH, spline PH and Weibull AFT. The timings do not predict performance on other model families, larger random-effects dimensions or other CPUs.

## Follow-up on reusing survival calculations

The comparisons above use the native implementation before this follow-up. Here the reference is the PR at `e495a42`. Consecutive time points for the same survival record share marker coefficients and a posterior mass. The revised code loads those once per run. In the proportional hazards M-step, it skips exactly zero mass, keeps negative mass and accumulates the score as it computes each rate. Accelerated time still needs the complete time integral before weighting rates. The code stores run boundaries and avoids caching rates across random effects nodes.

I ran the [paired comparison](README.md) twice with the library arguments in the order `e495a42`, revised JM, `e495a42`. Each run used a separate output directory, one CPU and single-threaded BLAS. The table pools the paired ratios across runs. Background builds on the same host overlapped part of the first run, so I repeated the comparison after the builds. The short timings varied considerably.

| Subjects | Random effects | Rule | Pairs | Median speedup | Middle 50% | Faster pairs |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 80 | Intercept | Pseudo-adaptive GH5 | 12 | 1.07× | 1.02–1.18 | 9 |
| 80 | Intercept | Fixed GH15 | 12 | 1.18× | 1.14–1.25 | 12 |
| 80 | Intercept + slope | Pseudo-adaptive GH5 | 12 | 1.04× | 0.87–1.09 | 8 |
| 80 | Intercept + slope | Fixed GH9 | 12 | 1.18× | 1.15–1.30 | 11 |
| 312 | Intercept + slope | Pseudo-adaptive GH5 | 8 | 1.19× | 1.15–1.32 | 8 |
| 312 | Intercept + slope | Fixed GH9 | 8 | 1.29× | 1.25–1.34 | 8 |

The 312-subject fits improved in both runs. The separate median ratios were 1.33× and 1.14× for pseudo-adaptive GH5 and 1.35× and 1.26× for fixed GH9. All 64 fit pairs matched exactly on the reported log likelihoods, estimates, scores, standard errors, iteration counts and convergence codes. All 80 callback pairs returned identical values.

The short callback measurements were mixed. Fully adaptive GH9 likelihood calls had a median ratio of 0.90× in the five-call timings. Repeating the GH9 case alone with 50 calls per callback in each of eight additional balanced pairs gave 1.04× for the likelihood and 1.08× for the score, with identical values. The evidence for a speedup is strongest for complete fits.

Separate gprofng runs of the 80-subject workload showed inclusive CPU time in `_JM_survival_terms` falling from 1.736 to 1.214 seconds across the fixed GH9 profile and from 3.186 to 2.690 seconds across the fully adaptive GK16 profile. Each profile includes startup and a warm-up. These are sample estimates from one run per version and workload.
