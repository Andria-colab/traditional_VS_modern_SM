# Speaker notes

There are 18 numbered slides (the number is in the bottom-right corner). At about 1 minute each, the talk takes 15–18 minutes. Slides 2 (notation), 7 (BCa acceleration) and 11 (scoring) are reference slides: leave each on screen for about 20 seconds, say one sentence, and come back to them if someone asks. That brings the talk to about 13–15 minutes. If your slot is shorter still, also skip slide 12 (Monte Carlo error) and say in one sentence that the grey bands show the Monte Carlo error. The backup slides come after "Questions?" and are only for answering questions.

**Suggested split** (each presents the parts they coded, since questions on code will go to its author):

- **Dachi:** 1–7 (question, notation, Welch interval and test, percentile, BCa), 13–14 (interval results), 18 (conclusions)
- **Andria:** 8–12 (permutation test, shapes, design, scoring, Monte Carlo error), 15–17 (test results)

Slide 4 (Welch test) is in Dachi's block because it follows from the Welch interval, but Andria wrote the code for it, so Andria should take code questions about it.

## Slide by slide

1. **What we compare.** One parameter, θ = μ2 − μ1, and two jobs: estimate it and test it. For each job there is one classical method and resampling alternatives. The question: does not assuming normality make resampling the better choice?
2. **Notation.** Everything on the later slides uses these symbols. Point out the two that matter most: θ̂ = x̄2 − x̄1 (the estimate) and s²k (the sample variance with divisor n − 1). Then move on.
3. **Welch interval.** This is the baseline. It doesn't assume equal variances; ν̂ adjusts the degrees of freedom for that. With small samples it relies on normal data.
4. **Welch test.** T counts how many standard errors θ̂ is from 0. The duality matters later: the test rejects exactly when the interval excludes 0, so on the same data the two always agree.
5. **Percentile bootstrap.** Resample *within each group* to keep the two-sample design. Repeat 999 times and read off the 25th and 975th sorted values.
6. **BCa.** The same 999 values, but the cut-offs are moved: ẑ0 corrects for bias (are the bootstrap values centred on θ̂?) and â for skewness. If both are 0, BCa is the percentile interval.
7. **Acceleration.** â is computed by leaving out one observation at a time. Key point for later: in our design both groups have the same shape, so the skewness cancels in the difference and â is about 0. BCa therefore can't help much here.
8. **Permutation test.** Shuffle the labels to see what T looks like when H0 is true. The "+1" counts the observed split as one of the permutations. It is exact only if the groups are exchangeable, which they are in our design.
9. **Shapes.** All three have mean 0 and variance 1, so only the shape differs: bell, flat, and strongly skewed. Under H1 group 2 is shifted by 0.5.
10. **Design.** 12 scenarios × 1000 datasets, with every method run on the same datasets. Every number can be reproduced from the seed.
11. **Scoring.** Coverage and average width for intervals; rejection rate for tests, which is the Type I error under H0 and the power under H1.
12. **Monte Carlo error.** 1000 datasets give a standard error of about 0.007, so anything inside the grey bands could be exact. Don't read meaning into single points.
13. **Coverage.** At n = 100 everything works. At n = 10 only Welch stays in the band, and the bootstrap intervals are low even for *normal* data.
14. **Why.** The bootstrap is too narrow for two reasons: divisor n instead of n − 1, and normal instead of t quantiles. Theory predicts at least 11% narrower; we measured 10–13%. BCa can't fix the spread.
15. **Type I error.** Both tests hold the level everywhere. The one difference: Welch is conservative for exponential data at n = 10.
16. **Power.** Sample size dominates: about 0.2 at n = 10 and about 0.95 at n = 100. Normal data match the theoretical power.
17. **Paired comparison.** Because both tests ran on the same datasets, we can compare them dataset by dataset. For exponential data at n = 10, the permutation test rejects on 13 and 18 extra datasets and never the other way round, so the difference is real.
18. **Conclusions.** Read the four points. The key line is that not assuming normality does not make the bootstrap safer in small samples.

## Likely questions

- **Why do bootstrap intervals under-cover for normal data at n = 10?** Resampling 10 values reproduces their spread with divisor n, which shrinks the spread by √0.9. The bootstrap distribution of a mean also behaves like a normal, not a t, so it ignores the uncertainty from estimating the variances. That makes the intervals about 11% too narrow.
- **Why B = 999 and 4999?** B + 1 = 1000 makes the 2.5% and 97.5% points exactly the 25th and 975th replicates. With 4999 permutations the p-value is a multiple of 1/5000 and its own Monte Carlo error is small.
- **Why the +1 in the permutation p-value?** The observed labelling is itself one of the possible labellings. Counting it keeps the Type I error at or below α and stops p from ever being 0.
- **When is the permutation test not exact?** When the groups are not exchangeable under H0, for example equal means but different variances or shapes. Using Welch's statistic helps in large samples but doesn't remove the requirement.
- **Why is Welch conservative for exponential data at n = 10?** With equal sizes and equal shapes, the skewness of the two means cancels. What remains is that a large observation raises both the mean and the variance of its group. So a large difference tends to come with a large standard error, and |T| is smaller than the t distribution expects.
- **Why is BCa worst for exponential data?** With 10 observations, ẑ0 and â are mostly noise. They push the cut-offs into the tails, where 999 replicates give unstable endpoints. There's also no systematic skewness to correct, because the difference of two equally skewed means is not skewed.
- **Why are the H0 and H1 results nearly equal?** All intervals are translation-equivariant: shifting group 2 by 0.5 shifts the interval by 0.5. The small differences come from the H0 and H1 datasets being different random draws.
- **Is 0.038 (uniform, n = 100) a problem?** No. It's inside the Monte Carlo range, and both tests give 0.038 because they ran on the same datasets.
- **What is the McNemar test doing?** It only looks at the datasets where the two tests disagree. If neither test rejected more often, each disagreement would be a coin flip, so 13 to 0 (or 18 to 0) would be very unlikely: p = 0.0002 and p < 0.0001.
- **How do you know the code is correct?**
  - The Welch test matches R's `t.test` to about 1e-14.
  - The fast permutation test gives exactly the same p-values as a slow loop.
  - The BCa acceleration matches an explicit jackknife and the `boot` package.
  - Power for normal data matches `power.t.test`.
  - Welch coverage under H0 equals 1 − Welch Type I error exactly, as the duality requires.
- **What would change with unequal variances or unequal group sizes?** The skewness of the two means would no longer cancel, which could help BCa. The permutation test would no longer be an exact test of equal means. Our conclusions are limited to the setting we simulated.
