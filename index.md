---
layout: default
title: Co-abundance or co-response?
---

## A note on scope
This work uses an unpublished dataset from a manuscript in preparation. Empirical results are reported qualitatively here instead of using specific values. The detailed analysis pipeline including the data preprocessing and subsetting is not shared. The applied results are presented in the accompanying course presentation.

The derivation, the methodological argument, and the simulations below are complete and self-contained: they do not depend on the dataset, and the simulation code is included in full.

## Problem and motivation
In an ex vivo fermentation experiment where a subject's microbiota is incubated under controlled conditions outside the body, the variation between subjects can be far larger than the treatment effect being measured. Design choices in this field can keep inter-individual variation out of the analysis. Across 27 studies using continuous multi-staged in vitro fermentation models, donor numbers ranged from 1 to 12 ([Zhang et al. 2025](https://www.sciencedirect.com/science/article/pii/S0271531725000193)). Pooling stool from several volunteers into a single inoculum ([Whitman et al. 2024](https://doi.org/10.3390/nu16081159) combined material from 30) is a practice to remove it. In both cases, a treatment effect can be detected without the subject term becoming a problem.

The current study used 20 subjects, with each subject's fecal sample divided into 5 groups and 5 replicates per group. It has more subjects than any referenced studies above. The resulting dataset therefore retains large, naturally occurring inter-individual variation, and at this scale it becomes the dominant source of variance, which is large enough that any correlation estimated across pooled samples is likely measuring it rather than the treatment response.

The current pipeline uses a guild-based analysis ([Wu et al. 2021](https://doi.org/10.1186/s13073-021-00840-y)) to look for groups of co-abundant bacteria and treat them as functional guilds, or co-abundance groups (CAGs). However, constructing a CAG means choosing a correlation method, and that choice determines what the resulting groups represent: bacteria that respond to treatment together, or bacteria that are simply abundant in the same hosts.

Sequences differing by as little as a single base pair are treated as distinct features, referred to as amplicon sequence variants (ASVs) [Wang et al. 2018](https://doi.org/10.7287/peerj.preprints.26872v1).

## Methodology

### Partitioning the variance
Variance was partitioned by multifactorial PERMANOVA across subject, treatment, and interaction, with permutations restricted within subject to respect the repeated-measures structure [Anderson 2017](https://doi.org/10.1002/9781118445112.stat07841).

### What a correlation between two ASVs estimates
Writing one ASV's abundance as $$x_j = a_j + \beta_j \text{trt} + e_j$$ gives a subject baseline, a treatment response, and noise.

Taking the covariance between two ASVs across pooled samples:

$$\text{Cov}(x_j, x_k) = \text{Cov}(a_j, a_k) + \beta_j\beta_k \text{Var}(\text{trt}) + \text{Cov}(e_j, e_k)$$

Three terms: between-subject, treatment-driven, and noise. Only the middle one is the guild signal. It is the product of the two ASVs' treatment responses, positive exactly when their abundance changes in the same direction. The first term carries its own independent sign, so when between-subject variance is large it can dominate the total and even reverse it [demonstrated by simulation below](#AI-assisted).

Conditioning on subject removes it:

$$\text{Cov}(x_j, x_k \mid \text{subject}) = \beta_j\beta_k \text{Var}(\text{trt}) + \text{Cov}(e_j, e_k)$$

### Two estimators

**SparCC** estimates the left-hand side of the decomposition above: the covariance between two ASVs across pooled samples, with the compositional constraint accounted for [Friedman & Alm 2012](https://doi.org/10.1371/journal.pcbi.1002687). It makes no distinction between the between-subject and treatment-driven terms, so when the first dominates, that is largely what the estimate reflects.

**Repeated measures correlation (rmcorr)** estimates the conditional version. It is an ANCOVA with subject-specific intercepts and a single common slope: the intercepts absorb the between-subject differences, leaving the within-subject association as the slope [Bakdash & Marusich 2017](https://doi.org/10.3389/fpsyg.2017.00456). 

The reported coefficient is

$$r_{rm} = \text{sign}(\beta_1)\sqrt{\frac{SS_x}{SS_x + SS_{error}}}$$

which is the signed square root of the partial R-squared for x after subject. In other words, a partial correlation adjusting for subject. Note that subject's sum of squares appears nowhere in that ratio, which is the mechanism by which between-subject structure is excluded.

Since rmcorr is not designed for microbiome data, it does not account for compositionality. Thus, the robust centered log-ratio (rclr) transform is applied first to move the data out of the simplex [Martino et al. 2019](https://doi.org/10.1128/mSystems.00016-19). 

### AI-assisted validation
Each methodological claim in this post was checked by simulation before being asserted. The procedure was the same in every case: state the mechanism precisely enough to generate data under it, generate that data with one parameter varied and everything else held fixed, and check whether the predicted behaviour appears. Where it did not, the claim was dropped.

An AI assistant (Claude) was used to draft and run these simulations and to specify the null under which each claim should fail. Three checks are reported below: whether increasing between-subject variation can reverse the sign of a pooled correlation; whether forming guilds by correlation and then testing those same guilds for coherent response is circular; and whether the nested F test is correctly calibrated under the specification used here. The second and third were run specifically against claims it would have been convenient to assume, and one of them overturned a result that had been treated as a finding.

### Evaluating guild coherence

A guild can be defined in more than one way. The basic definition in our pipeline is co-abundant behavior. In this study, however, our pipeline is looking for treatment-responding CAGs. Thus, the relevant question becomes one of parameter equality: do all members of a CAG share a single treatment coefficient?

This is a nested model comparison. All member ASVs are stacked into one response vector, so that each row is one sample for one ASV. The reduced model gives each member its own intercept, includes subject, and fits one treatment effect shared across all members. The full model lets every member have its own treatment effect. If the guild is coherent, those extra parameters improve the fit no more than chance would, and the F statistic sits near one.

Rather than referring the statistic to an F distribution, the null was built by permuting treatment labels within each subject, at the sample level, and recomputing F. This preserves the subject structure and the co-variation among members, breaking only the link between treatment and response.

The permutation is restricted because free permutation would treat labels as exchangeable across subjects, not only within them, reintroducing the very problem this post is about.

This is a controlled comparison: the same test, on identical data, applied to guilds built by each correlation method, with only the membership differing.

## Results and findings

### How much variance is where

Fitting the multifactorial PERMANOVA model confirmed what the design predicted: subject was by far the dominant term, accounting for the large majority of the variance, while treatment accounted for only a small fraction. Both terms were significant under permutation, confirming that the treatment effect is detectable. Furthermore the term subject:treatment was also significant, and accounted for more variance than treatment alone, showing highly individualized treatment responses.

### AI-assisted simulation: Why pooled correlation picks up the wrong term {#AI-assisted}

Two characteristics of the variance partition bear directly on the choice of estimator. The dominance of the subject main effect means the host term is the largest contributor to any covariance computed across pooled samples. The significant interaction means that the treatment response itself is subject-specific, so there is no single common response for a pooled estimator to recover. Together these are the conditions under which the decomposition predicts the two estimators will disagree.

Simulating data in which the size of the subject term is varied while the within-subject treatment response is held fixed and negative confirms this mechanism. The within-subject estimate is unchanged to three decimal places at every level of between-subject spread, as subject-centering guarantees. The pooled estimate declines as the subject term grows, crosses zero once the between-subject spread reaches roughly 1.6 times the residual spread, and then becomes increasingly positive. At the largest spread tested the two estimates are nearly equal in magnitude and opposite in sign. The pooled estimator reports a strong positive association between a pair of ASVs whose within-subject response is strongly negative.

| host SD (× residual SD) | pooled r | within-subject r | pooled r > 0 |
|:---|---:|---:|---:|
| 0.0 | −0.666 | −0.675 | 0% |
| 0.5 | −0.559 | −0.675 | 0% |
| 1.0 | −0.319 | −0.675 | 0% |
| 1.6 | −0.028 | −0.676 | 43% |
| 2.0 | +0.132 | −0.675 | 83% |
| 3.0 | +0.394 | −0.675 | 98% |
| 6.0 | +0.663 | −0.675 | 100% |

Each row is the mean of 500 simulations. The final column gives the proportion of those simulations in which the pooled estimate had the wrong sign.

<details markdown="1">
<summary>Simulation code</summary>

```python
import numpy as np

# Two ASVs measured repeatedly within each subject.
#
#   x_j[i,s] = a_j[s] + beta_j * trt[i] + e_j[i,s]
#   x_k[i,s] = a_k[s] + beta_k * trt[i] + e_k[i,s]
#
# a    = subject (host) term, positively correlated between the two ASVs
# beta = treatment response, OPPOSITE signs -> within-subject corr is negative
# e    = independent residual
#
# Only the size of the host term changes across rows; the within-subject
# treatment response is identical in every row.

N_SUBJ, N_LEVELS, N_REPS = 20, 5, 5
RHO_A = 0.8           # between-subject correlation of the host term
BETA = (1.0, -1.0)    # treatment response: opposite directions
SIGMA_E = 1.0
N_SIM = 500

trt = np.repeat(np.arange(N_LEVELS) - (N_LEVELS - 1) / 2, N_REPS)  # centred
n_per_subj = trt.size


def pooled_corr(xj, xk):
    """Pearson correlation ignoring subject."""
    return np.corrcoef(xj.ravel(), xk.ravel())[0, 1]


def within_corr(xj, xk):
    """Correlation after removing each subject's mean = rmcorr
    (subject-specific intercepts, common slope)."""
    cj = xj - xj.mean(axis=1, keepdims=True)
    ck = xk - xk.mean(axis=1, keepdims=True)
    return np.corrcoef(cj.ravel(), ck.ravel())[0, 1]


def run(host_sd, rng):
    cov_a = host_sd**2 * np.array([[1.0, RHO_A], [RHO_A, 1.0]])
    a = rng.multivariate_normal([0, 0], cov_a, size=N_SUBJ)

    xj = a[:, [0]] + BETA[0] * trt + rng.normal(0, SIGMA_E, (N_SUBJ, n_per_subj))
    xk = a[:, [1]] + BETA[1] * trt + rng.normal(0, SIGMA_E, (N_SUBJ, n_per_subj))
    return pooled_corr(xj, xk), within_corr(xj, xk)


print(f"{'host SD':>8} {'pooled r':>10} {'within r':>10} {'wrong sign':>12}")
for host_sd in [0.0, 0.5, 1.0, 1.6, 2.0, 3.0, 6.0]:
    rng = np.random.default_rng(20261210)
    res = np.array([run(host_sd, rng) for _ in range(N_SIM)])
    print(f"{host_sd:>8.1f} {res[:,0].mean():>+10.3f} {res[:,1].mean():>+10.3f} "
          f"{(res[:,0] > 0).mean():>11.0%}")
```

</details>

### Coherence of the two guild sets

Sets of guilds were constructed from each estimator and put through the same coherence test, with membership the only thing differing between the two fits. The SparCC-derived guilds behaved as the decomposition predicts: median alignment among member responses, which is a measure of whether members share the same treatment coefficient, was only moderate, and the subject-specific parameters in the nested model absorbed a substantial share of the remaining variance. This means members of the same guild were not responding to treatment as a unit. Guilds built from repeated measures correlation reversed both measures: alignment was high and close to its ceiling, and the extra parameters added little. The ordering held on both metrics, and the gap was large.

The formal test is less decisive than the continuous measures. Under either estimator only a few guilds cleared the significance threshold, and the counts are too low to support a formal comparison between methods. The test as specified fits subject as a main effect rather than as a subject-by-ASV interaction, which simulation indicates is conservative. Separately, the number of guilds recovered differs across networks in a way that is confounded with the number of samples contributing to each network, so guild counts are not comparable across rows.

### Addressing circularity
The simulation under the null gave rejection rates at nominal level, both on the same data and on held-out data. This avoids the circularity argument that I am forming guilds by correlation and testing those same guilds for coherent responses.

## Discussion and conclusions
### Individualized response and the cost of pooling donors

The inter-individual differences in gut microbiome composition are well established. The interaction term adds that the response is individualized too. This leads to concerns on a practice adopted specifically to improve reproducibility: pooling fecal samples from several donors into a single inoculum, or pooling samples across donors at the analysis stage, in order to reduce between-subject variability.

The significant interaction term means the treatment response is not a common effect differing only in magnitude. Where responses differ in direction, averaging across donors can cancel them, and the pooled result need not resemble any individual donor's. Even if it is reproducible, it is not representative.

The analysis-stage version of this problem is demonstrated directly above. The simulation shows that the between-subject term can dominate the treatment response. The inoculum-pooling version follows by the same logic but was not tested here.

### Choosing an estimand
Guilds built from the within-subject estimator showed substantially lower partial R2 and higher alignment than those built from the pooled estimator. However, both methods estimate a correlation. The only difference is which correlation they are measuring. In a repeated-measures design, the covariance between two ASVs has several sources, and no estimator can be called correct without first stating which source is of interest. The choice is therefore between estimands: co-abundance across individuals, or co-response within them.

### Limitations
Conditioning on subject removes between-subject variation by design, so this estimator is not suitable for questions about whether diseased and healthy microbiomes respond differently.

The power of the per-guild coherence test was not characterized. It depends on the number of subjects and on guild size rather than total sample count. Neither was varied in simulation, so the low pass rates cannot be attributed to the conservative test alone.




## References

## References

Anderson, M. J. (2017). Permutational multivariate analysis of variance (PERMANOVA). In *Wiley StatsRef: Statistics Reference Online* (pp. 1–15). John Wiley & Sons. [https://doi.org/10.1002/9781118445112.stat07841](https://doi.org/10.1002/9781118445112.stat07841)

Bakdash, J. Z., & Marusich, L. R. (2017). Repeated measures correlation. *Frontiers in Psychology*, 8, 456. [https://doi.org/10.3389/fpsyg.2017.00456](https://doi.org/10.3389/fpsyg.2017.00456)

Friedman, J., & Alm, E. J. (2012). Inferring correlation networks from genomic survey data. *PLoS Computational Biology*, 8(9), e1002687. [https://doi.org/10.1371/journal.pcbi.1002687](https://doi.org/10.1371/journal.pcbi.1002687)

Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi, A., Knight, R., & Zengler, K. (2019). A novel sparse compositional technique reveals microbial perturbations. *mSystems*, 4(1), e00016-19. [https://doi.org/10.1128/mSystems.00016-19](https://doi.org/10.1128/mSystems.00016-19)

Wang, J., Zhang, Q., Wu, G., Zhang, C., Zhang, M., & Zhao, L. (2018). Minimizing spurious features in 16S rRNA gene amplicon sequencing. *PeerJ Preprints*, 6, e26872v1. [https://doi.org/10.7287/peerj.preprints.26872v1](https://doi.org/10.7287/peerj.preprints.26872v1)

Whitman, J. A., Doherty, L. A., Pantoja-Feliciano de Goodfellow, I. G., Racicot, K., Anderson, D. J., Kensil, K., Karl, J. P., Gibson, G. R., & Soares, J. W. (2024). In vitro fermentation shows polyphenol and fiber blends have an additive beneficial effect on gut microbiota states. *Nutrients*, 16(8), 1159. [https://doi.org/10.3390/nu16081159](https://doi.org/10.3390/nu16081159)

Wu, G., Zhao, N., Zhang, C., Lam, Y. Y., & Zhao, L. (2021). Guild-based analysis for understanding gut microbiome in human health and diseases. *Genome Medicine*, 13, 22. [https://doi.org/10.1186/s13073-021-00840-y](https://doi.org/10.1186/s13073-021-00840-y)

Zhang, S., Niu, H., & Zhu, J. (2025). Personalized nutrition studies of human gut microbiome–polyphenol interactions utilizing continuous multistaged in vitro fermentation models — a narrative review. *Nutrition Research*, 135, 101–127. [https://doi.org/10.1016/j.nutres.2025.01.011](https://doi.org/10.1016/j.nutres.2025.01.011)



<script src="https://cdnjs.cloudflare.com/ajax/libs/mathjax/2.7.9/MathJax.js?config=TeX-MML-AM_CHTML" async></script>
