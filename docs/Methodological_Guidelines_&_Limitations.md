# Methodological Guidelines & Limitations

> [!WARNING]
> **Decision Support & Data Responsibility:**
> Although HERA employs a rigorous statistical framework to evaluate uncertainty
> and test assumptions, the ranking logic itself—like all ranking methods—should
> be understood as a heuristic to estimate real-world method performance based
> on underlying benchmark results. Even when metrics are robust, statistical
> superiority in an isolated benchmark does not guarantee that the identified top
> candidate is optimal for a specific real-world deployment.
> 
> Therefore, HERA results should be treated as a decision-support tool: final
> rankings must always be critically reviewed, validated within the targeted
> application context, and discussed in detail. Furthermore, HERA cannot compensate
> for improper experimental design; the validity of the output remains
> fundamentally dependent on the quality and appropriateness of the input data.

The statistical rigor of HERA (e.g., Holm-Bonferroni correction, Bootstrapping)
imposes practical limits on the number of datasets (*N*) and sample size (*n*).
Therefore the following guidelines are provided as theoretical considerations
but should not be taken as strict requirements.

## Number of Datasets (*N*)

Increasing *N* quadratically increases the number of pairwise comparisons (*m* =
*N*(*N*-1)/2), which reduces statistical power due to strict corrections.

* **Minimum (*N* = 3)**: Required for a meaningful ranking. (*N* = 2 is just a
    simple comparison).
* **Optimal (*N* ≈ 8–15)**: Balances ranking depth with statistical
    power (28–105 comparisons).
* **Upper Limit (*N* > 15)**: Beyond *N* ≈ 15 (105 comparisons), control of the
    Family-Wise Error Rate (FWER) via Holm-Bonferroni correction becomes strictly
    conservative, reducing power to detect true differences. However, it is
    technically possible to run HERA with *N* > 15.

> [!NOTE]
> **Visual Density (*N* > 20–25)**: HERA dynamically scales figure dimensions
> (capped at 48 inches) and switches to extended colorblind-safe palettes so
> plots remain technically legible even for larger cohorts. However, visual
> density and print readability—particularly in quadratic *N* × *N* Win-Loss
> matrices, multi-panel histogram grids, and heavily crossing Sankey diagrams
> when embedded on standard A4/Letter pages—naturally decrease beyond roughly
> *N* ≈ 20–25. For large cohorts, relying primarily on the machine-readable
> CSV/JSON and text-based outputs (optionally setting `create_reports: false`
> to save runtime) is recommended.

---

> [!IMPORTANT]
> **Recommendation:**
> For larger comparisons (*N* > 15), a two-stage approach is recommended: first,
> perform an initial exploratory screening using methods controlled via the False
> Discovery Rate (FDR) to identify a top-performing subset (e.g., the best 8–15
> candidates), followed by a focused HERA analysis for the final ranking.

## Sample Size (*n*)

A balance between statistical stability and computational feasibility is
required.

* **Small Samples & Exact Testing (*n* < 16)**: HERA uses the MATLAB `signrank`
    function which employs the exact Wilcoxon
    signed-rank test for small sample sizes and transitions to the normal
    approximation with continuity correction for *n* ≥ 16.
* **Robust Min (*n* ≈ 25–30)**: Recommended (especially *n* ≥ 30) for stable
    confidence intervals for ranks, BCa intervals, and Jackknife acceleration
    estimates. For BCa, HERA automatically falls back to a standard Percentile
    Bootstrap if both bias ($\hat{z}_0$) and Jackknife acceleration ($\hat{a}$)
    estimates become degenerate or unstable, or to a partially corrected bootstrap
    interval if only one of the two correction factors is set to zero.
* **Optimal (*n* ≈ 50–500)**: Best balance of power, stability, and
    runtime.
* **Upper Limit (*n* ≈ 1,000–5,000)**: Higher *n* improves statistics
    but linearly scales runtime. *n* ≫ 5,000 may be computationally
    impractical due to extensive bootstrapping.

> [!IMPORTANT]
> **Recommendation:** Perform an *a priori* power analysis to estimate the
> required *n* for your chosen *N*.

## Missing Data Handling (NaN)

HERA is robust against missing data (`NaN`) but handling it comes with trade-offs:

* **Pairwise Deletion**: HERA employs pairwise deletion to maximize data
    usage without requiring complex imputation. While this assumes data is missing
    completely at random (MCAR), it remains methodologically robust: By relying
    on discrete, independent pairwise comparisons, the algorithm avoids the
    mathematical inconsistencies (e.g., non-positive definite matrices) that
    typically compromise pairwise deletion in global multivariate statistics.
* **Robust Bootstrapping**: If `NaN`s are detected, HERA automatically switches
    to a "Robust Path". This dynamically filters invalid data for each bootstrap
    resample to ensure correctness, which **significantly increases runtime**
    especially for large sample sizes (*n*).
* **Automatic Warning**: A warning is issued if valid data drops below 80% for
    any comparison however it is not a strict requirement.
* **Penalizing Missing Values (MNAR / Failure-to-Complete)**: Pairwise deletion
    treats `NaN` values neutrally (assuming MCAR). HERA intentionally does not
    provide a built-in `NaN → 0` replacement option, because zero-imputation is
    invalid for negative or shifted scales (e.g., log-likelihoods, correlations,
    or AUC where 0.5 denotes chance) and introduces an artificial point mass at
    zero that inflates variance, depresses the grand mean, and distorts global
    bootstrap and SEM thresholds for unaffected method pairs. If missing values
    represent deliberate failures (e.g., solver timeouts or unparseable outputs)
    that should be penalized, apply a domain-appropriate worst-case imputation
    (such as `0` strictly for non-negative `[0, 1]` metrics) *before* running
    HERA and document this preprocessing explicitly.

> [!IMPORTANT]
> **Recommendation**: Minimize `NaN`s to preserve statistical power and
> performance. For critical analyses with substantial data loss, use
> validated imputation methods (e.g., MICE) *before* running HERA.

## Number of Metrics (*M* ≤ 3)

HERA is designed for a maximum of 3 metrics across both its hierarchical modes
(`M1_M2_M3`, `M1_M3B_M3B`) and its non-hierarchical pooled mode (`M1_POOLED`) to
maintain methodological robustness, interpretability, and visual legibility:

* **Loss of Interpretability**: In hierarchical modes, every additional level makes
    the causal chain of the ranking decision more opaque and difficult to trace.
    Limiting the depth to 3 levels ensures that the ranking logic remains transparent
    and empirically justifiable.
* **Increased Risk of Collinearity (Double-Counting)**: Adding more metrics increases
    the probability of introducing redundant criteria (e.g., two metrics measuring
    closely related aspects of the same underlying property). In sequential modes,
    these correlates can distort downstream stages; in the non-hierarchical
    `M1_POOLED` mode, strongly correlated metrics directly double-count the same
    underlying advantage in the pooled net-win score—before running `M1_POOLED`,
    it is therefore good practice to briefly inspect pairwise Spearman correlations
    between metrics (e.g., via the diagnostics of `HERA.prepare_data` or a standalone
    correlation matrix) to avoid unnoticed double-counting of highly collinear criteria.
* **Functional Saturation**: The hierarchical-compensatory logic is fully saturated
    by three levels (Sorting, Correction, Finalization). Adding a fourth metric
    yields diminishing margins of utility, as the probability of meaningful rank
    adjustments approaches zero, while the complexity of the decision model
    increases disproportionately.
* **Non-Hierarchical Considerations (`M1_POOLED`)**: When all metrics ($M \in \{2, 3\}$)
    are pooled equally without an a priori hierarchy, two additional statistical
    properties should be kept in mind:
    1. **Implicit Power Weighting**: Because only statistically significant and
       practically relevant wins and losses contribute to the Copeland net-win score
       ($\sum_k (w_i^{(k)} - \ell_i^{(k)})$), pure noise metrics add zero noise,
       whereas lower-noise (higher-power) metrics naturally generate more decisive
       duels and therefore carry greater effective influence than noisier metrics.
    2. **Metric-Specific FWER Control**: Holm-Bonferroni correction controls the
       Family-Wise Error Rate per metric ($m = \binom{N}{2}$ comparisons per metric),
       not jointly across all $M \cdot m$ comparisons. Keeping $M \le 3$ bounds
       cross-metric Type I error inflation (especially in conjunction with the
       effect-size thresholds $\theta_d$ and $\theta_{\text{RelDiff}}$).

> [!IMPORTANT]
> **Recommendation:**
> If you want to consider more than 3 metrics ($M > 3$) with HERA, there are
> two complementary preprocessing options before running HERA:
>
> 1. **Weight-Free Composite Preparation (`HERA.prepare_data` $\rightarrow$ Stage 1 `'M1'`)**:
>    The standalone utility `HERA.prepare_data` (`HERA.stats.aggregate_metrics`)
>    aggregates an arbitrary number of polarity-aligned metrics via global pooled
>    ECDF mid-ranks, an unweighted geometric mean (soft-veto protection), and
>    exponential ratio calibration ($C_{ij} = \exp(g_{ij} - 0.5)$), while
>    automatically reporting the pairwise Spearman correlation matrix and
>    redundancy warnings so strongly collinear criteria can be removed without
>    introducing subjective weights. Keep its methodological boundaries in mind:
>    (i) it performs *subject-level* compensation with soft-veto (so adding pure
>    noise metrics dilutes signal-to-noise, unlike `M1_POOLED`), (ii) it is
>    strictly weight-free, (iii) the downstream Stage 1 bootstrap operates
>    conditionally on the global sample ECDF across all $n \cdot N$ observations
>    per metric (practically negligible for $n \cdot N \ge 60$, and logged in the
>    preparation report), and (iv) **candidate-set dependence (IIA)**: because the
>    global pooled ECDF mid-rank scaling is computed across all $n \cdot N$ cells,
>    the transformed ranks—as in all global rank-based aggregations—depend on the
>    specific candidate set, so adding or removing extreme reference methods can
>    slightly shift empirical ranks.
> 2. **Collinearity Screening / Latent Factor Reduction ($M \le 3$)**:
>    Inspect inter-metric correlations first (e.g., via a Spearman correlation
>    matrix) and either drop redundant criteria or aggregate strongly correlated
>    metrics into a common latent factor (e.g., via Principal Component Analysis
>    (PCA)) before running HERA with up to 3 metrics (`M1_M2_M3`, `M1_M3B_M3B`,
>    or `M1_POOLED`).

---

> [!WARNING]
> **Fundamental Scope Boundaries & Alternative Methods:**
> Even with `HERA.prepare_data`, HERA remains intentionally **weight-free** and
> focused on paired, non-parametric effect-size benchmarking. If your study
> design requires the **simultaneous integration** of a large number of metrics
> ($M \gg 3$) with **explicit domain weights**, stakeholder preference functions,
> or full compensatory trade-off modeling, modern MCDA methods such as
> **TOPSIS**, **PROMETHEE**, or **AHP / MAUT** are methodologically more
> appropriate. Likewise, for complex experimental designs where hierarchical
> random effects, latent variables, or underlying data-generating processes must
> be modeled explicitly, advanced **Bayesian hierarchical frameworks** remain a
> better choice than HERA.
