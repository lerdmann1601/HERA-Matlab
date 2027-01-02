# Methodological Guidelines & Limitations

> [!WARNING]
> **Decision Support & Data Responsibility:**
> Although HERA employs a rigorous statistical framework to evaluate uncertainty
> and test assumptions, the ranking logic itself, like all ranking methods, should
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
> density and print readability (particularly in quadratic *N* × *N* Win-Loss
> matrices, multi-panel histogram grids, and heavily crossing Sankey diagrams
> when embedded on standard A4/Letter pages) naturally decrease beyond roughly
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
* **Practical Minimum (*n* ≈ 25–30)**: Recommended (especially *n* ≥ 30) for stable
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

HERA handles missing data (`NaN`) via pairwise deletion, with the following trade-offs:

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
    any comparison; however, it is not a strict requirement.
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
    underlying advantage in the pooled net-win score. Before running `M1_POOLED`,
    inspect pairwise Spearman correlations between metrics (e.g., via
    `HERA.prepare_data` diagnostics or a standalone correlation matrix) to catch
    highly collinear criteria.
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
>    `HERA.prepare_data` (`HERA.stats.aggregate_metrics`) combines an arbitrary
>    number of polarity-aligned metrics into a single Stage 1 composite (via
>    global ECDF mid-ranks, unweighted geometric mean, and exponential ratio
>    calibration; see [Input Data Specification](Input_Data_Specification.md#multi-metric-data-preparation-aggregate-then-rank))
>    and exports pairwise Spearman collinearity diagnostics. Keep four
>    methodological boundaries in mind:
>
>     - *Subject-level soft-veto*: Unlike `M1_POOLED`, compensation happens per
>       subject, so adding pure noise metrics dilutes the signal-to-noise ratio.
>     - *Weight-free*: All metrics contribute equally after ECDF scaling.
>     - *Conditional ECDF bootstrap*: Downstream Stage 1 resampling treats the
>       global sample ECDF (over all $n \cdot N$ observations per metric) as fixed.
>       This effect is negligible for $n \cdot N \ge 60$ and is logged in the
>       preparation report.
>     - *Candidate-set dependence (IIA)*: Because global ECDF mid-ranks span all
>       $n \cdot N$ cells, transformed ranks depend on the candidate set (as in all
>       global rank-based aggregations). Adding or removing extreme reference
>       methods can slightly shift empirical ranks.
>
> 2. **Collinearity Screening / Latent Factor Reduction ($M \le 3$)**:
>    Inspect inter-metric correlations first (e.g., via a Spearman correlation
>    matrix) and either drop redundant criteria or aggregate strongly correlated
>    metrics into a common latent factor (e.g., via Principal Component Analysis
>    (PCA)) before running HERA with up to 3 metrics (`M1_M2_M3`, `M1_M3B_M3B`,
>    or `M1_POOLED`).

---

## Multi-Task Aggregation (Fixed-Task Scope)

`HERA.aggregate_tasks` extends HERA across $T \ge 2$ independent benchmark tasks while keeping all task contributions equally weighted and leaving HERA's single-task ranking rules unmodified (see [Multi-Task Aggregation](Multi_Task_Aggregation.md)). Keep the following methodological boundaries in mind when interpreting multi-task outputs:

1. **Conditional `fixed_tasks` Inference (Not Generalization to Unseen Tasks):**
   Stratified recombination bootstrapping resamples each task's within-task bootstrap distribution independently. The resulting Mid-$p$ BC score CIs, empirical rank CIs, pairwise dominance probabilities $P_{\text{agg}}(i \succ j)$, and Piepho CLD groups quantify uncertainty with respect to **within-task subject sampling variance** over the exact supplied set of $T$ tasks. They do **not** measure out-of-sample generalization variance over unseen future tasks. For large suites ($T \ge 20$), HERA logs an explicit scope notice; cross-task stability should always be inspected alongside the leave-one-task-out (`LOO_Rank_Min`/`Max`, `LOO_Leverage`, `Stability_LOO`) diagnostics.
2. **Independent Cohorts vs. Paired Subjects Across Tasks:**
   Recombination assumes that subject sampling noise is independent across tasks (e.g., distinct organ cohorts, datasets, or test splits). If all tasks evaluate the **exact same paired subjects** (or substantially overlapping cohorts), cross-task subject correlations violate independence and make recombination CIs artificially narrow. For identical paired subjects across tasks, use `M1_POOLED` (for 2–3 equal-priority tasks) or `HERA.prepare_data` $\rightarrow$ Stage 1 `'M1'` (for $> 3$ tasks) instead.
3. **Implicit Equal Task Weighting & Ordinal Rank Compression:**
   Omitting manual weights assigns equal weight ($1/T$) to every task regardless of sample size $n_t$, domain importance, or redundancy across near-duplicate tasks. Likewise, aggregating per-task ranks rather than raw metric values enables scale-free comparison across heterogeneous tasks but discards metric-scale effect magnitudes; always verify raw effect sizes in the underlying single-task results.
4. **Fixed Bootstrap Counts & Upstream Precision Ceiling (No Auto-Convergence):**
   By design, multi-task aggregation uses fixed bootstrap counts (`B_agg = 10000` in Layer 2; `2000 / 2000 / 1000` in End-to-End Layer 1) rather than adaptive convergence loops (see [Multi-Task Aggregation — Bootstrap Design](Multi_Task_Aggregation.md#31-fixed-bootstrap-counts-and-recombination-size)). While $B_{\text{agg}} = 10\,000$ keeps Layer-2 recombination Monte Carlo error small across the $1\,000^T$ cross-task product space, it cannot compensate for small per-task bootstrap counts ($B_t < 500$) or small cohorts ($n_t$), and End-to-End mode does not automatically verify convergence on unusually noisy tasks unless overridden.
5. **Candidate-Set Dependence under `missing_models = 'common_subset'` (IIA Caveat):**
   When tasks evaluate overlapping but non-identical model sets and `common_subset` is selected, HERA restricts every task to the common intersection, re-ranks each task's point and bootstrap ranks onto $[1, N_{\text{common}}]$, and slices `all_sig_matrices` to the surviving models. Because dropping non-common models can alter pairwise dominance counts and relative rank spacing (Independence of Irrelevant Alternatives), HERA defaults to `'strict'` and logs an explicit IIA warning whenever `'common_subset'` excludes models.
6. **Low-Resolution Tasks & Legacy `'raw'` Fallback:**
   Tasks with very low HERA win-resolution rate ($\rho_t^{\text{win}} < 15\%$, e.g., underpowered cohorts or near-tied candidates) contribute little pairwise separation. With weak-order mid-ranks (`rank_source = 'auto'`/`'weak'`), a task with zero HERA wins maps every model to exact mid-rank $(N+1)/2$, preventing false `soft_veto` collapse flags; however, partially resolved low-resolution tasks ($0 < \rho_t^{\text{win}} < 15\%$) still produce coarse rank blocks and remain in the equal-weight mean unless excluded explicitly. When aggregating legacy `data_*.json` archives created prior to `weak_rank` export, HERA falls back consistently to `'raw'` strict `1..N` ranks across all tasks; in `'raw'` mode, noise immunity does not apply and `Resolution_Rate` in `multitask_tasks_*.csv` should be checked before interpreting `Collapse_Flag` alerts.
7. **Single-Task Collapse vs. Equal-Weight Mean (`additive` vs. `soft_veto`):**
   `additive` Mid-Rank Borda treats rank gains and losses linearly across tasks and can mask a severe failure on a single task when a model excels on the remaining tasks. `soft_veto` geometric utility penalizes single-task collapses while remaining equally weighted across tasks. Both rules are always computed in parallel (`Collapse_Flag` flags any model dropping by $\ge \text{collapse\_rank\_drop}$ ranks under `soft_veto`, default `2`); always review flagged models in `MultiTask_Task_Profile_*.png`.

---

> [!WARNING]
> **Fundamental Scope Boundaries & Alternative Methods:**
> Even with `HERA.prepare_data` and `HERA.aggregate_tasks`, HERA remains intentionally **weight-free** and
> focused on paired, non-parametric effect-size benchmarking. If your study
> design requires the **simultaneous integration** of a large number of metrics
> ($M \gg 3$) or tasks with **explicit domain weights**, stakeholder preference functions,
> or full compensatory trade-off modeling, modern MCDA methods such as
> **TOPSIS**, **PROMETHEE**, or **AHP / MAUT** are methodologically more
> appropriate. Likewise, for multi-task designs requiring **random-effects generalization over unseen tasks**,
> crossed subject-by-task variance decomposition, or parametric latent-trait modeling,
> **Bayesian hierarchical models** remain a better choice than HERA.
