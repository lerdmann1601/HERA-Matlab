# Ranking Modes Explained

HERA (Hierarchical-Compensatory, Effect-Size-Driven Ranking Algorithm) implements a structured, mostly non-parametric framework to resolve trade-offs across up to three user-prioritized metrics. Unlike traditional aggregation methods that rely on subjective weighting, HERA utilizes a sequential hierarchical-compensatory ranking logic by default (optionally complemented by established lexicographic tie-breaking, equal-weight pooled Copeland ranking, and weight-free multi-metric preprocessing for $M \ge 2$ metrics). This logic combines statistical significance and effect sizes with data-driven (or optional fixed) thresholds for practical equivalence in which candidates are considered neutral if they do not show a statistically significant and practically relevant difference.

For more information please refer to the [Theoretical Background](https://lerdmann1601.github.io/HERA-Matlab/Methodology) and [Methodological Guidelines & Limitations](https://lerdmann1601.github.io/HERA-Matlab/Methodological_Guidelines_&_Limitations) sections.

## The Core Philosophy: Hierarchical-Compensatory

The algorithm is structured as a multi-stage tournament that distinguishes between **primary baseline performance** (Metric 1), **compensatory rank correction** (Metric 2), and **local adjustment and indifference resolution** (Metric 3).

This allows HERA to resolve trade-offs without collapsing multi-dimensional performance into a single weighted scalar, maintaining full transparency about *why* a candidate was ranked in its position.

---

## 1. The "Win" Logic: Dual-Criteria Assessment

A candidate $A$ only "wins" over candidate $B$ if the difference satisfies three conjunctive criteria. If any criterion is not met, the comparison is considered *neutral*. Here, Cliff's Delta ($d$) and the Relative Mean Difference ($\text{RelDiff}$) complement Statistical Significance ($p$) to provide a dual-criteria assessment of **Stochastic Dominance** and **Practical Magnitude**. While the Wilcoxon signed-rank test evaluates within-pair differences, Cliff's Delta uses the independent-samples formulation across all cross-pairs as a conservative, orthogonal filter. This prevents "wins" driven by isolated outliers or consistent but practically trivial differences, ensuring that every win reflects both within-pair statistical significance and global distributional superiority.

1. **Statistical Significance**: $p \leq \alpha_{\text{Holm}}$ (paired Wilcoxon signed-rank test with step-down Holm-Bonferroni correction; pairs with $< 2$ valid observations receive `NaN` and are excluded from the multiplicity family size $m$).
2. **Stochastic Dominance**: $|d| > 10^{-12}$ and $|d| \geq \theta_d - \epsilon$ (Cliff's Delta, $d = P(X > Y) - P(Y > X)$, must be strictly non-zero beyond floating-point noise and meet or exceed the data-driven threshold within tolerance $\epsilon = 10^{-9}$).
3. **Practical Magnitude**: $\text{RelDiff} \geq \theta_{\text{RelDiff}} - \epsilon$ (Relative Mean Difference must meet or exceed the threshold within the same floating-point tolerance $\epsilon = 10^{-9}$).
   The Relative Mean Difference ($\text{RelDiff}$) is defined for group means $\bar{x}$ and $\bar{y}$ as:
   $\text{RelDiff} = \frac{\vert\bar{x} - \bar{y}\vert}{\vert\frac{1}{2}(\bar{x} + \bar{y})\vert}$

> [!NOTE]
> **Metric Polarity**: Across all stages, HERA assumes that **higher metric values indicate better performance** (i.e., $d > 0$ indicates that candidate $X$ outperforms candidate $Y$). Error, loss, or latency and other metrics where lower values are better must be inverted prior to input.

### Data-Driven Threshold Calculation

To eliminate subjective parameterization, HERA derives the thresholds $\theta_d$ and $\theta_{\text{RelDiff}}$ directly from the data using a *Percentile Bootstrap* procedure. Following the principle of *Empirical Benchmarks*, where the data itself provides the standard for the plausibility and magnitude of differences, the algorithm identifies a distribution-based *Minimal Important Difference (MID)*:

1. **Bootstrap Medians**: For each metric, HERA performs bootstrap iterations on the distribution of pairwise effect sizes and calculates the median for each iteration.
2. **Threshold Selection**: The threshold is defined as the lower $\alpha/2$-quantile (e.g., the 2.5th percentile) of these bootstrap medians. This identifies the lower bound of what is considered a "typical" effect in the dataset.

### SEM-Based Lower Bound for Relative Difference

For cases where the bootstrapped threshold for $\text{RelDiff}$ ($\theta_{\text{RelDiff},b}$) becomes systematically too low (e.g., in homogeneous or low-variance datasets), potentially allowing "wins" based on trivial differences within measurement noise, HERA enforces a dynamic lower bound ($\theta_{\text{SEM}}$) inspired by the *Smallest Worthwhile Effect* concept. This minimum threshold is derived from the two-sided critical value of the $t$-distribution ($df = n_{\text{median}} - 1$) multiplied by the median Standard Error of the Mean (SEM) across all candidates, normalized by the absolute grand mean of the metric. The final $\text{RelDiff}$ threshold is the maximum of the empirical bootstrap estimate and this SEM-based lower bound: $\theta_{\text{RelDiff}} = \max(\theta_{\text{RelDiff},b}, \theta_{\text{SEM}})$.

> [!WARNING]
> **Safety Mechanism**: HERA implements specific numerical safeguards (`zero_tol = 1e-12`) to handle scenarios where mathematical singularities could occur:
>
> - **RelDiff Effect Size**: To prevent division by zero or floating-point noise inflation when the sum of the means of a compared pair is effectively zero ($|\bar{x} + \bar{y}| \leq 10^{-12}$, e.g., in z-transformed or zero-centered data), $\text{RelDiff}$ is conservatively set to $0$ for that pair, accepting a Type II error (preventing a win unless $\theta_{\text{RelDiff}} = 0$) to preserve metric integrity.
> - **SEM-based Threshold**: The lower bound $\theta_{\text{SEM}}$ is explicitly deactivated (set to $0$) if the grand mean across all candidates is effectively zero ($|\bar{S}_{\text{total}}| \leq 10^{-12}$) or if no candidate has $\ge 2$ valid observations (undefined `median_sem`), and it vanishes naturally if the median of the candidate SEMs is zero (when the majority of candidates exhibit zero variance). In these cases, the algorithm conservatively falls back to the empirical bootstrap threshold ($\theta_{\text{RelDiff},b}$) to dictate the minimum relevance criterion for $\text{RelDiff}$ (and if all pairwise $\text{RelDiff}$ values are zero, the decision relies on $\theta_d$ and statistical significance).

### Optional User-Defined Fixed Thresholds

When domain-specific cutoffs are already established (e.g., a validated Minimal Clinically Important Difference or engineering tolerance), HERA also allows fixing $\theta_d$ and/or $\theta_{\text{RelDiff}}$ globally or per metric via `fixed_d_thresh` and `fixed_rel_thresh` (or via `[f]ixed thresholds` in the interactive wizard). Entries left empty (`[]`, `null`, or `NaN`) automatically remain data-driven via Percentile Bootstrap (mixed mode), while fixing all metrics skips the threshold bootstrap altogether (`meta.bootstrap_B.thresholds = 0`). By default, fixed relative thresholds are applied verbatim (`fixed_rel_sem_cap = false`); setting `fixed_rel_sem_cap = true` enforces $\theta_{\text{RelDiff}} = \max(\theta_{\text{RelDiff,fixed}}, \theta_{\text{SEM}})$. See [Configuration & Parameters](https://lerdmann1601.github.io/HERA-Matlab/Configuration_&_Parameters) for JSON examples.

---

## 2. Sequential Ranking Stages

### Stage 1: Primary Baseline Ranking (Metric 1)

Candidates are canonically initialized in descending order of *Win Count* ($w_i^{(1)}$) and primary mean (ensuring column-order-invariant resolution even under tied-win Condorcet cycles). Ties between adjacent candidates are then refined deterministically via a cascading hierarchy:

- **Tie-Break A (Stochastic Dominance)**: If Win Counts are equal, the pairwise Cliff's Delta ($d$) between the adjacent tied candidates decides (requires $|d| > \epsilon$, with numerical tolerance $\epsilon = 10^{-9}$).
- **Tie-Break B (Numerical Mean)**: If $|d| \leq \epsilon$ or pairwise $d$ is unavailable (`NaN`), the raw mean value of Metric 1 serves as the final arbiter.

### Stage 2: Compensatory Correction (Metric 2)

The baseline ranking from Stage 1 is iteratively adjusted through global pairwise comparisons with all higher-ranked candidates. If a lower-ranked candidate demonstrates a statistically significant and practically relevant win over a higher-ranked one in Metric 2, their positions are swapped.

Stage 2 performs an independent **compensatory rank correction**: unlike classical weighted-sum aggregation (where a large advantage in Metric 1 can mathematically offset a weakness in Metric 2) and unlike simple non-compensatory veto filters in classical MCDA, a statistically significant and practically relevant superiority in Metric 2 always corrects the rank order—regardless of how well the higher-ranked candidate performed in Metric 1.

### Stage 3: Local Adjustment and Refinement (Metric 3)

Stage 3 extends beyond simple tie-breaking to resolve remaining local indifferences where Metric 1 or Metric 2 did not establish a robust difference, using two sequential sub-logics:

- **Sublogic 1 / Logic 3A (Constrained Local Correction)**: Performs a single-pass swap of adjacent candidates if the preceding comparison was neutral (Metric 2 in `M1_M2_M3` mode, or Metric 1 in `M1_M3A` mode) and the active tie-breaker shows a statistically significant and practically relevant win. In `M1_M2_M3` mode, this provides a bounded local correction without triggering cascading global shifts; in `M1_M3A` mode, it functions as a single-step ($\pm 1$) lexicographic tie-breaker for Metric 1.
- **Sublogic 2 / Logic 3B (Indifference / Cluster Resolution)**: Performs iterative swaps of adjacent candidates within neutral clusters where all higher-priority metrics were neutral, utilizing the active metric until a stable local ordering is achieved. Because swaps are strictly adjacent and guarded by higher-priority neutrality, established wins of higher-priority metrics are mathematical invariants and can never be inverted:
  - In `M1_M3B` (2 metrics), Metric 2 resolves arbitrarily sized $M_1$-neutral clusters without overriding any $M_1$ win (classical *lexicographic semiorder*).
  - In `M1_M3B_M3B` (3 metrics), Stage 3B is applied sequentially—first Metric 2 within $M_1$-neutral clusters, then Metric 3 within $(M_1 \land M_2)$-neutral clusters—guaranteeing strict hierarchical monotonicity ($M_1 \gg M_2 \gg M_3$) and Pareto-monotonicity.
  - In `M1_M2_M3` (3 metrics), Logic 3B resolves remaining $(M_1 \land M_2)$-neutral clusters after Stage 2 and Logic 3A.

### Non-Hierarchical Pooled Stage 1 (`M1_POOLED`: Effect-Size-Gated Copeland)

When all loaded metrics ($M = 2$ or $3$) are of equal scientific importance and no a priori hierarchy is warranted, `M1_POOLED` aggregates the dual-criteria win matrices across every metric simultaneously into a symmetric **Copeland Net-Win Score**:

$$s_i = \sum_{k=1}^{M} \left( w_i^{(k)} - \ell_i^{(k)} \right)$$

where $w_i^{(k)}$ and $\ell_i^{(k)}$ denote candidate $i$'s statistically significant and practically relevant wins and losses on metric $k$. Using net wins rather than raw win counts penalizes significant and practically relevant trade-off losses symmetrically, while pure noise metrics (zero significant and relevant wins/losses) contribute zero noise to the ranking. Equal net-score ties are refined deterministically via adjacent swaps using a **100% scale-invariant** hierarchy (never mixing raw metric means across disparate units):

- **Tie-Break A (Stochastic Dominance)**: Mean pairwise Cliff's Delta across valid metrics ($\bar{d}_{ij}$, requiring $|\bar{d}_{ij}| > 10^{-9}$).
- **Tie-Break B (Practical Magnitude)**: Mean pairwise signed Relative Mean Difference across valid metrics ($\bar{r}^{\pm}_{ij} = \text{mean}_k(\operatorname{sign}(\bar{x}_i^{(k)} - \bar{x}_j^{(k)}) \cdot \text{RelDiff}_{ij}^{(k)})$, requiring $|\bar{r}^{\pm}_{ij}| > 10^{-9}$).
- **Tie-Break C (Canonical Field Fallback)**: Field-level scale-invariant averages ($\bar{d}_i^{\text{field}}, \bar{r}_i^{\text{field}}$), also used for canonical initialization so convergence remains strictly invariant to input column order and guaranteed cycle-free.

> [!NOTE]
> **Methodological Notes for `M1_POOLED`**: Because `M1_POOLED` is strictly invariant to metric ordering, hierarchy-permutation sensitivity analysis (Borda count) and multi-stage Sankey diagrams are automatically skipped, and a dedicated **Pooled Net-Win Barplot** (`Pooled_Ranking_*.png`) is generated instead. Holm-Bonferroni FWER control remains metric-specific ($m = \binom{N}{2}$ pairs per metric), and—as in all non-hierarchical aggregations—higher-power (lower-noise) metrics naturally contribute more significant and practically relevant wins than noisy metrics, while strongly collinear metrics can double-count shared signal (see [Methodological Guidelines & Limitations](https://lerdmann1601.github.io/HERA-Matlab/Methodological_Guidelines_&_Limitations)).
>
> **Complement — Aggregate-then-Rank (`M >= 2`, including `M > 3`)**: Whereas `M1_POOLED` implements *Test-then-Aggregate* (evaluating statistical significance and practical relevance on each metric separately before summing net wins), users working with more than 3 metrics—or wishing to pool subtle consistent effects across metrics prior to hypothesis testing—can run the standalone weight-free preparation tool **`HERA.prepare_data`** (ratio-calibrated geometric ECDF composite $C_{ij} = \exp(g_{ij} - 0.5)$) and feed the resulting composite metric directly into Stage 1 **`M1`** (see [Input Data Specification](Input_Data_Specification.md#multi-metric-data-preparation-aggregate-then-rank)).

### Handling Intransitivity (Cycle Detection & Fallback)

Pairwise comparisons across multiple criteria or skewed distributions can theoretically exhibit cyclic preferences ($A \succ B \succ C \succ A$). HERA addresses intransitivity through a two-layered defense strategy:

1. **Intrinsic Cycle Suppression**: Requiring every win to exceed both data-driven thresholds ($\theta_d, \theta_{\text{RelDiff}}$) creates an indifference zone for trivial effects, while $\text{RelDiff}$ operates on a transitive scale of group means. This naturally suppresses spurious, noise-induced cycles before explicit detection is required.
2. **Deterministic Cycle Detection & Rollback**: While Stage 1 and Stage 3 Sublogic 1 (3A) are inherently cycle-free by design (each adjacent swap under an asymmetric relation strictly reduces total pairwise inversions), the iterative global sorting loop in Stage 2 (as well as Stage 3 Sublogic 2 / 3B as an additional defensive guard) enforces a strict iteration cap ($I_{\max} = N^2$, with a numerical safety margin). If an iterative loop does not converge within this limit, the step is flagged as intransitive (`cycle_m2` or `cycle_m3b`), the loop is aborted, and the ranking deterministically reverts (rolls back) to the validated, stable ordering of the preceding hierarchy stage.

---

## 3. Operational Modes & Use Cases

HERA's **core framework** (`M1`, `M1_M2`, `M1_M3A`, `M1_M2_M3`) introduces a sequential hierarchical-compensatory ranking logic built on established statistical and MCDA principles. Alongside these core modes, HERA provides **optional classical standard ranking modes** powered by the same effect-size-gated dual-criteria engine—namely **Strict Lexicographic Semiorder** (`M1_M3B`, `M1_M3B_M3B`, where established higher-priority wins are unbreakable barriers and lower-priority metrics resolve neutral clusters) and **Non-Hierarchical Pooled Net-Wins** (`M1_POOLED`, classical equal-weight Copeland)—as well as optional weight-free multi-metric preprocessing (`HERA.prepare_data` $\rightarrow$ `M1`):

![Flexible Configuration options for Ranking Logic](https://raw.githubusercontent.com/lerdmann1601/HERA-Matlab/main/paper/images/features.png)

> [!IMPORTANT]
> **A Priori Mode Selection Guide**: To avoid unintended "mode-shopping" (researcher degrees of freedom), select the ranking mode *before* inspecting the results according to your study's metric structure:
>
> 1. **1 metric** $\rightarrow$ `M1`
> 2. **2–3 equally important metrics (no priority order)** $\rightarrow$ `M1_POOLED` (*Test-then-Aggregate*; pure noise metrics exert zero influence)
> 3. **2–3 metrics with strict, unbreakable priority (established $M_1$ wins must never be overturned)** $\rightarrow$ `M1_M3A` (single $\pm 1$ adjacent swap only) or `M1_M3B` / `M1_M3B_M3B` (full iterative resolution of neutral clusters)
> 4. **2–3 metrics with compensatory rank correction ($M_2$ may override $M_1$ upon a statistically significant and practically relevant advantage)** $\rightarrow$ `M1_M2` or `M1_M2_M3`
> 5. **$> 3$ metrics (or *Aggregate-then-Rank* preferred)** $\rightarrow$ `HERA.prepare_data` $\rightarrow$ `M1`
>
> **Key distinction (`M1_M2` vs. `M1_M3B`)**: In `M1_M2` (HERA Core), a statistically significant and practically relevant advantage in $M_2$ actively overrides $M_1$, whereas in `M1_M3B` (Optional Classical), established $M_1$ wins remain a hard barrier and $M_2$ only resolves $M_1$-neutral clusters.

| Mode | Category | Metrics | Stage Progression | Logical Focus | Recommended Use Case |
| :--- | :---: | :---: | :--- | :--- | :--- |
| **`M1`** | **HERA Core** | 1 | Stage 1 only | **Single-Metric** | Evaluating a single primary performance metric (also the target for `HERA.prepare_data`). |
| **`M1_M2`** | **HERA Core** | 2 | Stage 1 $\rightarrow$ 2 | **Compensatory Correction** | Balancing primary performance against a secondary compensatory rank-correction criterion. |
| **`M1_M3A`** | **HERA Core** | 2 | Stage 1 $\rightarrow$ 3A | **Bounded Lexicographic** | Resolving adjacent primary-metric indifferences ($\pm 1$ step cap) without overriding established primary wins. |
| **`M1_M2_M3`** | **HERA Core** | 3 | Stage 1 $\rightarrow$ 2 $\rightarrow$ 3 (3A & 3B) | **Full Compensatory Hierarchy** | Multi-criteria sequential benchmarking where $M_1$ sorts, $M_2$ compensates/corrects, and $M_3$ locally adjusts and refines. |
| **`M1_M3B`** | Optional Classical | 2 | Stage 1 $\rightarrow$ 3B | **Lexicographic Semiorder** | Fully resolving arbitrarily sized $M_1$-neutral clusters via $M_2$ while strictly protecting all $M_1$ wins. |
| **`M1_M3B_M3B`** | Optional Classical | 3 | Stage 1 $\rightarrow$ 3B($M_2$) $\rightarrow$ 3B($M_3$) | **Strict Lexicographic Semiorder** | Strict non-compensatory priority ($M_1 \gg M_2 \gg M_3$): $M_2$ resolves $M_1$-neutral clusters and $M_3$ resolves $(M_1 \land M_2)$-neutral clusters with full Pareto-monotonicity. |
| **`M1_POOLED`** | Optional Classical | 2 or 3 | Pooled Stage 1 only | **Non-Hierarchical Pooled (Copeland)** | Equally important metrics without a priori hierarchy: aggregates significant & relevant `Wins - Losses` across all metrics with scale-invariant tie-breaking. |

---

## 4. Sensitivity & Stability Analysis

To ensure the ranking is not an artifact of a specific hierarchy configuration or point estimate, HERA provides three complementary analyses to assess robustness, stability, and statistical power:

- **Borda Count (Sensitivity Analysis)**: Re-runs the ranking across all $M!$ permutations of the metric hierarchy and aggregates the outcomes into a normalized Borda consensus score (0–100%). This identifies candidates that are robustly superior regardless of metric prioritization and quantifies how sensitive a candidate's rank is to the chosen hierarchy.
- **Cluster Bootstrap (Rank Stability)**: Resamples subjects as complete clusters with replacement and repeats the full hierarchical ranking in each bootstrap sample to compute a *95% Rank Confidence Interval* via the percentile method, quantifying the stability of each rank position under sampling variability.
- **Empirical Power Analysis**: Estimates the empirical probability (relative frequency) of detecting a statistically significant and practically relevant *win* for every pairwise comparison under the observed data distribution using cluster bootstrap resampling ($B = 10{,}000$ iterations by default), contrasting with classical *post-hoc* power analyses that assume the observed effect equals the true population effect. For an observed *win*, high empirical power (e.g., $> 75\%$) confirms that superiority is robust and reproducible under resampling, whereas lower power indicates a marginally reliable result. Conversely, for an observed *neutral* result, low empirical power confirms that a win is rarely reproduced under resampling, whereas intermediate power (e.g., $> 25\%$) highlights borderline cases where data variance prevents a definitive decision.
