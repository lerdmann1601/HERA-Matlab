---
title: 'HERA: A Hierarchical-Compensatory Ranking Framework for Paired Benchmarking with Data-Driven Effect-Size Thresholds'
tags:
  - MATLAB
  - ranking
  - statistics
  - benchmarking
  - bootstrap
  - effect size
  - multi-criteria decision making
authors:
  - name: Lukas von Erdmannsdorff
    orcid: 0009-0009-3758-7363
    affiliation: 1

affiliations:
 - name: Institute of Neuroradiology, Goethe University Frankfurt
   index: 1
date: 15 March 2026
bibliography: paper.bib
---

# HERA: A Hierarchical-Compensatory Ranking Framework for Paired Benchmarking with Data-Driven Effect-Size Thresholds

**Lukas von Erdmannsdorff**  
*Institute of Neuroradiology, Goethe University Frankfurt*

---

## Summary

In scientific disciplines ranging from clinical research to machine learning, researchers face the challenge of objectively comparing multiple algorithms, experimental conditions, or datasets across up to three performance or quality metrics. This process, often framed as Multi-Criteria Decision Making (MCDM), is critical for identifying state-of-the-art methods. However, traditional ranking approaches frequently suffer from limitations: they may rely on central tendencies that ignore data variability [@Demsar2006; @Benavoli2016], depend solely on p-values which can be misleading in large samples [@Wasserstein2016], or require subjective weighting of conflicting metrics [@Taherdoost2023].

*HERA* (Hierarchical-Compensatory, Effect-Size-Driven Ranking Algorithm) is a MATLAB-based ranking framework designed to automate the Paired Benchmarking process, bridging the gap between elementary statistical tests and complex decision-making methods. Unlike weighted-sum approaches that collapse multi-dimensional performance into a single scalar, HERA implements a *hierarchical-compensatory logic*. This logic integrates non-parametric significance testing (Wilcoxon signed-rank test), robust effect size estimation (Cliff's Delta, Relative Difference), and bootstrapping (e.g. Percentile and Cluster) to produce rankings that are both statistically robust and practically relevant. HERA is designed for researchers in biomedical imaging, machine learning, and applied statistics who need to compare method performance across multiple quality metrics in a statistically rigorous manner without requiring subjective parameter tuning.

## Statement of Need

The scientific community increasingly recognizes the pitfalls of relying on simple summary statistics or p-values alone [@Wasserstein2016]. In benchmarking studies, specifically, several issues persist:

1. **Ignoring Variance**: Ranking based on mean scores fails to account for the stability of performance across different subjects or folds. A method might achieve a high average score due to exceptional performance on a few easy cases while failing catastrophically on others, yet still outrank a more consistent competitor [@Demsar2006].
2. **Statistical vs. Practical Significance**: A result can be statistically significant but practically irrelevant, especially in large datasets where even trivial differences yield $p < 0.05$. Standard tests do not inherently distinguish between these cases, potentially leading to the adoption of methods that offer no tangible benefit [@Sullivan2012].
3. **Subjectivity in Aggregation**: Many MCDM methods require users to assign subjective weights to metrics (e.g., "Accuracy is 0.7, Speed is 0.3"). These weights are often chosen post-hoc or lack empirical justification, introducing researcher bias that can be manipulated to favor a specific outcome [@Taherdoost2023].
4. **Distributional Assumptions**: Parametric tests (e.g., t-test) assume normality, which is often violated in real-world benchmarks where performance metrics may be skewed, bounded, or ordinal [@Romano2006].

HERA addresses these challenges by providing a standardized, data-driven framework. It ensures that a method is only ranked higher if it demonstrates a statistically significant and sufficiently large advantage, preventing "wins" based on negligible differences or noise. Existing MCDM software packages such as the Python libraries pyDecision [@Pereira2026] and pymcdm [@Kizielewicz2023], or R's RMCDA [@Najafi2025] often implement classical methods like TOPSIS [@Hwang1981], PROMETHEE [@Brans1985], and ELECTRE [@Roy1968] that require user-defined weights or preference functions. With HERA, subjective parameterization is reduced by using data-driven thresholds derived from bootstrap resampling. Furthermore, the framework integrates statistical hypothesis testing directly into the ranking process, a feature absent in standard MCDM toolboxes. By unifying strictly paired statistical inference with adaptive hierarchical-compensatory logic, the algorithm establishes an improved methodological paradigm. This framework fills a critical gap across scientific software ecosystems—including MATLAB—by providing a dedicated, open-source environment for statistically rigorous, multi-criteria benchmarking that minimizes both subjective weighting and the need for ad-hoc scripting.

## Methodological Framework

HERA operates on paired data matrices where rows represent subjects (or tests) and columns represent the candidates to be compared. The core innovation is its sequential logic, which allows for "compensation" between metrics based on strict statistical evidence.

### Statistical Rigor and Effect Sizes

HERA quantifies differences using statistical significance and effect sizes to ensure practical relevance independent of sample size [@Sullivan2012]. A "win" always requires satisfying three conjunctive criteria, if not it is considered "neutral":

- **Significance**: $p \leq \alpha_{\text{Holm}}$ (Holm-Bonferroni corrected). Pairwise comparisons use the Wilcoxon signed-rank test [@Wilcoxon1945], with p-values corrected using the step-down Holm-Bonferroni method [@Holm1979] to control the Family-Wise Error Rate (FWER).
- **Stochastic Dominance (Cliff's Delta)**: Cliff's Delta ($d = P(X>Y) - P(Y>X)$) quantifies distribution overlap, is robust to outliers, and relates to common-language effect sizes [@Cliff1993; @Vargha2000]. Its magnitude $|d|$ must be strictly non-zero ($|d| > 10^{-12}$) and meet or exceed a bootstrapped threshold $\theta_d$ ($|d| \geq \theta_d$).
- **Magnitude (Relative Difference)**: The Relative Mean Difference (RelDiff) quantifies effect magnitude on the original metric scale, defined for group means $\bar{x}$ and $\bar{y}$ as: $\text{RelDiff} = \frac{\vert\bar{x} - \bar{y}\vert}{\vert\frac{1}{2}(\bar{x} + \bar{y})\vert}$.
  This normalization is formally identical to the Symmetric Mean Absolute Percentage Error (SMAPE) used in forecasting [@Makridakis1993]. However, by being applied to group means rather than individual observations, it becomes a distinct between-group measure of practical magnitude, conceptually related to the Response Ratio in meta-analysis [@Hedges1999]. The metric enables scale-independent comparisons and facilitates the interpretation of percentage changes [@Kampenes2007]. RelDiff must meet or exceed a threshold $\theta_{\text{RelDiff}}$ ($\text{RelDiff} \geq \theta_{\text{RelDiff}}$).
- **Complementary Criteria & SEM Lower Bound:** HERA's complementary logic requires statistical significance, stochastic dominance and practical magnitude, preventing "wins" based on trivial consistent differences or noisy outliers. This approach is conceptually aligned with the recommendation to evaluate both significance and effect sizes for a comprehensive assessment of experimental results [@Lakens2013]. Thresholds are determined via Percentile Bootstrapping (lower $\alpha/2$-quantile) [@Rousselet2021]. To filter trivial effects (e.g. in low-variance datasets), the RelDiff threshold enforces a lower bound based on the Standard Error of the Mean (SEM), ensuring $\theta_{\text{RelDiff}} \geq \theta_{\mathrm{SEM}}$. This approach is inspired by the concept of the "Smallest Worthwhile Effect" [@Hopkins2004], but adapted for HERA to quantify the uncertainty of the group mean rather than individual measurement error.

### Hierarchical-Compensatory Logic

The ranking process is structured as a multi-stage tournament that extends classical lexicographic ordering [@Keeney1993]. It does not use a global score but refines the rank order iteratively (see Fig. 1):

![Hierarchical-Compensatory Ranking Logic](images/hierarchical_logic.png){height=85%}

- **Stage 1 (Primary Baseline Ranking)**: Methods are initially ordered canonically by descending win count of the primary metric $M_1$ and descending $M_1$ mean. Adjacent ties in win count are then refined using pairwise Cliff's Delta ($|d| > \epsilon$, with $\epsilon = 10^{-9}$), falling back to the raw $M_1$ mean if $|d| \leq \epsilon$ or pairwise $d$ is unavailable (`NaN`). Because Stage 1 performs only adjacent swaps under an asymmetric criterion, it is guaranteed to terminate without cycling; the canonical starting order additionally ensures column-order-invariant convergence to a deterministic fixed point even if tied-win candidates form a Condorcet cycle in pairwise Cliff's Delta.
- **Stage 2 (Compensatory Correction)**: This stage addresses the trade-off between metrics through iterative global comparisons. A lower-ranked candidate swaps places with a higher-ranked one if it demonstrates a statistically significant and practically relevant superiority in the secondary metric $M_2$. Unlike weighted-sum approaches where an advantage in $M_1$ can offset a secondary deficit, Stage 2 operates as an independent *compensatory rank correction* (conceptually distinct from simple non-compensatory veto filters in classical MCDA literature [@Roy1991]): a candidate that is weaker in the primary metric but robustly superior in the secondary metric moves ahead, implementing a hierarchical-compensatory ordering.
- **Stage 3 (Local Adjustment and Refinement)**: This stage extends beyond simple tie-breaking to resolve remaining "neutral" results using a tertiary metric $M_3$. It applies two distinct sub-logics to ensure a complete ordering while maintaining hierarchical stability:
  - **Sublogic 1 / 3A (Constrained Local Correction)**: A single-pass swap of adjacent pairs if the preceding metric ($M_2$ in full hierarchy mode, or $M_1$ in bounded tie-break `M1_M3A` mode) is neutral and the active metric shows a statistically significant and practically relevant win. This allows local adjustment without triggering cascading global shifts.
  - **Sublogic 2 / 3B (Indifference Resolution)**: To resolve clusters of remaining undecided candidates without ever violating higher-priority wins, an iterative adjacent-swap loop is applied within subsets where all higher-priority metrics are neutral—used in `M1_M2_M3` (when both $M_1$ and $M_2$ are neutral), as well as optionally in the classical strictly non-compensatory lexicographic semiorder modes [@Fishburn1974] `M1_M3B` (2 metrics: $M_2$ resolves $M_1$-neutral clusters) and `M1_M3B_M3B` (3 metrics: $M_2$ resolves $M_1$-neutral clusters and $M_3$ resolves $(M_1 \land M_2)$-neutral clusters).
- **Optional Non-Hierarchical Pooled Mode (`M1_POOLED`)**: For multi-metric benchmarks without an a priori metric hierarchy ($M \in \{2, 3\}$), `M1_POOLED` optionally provides classical equal-weight Copeland aggregation [@Saari1996] within HERA's effect-size-gated Stage 1 engine via a symmetric net-win score ($\sum_k (w_i^{(k)} - \ell_i^{(k)})$), with fully scale-invariant tie-breaking (mean pairwise Cliff's Delta followed by mean pairwise signed RelDiff).
- **Handling Intransitivity**: Relevance thresholds ($\theta_d, \theta_{\text{RelDiff}}$) and the transitive mean-based scale of $\text{RelDiff}$ naturally suppress noise-induced cycles. In addition, iterative stages (Stage 2 and Stage 3B) enforce a deterministic iteration limit ($I_{\max} = N^2$); if a cyclic dependency prevents convergence, the loop is aborted and the ranking reverts to the validated ordering of the preceding hierarchy stage.

### Validation and Uncertainty

HERA integrates advanced resampling methods to quantify uncertainty:

- **BCa Confidence Intervals**: Bias-Corrected and Accelerated (BCa) intervals are calculated for all effect sizes in the pairwise comparisons for each metric [@Efron1987].
- **Cluster Bootstrap**: To assess the stability of the final ranking, HERA performs a cluster bootstrap resampling subjects with replacement [@Field2007]. This yields a configurable (default 95%) confidence interval using the percentile method for the achieved ranks of each method.
- **Empirical Power Analysis**: A resampling-based simulation using cluster bootstrap estimates the empirical probability (relative frequency) of detecting a statistically significant and practically relevant "win" for every pairwise comparison per metric under the observed data distribution.
- **Sensitivity Analysis**: The algorithm permutes the metric hierarchy and aggregates the resulting rankings using a Borda Count [@Young1974] to evaluate the robustness of the decision against hierarchy changes.

## Software Features

HERA offers a flexible configuration of up to three metrics—complemented by a standalone weight-free data preparation utility that aggregates arbitrary metric counts ($M > 3$, or $M \ge 2$) via ratio-calibrated geometric ECDF scores for Stage 1 ranking (see Fig. 2). This allows users to adapt the ranking logic to different study designs and needs. It also combines this flexibility with a range of reporting options, data integration, and reproducibility features. By providing robust default parameters for all statistical and convergence settings, researchers can focus exclusively on core scientific decisions—such as the selection of metrics, the choice of ranking logic, and the assignment of metrics to the specific stages—while all technical tuning and validation steps are fully automated. This allows the ranking process to directly reflect the user's scientific expertise without requiring ad-hoc parameterization.

- **Automated Reporting**: Generates PDF reports, Win-Loss Matrices, Sankey Diagrams, two-panel Borda sensitivity plots, and machine-readable JSON/CSV exports.
- **Reproducibility**: Supports fixed-seed execution and configuration file-based workflows using hardware- and worker-independent, chunk-aligned parallel RNG substreams (`mlfg6331_64`), ensuring bit-identical results across serial and parallel execution, varying CPU core counts, and RAM-dependent batch sizes. The full analysis state, including random seeds and parameter settings, is saved in a JSON file, allowing other researchers to exactly replicate the ranking results.
- **Convergence Analysis**: To avoid the common pitfall of using an arbitrary number of bootstrap iterations, HERA implements an adaptive algorithm. It automatically monitors the stability of the estimated confidence intervals and effect size thresholds, continuing the resampling process until the estimates converge within a specified tolerance, thus determining the optimal number of iterations $B$ dynamically [@Pattengale2010]. If the characteristics of the data for bootstrapping are known, the number of bootstrap iterations can be set manually.
- **Data Integration**: HERA supports seamless data import from standard formats (CSV, Excel), MATLAB tables, and NumPy arrays or Pandas DataFrames when using the Python interface, facilitating integration into existing research pipelines. Example datasets and workflows demonstrating practical applications are included in the repository.
- **Accessibility**: HERA can be installed by cloning the GitHub repository, as a MATLAB Toolbox (`.mltbx`), via the `hera-matlab` Python interface on PyPI, or deployed as a standalone application (pre-built for macOS). Neither the Python interface nor the standalone application requires a commercial MATLAB license or manual Java (JRE) installation; both operate entirely on the freely downloadable MATLAB Runtime. While the MATLAB toolbox and standalone application feature an interactive CLI that guides users through the analysis without programming expertise, an API and JSON configuration enable reproducible single runs and automated batch processing without interactive terminal prompts.

![Flexible Configuration options for Ranking Logic](images/features.png)

For detailed information on the algorithmic background, we refer to the [Ranking Logic and Methodology](https://lerdmann1601.github.io/HERA-Matlab/Ranking_Modes_Explained), the [Bootstrap Logic and Convergence](https://lerdmann1601.github.io/HERA-Matlab/Convergence_Modes), and the [Methodological Guidelines and Limitations](https://lerdmann1601.github.io/HERA-Matlab/Methodological_Guidelines_&_Limitations) pages. An [Example Analysis](https://lerdmann1601.github.io/HERA-Matlab/Example_Analysis) using HERA on synthetic data is also available.

## Code and Data Availability

HERA is open-source software distributed under the MIT license. Source code, synthetic benchmarking datasets, and pre-compiled distributions are openly accessible:

- **Source Code & Standalone Releases**: [https://github.com/lerdmann1601/HERA-Matlab](https://github.com/lerdmann1601/HERA-Matlab)
- **MATLAB Toolbox**: Available on the [MATLAB File Exchange](https://de.mathworks.com/matlabcentral/fileexchange/183089-hera)
- **Python Interface**: Available on PyPI as [`hera-matlab`](https://pypi.org/project/hera-matlab/)
- **Documentation & Installation Guides**: Step-by-step setup guides, security authorizations, and workflow tutorials are available directly on the project website:
  - [Standalone Runtime Guide](https://lerdmann1601.github.io/HERA-Matlab/Standalone_Runtime): macOS pre-built application, launcher execution, Gatekeeper authorization, and CLI commands.
  - [Python Integration Guide](https://lerdmann1601.github.io/HERA-Matlab/Python_Integration): PyPI installation, automated runtime setup, and direct NumPy/Pandas pipelines.
  - [MATLAB Guide](https://lerdmann1601.github.io/HERA-Matlab/Advanced_Usage): Toolbox installation, interactive prompt, and programmatic API.
  - [Configuration Reference](https://lerdmann1601.github.io/HERA-Matlab/Configuration_&_Parameters): JSON configuration specifications for reproducible single-run and batch analyses.

## References
