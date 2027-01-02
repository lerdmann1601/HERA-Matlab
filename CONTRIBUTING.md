# Contributing to HERA

Thank you for your interest in contributing to **HERA**! Contributions that improve
scientific reliability, statistical robustness, performance, or usability are welcome.

This guide summarizes the collaboration workflow, engineering conventions, and mandatory
local verification gates for the repository.

## Collaborator Access

To maintain a clear overview of ongoing development and avoid duplicate work,
**contributions are currently coordinated via collaborator access**.

If you would like to contribute, please open a
[Discussion](https://github.com/lerdmann1601/HERA-Matlab/discussions) or an Issue first
to outline your proposed change and request access if needed.

## Code of Conduct

This project and everyone participating in it is governed by the
[Code of Conduct](CODE_OF_CONDUCT.md) (Contributor Covenant v2.1). By participating, you
are expected to uphold these standards.

## Getting Started

### Questions & Methodological Discussions

Check the [README](README.md) and the
[HERA Documentation](https://lerdmann1601.github.io/HERA-Matlab/) first. For usage
questions or methodological discussions, open a
[Discussion](https://github.com/lerdmann1601/HERA-Matlab/discussions) or an Issue with
the `question` label.

### Reporting Bugs

1. Search existing Issues to check whether the problem has already been reported.
2. Open a new Issue using the **Bug Report template** and include:
   * Interface used (MATLAB Toolbox, MATLAB source, Standalone Runtime, or Python `hera-matlab`).
   * Operating system, CPU architecture (e.g., macOS Apple Silicon, Linux x86_64, Windows), and MATLAB / Runtime / Python version.
   * Minimal steps or a sanitized JSON configuration to reproduce the issue, plus any log excerpt (`Ranking_*.txt`).

## Engineering & Coding Standards

All contributions should follow HERA's architecture and quality standards (see also
[Repository Structure & Architecture](docs/Repository_Structure.md)):

* **Baseline Environment**: MATLAB **R2022a+** (R2025b recommended) with the *Statistics
  and Machine Learning Toolbox* and *Parallel Computing Toolbox*; Python **3.9–3.12**
  (3.13+ via Stable ABI `abi3`) with `numpy`, `pandas`, `scipy`, and `matplotlib` for
  Python wrapper and simulation tests.
* **Architecture & Single Source of Truth**:
  * Keep pure, filesystem-free statistical kernels in `+HERA/+stats/`.
  * Declare every default and configurable threshold centrally in `+HERA/default.m` and
    merge/sanitize configs via `HERA.start.Utils.fill_defaults` and `Utils.clean_struct`
    (register intentional empty sentinels in `is_dynamic_path` and identifier fields in
    `text_fields`).
  * Reuse shared helpers in `HERA.start.Utils`, `HERA.start.ConfigValidator`, and
    package-scoped `private/` folders (`+HERA/private/`, `+HERA/+plot/private/`,
    `+HERA/+analysis/+convergence/private/`) rather than duplicating logic.
* **Scientific Integrity & Numerical Safety**:
  * Preserve HERA's **weight-free** core philosophy, chunked RNG reproducibility, and
    backward compatibility across existing ranking modes (`M1`, `M1_M2`, `M1_M3A`,
    `M1_M3B`, `M1_M2_M3`, `M1_M3B_M3B`, `M1_POOLED`) by default. Breaking backward
    compatibility is acceptable when well-justified, but should be discussed and agreed
    upon beforehand (explaining why the change is necessary).
  * Validate inputs fail-fast (`NaN`/`Inf`, complex numbers, non-integer counts, shape
    mismatches). Never use `eval`, `str2num`, or bare `logical(str)` on user inputs
    (use `HERA.start.Utils.parse_logical_flag`).
  * Use RAII `onCleanup` handles to restore diaries, global `RandStream`, graphics
    defaults, figures, and temporary folders; guard non-deployed MATLAB features with
    `if ~isdeployed` and respect `exitOnComplete = false` under Python (`matlab_pysdk`).
* **100 % Localization**:
  * Place all user-facing strings (console output, warnings, errors, prompts, plot labels,
    report headers) in `+HERA/language/en.json` — do not hardcode English messages in
    production `+HERA/` files.
* **Commenting & Documentation**:
  * Follow the repository's MATLAB docblock header (`Syntax`, `Description`, `Workflow`,
    `Inputs`, `Outputs`, `Author`), numbered section dividers (`%% 1. ...`), and concise
    inline comments explaining *why* non-obvious guards or numerical choices exist.
  * Use Google-style docstrings and PEP-484 type annotations (`deploy/python_assets/__init__.pyi`)
    in Python code.
  * Update affected docs (`docs/*.md`, `README.md`, `+HERA/Contents.m`) and keep
    `CHANGELOG.md` (`## [Unreleased]`) concise and restricted to genuinely user-facing
    changes.
* **Testing Policy (Anti-Bloat)**:
  * Back changes to core statistical, ranking, preprocessing, or execution logic with
    invariant- or contract-based checks in the existing 4 MATLAB suites (102 tests) and
    8 Python suites (53 tests).
  * Prefer extending existing test modules with substantive assertions over adding
    redundant test files, brittle wording/RGB change-detectors, or interactive CLI mocks.

## Development Workflow

### 1. Clone and Branch

Clone the repository and create a descriptively named branch from `main`
(`feat/<topic>`, `fix/<topic>`, `docs/<topic>`):

```bash
git clone https://github.com/YOUR-USERNAME/HERA-Matlab.git
cd HERA-Matlab
git checkout -b fix/short-description
```

In MATLAB, configure the path for development with `setup_HERA`.

### 2. Run Mandatory Local Quality Gates

Before committing or opening a Pull Request, run and pass all local verification gates:

```matlab
% 1. Static Code Analysis Gate (must report 0 errors, 0 warnings, 0 info)
run('.github/scripts/check_code_issues.m');

% 2. Full 4-Suite MATLAB Validation + Native Statement Coverage (102 tests)
addpath('tests');
run_HERA_tests(true);
```

```bash
# 3. Inspect MATLAB coverage & static analysis summary
python3 .github/scripts/summarize_matlab_coverage.py \
  --coverage-xml tests/logs/coverage.xml \
  --code-issues-json tests/logs/code_issues.json

# 4. Full Python Wrapper, Launcher, Packaging & Simulation Suite (53 tests)
python3 -m unittest discover -s tests/python -v

# 5. Python static type checking (when modifying deploy/python_assets/)
mypy deploy/python_assets/
```

Remove all temporary test logs and caches before committing (`tests/logs/`, `__pycache__/`,
`*.pyc`, `.DS_Store`).

### 3. Commit with Conventional Commits

Keep commits small, focused, and atomic (one cohesive concern per commit) using
[Conventional Commits](https://www.conventionalcommits.org/) (`feat:`, `fix:`,
`refactor:`, `test:`, `docs:`, `ci:`, with an optional package scope):

```bash
git commit -m "fix(stats): guard fractional bootstrap trial counts"
git push origin fix/short-description
```

### 4. Open a Pull Request

Open a Pull Request against `main` using the repository's Pull Request template:

* Fill out the impact, test environment, and quality-gate checklist completely.
* Link any relevant issues (e.g., `Fixes #123`).
* For release packaging (`.mltbx`, Standalone Runtime, and PyPI), see
  [Automated Build & Release](docs/Automated_Build.md).

---

**Thank you for helping keep HERA rigorous and maintainable!**
