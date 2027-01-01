# Description

<!-- Provide a clear and concise description of the changes introduced by this Pull Request. -->

## Type of Change

<!-- Please delete options that are not relevant. -->

- [ ] Bug fix (non-breaking change which fixes an issue)
- [ ] New feature (non-breaking change which adds functionality)
- [ ] Breaking change (fix or feature that would cause existing functionality to not work as expected)
- [ ] Documentation update
- [ ] Performance optimization / Refactor

## Scientific & Technical Impact

<!-- Describe how this change affects statistical/ranking results, bit-identical backward compatibility, convergence behavior, deployed/Python execution, or runtime performance. -->

## How Has This Been Tested?

<!-- Please list the environments and quality gates you ran locally. -->

- **Test Environment**: (e.g., MATLAB R2025b, macOS 15 Apple Silicon / Ubuntu 24.04, Python 3.12)
- **Static Analysis Gate**: `run('.github/scripts/check_code_issues.m')` (0 errors, 0 warnings, 0 info)
- **MATLAB Validation Suite**: `run_HERA_tests(true)` (96 tests)
- **Python Test Suite**: `python3 -m unittest discover -s tests/python -v` (50 tests) & `mypy deploy/python_assets/` (if applicable)
- **Manual Verification**: (e.g., inspected generated plots, PDF reports, CSV/JSON outputs)

## Checklist

- [ ] My code follows the repository standards in `CONTRIBUTING.md` and `docs/Repository_Structure.md`
- [ ] Static analysis (`check_code_issues.m`) reports **0 errors, 0 warnings, and 0 info**
- [ ] All user-facing strings are localized in `+HERA/language/en.json` (if applicable)
- [ ] Defaults/thresholds stay centralized in `+HERA/default.m` (and any intentional breaking change is justified and discussed upfront)
- [ ] Existing and new invariant/contract tests pass locally (MATLAB and Python)
- [ ] Relevant documentation (`docs/*.md`, `README.md`, `+HERA/Contents.m`, `CHANGELOG.md`) is updated if user-facing behavior changed
- [ ] Temporary logs/caches (`tests/logs/`, `__pycache__/`, `.DS_Store`) are removed and commits follow Conventional Commits

---

**Thank you for your contribution to HERA!**
