# Automated Build (GitHub Actions)

> [!NOTE]
> The automated MATLAB **build** workflow (`build_release.yml`) requires a valid MATLAB Compiler license token to be configured
> as a secret (`MLM_LICENSE_TOKEN`) in the repository settings.
> I sadly cannot provide a compiler license for this repository.
> Student licenses may not support this feature.
> *(Note: Publishing a GitHub Release automatically triggers the unified release gatekeeper workflow `publish_pypi.yml` without requiring any commercial MATLAB license: it runs all three reusable verification suites in parallel—`manual_test.yml` for MATLAB tests + native Code Coverage + `codeIssues` gate, `python_tests.yml` for Python unit tests + `mypy`, and `verify_nojvm_macos.yml` for zero-Java Apple Silicon verification—and publishes to PyPI only if all three succeed. Each test workflow can also be run individually via `workflow_dispatch`.)*

To enable GitHub Actions for building and testing MATLAB artifacts, you need to provide a valid
MATLAB license token:

1. Go to your repository's *Settings* > *Secrets and variables* > *Actions*.
2. Click *New repository secret*.
3. Name the secret `MLM_LICENSE_TOKEN` and paste your MathWorks licensing token.

## Running the Build

This workflow is set to *manual execution* (`workflow_dispatch`) to save
resources. It is currently configured *not* to trigger automatically on new tags because I, the repository owner, do not have a MATLAB license for the GitHub runner.

> [!NOTE]
> **Info for Forks:** If you have a valid MATLAB license configured, you can re-enable automatic builds by uncommenting the `release` trigger in `.github/workflows/build_release.yml`.

1. Navigate to the *Actions* tab in the repository.
2. Select *Build HERA Runtime* from the sidebar.
3. Click the *Run workflow* button.

The workflow performs the following steps:

1. **Unit Testing**: Runs the full test suite (`HERA.run_unit_test`) to ensure
   code integrity.
2. **Compilation**: Builds the standalone application for the target operating
   system (macOS/Linux/Windows) using the `deploy/build_HERA_matlab.m` script.
3. **Toolbox Packaging**: Packages the OS-independent MATLAB Toolbox (`.mltbx`) once on `ubuntu-24.04` using
   `package_HERA_toolbox.m` (avoiding concurrent release-asset upload races across OS matrix runners).
4. **Python Build**: Compiles the Python interface using `build_hera_python.m`.
5. **Artifact Upload**: Uploads the compiled installer, toolbox, and Python
   package as build artifacts, which can be downloaded from the GitHub Actions
   run page.

## Publishing to PyPI

PyPI publication is automated via a gated release workflow (`publish_pypi.yml`) using PyPI Trusted Publishing (since GitHub runners build artifacts locally due to compiler licensing, the workflow verifies the uploaded release artifacts and publishes them automatically once all checks pass):

### Prerequisites

1. **PyPI Trusted Publishing**: Configure GitHub Actions as a trusted publisher in your PyPI account settings.
   - Owner: `lerdmann1601`
   - Repository: `HERA-Matlab`
   - Workflow name: `publish_pypi.yml`
   - Environment: `pypi`
2. **Local Environment**: Ensure you have MATLAB and `python3`, `pip3` installed locally.

> [!IMPORTANT]
> **Release Scope & Policy**
>
> - **Full Suite Releases**: Releases are not just for Python. A release MUST always include all artifacts: the MATLAB Toolbox (`.mltbx`), standalone executables, and the Python distribution.
> - **Mandatory Review**: All changes must be reviewed and approved by the repository owner before a release is prepared.
> - **Compliance**: Contributors must strictly follow the rules outlined in [CODE_OF_CONDUCT.md](https://github.com/lerdmann1601/HERA-Matlab/blob/main/CODE_OF_CONDUCT.md) and [CONTRIBUTING.md](https://github.com/lerdmann1601/HERA-Matlab/blob/main/CONTRIBUTING.md).

### Release Steps

1. **Build All Release Artifacts Locally**:
   To satisfy the Full Suite Release policy, generate all three distributions locally:

   - **MATLAB Toolbox (.mltbx)**:

     ```matlab
     cd deploy
     package_HERA_toolbox
     ```

     Produces the `.mltbx` file in `deploy/output/toolbox/`.

   - **Standalone Application & Installer**:

     ```matlab
     cd deploy
     build_HERA_matlab
     ```

     Produces the release ZIP archive in `deploy/output/matlab/`.

   - **Python Package (PyPI)**:

     ```bash
     ./deploy/build_and_prep_pypi.sh
     ```

     Produces the `.whl` and `.tar.gz` distribution files in `deploy/dist/`.

2. **Create GitHub Release & Upload Artifacts**:
   - Go to GitHub -> Releases -> *Draft a new release*.
   - Push your local tag to GitHub and select it as the release tag (e.g., `v1.5.0`).
   - Upload the artifacts:
     - The MATLAB Toolbox: `deploy/output/toolbox/HERA_*.mltbx`
     - The Standalone App ZIP: `deploy/output/matlab/HERA_Runtime_*.zip`
     - The Python distributions: `deploy/dist/*.whl` and `deploy/dist/*.tar.gz`
   - Publish the release.

3. **Automated Verification & PyPI Publication**:
   - Publishing a full (non-prerelease) GitHub Release automatically triggers **Release Verification & Publish to PyPI** (`publish_pypi.yml`).
   - It runs all three verification suites in parallel (`manual_test.yml`, `python_tests.yml`, and `verify_nojvm_macos.yml`) and automatically downloads and uploads the pre-built `.whl` and `.tar.gz` assets to PyPI **only if all three suites pass**.
   - *(Manual fallback)*: You can also trigger **Release Verification & Publish to PyPI** manually via *Actions → Run workflow* with a *Release Tag* (e.g., `v1.5.0`) and an optional `run_tests` toggle.
