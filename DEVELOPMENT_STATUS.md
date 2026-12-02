# TF-Coop v0.1.0 MVP development status

## Completed milestones

- Built the Python package, CLI, and nine-page Streamlit research dashboard.
- Bundled seven curated public CXCL8 evidence records with source links and assay context. The offline demo generates a SQLite database, evidence graph, case report, hypotheses, and experiment rankings.
- Added factorial, equilibrium occupancy, and effective RNA dynamics models with seeded synthetic datasets and retrospective benchmarks.
- Fixed the dashboard integration test to resolve the root `app.py` by absolute path. The test still exercises every dashboard page.
- Added a constrained install path and independent CI matrix diagnostics. This release preparation changes documentation only.

## Verified checks

| Environment | Verification |
|---|---|
| Local Apple Silicon, macOS 14.2, CPython 3.11.18 | Ruff passed, 10 tests passed, and the installed `tf-coop demo` command produced its report and evidence database. Streamlit AppTest executed all nine pages. |
| GitHub Actions Ubuntu, CPython 3.11.18 | Ruff passed, 10 tests passed, and the CLI demo succeeded. |
| GitHub Actions Ubuntu, CPython 3.13.18 | Ruff passed, 10 tests passed, and the CLI demo succeeded. |
| GitHub Actions macOS, Python 3.11 and 3.13 | Initial jobs were cancelled without test results. A single retry request was accepted. Both macOS jobs were queued at the release-preparation check, with no test results available. |

The remote results are for baseline commit `9593825aa6fe38277e10a6272160de4c410f272d` in [CI run 46955669585](https://github.com/WeichengLite/TF-Coop/actions/runs/46955669585). The retry was sent through the authenticated GitHub connector because `gh` could not reach the API from this session.

## Installation and release checks

Use the [README](README.md) from the source checkout or release archive. `constraints-ci.txt` pins the eight directly tested dependencies.

| Package | Version |
|---|---|
| NumPy | 2.3.2 |
| SciPy | 1.16.1 |
| pandas | 2.3.1 |
| NetworkX | 3.5 |
| Plotly | 6.2.0 |
| Streamlit | 1.47.1 |
| pytest | 8.4.1 |
| Ruff | 0.12.7 |

CI logs the full installed package list. Transitive dependencies, build tools, and hosted runner images can drift. These constraints do not provide a full lockfile or bit-for-bit build guarantee.

The constrained editable install was verified offline with the listed packages already available because the sandbox could not resolve PyPI. The documented CLI command ran from that installation. The documented Streamlit command reached server startup, where the sandbox denied the loopback socket bind. Dashboard pages passed in-process. Browser access still needs a smoke test on a host that permits local sockets.

The release source archive includes the tracked checkout, including `app.py` and the install constraints. A v0.1.0 wheel was built, installed locally, and used to run the CLI demo. Use the source checkout or archive for the documented dashboard command. Generate a source archive from the intended release commit with:

```sh
git archive --format=tar --prefix=TF-Coop-0.1.0/ HEAD | gzip -n > TF-Coop-0.1.0.tar.gz
```

## Outstanding limitations and next steps

- **CI infrastructure.** If hosted macOS remains unavailable, propose making the existing Ubuntu 3.11 and 3.13 jobs the push and pull-request checks. Give the same macOS matrix and commands a separate workflow with manual dispatch and an optional weekly schedule. Record macOS results in release notes independently. This proposal leaves the current workflow and repository settings in place.
- **Reproducibility.** Add platform-specific, hash-checked transitive locks once fresh Linux and Apple Silicon environments can be verified. Smoke-test dashboard startup outside the sandbox before distributing a release.
- **Public inputs.** The CXCL8 Ensembl/JASPAR reference workflow still needs live verification and a versioned public fixture. Existing tests exercise mocked public responses.
- **Scientific validation.** The benchmark measures recovery and held-out prediction on simulated data. Build a curated HCC perturbation and occupancy benchmark with study-level holdouts. HCC predictive accuracy and prospective experiment ranking remain unvalidated.
