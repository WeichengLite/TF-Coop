# MVP validation

The offline CLI generated a SQLite evidence database, research report, graph, six hypotheses, ranked experiments and three example datasets. The bundled evidence contains seven source-linked PubMed claims, including one checked against the full-text figure and results. Their assay contexts and confidence justifications are retained.

## Synthetic demonstration data

Seed 42 used eight independent simulated biological groups for training and four for testing. Test expression RMSE was 0.380 for the additive model, 0.252 for the multiplicative model and 0.121 for the pairwise model. In a separate activity-condition split, occupancy RMSE was 0.0460 for independent binding and 0.0070 for the pairwise binding model. The simulated energies were −1.10, 0.25 and 0 kBT. Estimates were −1.110, 0.245 and 0.010 kBT. Local binding Jacobian rank was six. The kinetic integration test compares against the analytic solution under constant input.

## Environment and access limits

The live CLI run returned service failures for Europe PMC and Ensembl due to restricted DNS. A direct JASPAR request also failed DNS resolution. The scanner coordinate and interval pipeline was exercised with mocked public responses. The separately selectable synthetic scanner example uses an invented sequence. No reference promoter output was generated in the live run.

Streamlit server launch was attempted on loopback. The workspace sandbox blocked the socket bind. Streamlit component tests execute the dashboard script in-process. The GitHub CLI reports invalid authentication, and its API request failed in this environment. The workspace also denies writes to its .git path.

The benchmark does not establish biological predictive accuracy, prospective experiment performance or grounding and extraction reliability. See the roadmap for remaining work.

## Local repository recovery

The project source can be cloned into a new directory from the audited local Git bundle produced alongside the workspace. The bundle carries branch `main`. This transfers Git history without writing the managed workspace's protected metadata path.

```sh
git clone --branch main artifacts/TF-Coop.bundle ../TF-Coop
gh auth login --hostname github.com --git-protocol https --web
gh auth status --hostname github.com
gh api user --jq .login
```

Verify that any existing remote is owned by the intended account or organization and has private visibility before synchronizing. Obtain approval for the initial upload.
