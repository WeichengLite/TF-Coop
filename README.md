# TF-Coop

TF-Coop links public regulatory evidence to factorial perturbation analysis, equilibrium promoter models, effective RNA dynamics and proposed experiments. Human CXCL8 is the initial case study. Evidence records retain source and assay context. All demonstration measurements are synthetic.

## Reproduce the case study

Use Python 3.11–3.14 on macOS or Linux.

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
tf-coop demo
streamlit run app.py
```

The demo writes the case study report, SQLite claims, graph, three synthetic CSVs, hypothesis comparisons, experiment priorities and benchmark metrics to `artifacts/`. It requires no API key or network access after dependencies are installed.

To search public literature, fetch a reference promoter and scan default or chosen matrix profiles, run:

```sh
tf-coop fetch --gene CXCL8 --factors RELA HIF1A JUN CEBPB --output /tmp/tfcoop-public
pytest -q
ruff check .
```

Public retrieval contacts Europe PMC, Ensembl and JASPAR. Partial failures are written alongside successful responses and cause a nonzero exit. The app can select a transcript and change the promoter window and JASPAR IDs. See [data dictionary](docs/DATA_DICTIONARY.md) for local CSV formats. See [limitations](docs/LIMITATIONS.md) and [roadmap](ROADMAP.md) for validation scope.

## Architecture

```mermaid
flowchart LR
    EuropePMC --> SearchRecords[Public discovery records]
    Curation[Reviewed PubMed claims] --> Graph[Evidence graph and SQLite]
    Ensembl --> DNA[Promoter and motif scan]
    JASPAR --> DNA
    Local[Local CSV or synthetic fixtures] --> Models[Factorial, equilibrium and kinetic models]
    Graph --> Outputs[CLI reports and Streamlit]
    SearchRecords --> Outputs
    DNA --> Outputs
    Models --> Outputs
    Hypotheses[Hypothesis comparison and experiment ranking] --> Outputs
```

## Research data

Keep private inputs in ignored local directories. Review staged files and history before any push. CI uses synthetic data and mocked APIs. The app sends public search terms only on explicit retrieval and processes experimental uploads locally. Launch the app locally for private inputs. Repository visibility and upload approvals are tracked separately from scientific validation.
