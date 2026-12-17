# TF-Coop

TF-Coop links public regulatory evidence to factorial perturbation analysis, equilibrium promoter models, effective RNA dynamics and proposed experiments. Human CXCL8 is the initial case study. Evidence records retain source and assay context. All demonstration measurements are synthetic.

## Reproduce the case study

Run these commands from the source checkout or extracted release archive. The MVP was verified with Python 3.11 on Apple Silicon and with Python 3.11 and 3.13 on Ubuntu. Installation requires access to PyPI or a package mirror.

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -c constraints-ci.txt -e '.[dev]'
tf-coop demo --output /tmp/tfcoop-demo
python -m streamlit run app.py --server.headless true
```

Open the dashboard at `http://127.0.0.1:8501`. It opens on the curated human CXCL8 promoter. Click a site or ChIP region to inspect its reference bases, assay context and source figure. Switch between the core and extended windows, or enable the offline JASPAR prediction overlay. Select or remove regulator families above the workspace to filter the promoter map and evidence graph and change the sequence-resolved sites used by Cooperativity. The other dashboard pages are under **Research Tools**. Stop the server with Ctrl+C. The CLI writes the case study report, SQLite claims, graph, three synthetic CSVs, hypotheses, experiment priorities and benchmark metrics to the selected directory. The offline demo and dashboard example data require no API key or network access after installation.

The constraints pin the direct dependencies used in CI. See [development status](DEVELOPMENT_STATUS.md) for the tested environments, release checks, and current validation limits.

To search public literature, fetch a reference promoter and scan default or chosen matrix profiles, run:

```sh
tf-coop fetch --gene CXCL8 --factors RELA HIF1A JUN CEBPB --output /tmp/tfcoop-public
pytest -q
ruff check .
```

Public retrieval contacts Europe PMC, Ensembl and JASPAR. Partial failures are written alongside successful responses and cause a nonzero exit. The app can select a transcript and change the promoter window and JASPAR IDs. See [data dictionary](docs/DATA_DICTIONARY.md) for local CSV formats. See [limitations](docs/LIMITATIONS.md) and [roadmap](ROADMAP.md) for validation scope.

## Curated CXCL8 reference

The offline viewer uses a 1,601-base GRCh38 sequence anchored to the CXCL8 MANE Select transcript. The [curation notes](docs/CXCL8_PROMOTER.md) document the mapping rules and the reviewed regulators. After installation, verify the bundled reference against Ensembl and RefSeq and reproduce all feature intervals.

```sh
python scripts/build_cxcl8_reference.py --verify
```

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
