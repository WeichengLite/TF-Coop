# TF-Coop

**Explore who regulates human CXCL8, where the evidence maps, and how cooperativity changes predicted promoter occupancy.**

[Open the live workspace](https://tf-coop-cxcl8.streamlit.app/) · [Run locally](#run-locally) · [Deploy to Streamlit](#deploy-to-streamlit) · [Read the evidence notes](docs/CXCL8_PROMOTER.md)

## Explore the workspace

Start with **NF-κB** selected. Click its span to inspect the reference bases, assay context, and paper figure. The regulator selector stays shared as you switch views.

| View | What you can do |
| --- | --- |
| **Promoter map** | Zoom between the core and extended promoter. Inspect sequence-resolved sites, mapped ChIP regions, and optional JASPAR motif predictions. |
| **Evidence graph** | Add or remove regulators, then click a node to inspect its published observations. Edge styles distinguish sequence-resolved, ChIP-region, and gene-level evidence. |
| **Cooperativity** | Adjust activity and coupling energy for AP-1, C/EBP, and NF-κB. Compare nearest-neighbor occupancy with independent binding and inspect individual microstates. |

```mermaid
flowchart LR
    R["GRCh38 reference"] --> B["Curated CXCL8 bundle"]
    P["Primary papers and assays"] --> B
    B --> M["Promoter map"]
    B --> G["Evidence graph"]
    B --> C["Occupancy scenarios"]
    classDef reference fill:#14243a,stroke:#486785,color:#eaf3fd
    classDef bundle fill:#123b3a,stroke:#59e8cf,color:#eaf3fd
    classDef view fill:#24233e,stroke:#af9aff,color:#eaf3fd
    class R,P reference
    class B bundle
    class M,G,C view
```

The app bundles 1,601 bases anchored to the human CXCL8 MANE Select transcript and retains the original assay conditions and paper coordinates. The viewer requires no API key. The occupancy scenarios use adjustable, illustrative energies and follow the nearest-neighbor statistical thermodynamic approach of [Li et al. (2022)](https://doi.org/10.1002/pro.4424). [Curation and model assumptions](docs/CXCL8_PROMOTER.md)

## Run locally

From the repository root with Python 3.11:

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m streamlit run app.py --server.address 127.0.0.1
```

Open [the local workspace](http://127.0.0.1:8501/). Use a local instance for private experimental inputs.

## Deploy to Streamlit

In [Streamlit Community Cloud](https://share.streamlit.io/), choose **Create app** and use the following settings. The root [requirements file](requirements.txt) installs TF-Coop and uses the repository’s tested dependency constraints.

| Setting | Value |
| --- | --- |
| Repository | `WeichengLite/TF-Coop` |
| Branch | The branch containing this README and `requirements.txt` |
| App file | `app.py` |
| Python | `3.11` in Advanced settings |
| Secrets | Leave empty for the bundled viewer |

[Streamlit deployment guide](https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/deploy)

## Research tools and CLI

Use **Research Tools** in the sidebar for occupancy fitting, factorial models, RNA dynamics, benchmarks, and experiment prioritization. Example measurements are synthetic. Public literature and motif discovery make network requests when invoked.

```sh
tf-coop demo --output /tmp/tfcoop-demo
tf-coop fetch --gene CXCL8 --factors RELA HIF1A JUN CEBPB --output /tmp/tfcoop-public
python scripts/build_cxcl8_reference.py --verify
```

The demo writes a report, evidence database, graph, synthetic datasets, and benchmark results. The reference verification command compares the bundle with public reference sources.

[Data dictionary](docs/DATA_DICTIONARY.md) · [Scientific limitations](docs/LIMITATIONS.md) · [Development status](DEVELOPMENT_STATUS.md) · [Roadmap](ROADMAP.md)
