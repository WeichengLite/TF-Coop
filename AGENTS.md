# TF-Coop development

- Keep HTTP retrieval in evidence.py and dna.py, numerical models in models.py and kinetics.py, experimental hypotheses in hypotheses.py, and public interfaces in cli.py and app.py.
- Attach assay context, source identifiers, source text or a faithful paraphrase, and confidence justification to every curated edge. Keep search records separate from curated claims.
- Keep β-catenin activity separate from CTNNB1 genotype. Represent DNA binding through sequence-specific complexes such as TCF/LEF.
- Distinguish motif predictions, functional interactions, physical occupancy and effective kinetics. Require occupancy for affinity or energy fits. Report rank and uncertainty limitations.
- Before committing, run Ruff, pytest and the CLI demonstration. Use seeded synthetic inputs, mocked API tests and independent biological-group splits.
- Keep unpublished material and secrets out of Git, CI, public queries and generated demo outputs. Request approval before initial private GitHub upload and verify ownership and visibility before pushing.
