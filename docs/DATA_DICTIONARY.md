# Data dictionary

| Input or output | Fields and conventions |
|---|---|
| Curated claim | `source_id`, `url`, `regulator`, `target`, `sign` (-1 repressive, 0 mixed/unknown, +1 activating), `category`, `context`, `support` (paraphrase), `justification`, `label` |
| Evidence database | SQLite `claims(id TEXT PRIMARY KEY, payload TEXT)`. ID is the SHA-256 of the canonical JSON payload. |
| Factorial CSV | Numeric factor columns; `expression` response; optional `group` for biological bootstrap. Prefer 0/1 levels for perturbation effects. Use positive expression for multiplicative fits. |
| Binding CSV | Three nonnegative activity columns in chosen order; matching `occ_<factor>` fractions between 0 and 1; optional nonnegative `expression`. Synthetic columns are RELA, HIF1A and JUN. |
| Dynamics CSV | Strictly increasing `time`; nonnegative `activity`; optional `mature_rna`. The first mature RNA value seeds the simulation. Rates use inverse input-time units. Optional `occupancy`, `nascent_rna`, and `secreted_protein` are displayed as observations. |
| Promoter and motif results | Assembly, transcript version, contig, genomic interval (1-based inclusive), signed genomic strand, transcript-oriented sequence. TSS offset refers to the transcript-oriented start of a motif window. Score is the PWM score scaled by its theoretical minimum and maximum. |
| Occupancy interval CSV | `assembly,chromosome,start,end,assay,source,context`. Use 1-based inclusive coordinates, as in Ensembl. Convert BED starts before import. |
| Experiment ranking | Mechanism IDs, ordinal discrimination, cost, time and context/uncertainty multipliers. Score = number of hypotheses × discrimination × context × uncertainty − weighted cost − weighted time. |

The public and synthetic files use their corresponding evidence labels. Uploaded local measurements are shown as user-provided unpublished evidence. Model outputs and interval joins are computational predictions.
