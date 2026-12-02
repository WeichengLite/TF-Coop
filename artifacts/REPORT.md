# CXCL8 case study

## Published evidence

- The study reported synergistic activation by p65 and NF-IL6. Human IL-8 promoter transactivation assays; RELA and NF-IL6. [PMID:8207232](https://pubmed.ncbi.nlm.nih.gov/8207232/)
- The authors distinguish independent and cooperative DNA binding and report site-dependent transcriptional activation or inhibition. In vitro DNA-binding assays and promoter transfection; inflammatory stimuli discussed. [PMID:8413306](https://pubmed.ncbi.nlm.nih.gov/8413306/)
- Regulatory-region mutation implicated AP-1 and NF-kB-like elements in cytokine responsiveness. Human gastric cancer cell line, TNF-alpha plus IFN-gamma. [PMID:1331059](https://pubmed.ncbi.nlm.nih.gov/1331059/)
- The NF-kB element contributed to inducible activity; AP-1 and C/EBP elements influenced basal and inducible activity. Promoter assays, basal and IL-1beta stimulation. [PMID:8999951](https://pubmed.ncbi.nlm.nih.gov/8999951/)
- Mutated promoter constructs indicated that NF-kB and NF-IL6 sites were jointly required for IL-1beta induction. Bronchial cells, IL-1beta. [PMID:15939312](https://pubmed.ncbi.nlm.nih.gov/15939312/)
- Figure 2 shows reduced IL-8 mRNA and protein after HIF-1α knockdown. Hypoxic liver cancer cell models as described by the study. [PMID:29881400](https://pmc.ncbi.nlm.nih.gov/articles/PMC5984319/#Fig2)
- HIF-1α overexpression reversed the reported drug-associated suppression of IL-8 expression. Hypoxic Huh7 cells exposed to ursodeoxycholic acid. [PMID:34975472](https://pubmed.ncbi.nlm.nih.gov/34975472/)

## Synthetic demonstration data

```json
{
  "label": "Synthetic demonstration data",
  "seed": 42,
  "held_out_group_expression_rmse": {
    "additive": 0.38048373977239514,
    "multiplicative": 0.2519690371274959,
    "ridge_main_effects": 0.37990006464320647,
    "pairwise": 0.12139972238098055
  },
  "held_out_condition_occupancy_rmse": {
    "independent": 0.04603303774954182,
    "pairwise": 0.007024286617089413
  },
  "true_energies": [
    -1.1,
    0.25,
    0.0
  ],
  "estimated_energies": [
    -1.109510440647318,
    0.2453332782769206,
    0.01033301315795448
  ],
  "binding_jacobian_rank": 6,
  "not_benchmarked": [
    "Retrieval precision/recall",
    "Grounding accuracy",
    "Relationship extraction",
    "LLM-only baseline",
    "Experiment ranking effectiveness"
  ]
}
```

## Unvalidated hypothesis

The prioritization orders proposed experiments by mechanism coverage and ordinal costs.

- H1 — RELA drives baseline transcription. Test whether baseline nascent RNA is unchanged after RELA suppression.
- H2 — HIF1A preferentially drives hypoxic induction. Compare the HIF1A perturbation effect across oxygen conditions.
- H3 — RELA and HIF1A interact under stress. Estimate expression and occupancy interactions separately.
- H4 — β-catenin activity modifies the RELA effect. Test for a pathway-activity by RELA interaction in matched backgrounds.
- H5 — AP-1 or CEBPB explains context dependence. Quantify whether perturbing either improves predictions in held-out contexts.
- H6 — RNA stability contributes to induction. Test whether the decay rate changes while accounting for synthesis.

### Ranked experiments

- Factorial RELA/HIF1A perturbation with nascent RNA (7.80)
- Paired RNA time course and decay measurements (4.80)
- Pathway activity × RELA perturbation (4.40)
- Matched occupancy under factorial perturbation (4.15)
- Reporter or endogenous element perturbation (2.40)

The offline run uses the included PubMed curation. Reference DNA results require a public source retrieval run.
