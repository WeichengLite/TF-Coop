"""Curated hypotheses and a transparent, ordinal design heuristic."""
from tfcoop.evidence import HYPOTHESIS

HYPOTHESES = [
    ("H1", "RELA drives baseline transcription", "PMID:8207232 supports RELA transactivation.",
     "PMID:8999951 found an inducible contribution in its promoter assay.",
     "AP-1 and C/EBP could maintain basal activity.",
     "Nascent RNA after RELA perturbation under baseline conditions.",
     "Baseline nascent RNA decreases after verified RELA suppression.",
     "Test whether baseline nascent RNA is unchanged after RELA suppression."),
    ("H2", "HIF1A preferentially drives hypoxic induction", "PMID:29881400 and PMID:34975472 support HIF1A-dependent CXCL8 abundance in tested hypoxic cell contexts.",
     "No curated contrary result.", "Stress signaling could account for the effect.",
     "Matched oxygen-by-HIF1A perturbation with verified activity.",
     "HIF1A suppression has a larger effect in hypoxia.",
     "Compare the HIF1A perturbation effect across oxygen conditions."),
    ("H3", "RELA and HIF1A interact under stress", "PMID:8207232 establishes precedent for a different partner.",
      "No curated joint occupancy or factorial evidence for this pair.", "Downstream transcriptional synergy, serial signaling or independent activation.",
     "Matched occupancy and nascent RNA under factorial perturbation.",
     "A nonzero expression interaction; interdependent occupancy if binding is cooperative.",
     "Estimate expression and occupancy interactions separately."),
    ("H4", "β-catenin activity modifies the RELA effect", "No curated source in this case study.",
     "No curated contrary result.", "Cell state could confound a genotype association.",
     "Separate β-catenin activity and genotype measurements.",
     "Higher experimentally verified pathway activity weakens the RELA-dependent component.",
     "Test for a pathway-activity by RELA interaction in matched backgrounds."),
    ("H5", "AP-1 or CEBPB explains context dependence", "PMID:8413306, PMID:1331059 and PMID:8999951.",
     "NF-kB/C/EBP effects can change sign with site context (PMID:8413306).",
     "Context-dependent accessibility or related factors could drive the signal.",
     "Endogenous perturbation with RELA/HIF1A measured concurrently.",
     "AP-1 or CEBPB explains residual nascent RNA variation.",
     "Quantify whether perturbing either improves predictions in held-out contexts."),
    ("H6", "RNA stability contributes to induction", "No curated source in this case study.",
     "No curated contrary result.", "Changes in synthesis could explain mature RNA.",
     "Paired nascent/mature RNA and independent decay measurements.",
     "Mature RNA decay slows in the inducing condition.",
     "Test whether the decay rate changes while accounting for synthesis."),
]

EXPERIMENTS = {
    "Factorial RELA/HIF1A perturbation with nascent RNA": (["H1", "H2", "H3"], 3, 3, 3),
    "Matched occupancy under factorial perturbation": (["H3", "H5"], 3, 5, 4),
    "Paired RNA time course and decay measurements": (["H2", "H6"], 3, 3, 3),
    "Pathway activity × RELA perturbation": (["H1", "H4"], 3, 4, 4),
    "Reporter or endogenous element perturbation": (["H3", "H5"], 2, 4, 4),
}


def hypotheses():
    keys = ["id", "mechanism", "support", "contrary", "alternative", "missing",
            "directional_prediction", "falsification_test"]
    return [{**dict(zip(keys, row)), "label": HYPOTHESIS} for row in HYPOTHESES]


def prioritize(selected=None, cost_weight=0.25, time_weight=0.15, estimates=None,
               relevance=None, uncertainty=None):
    selected = {row[0] for row in HYPOTHESES} if selected is None else set(selected)
    rows = []
    for name, (tested, discrimination, cost, time) in EXPERIMENTS.items():
        covered = sorted(selected.intersection(tested))
        cost, time = (estimates or {}).get(name, (cost, time))
        context = (relevance or {}).get(name, 1.0)
        uncertainty_weight = (uncertainty or {}).get(name, 1.0)
        score = len(covered) * discrimination * context * uncertainty_weight - cost_weight * cost - time_weight * time
        rows.append({"experiment": name, "tests": covered, "discrimination": discrimination,
                     "cost": cost, "time": time, "context_weight": context,
                     "uncertainty_weight": uncertainty_weight, "score": score, "label": HYPOTHESIS})
    return sorted(rows, key=lambda row: (-row["score"], row["experiment"]))
