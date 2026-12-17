"""Manually reviewed observations and primary-paper anchors for the CXCL8 bundle."""
from tfcoop.evidence import reverse_complement


def motif(key, family, sequence, numbering):
    return {"id": key, "tf_family": family, "resolution": "base_pair_motif",
            "source_sequence": sequence, "paper_coordinates": numbering}


def amplicon(key, family, forward, reverse, numbering):
    return {"id": key, "tf_family": family, "resolution": "chip_region",
            "reference_oriented_ends": [forward, reverse_complement(reverse)], "paper_coordinates": numbering}


FEATURES = [
    motif("ap1", "AP-1", "TGACTCA", "−126 to −120 (Tomita et al., Fig. 3A)"),
    motif("cebp", "C/EBP", "CAGTTGCAAATCG", "−94 to −81 (Tomita et al., Fig. 3A; printed site span)"),
    motif("nfkb", "NF-κB", "TGGAATTTCCT", "−80 to −70 (Tomita et al., Fig. 3A)"),
    amplicon("nfat-chip", "NFAT", "AAGTGTGATGACTCAGGTTTGC", "GAAGCTTGTGTGCTCTGCTG",
             "Promoter amplicon, primer sequences in Kaunisto et al., Methods §3.5"),
]


def source(authors, year, pmid=None, doi=None, url=None):
    return {"authors": authors, "year": year, "pmid": pmid, "doi": doi,
            "url": url or (f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else f"https://doi.org/{doi}")}


def observation(key, family, subunits, kind, assay, cell, stimulus, result, direction,
                citation, figure, feature=None):
    resolution = next(row["resolution"] for row in FEATURES if row["id"] == feature) if feature else "gene_level"
    return {"id": key, "tf_family": family, "subunits": subunits, "resolution": resolution,
            "feature_id": feature, "evidence_type": kind, "assay": assay, "cell_type": cell,
            "stimulus": stimulus, "result_summary": result, "direction": direction,
            "citation": {**citation, "figure": figure}}


REPORTER = "reporter_test"
BINDING = "binding_observed"
PERTURBATION = "expression_perturbation"
KHANJANI = source("Khanjani et al.", 2012, "22685373", "10.1155/2012/504952")
MYOMETRIUM = "Primary human myometrial cells"
IL1B = "Basal and IL-1β"
TOMITA = source("Tomita et al.", 2014, doi="10.1371/journal.pone.0108957",
                url="https://doi.org/10.1371/journal.pone.0108957.g003")
KAUNISTO = source("Kaunisto et al.", 2015, doi="10.1016/j.molonc.2015.02.004")

OBSERVATIONS = [
    observation("tomita-ap1", "AP-1", [], REPORTER, "Luciferase reporter mutagenesis", "LU99",
                "TNF-α", "Mutation reduced TNF-α-induced reporter activity.", "Activation",
                TOMITA, "Fig. 3A, C", "ap1"),
    observation("tomita-cebp", "C/EBP", [], REPORTER, "Luciferase reporter mutagenesis", "LU99",
                "TNF-α", "Activity was retained when the C/EBP site was mutated.", "No loss of induction",
                TOMITA, "Fig. 3A, C", "cebp"),
    observation("tomita-nfkb", "NF-κB", [], REPORTER, "Luciferase reporter mutagenesis", "LU99",
                "TNF-α", "Mutation strongly reduced TNF-α-induced reporter activity.", "Activation",
                TOMITA, "Fig. 3A, C", "nfkb"),
    observation("khanjani-nfkb-reporter", "NF-κB", [], REPORTER, "Luciferase reporter mutagenesis",
                MYOMETRIUM, IL1B, "NF-κB site mutation markedly lowered basal reporter activity and eliminated "
                "the IL-1β response.", "Activation", KHANJANI, "Fig. 2", "nfkb"),
    observation("khanjani-ap1-reporter", "AP-1", [], REPORTER, "Luciferase reporter mutagenesis",
                MYOMETRIUM, IL1B, "AP-1 site mutation lowered basal activity; an IL-1β response remained.",
                "Activation", KHANJANI, "Fig. 2", "ap1"),
    observation("khanjani-cebp-reporter", "C/EBP", [], REPORTER, "Luciferase reporter mutagenesis",
                MYOMETRIUM, IL1B, "C/EBP site mutation left basal reporter activity similar and eliminated "
                "IL-1β induction.", "Stimulus-dependent activation", KHANJANI, "Fig. 2", "cebp"),
    observation("khanjani-cebp-knockdown", "C/EBP", ["CEBPB/C/EBPβ", "CEBPD/C/EBPδ"], PERTURBATION,
                "Subunit siRNA and secreted CXCL8 ELISA", MYOMETRIUM, IL1B,
                "Knockdown of either subunit increased the IL-1β response, in contrast with the reporter "
                "site mutation.", "Repression in this knockdown assay", KHANJANI, "Fig. 3B, C"),
    observation("khanjani-nfkb-knockdown", "NF-κB", ["RELA/p65"], PERTURBATION,
                "Subunit siRNA and secreted CXCL8 ELISA", MYOMETRIUM, IL1B,
                "RELA knockdown eliminated the IL-1β-stimulated increase.", "Activation", KHANJANI, "Fig. 3B"),
    observation("khanjani-ap1-knockdown", "AP-1", ["JUN/c-Jun", "FOS/c-Fos"], PERTURBATION,
                "Subunit siRNA and secreted CXCL8 ELISA", MYOMETRIUM, IL1B,
                "Knockdown of either subunit reduced the IL-1β response.", "Activation", KHANJANI, "Fig. 3B"),
    observation("nfat-chip", "NFAT", ["NFATC2/NFAT1"], BINDING, "ChIP-qPCR", "MDA-MB-231",
                "Thapsigargin ± cyclosporine A", "Endogenous NFAT1 occupancy increased at the assayed CXCL8 "
                "promoter amplicon after thapsigargin. Cyclosporine A inhibited recruitment.", "Occupancy",
                KAUNISTO, "Fig. 3C; Methods §3.5", "nfat-chip"),
]

for family, subunits in [
    ("NF-κB", ["RELA/p65"]), ("AP-1", ["JUN/c-Jun", "FOS/c-Fos"]),
    ("C/EBP", ["CEBPB/C/EBPβ", "CEBPD/C/EBPδ"]),
]:
    OBSERVATIONS.append(observation(
        f"khanjani-{family}-chip", family, subunits, BINDING, "Promoter ChIP-PCR", MYOMETRIUM, IL1B,
        "Recruitment increased with IL-1β. The published Table 2 primer sequences do not exactly match "
        "the GRCh38 reference as printed, so this observation has no mapped interval in the bundle.",
        "Occupancy", KHANJANI, "Fig. 1B and Table 2",
    ))

# The legacy studies are retained at their demonstrated assay resolution.
# An abstract locator is explicit when the accessible record does not identify a figure.
OBSERVATIONS.extend([
    observation("kunsch-cooperation", "NF-κB", ["RELA/p65", "CEBPB/NF-IL6"], REPORTER,
                "Promoter cotransfection and transactivation", "Cell-based human IL-8 promoter assays",
                "RELA and NF-IL6 coexpression", "RELA and NF-IL6 cooperated in promoter transactivation.",
                "Activation", source("Kunsch et al.", 1994, "8207232"), "Abstract, cotransfection results"),
    observation("stein-cooperation", "C/EBP", ["C/EBP", "NF-κB"], BINDING,
                "EMSA and promoter transfection", "COS expression system and HeLa nuclear extracts",
                "TNF-α for HeLa extracts", "Binding of NF-κB promoted C/EBP binding on the adjacent site "
                "in vitro. Reporter effects depended on the site and factor combination.",
                "Cooperative binding", source("Stein and Baldwin", 1993, "8413306"), "Abstract, EMSA results"),
    observation("yasumoto-ap1", "AP-1", [], REPORTER, "Promoter deletion and mutation reporter",
                "Human gastric cancer cells", "TNF-α plus IFN-γ",
                "Mutant reporters implicated the AP-1 and NF-κB elements in the combined cytokine response.",
                "Activation", source("Yasumoto et al.", 1992, "1331059"), "Abstract, promoter mutant results"),
    observation("wu-nfkb", "NF-κB", [], REPORTER, "Promoter reporter mutagenesis",
                "Human epithelial cell promoter assay", IL1B,
                "The NF-κB element contributed to inducible activity, while AP-1 and C/EBP affected "
                "basal and induced reporter output.", "Stimulus-dependent activation",
                source("Wu et al.", 1997, "8999951"), "Abstract; reporter mutagenesis"),
    observation("wu-oct1", "Oct-1", ["POU2F1/Oct-1"], REPORTER,
                "EMSA and luciferase reporter mutagenesis", "Human epithelial cell promoter assay", "Basal",
                "Oct-1 bound an element overlapping the C/EBP site in vitro and repressed basal reporter "
                "activity. The exact Oct-1 assay footprint has not been pinned in this bundle.",
                "Repression", source("Wu et al.", 1997, "8999951"), "Scheme 1 and promoter assays"),
    observation("edwards-airway", "C/EBP", ["CEBPB/NF-IL6", "NF-κB"], REPORTER,
                "Mutant IL-8 promoter reporter", "BEAS-2B human bronchial epithelial cells", "IL-1β",
                "The NF-IL6 and NF-κB sites were required for full IL-1β induction in the reporter assay.",
                "Activation", source("Edwards et al.", 2005, "15939312"), "Abstract, mutant promoter results"),
    observation("feng-hif", "HIF-1", ["HIF1A"], PERTURBATION,
                "HIF1A knockdown, qPCR and protein assay", "Human hepatocellular carcinoma cell models", "Hypoxia",
                "HIF1A knockdown reduced CXCL8 mRNA and protein.", "Activation",
                source("Feng et al.", 2018, "29881400", url="https://pmc.ncbi.nlm.nih.gov/articles/PMC5984319/#Fig2"),
                "Fig. 2"),
    observation("lin-hif", "HIF-1", ["HIF1A"], PERTURBATION, "HIF1A overexpression rescue and expression assays",
                "Huh7 human hepatocellular carcinoma cells", "Hypoxia plus ursodeoxycholic acid",
                "HIF1A overexpression reversed drug-associated suppression of CXCL8. The generic HRE "
                "reporter measured HIF response activity.", "Activation",
                source("Lin et al.", 2021, "34975472", "10.3389/fphar.2021.755394"),
                "Results, HIF-1α overexpression rescue"),
    observation("nourbakhsh-nkrf", "NRF", ["NKRF"], PERTURBATION, "Antisense NRF and IL-8 expression",
                "Human cell culture", "Basal and IL-1",
                "Reducing NRF increased basal IL-8 expression and impaired IL-1-induced IL-8 secretion.",
                "Basal repression; supports induction",
                source("Nourbakhsh et al.", 2001, "11071890"), "Abstract, antisense experiments"),
    observation("oka-stat3", "STAT3", ["STAT3"], PERTURBATION, "STAT3 knockdown and overexpression",
                "Human melanoma WM1205Lu and WM35 cells", "Constitutive or experimentally activated STAT3",
                "STAT3 depletion lowered IL-8 production; active STAT3 increased it in WM35. "
                "The reported upstream STAT3-like motif was proposed for functional follow-up.",
                "Activation", source("Oka et al.", 2010, "19758315"), "Figs. 1–3"),
    observation("sun-creb", "CREB", ["CREB"], PERTURBATION, "CREB shRNA and CXCL8 qRT-PCR",
                "Human non-small-cell lung cancer cells", "IL-1β",
                "The study reported reduced cytokine-induced CXCL8 expression after CREB depletion.",
                "Activation", source("Sun et al.", 2008, doi="10.1158/1940-6207.CAPR-07-0002"), "Fig. 4D"),
])

CANDIDATES = [
    {"factor": "HIF-1 / HIF1A", "query": 'TITLE_ABS:HIF1A OR TITLE_ABS:"HIF-1α"',
     "decision": "Gene-level perturbation. The two HCC papers do not localize HIF-1 to the CXCL8 promoter."},
    {"factor": "NRF / NKRF", "query": 'TITLE_ABS:NKRF OR TITLE_ABS:"repressing factor"',
     "decision": "Xu et al. ChIP mapped at amplicon resolution; gene-level antisense evidence also retained."},
    {"factor": "Oct-1 / POU2F1", "query": 'TITLE_ABS:"Oct-1" OR TITLE_ABS:POU2F1',
     "decision": "Reporter and biochemical evidence retained. Pin the original binding oligonucleotide before mapping."},
    {"factor": "NFAT", "query": "TITLE_ABS:NFAT OR TITLE_ABS:NFATC2 OR TITLE_ABS:NFAT1",
     "decision": "ChIP amplicon anchored with both published primer ends."},
    {"factor": "STAT3", "query": "TITLE_ABS:STAT3",
     "decision": "Yoshida et al. ChIP mapped at amplicon resolution; Oka et al. perturbation remains gene level."},
    {"factor": "CREB", "query": "TITLE_ABS:CREB OR TITLE_ABS:CREB1",
     "decision": "Gene-level depletion evidence retained."},
    {"factor": "SP1", "query": 'TITLE_ABS:SP1 OR TITLE_ABS:"Sp-1"',
     "decision": "Excluded. Reviewed experiments on other promoters or consensus probes did not establish a CXCL8 site."},
    {"factor": "GR / NR3C1", "query": 'TITLE_ABS:NR3C1 OR TITLE_ABS:"glucocorticoid receptor"',
     "decision": "Promoter occupancy and transcriptional repression are assay-specific."},
]

GR_PAPER = source("Luecke and Yamamoto", 2005, "15879558", url="https://pmc.ncbi.nlm.nih.gov/articles/PMC1091745/",
                  doi="10.1101/gad.1297105")
FEATURES.append(amplicon(
    "gr-chip", "Glucocorticoid receptor", "GGGCCATCAGTTGCAAATC", "TTCCTTCCGGTGGTTTCTTC",
    "−121 to +61 (Luecke and Yamamoto, ChIP Methods; primers from Nissen and Yamamoto, 2000)",
))
OBSERVATIONS.extend([
    observation("gr-chip", "Glucocorticoid receptor", ["NR3C1/GR"], BINDING,
                "ChIP-PCR", "A549 human lung adenocarcinoma cells", "TNF-α plus dexamethasone",
                "GR occupancy increased at the assayed IL-8 promoter amplicon. "
                "The ChIP experiment resolves recruitment to the region.", "Occupancy",
                GR_PAPER, "Fig. 2D; ChIP Methods", "gr-chip"),
    observation("gr-repression", "Glucocorticoid receptor", ["NR3C1/GR"], PERTURBATION,
                "Nuclear run-on and RNA polymerase II ChIP", "A549 human lung adenocarcinoma cells",
                "TNF-α plus dexamethasone", "The study localized glucocorticoid repression of CXCL8 "
                "transcription to a step after initiation.", "Repression", GR_PAPER, "Fig. 3"),
])

NKRF_PAPER = source("Xu et al.", 2022, "34965935", doi="10.1158/0008-5472.CAN-21-1446",
                    url="https://pmc.ncbi.nlm.nih.gov/articles/PMC9359739/")
FEATURES.append(amplicon(
    "nkrf-chip", "NRF", "GGTTTGCCCTGAGGGGATGG", "CTTGTGTGCTCTGCTGTCTCT",
    "CXCL8 promoter amplicon spanning the NRE (Fig. 5A and ChIP Methods)",
))
OBSERVATIONS.append(observation(
    "nkrf-chip", "NRF", ["NKRF"], BINDING, "ChIP-PCR", "MDA-MB-231-P3 cells",
    "Control and Uc003xsl.1 knockdown", "NKRF was enriched at this CXCL8 promoter amplicon; "
    "Uc003xsl.1 depletion increased enrichment.", "Occupancy", NKRF_PAPER, "Fig. 5A, B", "nkrf-chip",
))

STAT3_PAPER = source("Yoshida et al.", 2004, "14593105")
FEATURES.append(amplicon(
    "stat3-chip", "STAT3", "TGCCATTAAAAGAAAATCATCCA", "CCTTATGGAGTGCTCCGGT",
    "−359 to +10 (Yoshida et al., chromatin immunoprecipitation Methods)",
))
OBSERVATIONS.append(observation(
    "stat3-chip", "STAT3", ["STAT3"], BINDING, "ChIP-PCR", "293/IL1RI human cells",
    "IL-1 or IL-6", "IL-1 and IL-6 recruited STAT3 to the assayed promoter region; the study distinguished "
    "STAT3 phosphorylation in the two conditions.", "Occupancy", STAT3_PAPER, "Fig. 5E", "stat3-chip",
))
