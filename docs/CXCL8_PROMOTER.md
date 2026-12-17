# CXCL8 promoter curation

The viewer bundles human GRCh38 reference sequence on chr4 from 73,739,069 to 73,740,669, inclusive. The plus-strand MANE Select transcript NM_000584.4 / ENST00000307407.8 starts at 73,740,569. The viewer uses that base as offset 0. The build checks the full 1,601-base interval against both Ensembl and RefSeq NC_000004.12.

The source anchors and assay observations live in [the curation module](../scripts/cxcl8_curation.py). The [bundle](../src/tfcoop/data/cxcl8_promoter_v1.json) records provenance and can be rendered without credentials or network requests. The existing seven gene-target claims remain available to the research tools, and each source is represented in the promoter bundle.

## Resolution and context

| Tier | What it records |
| --- | --- |
| Sequence-resolved site | A primary study's tested wild-type sequence with a unique reference match. Paper numbering is retained alongside reference coordinates. |
| ChIP region | The interval between verified amplicon ends, with the assayed factor and context. The highlighted bases show the region covered by the assay. |
| Gene level | Functional or related experimental observations without a verified feature interval. |

Reporter mutations and gene knockdowns have different experimental units. The C/EBP card retains Khanjani et al.'s reporter result and their separate C/EBPβ/δ knockdown result. Their reported ChIP occupancy is visible in the related evidence for each core factor. The printed Table 2 primers differ from the reference, so that specific amplicon is left unplaced. [Khanjani et al., Figs. 1–3 and Table 2](https://doi.org/10.1155/2012/504952)

AP-1, C/EBP and NF-κB are the sequence-resolved anchor sites. NFAT, NRF, STAT3 and GR have mapped ChIP amplicons. The STAT3 amplicon extends upstream of the core window. HIF-1, Oct-1 and CREB evidence is retained at gene level. SP1 was reviewed and excluded from the curated map because the reviewed reports did not establish a CXCL8-specific interval or perturbation. This release is a reviewed subset of the literature. [Core site reporter](https://doi.org/10.1371/journal.pone.0108957.g003) · [NFAT ChIP](https://doi.org/10.1016/j.molonc.2015.02.004) · [NRF ChIP](https://doi.org/10.1158/0008-5472.CAN-21-1446) · [STAT3 ChIP](https://pubmed.ncbi.nlm.nih.gov/14593105/) · [GR ChIP](https://pmc.ncbi.nlm.nih.gov/articles/PMC1091745/)

## Cooperativity scenarios

The model enumerates binary occupancy states in genomic order and normalizes their weights by the partition function. Each site has a relative activity and intrinsic binding free energy. Occupied adjacent sites contribute a coupling free energy in kBT. The promoter is modeled as an open chain, following the occupancy-state approach of [Li et al. (2022)](https://doi.org/10.1002/pro.4424). Deselecting a site sets its activity to zero while retaining its position in the chain.

The app compares the selected coupling with independent binding and displays occupancy by site, microstate, and number of occupied sites. The scenario uses editable energies and the three sequence-resolved promoter sites. The earlier occupancy-fitting workflow is available under Research Tools.

## Build and discovery

Run from a source checkout with the package installed.

```sh
python scripts/build_cxcl8_reference.py --verify
python scripts/build_cxcl8_reference.py --discover /tmp/cxcl8-literature.json
```

The first command compares a rebuild with the checked-in JSON. Run the script without flags to regenerate it after editing a reviewed source anchor or observation. To verify offline against saved public responses, pass `--snapshot-dir` containing `tfcoop_ensembl.json`, `tfcoop_refseq.fa`, and `tfcoop_<JASPAR matrix ID>.json` for each matrix listed in the builder.

The discovery command queries Europe PMC and falls back to PubMed. Review the primary paper and assay before adding a record. Candidate results and JASPAR predictions are never promoted automatically. The ENCODE K562 RELA conservative peak file ENCFF840ZAM had no overlap with this window. This release's mapped regions use primary-paper amplicons.
