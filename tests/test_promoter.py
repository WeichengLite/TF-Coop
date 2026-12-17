import hashlib
from copy import deepcopy

import pytest

from tfcoop.evidence import (
    curated,
    load_promoter,
    unique_reference_match,
    validate_promoter,
)


def test_bundled_reference_and_curated_site_positions():
    bundle = load_promoter()
    ref = bundle["reference"]
    assert (ref["assembly"], ref["chrom"], ref["strand"]) == ("GRCh38", "chr4", 1)
    assert (ref["start"], ref["tss"], ref["end"]) == (73739069, 73740569, 73740669)
    assert len(ref["sequence"]) == 1601
    assert hashlib.sha256(ref["sequence"].encode()).hexdigest() == ref["sha256"]
    assert ref["sha256"] == "ecfdf0d5333b916f8992e56ddd23b94f5f83fe05d445991592447d56d7ad3d7e"
    stat3 = next(row for row in bundle["features"] if row["id"] == "stat3-chip")
    assert (stat3["tss_start"], stat3["tss_end"]) == (-371, -2)
    expected = {
        "ap1": (73740432, 73740438, -137, -131, "TGACTCA"),
        "cebp": (73740464, 73740476, -105, -93, "CAGTTGCAAATCG"),
        "nfkb": (73740477, 73740487, -92, -82, "TGGAATTTCCT"),
    }
    for row in bundle["features"]:
        if row["resolution"] != "base_pair_motif":
            continue
        left, right = row["start"] - ref["start"], row["end"] - ref["start"] + 1
        assert row["ref_seq"] == ref["sequence"][left:right]
        if row["id"] in expected:
            assert tuple(row[k] for k in ("start", "end", "tss_start", "tss_end", "ref_seq")) == expected[row["id"]]


def test_schema_preserves_original_sources_and_conflicting_observations():
    bundle = load_promoter()
    rows = bundle["observations"]
    assert {row.source_id for row in curated()} <= {f"PMID:{row['citation']['pmid']}" for row in rows}
    assert {row["resolution"] for row in rows} == {"gene_level", "base_pair_motif", "chip_region"}
    assert all(row["citation"]["figure"] and row["assay"] and row["cell_type"] and row["stimulus"] for row in rows)
    by_id = {row["id"]: row for row in rows}
    assert by_id["khanjani-cebp-reporter"]["direction"] == "Stimulus-dependent activation"
    assert by_id["khanjani-cebp-knockdown"]["feature_id"] is None
    assert "Repression" in by_id["khanjani-cebp-knockdown"]["direction"]

    bad = deepcopy(bundle)
    bad["observations"][0]["citation"]["figure"] = ""
    with pytest.raises(ValueError, match="Invalid promoter observation"):
        validate_promoter(bad)
    bad = deepcopy(bundle)
    bad["features"][0]["end"] += 1
    with pytest.raises(ValueError, match="Invalid feature"):
        validate_promoter(bad)
    bad = deepcopy(bundle)
    original = bad["reference"]["sequence"]
    bad["reference"]["sequence"] = ("A" if original.startswith("C") else "C") + original[1:]
    with pytest.raises(ValueError, match="Invalid bundled promoter reference"):
        validate_promoter(bad)


def test_exact_mapping_rejects_missing_and_ambiguous_sites():
    assert unique_reference_match("TTAAGTCC", "ACTT") == (2, 6)
    with pytest.raises(ValueError, match="found 2"):
        unique_reference_match("AAGTTTAAGT", "ACTT")
    with pytest.raises(ValueError, match="found 0"):
        unique_reference_match("TTTTTT", "ACGT")
