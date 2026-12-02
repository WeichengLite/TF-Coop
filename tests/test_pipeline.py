import io
import json
import sqlite3

import pandas as pd

from tfcoop.cli import demo
from tfcoop.dna import motifs, overlaps, promoter, transcripts
from tfcoop.evidence import PREDICTION, PublicClient, curated, graph, literature
from tfcoop.hypotheses import prioritize


def test_evidence_cache_and_failure(monkeypatch, tmp_path):
    calls = []

    def fetch(request, timeout):
        url = request.full_url
        calls.append(url)
        if "SNAI1" in url:
            raise OSError("offline")
        return io.BytesIO(json.dumps({"resultList": {"result": [
            {"pmid": "8207232", "title": "Fixture abstract"}]}}).encode())

    monkeypatch.setattr("tfcoop.evidence.urlopen", fetch)
    client = PublicClient(tmp_path, interval=0)
    rows, failures = literature(client, "CXCL8", ["RELA", "SNAI1"])
    assert failures and rows["RELA"][0]["source_id"] == "PMID:8207232"
    assert "claim review" in rows["RELA"][0]["category"]
    literature(client, "CXCL8", ["RELA"])
    assert len(calls) == 2
    cache = json.loads(next(tmp_path.glob("*.json")).read_text())
    assert cache["retrieved_epoch"] > 0 and "EuropePMC" in cache["url"]


def test_negative_strand_end_to_end_with_mock_public_responses():
    class Client:
        def get(self, url, params=None):
            if "lookup" in url:
                return {"canonical_transcript": "T.3", "assembly_name": "GRCh38",
                        "seq_region_name": "4",
                        "Transcript": [{"id": "T", "version": 3, "strand": -1,
                                        "start": 90, "end": 100}]}
            if "sequence" in url:
                assert url.endswith("4:98..103:-1")
                return {"seq": "ACTTGT"}
            return {"pfm": {"A": [16, 0], "C": [0, 16], "G": [0, 0], "T": [0, 0]}}

    client = Client()
    region = promoter(client, transcripts(client, "CXCL8"), upstream=3, downstream=2)
    hits, failures = motifs(client, region, ["MA0000.1"])
    assert not failures
    assert region.transcript == "T.3"
    assert [(x["start"], x["end"], x["strand"], x["tss_offset"]) for x in hits] == [
        (102, 103, -1, -3), (98, 99, 1, 1)]
    intervals = pd.DataFrame([{"assembly": "GRCh38", "chromosome": "chr4", "start": 103,
                               "end": 106, "assay": "test", "source": "fixture", "context": "test"}])
    result = overlaps(region, hits, intervals)
    assert len(result) == 1 and result[0]["label"] == PREDICTION


def test_demo_outputs_and_database_idempotence(tmp_path):
    demo(tmp_path)
    demo(tmp_path)
    with sqlite3.connect(tmp_path / "evidence.sqlite") as db:
        assert db.execute("SELECT COUNT(*) FROM claims").fetchone()[0] == len(curated())
    assert "PMID:8207232" in (tmp_path / "REPORT.md").read_text()
    assert "Synthetic demonstration data" in (tmp_path / "synthetic_binding.csv").read_text()
    for _, _, edge in graph(curated()).edges(data=True):
        assert edge["url"] and edge["context"] and edge["justification"]
    assert prioritize(["H6"])[0]["tests"] == ["H6"]
