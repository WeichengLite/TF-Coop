"""Public source retrieval and provenance-preserving local storage."""
from __future__ import annotations

import hashlib
import json
import logging
import os
import sqlite3
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Literal
from urllib.parse import urlencode, urlsplit
from urllib.request import Request, urlopen

import networkx as nx

PUBLISHED = "Published evidence"
PREDICTION = "Computational prediction"
SYNTHETIC = "Synthetic demonstration data"
HYPOTHESIS = "Unvalidated hypothesis"
UNPUBLISHED = "User-provided unpublished evidence"
CONFIG = json.loads(Path(__file__).with_name("config.json").read_text())


@dataclass(frozen=True)
class Claim:
    source_id: str
    url: str
    regulator: str
    target: str
    sign: Literal[-1, 0, 1]
    category: str
    context: str
    support: str
    justification: str
    label: str = PUBLISHED
    resolution: str = "gene_level"


def curated() -> list[Claim]:
    return [Claim(**row) for row in json.loads(Path(__file__).with_name("claims.json").read_text())]


def save_claims(path: Path, claims: list[Claim]) -> None:
    with sqlite3.connect(path) as db:
        db.execute("CREATE TABLE IF NOT EXISTS claims (id TEXT PRIMARY KEY, payload TEXT NOT NULL)")
        for claim in claims:
            record = asdict(claim)
            payload = json.dumps(record, sort_keys=True)
            # Keep the existing content-derived identity when upgrading older local databases.
            del record["resolution"]
            legacy_payload = json.dumps(record, sort_keys=True)
            claim_id = hashlib.sha256(legacy_payload.encode()).hexdigest()
            db.execute("INSERT INTO claims VALUES (?, ?) ON CONFLICT(id) DO UPDATE SET payload = excluded.payload",
                       (claim_id, payload))


def graph(claims: list[Claim]) -> nx.MultiDiGraph:
    result = nx.MultiDiGraph()
    for claim in claims:
        result.add_node(claim.regulator, kind="regulator")
        result.add_node(claim.target, kind="gene")
        result.add_edge(claim.regulator, claim.target, **asdict(claim))
    return result


class PublicClient:
    def __init__(self, cache: Path | None = None, interval: float = 0.4):
        self.cache = cache or Path(os.environ.get("TFCOOP_CACHE", ".cache/tfcoop"))
        self.cache.mkdir(parents=True, exist_ok=True)
        self.interval = interval
        self.last_request: dict[str, float] = {}

    def get(self, url: str, params: dict | None = None):
        if params:
            url += "?" + urlencode(params)
        host = urlsplit(url).netloc
        key = hashlib.sha256(url.encode()).hexdigest()
        path = self.cache / (key + ".json")
        if path.exists():
            return json.loads(path.read_text())["data"]
        time.sleep(max(0, self.interval - (time.monotonic() - self.last_request.get(host, 0))))
        try:
            with urlopen(Request(url, headers={"Accept": "application/json",
                                               "User-Agent": "TF-Coop/0.1"}), timeout=12) as response:
                data = json.load(response)
        except (OSError, ValueError) as exc:
            logging.warning("Public source failed at %s: %s", host, exc)
            raise RuntimeError(f"{host}: {exc}") from exc
        finally:
            self.last_request[host] = time.monotonic()
        # One SQLite-free atomic cache write per response.
        from tempfile import NamedTemporaryFile

        with NamedTemporaryFile(mode="w", dir=self.cache, delete=False) as output:
            json.dump({"url": url, "retrieved_epoch": time.time(), "data": data}, output)
        Path(output.name).replace(path)
        return data


def literature(client: PublicClient, gene: str, factors: list[str], limit: int = 5):
    records, failures = {}, []
    genes = [gene, *CONFIG["aliases"]] if gene.upper() == CONFIG["gene"] else [gene]
    target_query = " OR ".join(f'TITLE_ABS:"{name}"' for name in genes)
    aliases = {"RELA": ["NF-kappa B", "NF-kappaB"], "JUN": ["AP-1"],
               "CEBPB": ["NF-IL6", "C/EBP"], "CTNNB1": ["beta-catenin"]}
    for factor in factors:
        factor_query = " OR ".join(f'TITLE_ABS:"{name}"' for name in [factor, *aliases.get(factor, [])])
        query = f"({target_query}) AND ({factor_query}) AND SRC:MED"
        try:
            data = client.get("https://www.ebi.ac.uk/EuropePMC/webservices/rest/search",
                              {"query": query, "format": "json", "resultType": "core", "pageSize": limit})
            records[factor] = [
                {"label": PUBLISHED, "source_id": f"PMID:{row['pmid']}",
                 "url": f"https://pubmed.ncbi.nlm.nih.gov/{row['pmid']}/",
                 "title": row.get("title", ""), "abstract": row.get("abstractText", ""),
                 "category": "Search result awaiting claim review"}
                for row in data.get("resultList", {}).get("result", []) if row.get("pmid")
            ]
        except RuntimeError as exc:
            failures.append(f"{factor}: {exc}")
    return records, failures


PROMOTER_DATA = Path(__file__).with_name("data") / "cxcl8_promoter_v1.json"
RESOLUTIONS = {"base_pair_motif", "chip_region", "gene_level"}
EVIDENCE_TYPES = {"reporter_test", "binding_observed", "expression_perturbation", "motif_prediction"}


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def unique_reference_match(sequence, query):
    """Find a unique match on either strand. Return a half-open reference slice."""
    if not query or set(query) - set("ACGT"):
        raise ValueError("An exact, unambiguous DNA sequence is required.")
    matches = {
        (match, match + len(word))
        for word in {query, reverse_complement(query)}
        for match in range(len(sequence) - len(word) + 1)
        if sequence.startswith(word, match)
    }
    if len(matches) != 1:
        raise ValueError(f"Expected one reference match for {query}, found {len(matches)}.")
    return matches.pop()


def feature_interval(sequence, feature):
    if feature["resolution"] == "base_pair_motif":
        return unique_reference_match(sequence, feature["source_sequence"])
    if feature["resolution"] == "chip_region":
        forward, reverse = feature["reference_oriented_ends"]
        left, left_end = unique_reference_match(sequence, forward)
        right_start, right = unique_reference_match(sequence, reverse)
        if not (left_end <= right_start and sequence.startswith(forward, left)
                and sequence.startswith(reverse, right_start)):
            raise ValueError("ChIP primer ends must face inward on the reference.")
        return left, right
    raise ValueError("Gene-level observations have no feature interval.")


def validate_promoter(data):
    reference = data["reference"]
    sequence = reference["sequence"]
    if (data["schema_version"] != 1 or reference["strand"] != 1
            or reference["start"] < 1 or not reference["start"] <= reference["tss"] <= reference["end"]
            or len(sequence) != reference["end"] - reference["start"] + 1
            or set(sequence) - set("ACGT")
            or hashlib.sha256(sequence.encode()).hexdigest() != reference["sha256"]):
        raise ValueError("Invalid bundled promoter reference.")
    features = {}
    for feature in data["features"]:
        feature_id = feature["id"]
        left, right = feature_interval(sequence, feature)
        start, end = reference["start"] + left, reference["start"] + right - 1
        if (feature_id in features or not feature["tf_family"] or not feature["paper_coordinates"]
                or feature["chrom"] != reference["chrom"] or feature["start"] != start or feature["end"] != end
                or feature["tss_start"] != start - reference["tss"]
                or feature["tss_end"] != end - reference["tss"]
                or (feature["resolution"] == "base_pair_motif" and feature["ref_seq"] != sequence[left:right])):
            raise ValueError(f"Invalid feature coordinates or metadata for {feature_id}.")
        features[feature_id] = feature

    used_features = set()
    observation_ids = set()
    for row in data["observations"]:
        citation = row["citation"]
        required = ("id", "tf_family", "assay", "cell_type", "stimulus", "result_summary", "direction")
        if (not all(isinstance(row[key], str) and row[key].strip() for key in required)
                or row["id"] in observation_ids or row["resolution"] not in RESOLUTIONS
                or row["evidence_type"] not in EVIDENCE_TYPES
                or not isinstance(row["subunits"], list)
                or not all(isinstance(item, str) and item.strip() for item in row["subunits"])
                or not citation["authors"] or not citation["year"] or not citation["figure"]
                or not (citation.get("pmid") or citation.get("doi"))
                or not citation["url"].startswith("https://")):
            raise ValueError(f"Invalid promoter observation {row.get('id')}.")
        observation_ids.add(row["id"])
        feature_id = row.get("feature_id")
        if row["resolution"] == "gene_level":
            if feature_id is not None:
                raise ValueError("Gene-level evidence cannot have a feature interval.")
        else:
            feature = features.get(feature_id)
            if not feature or feature["resolution"] != row["resolution"] or row["tf_family"] != feature["tf_family"]:
                raise ValueError(f"Observation does not match its feature: {row['id']}.")
            if row["resolution"] == "chip_region" and row["evidence_type"] != "binding_observed":
                raise ValueError("ChIP regions must link to an occupancy observation.")
            used_features.add(feature_id)
    if used_features != features.keys():
        raise ValueError("Every promoter feature must have linked observations.")
    if {row.source_id for row in curated()} - {
        f"PMID:{row['citation'].get('pmid')}" for row in data["observations"]
    }:
        raise ValueError("The promoter bundle omits a legacy curated source.")
    return data


def load_promoter():
    """Load validated public promoter evidence without network access."""
    return validate_promoter(json.loads(PROMOTER_DATA.read_text(encoding="utf-8")))
