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


def curated() -> list[Claim]:
    return [Claim(**row) for row in json.loads(Path(__file__).with_name("claims.json").read_text())]


def save_claims(path: Path, claims: list[Claim]) -> None:
    with sqlite3.connect(path) as db:
        db.execute("CREATE TABLE IF NOT EXISTS claims (id TEXT PRIMARY KEY, payload TEXT NOT NULL)")
        for claim in claims:
            payload = json.dumps(asdict(claim), sort_keys=True)
            db.execute("INSERT OR IGNORE INTO claims VALUES (?, ?)",
                       (hashlib.sha256(payload.encode()).hexdigest(), payload))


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
