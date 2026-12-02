"""Reference annotation and both-strand log-odds PWM scanning."""
from __future__ import annotations

from dataclasses import dataclass
from urllib.parse import quote

import numpy as np

from tfcoop.evidence import PREDICTION, PublicClient

ENSEMBL = "https://rest.ensembl.org"


@dataclass(frozen=True)
class Promoter:
    assembly: str
    transcript: str
    chromosome: str
    start: int
    end: int
    strand: int
    tss: int
    sequence: str
    source: str


def transcripts(client: PublicClient, gene: str):
    return client.get(f"{ENSEMBL}/lookup/symbol/human/{quote(gene, safe='')}",
                      {"expand": 1, "content-type": "application/json"})


def promoter(client: PublicClient, annotation: dict, transcript: str | None = None,
             upstream: int = 2000, downstream: int = 500) -> Promoter:
    if min(upstream, downstream) < 0:
        raise ValueError("Window distances must be nonnegative.")
    selected = transcript or annotation.get("canonical_transcript", "").split(".")[0]
    row = next((t for t in annotation.get("Transcript", []) if t["id"] == selected), None)
    if not row:
        raise ValueError("Select an annotated transcript.")
    strand = int(row["strand"])
    tss = row["start"] if strand == 1 else row["end"]
    start = max(1, tss - (upstream if strand == 1 else downstream))
    end = tss + (downstream if strand == 1 else upstream)
    chrom = annotation["seq_region_name"]
    url = f"{ENSEMBL}/sequence/region/human/{chrom}:{start}..{end}:{strand}"
    sequence = client.get(url, {"content-type": "application/json"})["seq"].upper()
    if len(sequence) != end - start + 1:
        raise ValueError("Reference response length does not match the requested interval.")
    version = row.get("version")
    transcript_id = f"{row['id']}.{version}" if version else row["id"]
    return Promoter(annotation["assembly_name"], transcript_id, chrom, start, end,
                    strand, tss, sequence, url)


def scan(region: Promoter, counts: dict, matrix: str, threshold: float = 0.85):
    bases = "ACGT"
    raw = np.array([counts[b] for b in bases], dtype=float)
    if (raw.ndim != 2 or not raw.shape[1] or not np.isfinite(raw).all()
            or np.any(raw < 0) or not 0 <= threshold <= 1):
        raise ValueError("Expected a finite nonnegative PFM and threshold in [0, 1].")
    values = raw + 0.5
    pwm = np.log2(4 * values / values.sum(axis=0))
    low, high = pwm.min(axis=0).sum(), pwm.max(axis=0).sum()
    if high == low:
        return []
    width = pwm.shape[1]
    positions = np.arange(width)
    hits = []
    for offset in range(len(region.sequence) - width + 1):
        word = region.sequence[offset:offset + width]
        if any(base not in bases for base in word):
            continue
        reverse = word.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        coordinate = region.start + offset if region.strand == 1 else region.end - offset
        other = coordinate + region.strand * (width - 1)
        for strand, site in [(1, word), (-1, reverse)]:
            score = (pwm[[bases.index(b) for b in site], positions].sum() - low) / (high - low)
            if score >= threshold:
                hits.append({"matrix": matrix, "start": min(coordinate, other),
                             "end": max(coordinate, other), "strand": strand * region.strand,
                             "tss_offset": (coordinate - region.tss) * region.strand,
                             "score": float(score), "label": PREDICTION,
                             "source": f"https://jaspar.elixir.no/matrix/{matrix}/"})
    return hits


def motifs(client, region, matrices, threshold=0.85):
    hits, failures = [], []
    for matrix in matrices:
        try:
            data = client.get(f"https://jaspar.elixir.no/api/v1/matrix/{matrix}/")
            hits.extend(scan(region, data["pfm"], matrix, threshold))
        except (RuntimeError, KeyError, ValueError) as exc:
            failures.append(f"{matrix}: {exc}")
    return hits, failures


def overlaps(region: Promoter, hits: list[dict], intervals):
    """Join local, source-annotated intervals in the same assembly (1-based inclusive)."""
    required = {"assembly", "chromosome", "start", "end", "assay", "source", "context"}
    if not required.issubset(intervals.columns):
        raise ValueError(f"Required interval columns: {', '.join(sorted(required))}")
    rows = []
    for interval in intervals.to_dict("records"):
        start, end = int(interval["start"]), int(interval["end"])
        if start < 1 or end < start:
            raise ValueError("Invalid interval bounds.")
        if interval["assembly"] != region.assembly or str(interval["chromosome"]).removeprefix("chr") != region.chromosome:
            continue
        for hit in hits:
            if start <= hit["end"] and end >= hit["start"]:
                rows.append({**interval, "matrix": hit["matrix"], "motif_start": hit["start"],
                             "motif_end": hit["end"], "label": PREDICTION})
    return rows


def synthetic_motif_example():
    """Explicit teaching input with no genomic assembly or reference claim."""
    from tfcoop.evidence import SYNTHETIC

    sequence = "TATACGTTGATATACGTTGCATAGCGTAA"
    region = Promoter("synthetic", "synthetic", "synthetic", 1, len(sequence), 1, 12,
                      sequence, "bundled motif demonstration")
    hits = []
    for idx, word in enumerate(["ACGTT", "TATAC"], start=1):
        counts = {base: [20 if letter == base else 0 for letter in word] for base in "ACGT"}
        for hit in scan(region, counts, f"Toy profile {idx}", threshold=0.95):
            hits.append({**hit, "label": SYNTHETIC, "source": region.source})
    return region, hits
