"""Rebuild or verify the reviewed human CXCL8 promoter bundle."""
import argparse
import hashlib
import json
import re
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from cxcl8_curation import CANDIDATES, FEATURES, OBSERVATIONS

from tfcoop.evidence import PROMOTER_DATA, feature_interval, validate_promoter

START, END, TSS = 73739069, 73740669, 73740569
ENSEMBL = f"https://rest.ensembl.org/sequence/region/human/4:{START}..{END}:1"
NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urlencode({
    "db": "nuccore", "id": "NC_000004.12", "seq_start": START, "seq_stop": END,
    "strand": 1, "rettype": "fasta", "retmode": "text",
})
MATRICES = ("MA0099.3", "MA0466.1", "MA0107.1")
JASPAR = "https://jaspar.elixir.no/api/v1/matrix"


def fetch(url):
    headers = {"User-Agent": "TF-Coop/0.1"}
    if "ensembl.org" in url:
        headers["Content-Type"] = "application/json"
    with urlopen(Request(url, headers=headers), timeout=30) as response:
        return response.read()


def load_source(snapshot_dir, name, url):
    return (snapshot_dir / name).read_bytes() if snapshot_dir else fetch(url)


def build(snapshot_dir=None):
    ensembl = json.loads(load_source(snapshot_dir, "tfcoop_ensembl.json", ENSEMBL))
    if ensembl["id"] != f"chromosome:GRCh38:4:{START}:{END}:1":
        raise ValueError("Ensembl returned an unexpected reference accession or interval.")
    sequence = ensembl["seq"].upper()
    ncbi = load_source(snapshot_dir, "tfcoop_refseq.fa", NCBI).decode().splitlines()
    if (not ncbi[0].startswith(f">NC_000004.12:{START}-{END} ")
            or sequence != "".join(ncbi[1:]).upper() or len(sequence) != END - START + 1):
        raise ValueError("Ensembl and NCBI RefSeq disagree on the requested reference.")

    features = []
    for row in FEATURES:
        left, right = feature_interval(sequence, row)
        start, end = START + left, START + right - 1
        mapped = dict(row, chrom="chr4", start=start, end=end, tss_start=start - TSS, tss_end=end - TSS)
        if row["resolution"] == "base_pair_motif":
            mapped["ref_seq"] = sequence[left:right]
        features.append(mapped)
    matrices = []
    for matrix_id in MATRICES:
        url = f"{JASPAR}/{matrix_id}/"
        row = json.loads(load_source(snapshot_dir, f"tfcoop_{matrix_id}.json", url))
        if row["matrix_id"] != matrix_id:
            raise ValueError(f"Unexpected matrix returned for {matrix_id}")
        matrices.append({**{key: row[key] for key in ("matrix_id", "name", "pfm")}, "source": url})

    return validate_promoter({
        "schema_version": 1,
        "reference": {
            "gene": "CXCL8", "assembly": "GRCh38", "refseq_contig": "NC_000004.12",
            "refseq_transcript": "NM_000584.4", "ensembl_transcript": "ENST00000307407.8",
            "chrom": "chr4", "strand": 1, "tss": TSS, "start": START, "end": END,
            "sequence": sequence, "sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            "sources": {"ensembl": ENSEMBL, "refseq": NCBI},
        },
        "features": features,
        "observations": OBSERVATIONS,
        "candidate_review": CANDIDATES,
        "motif_profiles": matrices,
    })


def discover(path):
    """Save candidates for manual paper review. Search hits never enter the bundle."""
    endpoint = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    ncbi_search = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    results = {}
    europe_pmc_available = True
    for candidate in CANDIDATES:
        query = f'(TITLE_ABS:CXCL8 OR TITLE_ABS:"IL-8") AND ({candidate["query"]}) AND SRC:MED'
        if europe_pmc_available:
            params = urlencode({"query": query, "format": "json", "resultType": "core", "pageSize": 25})
            try:
                response = json.loads(fetch(f"{endpoint}?{params}"))
                if "resultList" not in response:
                    raise ValueError("Europe PMC search unavailable.")
            except (OSError, ValueError, KeyError):
                europe_pmc_available = False
            else:
                results[candidate["factor"]] = {"provider": "Europe PMC", "query": query, "response": response}
                continue
        terms = re.findall(r'TITLE_ABS:("[^"]+"|[^ ]+)', candidate["query"])
        tagged = " OR ".join(f"{term}[Title/Abstract]" for term in terms)
        query = f'(CXCL8[Title/Abstract] OR "IL-8"[Title/Abstract]) AND ({tagged})'
        params = urlencode({"db": "pubmed", "term": query, "retmode": "json", "retmax": 25})
        response = json.loads(fetch(f"{ncbi_search}?{params}"))["esearchresult"]
        results[candidate["factor"]] = {"provider": "PubMed", "query": query, "response": response}

    path.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Compare a fresh rebuild with the bundled file.")
    parser.add_argument("--snapshot-dir", type=Path, help="Use saved Ensembl, RefSeq and JASPAR responses.")
    parser.add_argument("--discover", type=Path, help="Write Europe PMC search results for manual review.")
    args = parser.parse_args()
    if args.discover:
        discover(args.discover)
        return
    data = build(args.snapshot_dir)
    if args.verify:
        if data != json.loads(PROMOTER_DATA.read_text(encoding="utf-8")):
            raise SystemExit("Bundled promoter does not match the rebuilt reference and evidence.")
        print("Verified Ensembl and RefSeq sequence, feature coordinates and curated evidence.")
        return
    PROMOTER_DATA.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
