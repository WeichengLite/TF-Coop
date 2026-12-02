"""Command line interface for auditable analysis runs."""
import argparse
import json
from dataclasses import asdict
from pathlib import Path

from tfcoop.dna import motifs, promoter, transcripts
from tfcoop.evidence import (
    CONFIG,
    SYNTHETIC,
    PublicClient,
    curated,
    graph,
    literature,
    save_claims,
)
from tfcoop.hypotheses import hypotheses, prioritize
from tfcoop.synthetic import benchmark, datasets


def write_json(directory, name, value):
    (directory / name).write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")


def demo(directory):
    directory.mkdir(parents=True, exist_ok=True)
    claims = curated()
    save_claims(directory / "evidence.sqlite", claims)
    write_json(directory, "claims.json", [asdict(claim) for claim in claims])
    network = graph(claims)
    write_json(directory, "graph.json", {
        "directed": True, "multigraph": True, "graph": {},
        "nodes": [{"id": node, **data} for node, data in network.nodes(data=True)],
        "edges": [{**data, "source": source, "target": target, "key": key}
                  for source, target, key, data in network.edges(keys=True, data=True)],
    })
    write_json(directory, "hypotheses.json", hypotheses())
    write_json(directory, "experiments.json", prioritize())
    for name, data in zip(["factorial", "binding", "kinetics"], datasets()):
        data.assign(label=SYNTHETIC).to_csv(directory / f"synthetic_{name}.csv", index=False)
    scores = benchmark()
    write_json(directory, "benchmark.json", scores)
    lines = ["# CXCL8 case study", "", "## Published evidence", ""]
    for claim in claims:
        lines.extend([f"- {claim.support} {claim.context}. [{claim.source_id}]({claim.url})"])
    lines.extend(["", "## Synthetic demonstration data", "", "```json", json.dumps(scores, indent=2),
                  "```", "", "## Unvalidated hypothesis", "",
                  "The prioritization orders proposed experiments by mechanism coverage and ordinal costs.", ""])
    lines.extend(f"- {row['id']} — {row['mechanism']}. {row['falsification_test']}" for row in hypotheses())
    lines.extend(["", "### Ranked experiments", ""])
    lines.extend(f"- {row['experiment']} ({row['score']:.2f})" for row in prioritize())
    lines.extend(["", "The offline run uses the included PubMed curation. Reference DNA results require a public source retrieval run.", ""])
    (directory / "REPORT.md").write_text("\n".join(lines))


def main():
    parser = argparse.ArgumentParser(prog="tf-coop")
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("demo", "fetch"):
        command = sub.add_parser(name)
        command.add_argument("--output", type=Path, default=Path("artifacts"))
        if name == "fetch":
            command.add_argument("--gene", default=CONFIG["gene"])
            command.add_argument("--factors", nargs="+", default=CONFIG["factors"])
            command.add_argument("--transcript")
            command.add_argument("--matrix", action="append")
    args = parser.parse_args()
    if args.command == "demo":
        demo(args.output)
    else:
        args.output.mkdir(exist_ok=True, parents=True)
        client = PublicClient()
        records, failures = literature(client, args.gene, args.factors)
        write_json(args.output, "literature.json", records)
        try:
            region = promoter(client, transcripts(client, args.gene), args.transcript,
                              CONFIG["upstream"], CONFIG["downstream"])
            matrices = args.matrix or [CONFIG["matrices"][factor] for factor in args.factors
                                       if factor in CONFIG["matrices"]]
            hits, motif_failures = motifs(client, region, matrices)
            failures.extend(motif_failures)
            write_json(args.output, "regulatory_dna.json", {"promoter": asdict(region), "hits": hits})
        except (RuntimeError, ValueError, KeyError) as exc:
            failures.append(f"Regulatory DNA: {exc}")
            write_json(args.output, "regulatory_dna.json", {"error": str(exc)})
        write_json(args.output, "source_failures.json", failures)
        for failure in failures:
            print(failure)
        if failures:
            parser.exit(2, "Public retrieval incomplete. See source_failures.json.\n")
    print(args.output.resolve())


if __name__ == "__main__":
    main()
