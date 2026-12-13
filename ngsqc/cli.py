"""Command line interface: QC a FASTQ file, optionally trimming it."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .fastq import read_fastq, write_fastq
from .gates import evaluate
from .metrics import run_metrics
from .trim import TrimSettings, trim_reads


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="ngsqc", description=__doc__)
    p.add_argument("fastq", type=Path, help="FASTQ file, optionally gzipped")
    p.add_argument("--adapter", default="AGATCGGAAGAGC",
                   help="adapter to look for; pass an empty string to skip")
    p.add_argument("--trim-to", type=Path,
                   help="write trimmed reads here as well as reporting")
    p.add_argument("--min-length", type=int, default=36)
    p.add_argument("--quality-cutoff", type=int, default=20)
    p.add_argument("--report", type=Path, help="write the JSON report here")
    p.add_argument("--fail-on-warn", action="store_true",
                   help="exit non-zero on a warning as well as a failure")
    args = p.parse_args(argv)

    reads = list(read_fastq(args.fastq))
    if not reads:
        print(f"{args.fastq}: no reads", file=sys.stderr)
        return 1

    metrics = run_metrics(reads, adapter=args.adapter)
    verdict = evaluate(metrics)
    payload = {"file": str(args.fastq), "metrics": metrics.as_dict(),
               "verdict": verdict.as_dict()}

    if args.trim_to:
        settings = TrimSettings(adapter=args.adapter, min_length=args.min_length,
                                quality_cutoff=args.quality_cutoff)
        kept, report = trim_reads(reads, settings)
        write_fastq(args.trim_to, kept)
        payload["settings"] = settings.as_dict()
        payload["trimming"] = report.as_dict()
        if kept:
            payload["after"] = run_metrics(kept, adapter=args.adapter).as_dict()

    text = json.dumps(payload, indent=2)
    if args.report:
        args.report.write_text(text)
        print(f"wrote {args.report}")
    else:
        print(text)

    for gate in verdict.gates:
        if gate.status != "pass":
            print(f"{gate.status.upper()}: {gate.message}", file=sys.stderr)

    if verdict.status == "fail":
        return 2
    if verdict.status == "warn" and args.fail_on_warn:
        return 1
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
