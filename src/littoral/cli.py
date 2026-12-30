"""Command-line entry point for LITTORAL."""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import List, Optional

from . import __version__
from ._backend import build_native, get_binary
from ._rescue import rescue_unclassified


def _print_help() -> None:
    print(
        f"littoral {__version__}\n"
        "Usage:\n"
        "  littoral build (--genomes-dir <dir> | --manifest <genomes.tsv>) "
        "(--gtdb-taxonomy <tsv[,tsv2]> | --ncbi-taxonomy-dir <dir> | --taxonomy <taxonomy.tsv>) --out <index> "
        "[--host <fa1,fa2>] [--amr <amr.fa>] [--genome-taxids <tsv>] [--query-side-decoys] [--threads N]\n"
        "  littoral profile --index <index> (--r1 <r1.fq[.gz][,lane2]> [--r2 <r2.fq[.gz][,lane2]>] | --samples <samples.tsv>) "
        "--out-dir <dir> [--threads N] [--format kreport,mpa,cami|all] [--emit-unclassified] [--emit-nonhost] [--emit-reads] "
        "[--alpha F] [--alpha-rank F] [--min-raw-uniformity F] [--index-mode auto|mmap|stream]\n"
        "  littoral classify ...   (alias for `profile --emit-reads`)\n"
        "  littoral rescue --unclassified <fq.gz> --db <targets.pxdb> --out <hits.tsv> "
        "[--device auto|cuda|cpu] [--model-dir <dir>]\n"
        "  littoral diversity --input <file.pbx|species.tsv|out_dir> [--out <diversity.json>] [--tsv <alpha.tsv>]\n"
        "  littoral compare --input <file.pbx|species.tsv|out_dir> [--other <file2.pbx|species2.tsv|out_dir2>] [--out <compare.json>] [--top-k N]\n"
        "  littoral build-native [--force] [--out <path>]\n"
        "Note: without --threads, build and profile use every available thread (OMP_NUM_THREADS if set).\n"
        "      --query-side-decoys uses independent query-side complemented decoys; outputs are not\n"
        "      guaranteed byte-identical to stored-decoy indexes (mmap == stream remains byte-identical)."
    )


def main(argv: Optional[List[str]] = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if not args or args[0] in ("-h", "--help"):
        _print_help()
        return 0 if args else 2
    if args[0] in ("-v", "--version"):
        print(f"littoral {__version__}")
        return 0
    sub = args[0]
    if sub == "build-native":
        ap = argparse.ArgumentParser(prog="littoral build-native")
        ap.add_argument("--force", action="store_true")
        ap.add_argument("--out", type=Path, default=None)
        ns = ap.parse_args(args[1:])
        try:
            path = build_native(force=ns.force, output_path=ns.out)
            print(f"Built native engine: {path}")
            return 0
        except Exception as exc:
            sys.stderr.write(f"error: {exc}\n")
            return 2
    if sub == "diversity":
        ap = argparse.ArgumentParser(prog="littoral diversity")
        ap.add_argument("--input", required=True, help="Path or URL to .pbx file, species.tsv, or LITTORAL output directory")
        ap.add_argument("--out", type=Path, default=None, help="Optional JSON output path")
        ap.add_argument("--tsv", type=Path, default=None, help="Optional per-sample alpha diversity TSV output path")
        ns = ap.parse_args(args[1:])
        try:
            from ._pbx import diversity as _diversity
            res = _diversity(ns.input)
            if ns.tsv is not None:
                import csv
                ns.tsv.parent.mkdir(parents=True, exist_ok=True)
                cols = ["sample", "richness", "total_counts", "shannon", "simpson", "pielou_evenness", "top_taxon", "top_fraction"]
                with ns.tsv.open("w", encoding="utf-8", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=cols, delimiter="	")
                    w.writeheader()
                    for row in res["alpha"]:
                        w.writerow(row)
            payload = json.dumps(res, indent=2)
            if ns.out is not None:
                ns.out.parent.mkdir(parents=True, exist_ok=True)
                ns.out.write_text(payload + "\n", encoding="utf-8")
            else:
                print(payload)
            return 0
        except Exception as exc:
            sys.stderr.write(f"error: {exc}\n")
            return 2
    if sub == "compare":
        ap = argparse.ArgumentParser(prog="littoral compare")
        ap.add_argument("--input", required=True, help="Primary .pbx file/URL, species.tsv, or LITTORAL output directory")
        ap.add_argument("--other", default=None, help="Optional second .pbx file/URL, species.tsv, or output directory")
        ap.add_argument("--out", type=Path, default=None, help="Optional JSON output path")
        ap.add_argument("--top-k", type=int, default=20)
        ns = ap.parse_args(args[1:])
        try:
            from ._pbx import compare as _compare
            res = _compare(ns.input, ns.other, top_k=ns.top_k)
            payload = json.dumps(res, indent=2)
            if ns.out is not None:
                ns.out.parent.mkdir(parents=True, exist_ok=True)
                ns.out.write_text(payload + "\n", encoding="utf-8")
            else:
                print(payload)
            return 0
        except Exception as exc:
            sys.stderr.write(f"error: {exc}\n")
            return 2
    if sub == "rescue":
        ap = argparse.ArgumentParser(prog="littoral rescue")
        ap.add_argument("--unclassified", required=True)
        ap.add_argument("--db", required=True)
        ap.add_argument("--out", required=True)
        ap.add_argument("--device", default="auto", choices=["auto","cuda","cpu"])
        ap.add_argument("--model-dir", default=None)
        ns = ap.parse_args(args[1:])
        try:
            res = rescue_unclassified(
                ns.unclassified, ns.db, ns.out, device=ns.device, model_dir=ns.model_dir
            )
            print(json.dumps(res, indent=2))
            return 0
        except Exception as exc:
            sys.stderr.write(f"error: {exc}\n")
            return 2
    if sub == "classify":
        fwd = ["profile"] + args[1:]
        if "--emit-reads" not in fwd and "-h" not in fwd and "--help" not in fwd:
            fwd.append("--emit-reads")
        try:
            binary = get_binary()
        except Exception as exc:
            sys.stderr.write(f"error: {exc}\n")
            return 2
        return subprocess.run([str(binary)] + fwd).returncode
    if sub in ("build", "profile"):
        try:
            binary = get_binary()
        except Exception as exc:
            sys.stderr.write(f"error: {exc}\n")
            return 2
        return subprocess.run([str(binary)] + args).returncode
    sys.stderr.write(f"error: unknown subcommand: {sub}\n")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
