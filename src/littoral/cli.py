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
        "  littoral build --manifest <genomes.tsv> --taxonomy <taxonomy.tsv> --out <index> "
        "[--host <fa1,fa2>] [--amr <amr.fa>] [--threads N]\n"
        "  littoral profile --index <index> --r1 <r1.fq[.gz]> [--r2 <r2.fq[.gz]>] "
        "--out-dir <dir> [--threads N] [--alpha F] [--alpha-rank F] [--index-mode auto|mmap|stream] [--emit-unclassified] [--emit-reads]\n"
        "  littoral classify ...   (alias for `profile --emit-reads`)\n"
        "  littoral rescue --unclassified <fq.gz> --db <targets.pxdb> --out <hits.tsv> "
        "[--device auto|cuda|cpu] [--model-dir <dir>]\n"
        "  littoral build-native [--force] [--out <path>]"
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
