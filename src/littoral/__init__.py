"""LITTORAL: low-RAM, zero-tuning clinical metagenomics and pathogen detection."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Union

from ._backend import build_native, get_binary
from ._rescue import rescue_unclassified

__version__ = "0.13.0"
__all__ = [
    "__version__",
    "build_native",
    "get_binary",
    "build_index",
    "profile",
    "classify",
    "rescue_unclassified",
]


def _run_checked(cmd: List[str]) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"littoral exited with code {proc.returncode}:\n{proc.stderr.strip()}"
        )
    return proc


def build_index(
    manifest: Union[str, Path],
    taxonomy: Union[str, Path],
    out: Union[str, Path],
    host: Optional[Union[str, Path, Iterable[Union[str, Path]]]] = None,
    amr: Optional[Union[str, Path]] = None,
    threads: int = 1,
    query_side_decoys: bool = False,
) -> Path:
    """Build a compact LITTORAL binary index with optional host and AMR layers."""
    binary = get_binary()
    cmd = [
        str(binary), "build",
        "--manifest", str(manifest),
        "--taxonomy", str(taxonomy),
        "--out", str(out),
        "--threads", str(int(threads)),
    ]
    if host is not None:
        host_arg = str(host) if isinstance(host, (str, Path)) else ",".join(str(p) for p in host)
        if host_arg:
            cmd += ["--host", host_arg]
    if amr is not None:
        cmd += ["--amr", str(amr)]
    if query_side_decoys:
        cmd.append("--query-side-decoys")
    _run_checked(cmd)
    return Path(out)


def profile(
    index: Union[str, Path],
    r1: Union[str, Path],
    out_dir: Union[str, Path],
    r2: Optional[Union[str, Path]] = None,
    threads: int = 1,
    emit_unclassified: bool = False,
    emit_reads: bool = False,
    alpha: Optional[float] = None,
    alpha_rank: Optional[float] = None,
    min_raw_uniformity: Optional[float] = None,
    index_mode: str = "auto",
) -> Dict[str, Any]:
    """Profile short PE/SE, HiFi, or ONT reads with optional statistical levels (alpha, alpha_rank, min_raw_uniformity)."""
    binary = get_binary()
    od = Path(out_dir)
    cmd = [
        str(binary), "profile",
        "--index", str(index),
        "--r1", str(r1),
        "--out-dir", str(od),
        "--threads", str(int(threads)),
    ]
    if r2 is not None:
        cmd += ["--r2", str(r2)]
    if index_mode != "auto":
        cmd += ["--index-mode", str(index_mode)]
    if emit_unclassified:
        cmd.append("--emit-unclassified")
    if alpha is not None:
        cmd += ["--alpha", repr(float(alpha))]
    if alpha_rank is not None:
        cmd += ["--alpha-rank", repr(float(alpha_rank))]
    if min_raw_uniformity is not None:
        cmd += ["--min-raw-uniformity", repr(float(min_raw_uniformity))]
    if emit_reads:
        cmd.append("--emit-reads")
    _run_checked(cmd)
    return json.loads((od / "summary.json").read_text(encoding="utf-8"))


def classify(
    index: Union[str, Path],
    r1: Union[str, Path],
    out_dir: Union[str, Path],
    r2: Optional[Union[str, Path]] = None,
    threads: int = 1,
    emit_unclassified: bool = False,
    alpha: Optional[float] = None,
    alpha_rank: Optional[float] = None,
    min_raw_uniformity: Optional[float] = None,
) -> Dict[str, Any]:
    """Alias for `profile(..., emit_reads=True)` emitting per-read `reads.tsv`."""
    return profile(
        index=index, r1=r1, out_dir=out_dir, r2=r2, threads=threads,
        emit_unclassified=emit_unclassified, emit_reads=True,
        alpha=alpha, alpha_rank=alpha_rank, min_raw_uniformity=min_raw_uniformity,
    )
