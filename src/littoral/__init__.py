"""LITTORAL: low-RAM, zero-tuning clinical metagenomics and pathogen detection."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Union

from ._backend import build_native, get_binary
from ._rescue import rescue_unclassified

__version__ = "1.1.0"
__all__ = [
    "__version__",
    "build_native",
    "get_binary",
    "build_index",
    "profile",
    "classify",
    "rescue_unclassified",
    "PbxError",
    "PbxReader",
    "is_pbx_source",
    "load_pbx",
    "diversity",
    "compare",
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


def is_pbx_source(obj: Any) -> bool:
    """Return True when `obj` is a `.pbx` file path, `.pbx` HTTP(S) URL, or has PBX1 magic."""
    from ._pbx import is_pbx_source as _is_pbx
    return _is_pbx(obj)


def load_pbx(
    source: Union[str, Path, Any],
    *,
    load_counts: bool = True,
    force_gene_fallback: bool = False,
    cell_mask: Any = None,
    round_counts: bool = False,
) -> Dict[str, Any]:
    """Load a PBX v1 (`.pbx`) sample-by-taxon abundance file or HTTP(S) Range URL."""
    from ._pbx import load_pbx as _load_pbx
    return _load_pbx(
        source,
        load_counts=load_counts,
        force_gene_fallback=force_gene_fallback,
        cell_mask=cell_mask,
        round_counts=round_counts,
    )


def diversity(
    source: Any,
    *,
    max_beta_samples: int = 256,
    force_gene_fallback: bool = False,
    cell_mask: Any = None,
) -> Dict[str, Any]:
    """Compute alpha and pairwise Bray-Curtis beta diversity from a `.pbx` file/URL or `species.tsv`/directory."""
    from ._pbx import diversity as _diversity
    return _diversity(
        source,
        max_beta_samples=max_beta_samples,
        force_gene_fallback=force_gene_fallback,
        cell_mask=cell_mask,
    )


def compare(
    source_a: Any,
    source_b: Any = None,
    *,
    top_k: int = 20,
    force_gene_fallback: bool = False,
    cell_mask_a: Any = None,
    cell_mask_b: Any = None,
) -> Dict[str, Any]:
    """Compare metagenomic profiles within a `.pbx`/TSV cohort or across two `.pbx`/TSV sources."""
    from ._pbx import compare as _compare
    return _compare(
        source_a,
        source_b,
        top_k=top_k,
        force_gene_fallback=force_gene_fallback,
        cell_mask_a=cell_mask_a,
        cell_mask_b=cell_mask_b,
    )


def __getattr__(name: str) -> Any:
    if name in ("PbxError", "PbxReader"):
        from . import _pbx
        return getattr(_pbx, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
