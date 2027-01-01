"""LITTORAL: low-RAM, zero-tuning clinical metagenomics and pathogen detection."""
from __future__ import annotations

import json
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Union

from ._backend import build_native, get_binary
from ._rescue import rescue_unclassified

__version__ = "1.4.1"
__all__ = [
    "__version__",
    "build_native",
    "get_binary",
    "build_index",
    "profile",
    "profile_cohort",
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


PathLike = Union[str, Path]
Paths = Union[PathLike, Iterable[PathLike]]


def _joined(paths: Paths) -> str:
    return str(paths) if isinstance(paths, (str, Path)) else ",".join(str(p) for p in paths)


def _thread_args(threads: Optional[int]) -> List[str]:
    """No option at all means every available thread (or `OMP_NUM_THREADS`)."""
    return ["--threads", str(int(threads))] if threads else []


def build_index(
    manifest: Optional[PathLike] = None,
    taxonomy: Optional[PathLike] = None,
    out: Optional[PathLike] = None,
    host: Optional[Paths] = None,
    amr: Optional[PathLike] = None,
    threads: Optional[int] = None,
    query_side_decoys: bool = False,
    *,
    genomes_dir: Optional[PathLike] = None,
    gtdb_taxonomy: Optional[Paths] = None,
    ncbi_taxonomy_dir: Optional[PathLike] = None,
    genome_taxids: Optional[PathLike] = None,
) -> Path:
    """Build a compact LITTORAL binary index with optional host and AMR layers.

    Genomes come from `manifest` or `genomes_dir`; the taxonomy from `taxonomy`,
    `gtdb_taxonomy` (one or more GTDB lineage files) or `ncbi_taxonomy_dir`
    (a directory with `nodes.dmp` and `names.dmp`).
    """
    if out is None:
        raise ValueError("build_index() needs an output path `out`")
    binary = get_binary()
    cmd = [str(binary), "build", "--out", str(out), *_thread_args(threads)]
    for flag, value in (
        ("--manifest", manifest),
        ("--genomes-dir", genomes_dir),
        ("--taxonomy", taxonomy),
        ("--gtdb-taxonomy", _joined(gtdb_taxonomy) if gtdb_taxonomy is not None else None),
        ("--ncbi-taxonomy-dir", ncbi_taxonomy_dir),
        ("--genome-taxids", genome_taxids),
    ):
        if value is not None:
            cmd += [flag, str(value)]
    if host is not None:
        host_arg = _joined(host)
        if host_arg:
            cmd += ["--host", host_arg]
    if amr is not None:
        cmd += ["--amr", str(amr)]
    if query_side_decoys:
        cmd.append("--query-side-decoys")
    _run_checked(cmd)
    return Path(out)


def _profile_options(
    threads: Optional[int],
    emit_unclassified: bool,
    emit_reads: bool,
    emit_nonhost: bool,
    formats: Optional[Union[str, Iterable[str]]],
    alpha: Optional[float],
    alpha_rank: Optional[float],
    min_raw_uniformity: Optional[float],
    index_mode: str,
) -> List[str]:
    cmd = _thread_args(threads)
    if index_mode != "auto":
        cmd += ["--index-mode", str(index_mode)]
    if emit_unclassified:
        cmd.append("--emit-unclassified")
    if emit_nonhost:
        cmd.append("--emit-nonhost")
    if formats:
        cmd += ["--format", formats if isinstance(formats, str) else ",".join(formats)]
    if alpha is not None:
        cmd += ["--alpha", repr(float(alpha))]
    if alpha_rank is not None:
        cmd += ["--alpha-rank", repr(float(alpha_rank))]
    if min_raw_uniformity is not None:
        cmd += ["--min-raw-uniformity", repr(float(min_raw_uniformity))]
    if emit_reads:
        cmd.append("--emit-reads")
    return cmd


def profile(
    index: PathLike,
    r1: Optional[Paths] = None,
    out_dir: Optional[PathLike] = None,
    r2: Optional[Paths] = None,
    threads: Optional[int] = None,
    emit_unclassified: bool = False,
    emit_reads: bool = False,
    alpha: Optional[float] = None,
    alpha_rank: Optional[float] = None,
    min_raw_uniformity: Optional[float] = None,
    index_mode: str = "auto",
    *,
    emit_nonhost: bool = False,
    formats: Optional[Union[str, Iterable[str]]] = None,
    samples: Optional[Union[PathLike, Iterable[Mapping[str, Any]]]] = None,
) -> Dict[str, Any]:
    """Profile short PE/SE, HiFi, or ONT reads with optional statistical levels (alpha, alpha_rank, min_raw_uniformity).

    `r1` and `r2` each take one file or the lanes of one sample. `formats` adds
    standard profiles: `"kreport"`, `"mpa"`, `"cami"` or `"all"`. `threads=None`
    uses every available thread, or `OMP_NUM_THREADS` if it is set. With
    `samples`, this is `profile_cohort()`.
    """
    if samples is not None:
        if r1 is not None or r2 is not None:
            raise ValueError("give either `samples` or `r1`/`r2`")
        return profile_cohort(
            index, samples, out_dir, threads=threads, emit_unclassified=emit_unclassified, emit_reads=emit_reads,
            emit_nonhost=emit_nonhost, formats=formats, alpha=alpha, alpha_rank=alpha_rank,
            min_raw_uniformity=min_raw_uniformity, index_mode=index_mode,
        )
    if r1 is None or out_dir is None:
        raise ValueError("profile() needs `r1` and `out_dir`")
    od = Path(out_dir)
    cmd = [str(get_binary()), "profile", "--index", str(index), "--r1", _joined(r1), "--out-dir", str(od)]
    if r2 is not None:
        cmd += ["--r2", _joined(r2)]
    cmd += _profile_options(threads, emit_unclassified, emit_reads, emit_nonhost, formats,
                            alpha, alpha_rank, min_raw_uniformity, index_mode)
    _run_checked(cmd)
    return json.loads((od / "summary.json").read_text(encoding="utf-8"))


def _read_samples(path: PathLike) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    names = ["sample_id", "r1", "r2", "out_dir"]
    with open(path, encoding="utf-8") as fh:
        for i, line in enumerate(ln.rstrip("\r\n") for ln in fh if ln.strip()):
            cells = line.split("\t")
            if i == 0 and cells[0].lstrip("#") == "sample_id":
                names = ["sample_id", *cells[1:]]
            elif not line.startswith("#"):
                rows.append({k: v for k, v in zip(names, cells) if v not in ("", ".", "-")})
    return rows


def profile_cohort(
    index: PathLike,
    samples: Union[PathLike, Iterable[Mapping[str, Any]]],
    out_dir: Optional[PathLike] = None,
    *,
    threads: Optional[int] = None,
    emit_unclassified: bool = False,
    emit_reads: bool = False,
    emit_nonhost: bool = False,
    formats: Optional[Union[str, Iterable[str]]] = None,
    alpha: Optional[float] = None,
    alpha_rank: Optional[float] = None,
    min_raw_uniformity: Optional[float] = None,
    index_mode: str = "auto",
) -> Dict[str, Dict[str, Any]]:
    """Profile many samples that share each pass over the index; returns `{sample_id: summary}`.

    `samples` is a `samples.tsv` (`sample_id`, `r1`, and optionally `r2` and
    `out_dir`) or mappings with those keys, whose `r1` and `r2` may list lanes.
    Every sample's files are those `profile()` would write for it alone, in
    its `out_dir` or in `<out_dir>/<sample_id>`.
    """
    with tempfile.TemporaryDirectory(prefix="littoral_samples_") as td:
        if isinstance(samples, (str, Path)):
            table = Path(samples)
        else:
            table = Path(td) / "samples.tsv"
            lines = ["sample_id\tr1\tr2\tout_dir"]
            for s in samples:
                r2, own = s.get("r2"), s.get("out_dir")
                lines.append("\t".join([str(s["sample_id"]), _joined(s["r1"]), _joined(r2) if r2 else "", str(own) if own else ""]))
            table.write_text("\n".join(lines) + "\n", encoding="utf-8")
        rows = _read_samples(table)
        cmd = [str(get_binary()), "profile", "--index", str(index), "--samples", str(table)]
        if out_dir is not None:
            cmd += ["--out-dir", str(out_dir)]
        cmd += _profile_options(threads, emit_unclassified, emit_reads, emit_nonhost, formats,
                                alpha, alpha_rank, min_raw_uniformity, index_mode)
        _run_checked(cmd)
    result: Dict[str, Dict[str, Any]] = {}
    for row in rows:
        own = Path(row["out_dir"]) if "out_dir" in row else Path(str(out_dir)) / row["sample_id"]
        result[row["sample_id"]] = json.loads((own / "summary.json").read_text(encoding="utf-8"))
    return result


def classify(
    index: PathLike,
    r1: Optional[Paths] = None,
    out_dir: Optional[PathLike] = None,
    r2: Optional[Paths] = None,
    threads: Optional[int] = None,
    emit_unclassified: bool = False,
    alpha: Optional[float] = None,
    alpha_rank: Optional[float] = None,
    min_raw_uniformity: Optional[float] = None,
    **options: Any,
) -> Dict[str, Any]:
    """Alias for `profile(..., emit_reads=True)` emitting per-read `reads.tsv`."""
    return profile(
        index=index, r1=r1, out_dir=out_dir, r2=r2, threads=threads,
        emit_unclassified=emit_unclassified, emit_reads=True,
        alpha=alpha, alpha_rank=alpha_rank, min_raw_uniformity=min_raw_uniformity, **options,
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
