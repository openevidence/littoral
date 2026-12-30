"""Zero-dependency PBX v1 (.pbx) reader and metagenomic abundance ingestion for LITTORAL.

Implements the exact PBX1 v1 binary specification and PBX Method Reader Contract
(v1) using only Python's standard library (`zlib`, `struct`, `json`, `base64`,
`urllib.request`, `http.client`, `csv`, `math`) plus `numpy` (with optional
`panbiota_pbx`, `panbiota_atlas`, `scipy.sparse`, `anndata`/`pandas`, and
`zstandard`/`compression.zstd` when available).

Key guarantees:
- Works identically on local paths (`str | os.PathLike`) and HTTP(S) Range URLs,
  wrapping HTTP/network/EOF errors into `PbxError`.
- Verifies header, directory, and block/shard/chunk CRC-32 checksums plus strict
  uint32/int32 offset, size, and index bounds on every read.
- Strips all 7 held-back legacy blocks (`cell/pseudotime`, `flow`, `branch`,
  `fates`, `fate_entropy`, `cyclic_phase`, `growth_rate`), `rheon_*` source
  blocks, and `meta["flow"]`.
- Preserves exact fractional EM counts (never `floor` or `astype(int)`),
  preserves `NaN` missing values in non-count float tables (e.g. proteomics),
  matches features strictly by name/ID (never column index), and honors
  optional `cell_mask` (bool array, packed-bit buffer, or manifest dict).
- Delegates cleanly to `panbiota_pbx` / `panbiota_atlas` when installed, and
  otherwise streams cell chunks natively via Zstandard (`compression.zstd` on
  Python 3.14+ or `zstandard`) with transparent fallback to deflate-raw gene
  shards (pure stdlib `zlib`, zero extra dependencies).
"""
from __future__ import annotations

import base64
import csv
import http.client
import json
import math
import os
import struct
import urllib.error
import urllib.request
import zlib
from pathlib import Path
from typing import Any, Iterator, Optional, Sequence, Union

MAGIC = b"PBX1\x00\x00\x00\x00"
VERSION = 1
HEADER = struct.Struct("<8sHHIQIIIIIIQII")
HEADER_LENGTH = 64
CODEC_NONE, CODEC_ZSTD, CODEC_DEFLATE = 0, 1, 2
ESCAPE = 255
FRONT_READ = 256 * 1024
MAX_I32 = 0x7FFFFFFF
MAX_U32 = 0xFFFFFFFF

DTYPES = {
    "f32": "<f4", "f64": "<f8", "u8": "|u1", "i8": "|i1",
    "u16": "<u2", "u32": "<u4", "i32": "<i4",
}
_HELD_BACK_PREFIXES = ("rheon_", "X_rheon_")
HELD_BACK_BLOCKS = frozenset({
    "cell/pseudotime",
    "flow",
    "branch",
    "fates",
    "fate_entropy",
    "cyclic_phase",
    "growth_rate",
})
_HELD_BACK_OBS_KEYS = frozenset({
    "pseudotime",
    "flow",
    "branch",
    "fates",
    "fate_entropy",
    "cyclic_phase",
    "growth_rate",
})


class PbxError(ValueError):
    """Raised when a .pbx file is invalid, truncated, OOB, or fails CRC-32 verification."""


def is_pbx_source(obj: Any) -> bool:
    """Return True when `obj` is a `.pbx` file path, `.pbx` HTTP(S) URL, or has PBX1 magic."""
    if isinstance(obj, PbxReader):
        return True
    if isinstance(obj, (str, os.PathLike)):
        s = os.fspath(obj)
        low = s.split("?", 1)[0].lower()
        if low.endswith(".pbx"):
            return True
        if not low.startswith(("http://", "https://")) and os.path.isfile(s):
            try:
                with open(s, "rb") as fh:
                    return fh.read(8) == MAGIC
            except OSError:
                return False
    return False


def _require_numpy():
    try:
        import numpy as np
    except ImportError as exc:
        raise ImportError(
            "Reading .pbx files in LITTORAL requires `numpy`; install `numpy`."
        ) from exc
    return np


def _has_zstd() -> bool:
    try:
        from compression import zstd as _  # noqa: F401
        return True
    except Exception:
        pass
    try:
        import zstandard as _  # noqa: F401
        return True
    except Exception:
        return False


# The most one compressed byte can expand to. DEFLATE spends at least 2 bits on
# a match of at most 258 bytes (RFC 1951); a Zstandard block of at most 128 KiB
# takes at least a 3-byte header and 1 byte (RFC 8878).
_MAX_EXPANSION = {CODEC_NONE: 1, CODEC_DEFLATE: 1032, CODEC_ZSTD: 32768}


def _check_expansion(size: int, codec: int, raw_size: int) -> None:
    """Reject an unpacked size that `size` compressed bytes cannot produce, before anything is allocated."""
    if size < 0:
        raise PbxError(f"Invalid compressed block size {size}")
    if raw_size < 0 or raw_size > MAX_U32:
        raise PbxError(f"Invalid unpacked block size {raw_size}")
    if codec not in _MAX_EXPANSION:
        raise PbxError(f"Unsupported .pbx codec {codec}")
    if raw_size > _MAX_EXPANSION[codec] * max(size, 1):
        raise PbxError(f"Unpacked block size {raw_size} is impossible for {size} compressed bytes")


def _check_shard(what: str, size: int, codec: int, raw_size: int, rows: int, nnz: int, width: int) -> None:
    """Row sizes, `width`-byte index gaps, one code per value, and at most one escaped float32 per value."""
    least = 4 * rows + (width + 1) * nnz
    if raw_size < least:
        raise PbxError(f"{what} raw size {raw_size} too small for {nnz} values")
    if raw_size > least + 4 * nnz:
        raise PbxError(f"{what} raw size {raw_size} too large for {nnz} values")
    _check_expansion(size, codec, raw_size)


def _inflate(data: bytes, raw_size: int) -> bytes:
    """Raw DEFLATE that never holds more than `raw_size` + 1 bytes of output."""
    d = zlib.decompressobj(-15)
    out = d.decompress(data, raw_size + 1)
    if len(out) <= raw_size and not d.eof:
        raise zlib.error("incomplete or truncated stream")
    return out


def _decompress(data: bytes, codec: int, raw_size: int) -> bytes:
    _check_expansion(len(data), codec, raw_size)
    if codec == CODEC_NONE:
        out = bytes(data)
    elif codec == CODEC_DEFLATE:
        try:
            out = _inflate(data, raw_size)
        except zlib.error as exc:
            raise PbxError(f"Failed to inflate deflate-raw .pbx block: {exc}") from exc
    elif codec == CODEC_ZSTD:
        out = None
        try:
            from compression import zstd as _py_zstd
            out = _py_zstd.decompress(data)
        except Exception:
            pass
        if out is None:
            try:
                import zstandard
            except ImportError as exc:
                raise PbxError(
                    "Reading Zstandard-compressed .pbx cell chunks directly requires `zstandard` "
                    "(or Python 3.14 `compression.zstd`); install `zstandard` or use `read_counts_csr_arrays()` "
                    "which falls back automatically to deflate-raw gene shards."
                ) from exc
            try:
                out = zstandard.ZstdDecompressor().decompress(data, max_output_size=raw_size)
            except Exception as exc:
                raise PbxError(f"Failed to decompress Zstandard .pbx block: {exc}") from exc
    else:
        raise PbxError(f"Unsupported .pbx codec {codec}")
    if len(out) != raw_size:
        raise PbxError(f"Unpacked block length {len(out)} != directory size {raw_size}")
    return out


def _unshuffle(buf: Any, dtype: Any) -> Any:
    np = _require_numpy()
    w = dtype.itemsize
    if w == 1:
        return buf.view(dtype)
    if buf.size % w != 0:
        raise PbxError(f"Shuffled buffer size {buf.size} not divisible by itemsize {w}")
    n = buf.size // w
    if w == 2:
        return buf[:n].astype(np.uint16).__ior__(buf[n:].astype(np.uint16) << np.uint16(8)).view(dtype)
    return np.ascontiguousarray(buf.reshape(w, n).T).reshape(-1).view(dtype)


def _decode_array(raw: bytes, spec: dict[str, Any]) -> Any:
    np = _require_numpy()
    try:
        at, size = int(spec["at"]), int(spec["bytes"])
        shape = [int(x) for x in spec["shape"]]
        dtype_name = str(spec["dtype"])
    except (KeyError, TypeError, ValueError) as exc:
        raise PbxError(f"Malformed PBX array spec: {exc}") from exc
    if at < 0 or size < 0 or at + size > len(raw):
        raise PbxError(f"{spec.get('name', '?')}: array slice [{at}:{at + size}] exceeds block size {len(raw)}")
    if any(dim < 0 or dim > MAX_I32 for dim in shape):
        raise PbxError(f"{spec.get('name', '?')}: invalid array shape {shape}")
    if dtype_name == "utf8":
        n = shape[0] if shape else 0
        try:
            out = raw[at : at + size].decode("utf-8").split("\n") if n else []
        except UnicodeDecodeError as exc:
            raise PbxError(f"{spec.get('name', '?')}: invalid UTF-8 string block: {exc}") from exc
        if len(out) != n:
            raise PbxError(f"{spec.get('name', '?')}: decoded {len(out)} strings, expected {n}")
        return out
    if dtype_name not in DTYPES:
        raise PbxError(f"{spec.get('name', '?')}: unsupported dtype {dtype_name!r}")
    dt = np.dtype(DTYPES[dtype_name])
    expected_bytes = int(math.prod(shape)) * dt.itemsize if shape else dt.itemsize
    if expected_bytes != size:
        raise PbxError(f"{spec.get('name', '?')}: byte size {size} != expected {expected_bytes} for shape {shape}")
    buf = np.frombuffer(raw, np.uint8, size, at)
    arr = _unshuffle(buf, dt) if spec.get("filter") == "shuffle" else buf.view(dt)
    return arr.reshape(shape).copy()


def _decode_shard(raw: bytes, rows: int, nnz: int, width: int, lut: Any) -> tuple[Any, Any, Any]:
    np = _require_numpy()
    if width not in (2, 4):
        raise PbxError(f"Unsupported PBX shard index width {width} (expected 2 or 4)")
    if rows < 0 or nnz < 0 or rows > MAX_I32 or nnz > MAX_U32:
        raise PbxError(f"Invalid PBX shard dimensions: rows={rows}, nnz={nnz}")
    b = np.frombuffer(raw, np.uint8)
    p = 4 * rows
    q = p + width * nnz
    if q + nnz > b.size:
        raise PbxError(f"Truncated PBX shard: need at least {q + nnz} bytes, got {b.size}")
    sizes = _unshuffle(b[:p], np.dtype("<u4"))
    if int(sizes.sum(dtype=np.int64)) != nnz:
        raise PbxError(f"PBX shard row-size sum {int(sizes.sum(dtype=np.int64))} != nnz {nnz}")
    dt = np.dtype("<u2") if width == 2 else np.dtype("<u4")
    gaps = _unshuffle(b[p:q], dt)
    # PBX1 v1 encodes row-boundary deltas modularly in uint16/uint32
    index = np.cumsum(gaps, dtype=dt)
    if index.size and int(index.max()) > MAX_I32:
        raise PbxError(f"PBX shard index overflow: max index {int(index.max())} exceeds int32")
    codes = b[q : q + nnz]
    values = lut[codes].copy()
    esc_mask = codes == ESCAPE
    n_esc = int(esc_mask.sum())
    rem = b.size - (q + nnz)
    if rem != 4 * n_esc:
        raise PbxError(f"PBX shard escape payload mismatch: {rem} bytes != 4 * {n_esc}")
    if n_esc > 0:
        values[esc_mask] = _unshuffle(b[q + nnz :], np.dtype("<f4"))
    return sizes, index.astype(np.int32, copy=False), values


def _csc_arrays_to_csr_arrays(
    g_data: Any, g_indices: Any, g_indptr: Any, n_cells: int, n_genes: int
) -> tuple[Any, Any, Any]:
    """Pure-NumPy CSC -> CSR transpose (zero scipy dependency, zero np.append)."""
    np = _require_numpy()
    try:
        from scipy import sparse
        csr = sparse.csc_matrix((g_data, g_indices, g_indptr), shape=(n_cells, n_genes)).tocsr()
        return (
            np.asarray(csr.data, dtype=np.float32),
            np.asarray(csr.indices, dtype=np.int32),
            np.asarray(csr.indptr, dtype=np.int64),
        )
    except ImportError:
        pass
    nnz = int(g_data.size)
    if nnz == 0:
        return (
            np.empty(0, dtype=np.float32),
            np.empty(0, dtype=np.int32),
            np.zeros(n_cells + 1, dtype=np.int64),
        )
    col_nnz = np.diff(g_indptr)
    col_ids = np.repeat(np.arange(n_genes, dtype=np.int32), col_nnz)
    row_ids = g_indices.astype(np.int64, copy=False)
    order = np.argsort(row_ids, kind="stable")
    sorted_rows = row_ids[order]
    indptr = np.empty(n_cells + 1, dtype=np.int64)
    indptr[0] = 0
    np.cumsum(np.bincount(sorted_rows, minlength=n_cells), dtype=np.int64, out=indptr[1:])
    return (
        g_data[order].astype(np.float32, copy=False),
        col_ids[order].astype(np.int32, copy=False),
        indptr,
    )


def _slice_csr_rows(data: Any, indices: Any, indptr: Any, mask: Any) -> tuple[Any, Any, Any]:
    """Filter CSR rows by boolean `mask` in pure NumPy (zero scipy, zero np.append)."""
    np = _require_numpy()
    n_s = int(mask.size)
    row_nnz = np.diff(indptr)
    kept_nnz = row_nnz[mask]
    new_indptr = np.empty(int(kept_nnz.size) + 1, dtype=np.int64)
    new_indptr[0] = 0
    np.cumsum(kept_nnz, dtype=np.int64, out=new_indptr[1:])
    if data.size == 0 or int(new_indptr[-1]) == 0:
        return np.empty(0, dtype=np.float32), np.empty(0, dtype=np.int32), new_indptr
    row_ids = np.repeat(np.arange(n_s, dtype=np.int64), row_nnz)
    elem_mask = mask[row_ids]
    return data[elem_mask].copy(), indices[elem_mask].copy(), new_indptr


def _resolve_cell_mask(cell_mask: Any, n_cells: int) -> Any:
    """Resolve `cell_mask` (bool array, packed-bit bytes/uint8, or manifest dict) into bool[n_cells]."""
    if cell_mask is None:
        return None
    np = _require_numpy()
    if isinstance(cell_mask, dict):
        uri = str(cell_mask["uri"])
        offset = int(cell_mask.get("offset", 0))
        n_bytes = (n_cells + 7) // 8
        if offset < 0:
            raise PbxError(f"Invalid cell_mask offset {offset}")
        if uri.lower().startswith(("http://", "https://")):
            raw = _HttpRangeSource(uri).read(offset, n_bytes)
        else:
            try:
                with open(uri, "rb") as fh:
                    fh.seek(offset)
                    raw = fh.read(n_bytes)
            except OSError as exc:
                raise PbxError(f"Failed to read cell_mask {uri!r}: {exc}") from exc
        if len(raw) < n_bytes:
            raise PbxError(f"Truncated cell_mask {uri!r}: got {len(raw)} bytes, need {n_bytes}")
        bits = np.unpackbits(np.frombuffer(raw[:n_bytes], dtype=np.uint8), bitorder="big")[:n_cells].astype(bool)
        if "kept" in cell_mask and int(bits.sum()) != int(cell_mask["kept"]):
            raise PbxError(f"cell_mask kept count {int(bits.sum())} != declared {int(cell_mask['kept'])}")
        return bits
    if isinstance(cell_mask, (bytes, bytearray, memoryview)):
        n_bytes = (n_cells + 7) // 8
        if len(cell_mask) < n_bytes:
            raise PbxError(f"Truncated packed cell_mask: got {len(cell_mask)} bytes, need {n_bytes}")
        return np.unpackbits(np.frombuffer(cell_mask[:n_bytes], dtype=np.uint8), bitorder="big")[:n_cells].astype(bool)
    arr = np.asarray(cell_mask)
    if arr.dtype == np.uint8 and arr.ndim == 1 and arr.size == (n_cells + 7) // 8 and n_cells > arr.size:
        return np.unpackbits(arr, bitorder="big")[:n_cells].astype(bool)
    if arr.ndim != 1 or arr.size != n_cells:
        raise PbxError(f"cell_mask length {arr.size} != n_cells {n_cells}")
    return arr.astype(bool, copy=False)


def _is_held_back_key(key: str) -> bool:
    if key in HELD_BACK_BLOCKS or key in _HELD_BACK_OBS_KEYS:
        return True
    if key.startswith(_HELD_BACK_PREFIXES):
        return True
    if key.startswith("X_") and key[2:] in _HELD_BACK_OBS_KEYS:
        return True
    if key.startswith("cell/") and key[5:] in _HELD_BACK_OBS_KEYS:
        return True
    return False


def _sanitize_pbx_dict(d: dict[str, Any]) -> dict[str, Any]:
    """Ensure all 7 held-back legacy blocks and rheon_* artifacts are stripped from any PBX dict."""
    if isinstance(d.get("obs"), dict):
        d["obs"] = {k: v for k, v in d["obs"].items() if not _is_held_back_key(str(k))}
    if isinstance(d.get("obsm"), dict):
        d["obsm"] = {k: v for k, v in d["obsm"].items() if not _is_held_back_key(str(k))}
    uns = d.get("uns")
    if isinstance(uns, dict):
        pbx_meta = uns.get("pbx")
        if isinstance(pbx_meta, dict):
            pbx_meta = dict(pbx_meta)
            if isinstance(pbx_meta.get("flow"), dict):
                pbx_meta.pop("flow", None)
            if isinstance(pbx_meta.get("tools"), dict) and "rheon" in pbx_meta["tools"]:
                tools_copy = dict(pbx_meta["tools"])
                tools_copy.pop("rheon", None)
                pbx_meta["tools"] = tools_copy
            uns["pbx"] = pbx_meta
    return d


class _FileSource:
    def __init__(self, path: str | os.PathLike[str]):
        self.path = os.fspath(path)
        self._fh = open(self.path, "rb")

    def read(self, offset: int, length: int) -> bytes:
        if offset < 0 or length < 0:
            raise PbxError(f"Invalid file read bounds: offset={offset}, length={length}")
        self._fh.seek(offset)
        return self._fh.read(length)

    def close(self) -> None:
        if not self._fh.closed:
            self._fh.close()


class _HttpRangeSource:
    def __init__(self, url: str, timeout: float = 60.0):
        self.url = url
        self.timeout = timeout

    def read(self, offset: int, length: int) -> bytes:
        if offset < 0 or length < 0:
            raise PbxError(f"Invalid HTTP Range bounds: offset={offset}, length={length}")
        if length == 0:
            return b""
        req = urllib.request.Request(
            self.url,
            headers={"Range": f"bytes={offset}-{offset + length - 1}"},
        )
        try:
            with urllib.request.urlopen(req, timeout=self.timeout) as resp:
                status = getattr(resp, "status", 206)
                body = resp.read()
        except (urllib.error.URLError, http.client.HTTPException, OSError, TimeoutError) as exc:
            raise PbxError(f"HTTP Range read failed at {offset}+{length} on {self.url}: {exc}") from exc
        if status == 200 and offset > 0:
            body = body[offset : offset + length]
        elif status == 200 and len(body) > length:
            body = body[:length]
        return body

    def close(self) -> None:
        pass


class PbxReader:
    """Lightweight reader for PBX v1 (.pbx) files and HTTP(S) Range URLs."""

    def __init__(self, source: str | os.PathLike[str]):
        np = _require_numpy()
        s = os.fspath(source)
        self.path = s
        self._source = _HttpRangeSource(s) if s.lower().startswith(("http://", "https://")) else _FileSource(s)
        try:
            self._front = self._source.read(0, FRONT_READ)
            if len(self._front) < HEADER_LENGTH or self._front[:8] != MAGIC:
                raise PbxError(f"Not a PBX v1 file: {s}")
            h = HEADER.unpack(self._front[:HEADER_LENGTH])
            if (zlib.crc32(self._front[: HEADER_LENGTH - 4]) & 0xFFFFFFFF) != h[13]:
                raise PbxError("PBX header CRC-32 mismatch")
            self.version, self.flags, self.n_cells, self.n_genes = int(h[1]), int(h[3]), int(h[4]), int(h[5])
            if self.version != VERSION:
                raise PbxError(f"Unsupported PBX version {self.version} (expected {VERSION})")
            dir_offset, dir_length, dir_raw, dir_crc = int(h[6]), int(h[7]), int(h[8]), int(h[9])
            self.data_offset, self.file_length, self.front_length = int(h[10]), int(h[11]), int(h[12])
            # Strict header uint32/int32 overflow & OOB guards
            if self.n_cells < 0 or self.n_cells > MAX_I32:
                raise PbxError(f"PBX header n_cells out of int32 bounds: {self.n_cells}")
            if self.n_genes < 0 or self.n_genes > MAX_I32:
                raise PbxError(f"PBX header n_genes out of int32 bounds: {self.n_genes}")
            if self.file_length < HEADER_LENGTH:
                raise PbxError(f"PBX header file_length {self.file_length} < {HEADER_LENGTH}")
            if self.data_offset < HEADER_LENGTH or self.data_offset > self.file_length:
                raise PbxError(f"PBX header data_offset {self.data_offset} out of bounds (file_length={self.file_length})")
            if self.front_length > self.file_length:
                raise PbxError(f"PBX header front_length {self.front_length} > file_length {self.file_length}")
            if dir_offset < HEADER_LENGTH or dir_length <= 0 or dir_offset + dir_length > self.data_offset:
                raise PbxError(
                    f"PBX header directory range [{dir_offset}:{dir_offset + dir_length}] "
                    f"out of bounds (data_offset={self.data_offset})"
                )
            if isinstance(self._source, _FileSource):
                actual_size = os.path.getsize(self._source.path)
                if actual_size < self.file_length:
                    raise PbxError(f"Truncated PBX file: {actual_size} bytes < header file_length {self.file_length}")
            packed = self._fetch(dir_offset, dir_length)
            if (zlib.crc32(packed) & 0xFFFFFFFF) != dir_crc:
                raise PbxError("PBX directory CRC-32 mismatch")
            try:
                self.directory: dict[str, Any] = json.loads(_decompress(packed, CODEC_DEFLATE, dir_raw))
            except (json.JSONDecodeError, UnicodeDecodeError) as exc:
                raise PbxError(f"Malformed PBX JSON directory: {exc}") from exc
            if not isinstance(self.directory, dict):
                raise PbxError("PBX directory root must be a JSON object")
            self.meta: dict[str, Any] = dict(self.directory.get("meta", {}))
            if isinstance(self.meta.get("flow"), dict):
                self.meta.pop("flow", None)
            if isinstance(self.meta.get("tools"), dict) and "rheon" in self.meta["tools"]:
                tools_copy = dict(self.meta["tools"])
                tools_copy.pop("rheon", None)
                self.meta["tools"] = tools_copy
            self.blocks: dict[str, dict[str, Any]] = {
                b["name"]: b
                for b in self.directory.get("blocks", [])
                if b.get("name") not in HELD_BACK_BLOCKS
                and not _is_held_back_key(str(b.get("name", "")))
                and not str(b.get("source", "")).startswith(_HELD_BACK_PREFIXES)
            }
            self._lut = np.zeros(256, np.float32)
            c = self.directory.get("counts")
            if c:
                try:
                    raw_dict = base64.b64decode(c["dictionary"])
                except Exception as exc:
                    raise PbxError(f"Invalid PBX counts dictionary: {exc}") from exc
                if len(raw_dict) % 4 != 0 or len(raw_dict) // 4 > 256:
                    raise PbxError(f"Invalid PBX counts dictionary length {len(raw_dict)}")
                d = np.frombuffer(raw_dict, "<f4")
                self._lut[: d.size] = d
        except PbxError:
            self.close()
            raise
        except Exception as exc:
            self.close()
            raise PbxError(f"Failed to open PBX source {s}: {exc}") from exc

    def close(self) -> None:
        self._source.close()

    def __enter__(self) -> "PbxReader":
        return self

    def __exit__(self, *_: Any) -> None:
        self.close()

    def _fetch(self, offset: int, size: int) -> bytes:
        if offset < 0 or size < 0 or offset + size > self.file_length:
            raise PbxError(
                f"PBX read [{offset}:{offset + size}] out of bounds (file_length={self.file_length})"
            )
        if offset + size <= len(self._front):
            return self._front[offset : offset + size]
        out = self._source.read(offset, size)
        if len(out) != size:
            raise PbxError(f"Truncated PBX read at {offset}: wanted {size} bytes, got {len(out)}")
        return out

    def _read_block(self, name: str) -> dict[str, Any]:
        if name in HELD_BACK_BLOCKS or _is_held_back_key(name):
            raise KeyError(f"PBX block {name!r} is held back by the PBX v1 reader contract")
        b = self.blocks[name]
        off, sz, raw_sz = int(b["offset"]), int(b["size"]), int(b["raw"])
        if off < 0 or sz < 0 or raw_sz < 0:
            raise PbxError(f"Invalid block bounds on {name!r}: offset={off}, size={sz}, raw={raw_sz}")
        packed = self._fetch(self.data_offset + off, sz)
        if (zlib.crc32(packed) & 0xFFFFFFFF) != int(b["crc"]):
            raise PbxError(f"CRC-32 mismatch on block {name!r}")
        raw = _decompress(packed, int(b["codec"]), raw_sz)
        return {a["name"]: _decode_array(raw, a) for a in b["arrays"]}

    @property
    def cell_columns(self) -> list[str]:
        return [n[5:] for n in self.blocks if n.startswith("cell/") and not _is_held_back_key(n)]

    def gene_names(self) -> list[str]:
        if "gene/name" in self.blocks:
            return list(next(iter(self._read_block("gene/name").values())))
        return [f"gene_{i}" for i in range(self.n_genes)]

    def gene_ids(self) -> list[str]:
        if "gene/id" in self.blocks:
            return list(next(iter(self._read_block("gene/id").values())))
        return self.gene_names()

    def barcodes(self) -> list[str]:
        if "cell/barcode" in self.blocks:
            return list(next(iter(self._read_block("cell/barcode").values())))
        return [str(i) for i in range(self.n_cells)]

    def xy(self) -> Any:
        return next(iter(self._read_block("cell/xy").values())) if "cell/xy" in self.blocks else None

    def spatial(self) -> Any:
        return next(iter(self._read_block("cell/spatial").values())) if "cell/spatial" in self.blocks else None

    def latent(self) -> Any:
        return next(iter(self._read_block("latent").values())) if "latent" in self.blocks else None

    def cell_column(self, name: str) -> Any:
        np = _require_numpy()
        if _is_held_back_key(name):
            raise KeyError(f"Cell column {name!r} is held back by the PBX v1 reader contract")
        b = self.blocks[f"cell/{name}"]
        arr = next(iter(self._read_block(b["name"]).values()))
        if "categories" in b:
            cats = np.asarray(b["categories"], dtype=object)
            if arr.size and (int(arr.min()) < 0 or int(arr.max()) >= cats.size):
                raise PbxError(f"Category code OOB in cell/{name}")
            return cats[arr]
        return arr

    def iter_cell_chunks(self) -> Iterator[tuple[int, int, Any, Any, Any]]:
        """Yield `(row_start, row_end, indptr, indices, data)` CSR chunks over cells/samples."""
        np = _require_numpy()
        c = self.directory.get("counts")
        if not c or "cells" not in c:
            return
        t = c["cells"]
        starts = t.get("start")
        width = int(t["index_width"])
        codec = int(t["codec"])
        if not starts or int(starts[0]) != 0 or int(starts[-1]) != self.n_cells:
            raise PbxError("Malformed cell-chunk starts table")
        n_chunks = len(starts) - 1
        for k in ("offset", "size", "raw", "crc", "values"):
            if len(t.get(k, ())) != n_chunks:
                raise PbxError(f"Malformed cell-chunk {k!r} table length")
        for i in range(n_chunks):
            a, b = int(starts[i]), int(starts[i + 1])
            if b < a or b > self.n_cells:
                raise PbxError(f"Non-monotonic or OOB cell chunk {i}: {a}..{b}")
            off, sz = int(t["offset"][i]), int(t["size"][i])
            _check_shard(f"Cell chunk {i}", sz, codec, int(t["raw"][i]), b - a, int(t["values"][i]), width)
            packed = self._fetch(self.data_offset + off, sz)
            if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t["crc"][i]):
                raise PbxError(f"CRC-32 mismatch on cell chunk {i}")
            raw = _decompress(packed, codec, int(t["raw"][i]))
            sizes, idx, vals = _decode_shard(raw, b - a, int(t["values"][i]), width, self._lut)
            if idx.size and (int(idx.min()) < 0 or int(idx.max()) >= self.n_genes):
                raise PbxError(f"Out-of-bounds gene index in cell chunk {i}")
            indptr = np.empty(b - a + 1, dtype=np.int64)
            indptr[0] = 0
            np.cumsum(sizes, dtype=np.int64, out=indptr[1:])
            yield a, b, indptr, idx, vals

    def read_counts_csr_arrays(self, *, force_gene_fallback: bool = False) -> tuple[Any, Any, Any, tuple[int, int]]:
        """Return `(data, indices, indptr, (n_cells, n_genes))` float32 CSR arrays without requiring scipy."""
        np = _require_numpy()
        c = self.directory.get("counts")
        if not c:
            return (
                np.empty(0, dtype=np.float32),
                np.empty(0, dtype=np.int32),
                np.zeros(self.n_cells + 1, dtype=np.int64),
                (self.n_cells, self.n_genes),
            )

        t_cells = c.get("cells")
        can_use_cells = (
            not force_gene_fallback
            and t_cells is not None
            and (int(t_cells["codec"]) != CODEC_ZSTD or _has_zstd())
        )
        max_entries = int(self.n_cells) * int(self.n_genes)
        if can_use_cells:
            starts = t_cells.get("start")
            width = int(t_cells.get("index_width", 0))
            if width not in (2, 4):
                raise PbxError(f"Invalid cell-chunk index_width {width}")
            if not starts or int(starts[0]) != 0 or int(starts[-1]) != self.n_cells:
                raise PbxError("Malformed cell-chunk starts table")
            n_chunks = len(starts) - 1
            for k in ("offset", "size", "raw", "crc", "values"):
                if len(t_cells.get(k, ())) != n_chunks:
                    raise PbxError(f"Malformed cell-chunk {k!r} table length")
            total_nnz = 0
            total_comp = 0
            max_payload = self.file_length - self.data_offset
            for i in range(n_chunks):
                a, b = int(starts[i]), int(starts[i + 1])
                if b < a or b > self.n_cells:
                    raise PbxError(f"Non-monotonic or OOB cell chunk {i}: {a}..{b}")
                v = int(t_cells["values"][i])
                raw_len = int(t_cells["raw"][i])
                if v < 0 or v > MAX_U32 or v > (b - a) * int(self.n_genes):
                    raise PbxError(f"Cell chunk {i} nnz {v} out of valid bounds")
                off_i, sz_i = int(t_cells["offset"][i]), int(t_cells["size"][i])
                if off_i < 0 or sz_i < 0 or self.data_offset + off_i + sz_i > self.file_length:
                    raise PbxError(f"Cell chunk {i} range [{self.data_offset + off_i}:{self.data_offset + off_i + sz_i}] out of bounds (file_length={self.file_length})")
                total_comp += sz_i
                if total_comp > max_payload:
                    raise PbxError(f"Total cell-chunk compressed bytes {total_comp} exceed payload length {max_payload}")
                _check_shard(f"Cell chunk {i}", sz_i, int(t_cells["codec"]), raw_len, b - a, v, width)
                total_nnz += v
                if total_nnz > max_entries:
                    raise PbxError(f"Total cell-chunk nnz {total_nnz} exceeds dense matrix size {max_entries}")
            indptr = np.empty(self.n_cells + 1, dtype=np.int64)
            indptr[0] = 0
            indices = np.empty(total_nnz, dtype=np.int32)
            data = np.empty(total_nnz, dtype=np.float32)
            pos = 0
            for a, b, sub_ptr, sub_idx, sub_val in self.iter_cell_chunks():
                nnz = sub_val.size
                indptr[a + 1 : b + 1] = pos + sub_ptr[1:]
                indices[pos : pos + nnz] = sub_idx
                data[pos : pos + nnz] = sub_val
                pos += nnz
            return data, indices, indptr, (self.n_cells, self.n_genes)

        t_genes = c.get("genes")
        if t_genes is None:
            raise PbxError("PBX file lacks deflate-raw gene shards needed for fallback reading")
        starts = t_genes.get("start")
        width = int(t_genes["index_width"])
        codec = int(t_genes["codec"])
        if not starts or int(starts[0]) != 0 or int(starts[-1]) != self.n_genes:
            raise PbxError("Malformed gene-shard starts table")
        n_shards = len(starts) - 1
        for k in ("offset", "size", "raw", "crc", "values"):
            if len(t_genes.get(k, ())) != n_shards:
                raise PbxError(f"Malformed gene-shard {k!r} table length")
        if width not in (2, 4):
            raise PbxError(f"Invalid gene-shard index_width {width}")
        total_nnz = 0
        total_comp = 0
        max_payload = self.file_length - self.data_offset
        for i in range(n_shards):
            a, b = int(starts[i]), int(starts[i + 1])
            if b < a or b > self.n_genes:
                raise PbxError(f"Non-monotonic or OOB gene shard {i}: {a}..{b}")
            v = int(t_genes["values"][i])
            raw_len = int(t_genes["raw"][i])
            if v < 0 or v > MAX_U32 or v > (b - a) * int(self.n_cells):
                raise PbxError(f"Gene shard {i} nnz {v} out of valid bounds")
            off_i, sz_i = int(t_genes["offset"][i]), int(t_genes["size"][i])
            if off_i < 0 or sz_i < 0 or self.data_offset + off_i + sz_i > self.file_length:
                raise PbxError(f"Gene shard {i} range [{self.data_offset + off_i}:{self.data_offset + off_i + sz_i}] out of bounds (file_length={self.file_length})")
            total_comp += sz_i
            if total_comp > max_payload:
                raise PbxError(f"Total gene-shard compressed bytes {total_comp} exceed payload length {max_payload}")
            _check_shard(f"Gene shard {i}", sz_i, codec, raw_len, b - a, v, width)
            total_nnz += v
            if total_nnz > max_entries:
                raise PbxError(f"Total gene-shard nnz {total_nnz} exceeds dense matrix size {max_entries}")
        g_indptr = np.empty(self.n_genes + 1, dtype=np.int64)
        g_indptr[0] = 0
        g_indices = np.empty(total_nnz, dtype=np.int32)
        g_data = np.empty(total_nnz, dtype=np.float32)
        pos = 0
        for i in range(n_shards):
            a, b = int(starts[i]), int(starts[i + 1])
            if b < a or b > self.n_genes:
                raise PbxError(f"Non-monotonic or OOB gene shard {i}: {a}..{b}")
            off, sz = int(t_genes["offset"][i]), int(t_genes["size"][i])
            packed = self._fetch(self.data_offset + off, sz)
            if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t_genes["crc"][i]):
                raise PbxError(f"CRC-32 mismatch on gene shard {i}")
            raw = _decompress(packed, codec, int(t_genes["raw"][i]))
            sizes, idx, vals = _decode_shard(raw, b - a, int(t_genes["values"][i]), width, self._lut)
            if idx.size and (int(idx.min()) < 0 or int(idx.max()) >= self.n_cells):
                raise PbxError(f"Out-of-bounds cell index in gene shard {i}")
            nnz = vals.size
            np.cumsum(sizes, dtype=np.int64, out=g_indptr[a + 1 : b + 1])
            g_indptr[a + 1 : b + 1] += pos
            g_indices[pos : pos + nnz] = idx
            g_data[pos : pos + nnz] = vals
            pos += nnz
        data, indices, indptr = _csc_arrays_to_csr_arrays(g_data, g_indices, g_indptr, self.n_cells, self.n_genes)
        return data, indices, indptr, (self.n_cells, self.n_genes)

    def read_counts_csr(self, *, force_gene_fallback: bool = False):
        """Return full `(n_cells, n_genes)` float32 `scipy.sparse.csr_matrix`."""
        from scipy import sparse
        data, indices, indptr, shape = self.read_counts_csr_arrays(force_gene_fallback=force_gene_fallback)
        return sparse.csr_matrix((data, indices, indptr), shape=shape)

    def to_dict(
        self,
        *,
        load_counts: bool = True,
        force_gene_fallback: bool = False,
        cell_mask: Any = None,
        round_counts: bool = False,
    ) -> dict[str, Any]:
        """Return a plain dict `{data, indices, indptr, shape, X, samples, taxa, taxon_ids, obs, obsm, uns}`."""
        np = _require_numpy()
        data = indices = indptr = X_csr = None
        uns: dict[str, Any] = {"pbx": dict(self.meta)}
        if load_counts:
            # Validate & read count shards BEFORE allocating barcode/gene metadata lists (prevents forged n_cells OOM).
            data, indices, indptr, _ = self.read_counts_csr_arrays(force_gene_fallback=force_gene_fallback)
        elif "cell/barcode" not in self.blocks and self.n_cells > max(1, self.file_length - self.data_offset) * _MAX_EXPANSION[CODEC_ZSTD]:
            raise PbxError(f"Declared n_cells {self.n_cells} impossible for payload size {self.file_length - self.data_offset}")
        mask = _resolve_cell_mask(cell_mask, self.n_cells)
        obs: dict[str, Any] = {}
        obsm: dict[str, Any] = {}
        for col in self.cell_columns:
            if col == "barcode" or _is_held_back_key(col):
                continue
            b = self.blocks[f"cell/{col}"]
            arr = next(iter(self._read_block(b["name"]).values()))
            if "categories" in b:
                cats = np.asarray(b["categories"], dtype=object)
                if arr.size and (int(arr.min()) < 0 or int(arr.max()) >= cats.size):
                    raise PbxError(f"Category code OOB in cell/{col}")
                arr = cats[arr]
            if mask is not None and isinstance(arr, np.ndarray) and arr.shape[0] == self.n_cells:
                arr = arr[mask]
            elif mask is not None and isinstance(arr, list) and len(arr) == self.n_cells:
                arr = [v for v, keep in zip(arr, mask) if keep]
            if isinstance(arr, np.ndarray) and arr.ndim > 1:
                obsm["spatial" if col == "spatial" else f"X_{col}"] = arr
            else:
                obs[col] = arr
        lat = self.latent()
        if lat is not None:
            if mask is not None and isinstance(lat, np.ndarray) and lat.shape[0] == self.n_cells:
                lat = lat[mask]
            obsm["X_latent"] = lat
        taxa = self.gene_names()
        taxon_ids = self.gene_ids()
        barcodes = self.barcodes()
        if mask is not None:
            barcodes = [bc for bc, keep in zip(barcodes, mask) if keep]
        var: dict[str, Any] = {"gene_name": taxa, "gene_id": taxon_ids}
        if "gene/svg" in self.blocks:
            svg = self._read_block("gene/svg")
            var["svg_qval"] = svg["qval"]
            svg_cats = self.blocks["gene/svg"].get("categories")
            var["svg_category"] = np.asarray(svg_cats, dtype=object)[svg["category"]] if svg_cats else svg["category"]
        n_out = len(barcodes)
        if load_counts:
            if mask is not None:
                data, indices, indptr = _slice_csr_rows(data, indices, indptr, mask)
            if round_counts and data.size > 0:
                # Never floor/truncate fractional counts: use np.rint and track rounding loss fraction.
                fin = np.isfinite(data)
                pos_sum = float(data[fin & (data > 0.0)].sum(dtype=np.float64))
                small_sum = float(data[fin & (data > 0.0) & (data <= 0.5)].sum(dtype=np.float64))
                uns["pbx_round_loss_fraction"] = (small_sum / pos_sum) if pos_sum > 0.0 else 0.0
                rounded = data.copy()
                rounded[fin] = np.rint(rounded[fin])
                keep = ~fin | (rounded != 0.0)
                if not bool(keep.all()):
                    row_nnz = np.diff(indptr)
                    row_ids = np.repeat(np.arange(n_out, dtype=np.int64), row_nnz)
                    kept_rows = row_ids[keep]
                    new_indptr = np.empty(n_out + 1, dtype=np.int64)
                    new_indptr[0] = 0
                    np.cumsum(np.bincount(kept_rows, minlength=n_out), dtype=np.int64, out=new_indptr[1:])
                    data = rounded[keep]
                    indices = indices[keep]
                    indptr = new_indptr
                else:
                    data = rounded
            try:
                from scipy import sparse
                X_csr = sparse.csr_matrix((data, indices, indptr), shape=(n_out, self.n_genes))
            except ImportError:
                X_csr = None
        return _sanitize_pbx_dict({
            "X": X_csr,
            "data": data,
            "indices": indices,
            "indptr": indptr,
            "shape": (n_out, self.n_genes),
            "barcodes": barcodes,
            "samples": barcodes,
            "taxa": taxa,
            "taxon_ids": taxon_ids,
            "obs": obs,
            "var": var,
            "obsm": obsm,
            "uns": uns,
        })


def _apply_mask_and_rounding_to_dict(d: dict[str, Any], *, cell_mask: Any = None, round_counts: bool = False) -> dict[str, Any]:
    """Post-process a delegated `panbiota_pbx`/`panbiota_atlas` dict with cell_mask, rint rounding, and sanitization."""
    np = _require_numpy()
    d = _sanitize_pbx_dict(d)
    n_cells, n_genes = int(d["shape"][0]), int(d["shape"][1])
    mask = _resolve_cell_mask(cell_mask, n_cells)
    if mask is not None:
        barcodes = [bc for bc, keep in zip(d["barcodes"], mask) if keep]
        d["barcodes"] = barcodes
        d["samples"] = barcodes
        d["shape"] = (len(barcodes), n_genes)
        for k, v in list(d.get("obs", {}).items()):
            if isinstance(v, np.ndarray) and v.shape[0] == n_cells:
                d["obs"][k] = v[mask]
            elif isinstance(v, list) and len(v) == n_cells:
                d["obs"][k] = [x for x, keep in zip(v, mask) if keep]
        for k, v in list(d.get("obsm", {}).items()):
            if isinstance(v, np.ndarray) and v.shape[0] == n_cells:
                d["obsm"][k] = v[mask]
        if d.get("data") is not None:
            data, indices, indptr = _slice_csr_rows(d["data"], d["indices"], d["indptr"], mask)
            d["data"], d["indices"], d["indptr"] = data, indices, indptr
            try:
                from scipy import sparse
                d["X"] = sparse.csr_matrix((data, indices, indptr), shape=d["shape"])
            except ImportError:
                d["X"] = None
    if round_counts and d.get("data") is not None and d["data"].size > 0:
        data, indices, indptr = d["data"], d["indices"], d["indptr"]
        n_out = int(d["shape"][0])
        fin = np.isfinite(data)
        pos_sum = float(data[fin & (data > 0.0)].sum(dtype=np.float64))
        small_sum = float(data[fin & (data > 0.0) & (data <= 0.5)].sum(dtype=np.float64))
        d.setdefault("uns", {})["pbx_round_loss_fraction"] = (small_sum / pos_sum) if pos_sum > 0.0 else 0.0
        rounded = data.copy()
        rounded[fin] = np.rint(rounded[fin])
        keep = ~fin | (rounded != 0.0)
        if not bool(keep.all()):
            row_nnz = np.diff(indptr)
            row_ids = np.repeat(np.arange(n_out, dtype=np.int64), row_nnz)
            new_indptr = np.empty(n_out + 1, dtype=np.int64)
            new_indptr[0] = 0
            np.cumsum(np.bincount(row_ids[keep], minlength=n_out), dtype=np.int64, out=new_indptr[1:])
            d["data"], d["indices"], d["indptr"] = rounded[keep], indices[keep], new_indptr
        else:
            d["data"] = rounded
        try:
            from scipy import sparse
            d["X"] = sparse.csr_matrix((d["data"], d["indices"], d["indptr"]), shape=d["shape"])
        except ImportError:
            d["X"] = None
    return d


def load_pbx(
    source: Union[str, os.PathLike[str], PbxReader],
    *,
    load_counts: bool = True,
    force_gene_fallback: bool = False,
    cell_mask: Any = None,
    round_counts: bool = False,
) -> dict[str, Any]:
    """Load a `.pbx` file or HTTP(S) Range URL into a LITTORAL sample-by-taxon dict.

    Delegates cleanly to `panbiota_pbx.open_pbx` or `panbiota_atlas.PbxFile` when
    installed (unless `force_gene_fallback=True`), otherwise uses the built-in
    zero-dependency `PbxReader`. Always strips held-back legacy blocks and honors
    optional `cell_mask` and `np.rint` rounding (`round_counts=True`).
    """
    if isinstance(source, PbxReader):
        return source.to_dict(
            load_counts=load_counts,
            force_gene_fallback=force_gene_fallback,
            cell_mask=cell_mask,
            round_counts=round_counts,
        )
    s_path = os.fspath(source)
    if not force_gene_fallback:
        # 1. Preferred contract package: panbiota_pbx
        try:
            import panbiota_pbx  # type: ignore[import-not-found]
            if hasattr(panbiota_pbx, "open_pbx"):
                np = _require_numpy()
                f = panbiota_pbx.open_pbx(s_path)
                X_csr = f.to_csr() if load_counts else None
                barcodes = list(f.barcodes)
                taxa = list(f.gene_names)
                taxon_ids = list(f.gene_ids)
                obs = {k: f.obs[k] for k in f.obs if not _is_held_back_key(str(k))} if hasattr(f, "obs") else {}
                obsm = {k: f.obsm[k] for k in f.obsm if not _is_held_back_key(str(k))} if hasattr(f, "obsm") else {}
                out = {
                    "X": X_csr,
                    "data": np.asarray(X_csr.data, dtype=np.float32) if X_csr is not None else None,
                    "indices": np.asarray(X_csr.indices, dtype=np.int32) if X_csr is not None else None,
                    "indptr": np.asarray(X_csr.indptr, dtype=np.int64) if X_csr is not None else None,
                    "shape": (int(f.n_cells), int(f.n_genes)),
                    "barcodes": barcodes,
                    "samples": barcodes,
                    "taxa": taxa,
                    "taxon_ids": taxon_ids,
                    "obs": obs,
                    "var": {"gene_name": taxa, "gene_id": taxon_ids},
                    "obsm": obsm,
                    "uns": {"pbx": dict(f.meta)},
                }
                return _apply_mask_and_rounding_to_dict(out, cell_mask=cell_mask, round_counts=round_counts)
        except PbxError:
            raise
        except Exception:
            pass
        # 2. Secondary package: panbiota_atlas
        if not s_path.lower().startswith(("http://", "https://")):
            try:
                import panbiota_atlas  # type: ignore[import-not-found]
                if hasattr(panbiota_atlas, "PbxFile"):
                    pf = panbiota_atlas.PbxFile(s_path)
                    if hasattr(pf, "to_dict"):
                        out = pf.to_dict(load_counts=load_counts)
                        if "samples" not in out and "barcodes" in out:
                            out["samples"] = out["barcodes"]
                        if "taxa" not in out and "var" in out:
                            out["taxa"] = out["var"].get("gene_name", [])
                            out["taxon_ids"] = out["var"].get("gene_id", out["taxa"])
                        return _apply_mask_and_rounding_to_dict(out, cell_mask=cell_mask, round_counts=round_counts)
            except PbxError:
                raise
            except Exception:
                pass
    with PbxReader(source) as reader:
        return reader.to_dict(
            load_counts=load_counts,
            force_gene_fallback=force_gene_fallback,
            cell_mask=cell_mask,
            round_counts=round_counts,
        )


def _read_species_tsv(path: Path) -> tuple[str, dict[str, float]]:
    """Read called species abundances from a LITTORAL `species.tsv` (or output directory)."""
    tsv = path / "species.tsv" if path.is_dir() else path
    if not tsv.is_file():
        raise FileNotFoundError(f"Expected species.tsv at {tsv}")
    sample_name = path.name if path.is_dir() else tsv.stem
    if sample_name == "species" and tsv.parent.name:
        sample_name = tsv.parent.name
    counts: dict[str, float] = {}
    with tsv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            if row.get("called", "1") not in ("1", "true", "True"):
                continue
            taxon = (row.get("organism_name") or row.get("species_taxid") or "").strip()
            if not taxon:
                continue
            val = 0.0
            for col in ("estimated_reads", "sequence_abundance", "relative_abundance", "abundance", "count"):
                raw = row.get(col)
                if raw is not None and raw != "":
                    try:
                        v = float(raw)
                    except ValueError:
                        continue
                    if math.isfinite(v) and v > 0.0:
                        val = v
                        break
            if val > 0.0:
                counts[taxon] = counts.get(taxon, 0.0) + val
    return sample_name, counts


def _feature_keys(taxa: Sequence[str], taxon_ids: Sequence[str]) -> list[str]:
    """Build canonical name/ID feature keys (never positional index)."""
    out: list[str] = []
    for i in range(max(len(taxa), len(taxon_ids))):
        nm = str(taxa[i]).strip() if i < len(taxa) else ""
        gid = str(taxon_ids[i]).strip() if i < len(taxon_ids) else ""
        out.append(nm if nm else gid)
    return out


def load_abundance_table(
    source: Union[str, os.PathLike[str], PbxReader, Sequence[Union[str, os.PathLike[str]]]],
    *,
    force_gene_fallback: bool = False,
    cell_mask: Any = None,
    round_counts: bool = False,
) -> dict[str, Any]:
    """Load a normalized CSR sample-by-taxon table from a `.pbx` file/URL, `species.tsv`, or directory list."""
    np = _require_numpy()
    if is_pbx_source(source):
        d = load_pbx(
            source,  # type: ignore[arg-type]
            load_counts=True,
            force_gene_fallback=force_gene_fallback,
            cell_mask=cell_mask,
            round_counts=round_counts,
        )
        taxa = _feature_keys(d["taxa"], d["taxon_ids"])
        return {
            "source_kind": "pbx",
            "samples": list(d["samples"]),
            "taxa": taxa,
            "taxon_ids": list(d["taxon_ids"]),
            "data": d["data"],
            "indices": d["indices"],
            "indptr": d["indptr"],
            "shape": d["shape"],
            "obs": d["obs"],
            "meta": d["uns"].get("pbx", {}),
        }

    if isinstance(source, (str, os.PathLike)):
        paths = [Path(source)]
    else:
        paths = [Path(p) for p in source]  # type: ignore[arg-type]

    sample_names: list[str] = []
    per_sample: list[dict[str, float]] = []
    taxa_set: dict[str, int] = {}
    for p in paths:
        sname, mp = _read_species_tsv(p)
        sample_names.append(sname)
        per_sample.append(mp)
        for tx in mp:
            if tx not in taxa_set:
                taxa_set[tx] = len(taxa_set)
    taxa = list(taxa_set.keys())
    n_s, n_t = len(sample_names), len(taxa)
    nnz = sum(len(mp) for mp in per_sample)
    data = np.empty(nnz, dtype=np.float32)
    indices = np.empty(nnz, dtype=np.int32)
    indptr = np.empty(n_s + 1, dtype=np.int64)
    indptr[0] = 0
    pos = 0
    for i, mp in enumerate(per_sample):
        items = sorted((taxa_set[tx], v) for tx, v in mp.items())
        for j, v in items:
            indices[pos] = j
            data[pos] = v
            pos += 1
        indptr[i + 1] = pos
    return {
        "source_kind": "tsv",
        "samples": sample_names,
        "taxa": taxa,
        "taxon_ids": taxa,
        "data": data,
        "indices": indices,
        "indptr": indptr,
        "shape": (n_s, n_t),
        "obs": {},
        "meta": {},
    }


def _row_dict(data: Any, indices: Any, indptr: Any, row: int) -> dict[int, float]:
    a, b = int(indptr[row]), int(indptr[row + 1])
    out: dict[int, float] = {}
    for k in range(a, b):
        v = float(data[k])
        if math.isfinite(v) and v > 0.0:
            idx = int(indices[k])
            out[idx] = out.get(idx, 0.0) + v
    return out


def _bray_curtis_maps(a: dict[int, float], b: dict[int, float]) -> float:
    sa = sum(a.values())
    sb = sum(b.values())
    if sa <= 0.0 and sb <= 0.0:
        return 0.0
    if sa <= 0.0 or sb <= 0.0:
        return 1.0
    small, big, ss, sb2 = (a, b, sa, sb) if len(a) <= len(b) else (b, a, sb, sa)
    overlap = 0.0
    for k, va in small.items():
        vb = big.get(k)
        if vb is not None:
            pa = va / ss
            pb = vb / sb2
            overlap += pa if pa < pb else pb
    return max(0.0, min(1.0, 1.0 - overlap))


def diversity(
    source: Union[str, os.PathLike[str], PbxReader, Sequence[Union[str, os.PathLike[str]]]],
    *,
    max_beta_samples: int = 256,
    force_gene_fallback: bool = False,
    cell_mask: Any = None,
) -> dict[str, Any]:
    """Compute alpha diversity (richness, Shannon, Simpson, Pielou) and pairwise Bray-Curtis beta diversity.

    Preserves fractional EM counts without truncation and safely ignores missing (`NaN`)
    values on non-count float tables (e.g. proteomics).
    """
    tbl = load_abundance_table(source, force_gene_fallback=force_gene_fallback, cell_mask=cell_mask)
    data, indices, indptr = tbl["data"], tbl["indices"], tbl["indptr"]
    samples, taxa = tbl["samples"], tbl["taxa"]
    n_s, n_t = tbl["shape"]

    np = _require_numpy()
    row_nnz = np.diff(indptr)
    if data.size > 0:
        pos_mask = np.isfinite(data) & (data > 0.0)
        vals64 = data[pos_mask].astype(np.float64, copy=False)
        cols_pos = indices[pos_mask]
        row_ids = np.repeat(np.arange(n_s, dtype=np.int64), row_nnz)[pos_mask]
        rich_arr = np.bincount(row_ids, minlength=n_s)
        tot_arr = np.bincount(row_ids, weights=vals64, minlength=n_s)
        p_arr = vals64 / tot_arr[row_ids]
        shan_arr = np.bincount(row_ids, weights=-p_arr * np.log(p_arr), minlength=n_s)
        simp_arr = np.where(rich_arr > 0, 1.0 - np.bincount(row_ids, weights=p_arr * p_arr, minlength=n_s), 0.0)
        top_val = np.zeros(n_s, dtype=np.float64)
        top_col = np.full(n_s, -1, dtype=np.int32)
        if vals64.size > 0:
            np.maximum.at(top_val, row_ids, vals64)
            is_top = vals64 == top_val[row_ids]
            top_rows = row_ids[is_top][::-1]
            top_cols = cols_pos[is_top][::-1]
            top_col[top_rows] = top_cols
    else:
        rich_arr = np.zeros(n_s, dtype=np.int64)
        tot_arr = np.zeros(n_s, dtype=np.float64)
        shan_arr = np.zeros(n_s, dtype=np.float64)
        simp_arr = np.zeros(n_s, dtype=np.float64)
        top_val = np.zeros(n_s, dtype=np.float64)
        top_col = np.full(n_s, -1, dtype=np.int32)

    alpha_rows: list[dict[str, Any]] = []
    for i in range(n_s):
        richness = int(rich_arr[i])
        total = float(tot_arr[i])
        shannon = float(shan_arr[i])
        simpson = float(simp_arr[i])
        pielou = float(shannon / math.log(richness)) if richness > 1 else (1.0 if richness == 1 else 0.0)
        tc = int(top_col[i])
        top_taxon = taxa[tc] if 0 <= tc < len(taxa) else ""
        top_frac = float(top_val[i] / total) if total > 0.0 else 0.0
        alpha_rows.append({
            "sample": samples[i],
            "richness": richness,
            "total_counts": round(total, 6),
            "shannon": round(shannon, 6),
            "simpson": round(simpson, 6),
            "pielou_evenness": round(pielou, 6),
            "top_taxon": top_taxon,
            "top_fraction": round(top_frac, 6),
        })

    beta: dict[str, Any] = {"computed": False, "n_samples": n_s, "mean_bray_curtis": None, "bray_curtis": None}
    if 2 <= n_s <= max_beta_samples:
        maps = [_row_dict(data, indices, indptr, i) for i in range(n_s)]
        mat: list[list[float]] = [[0.0] * n_s for _ in range(n_s)]
        pair_sum = 0.0
        pair_n = 0
        for i in range(n_s):
            for j in range(i + 1, n_s):
                bc = round(_bray_curtis_maps(maps[i], maps[j]), 6)
                mat[i][j] = bc
                mat[j][i] = bc
                pair_sum += bc
                pair_n += 1
        beta = {
            "computed": True,
            "n_samples": n_s,
            "samples": samples,
            "mean_bray_curtis": round(pair_sum / pair_n, 6) if pair_n else 0.0,
            "bray_curtis": mat,
        }

    mean_shannon = round(sum(r["shannon"] for r in alpha_rows) / n_s, 6) if n_s else 0.0
    mean_richness = round(sum(r["richness"] for r in alpha_rows) / n_s, 6) if n_s else 0.0
    return {
        "source_kind": tbl["source_kind"],
        "n_samples": n_s,
        "n_taxa": n_t,
        "mean_richness": mean_richness,
        "mean_shannon": mean_shannon,
        "alpha": alpha_rows,
        "beta": beta,
    }


def _aggregate_relative_profile(tbl: dict[str, Any]) -> tuple[dict[str, float], int]:
    """Mean relative abundance per taxon matched strictly by feature name/ID (vectorized NumPy)."""
    np = _require_numpy()
    data, indices, indptr = tbl["data"], tbl["indices"], tbl["indptr"]
    taxa = tbl["taxa"]
    n_s, n_t = tbl["shape"]
    if n_s == 0 or n_t == 0 or data.size == 0:
        return {}, 0
    pos_mask = np.isfinite(data) & (data > 0.0)
    if not bool(pos_mask.any()):
        return {}, 0
    vals64 = data[pos_mask].astype(np.float64, copy=False)
    cols_pos = indices[pos_mask]
    row_ids = np.repeat(np.arange(n_s, dtype=np.int64), np.diff(indptr))[pos_mask]
    tot_arr = np.bincount(row_ids, weights=vals64, minlength=n_s)
    valid = int((tot_arr > 0.0).sum())
    if valid == 0:
        return {}, 0
    rel = vals64 / tot_arr[row_ids]
    col_sum = np.bincount(cols_pos, weights=rel, minlength=n_t) / float(valid)
    nz = np.flatnonzero(col_sum > 0.0)
    prof: dict[str, float] = {}
    for j in nz:
        key = taxa[int(j)]
        prof[key] = prof.get(key, 0.0) + float(col_sum[int(j)])
    return prof, valid


def compare(
    source_a: Union[str, os.PathLike[str], PbxReader, Sequence[Union[str, os.PathLike[str]]]],
    source_b: Optional[Union[str, os.PathLike[str], PbxReader, Sequence[Union[str, os.PathLike[str]]]]] = None,
    *,
    top_k: int = 20,
    force_gene_fallback: bool = False,
    cell_mask_a: Any = None,
    cell_mask_b: Any = None,
) -> dict[str, Any]:
    """Compare metagenomic samples within one `.pbx`/TSV cohort or across two `.pbx`/TSV sources by feature name/ID."""
    tbl_a = load_abundance_table(source_a, force_gene_fallback=force_gene_fallback, cell_mask=cell_mask_a)
    if source_b is None:
        div = diversity(source_a, force_gene_fallback=force_gene_fallback, cell_mask=cell_mask_a)
        prof, _ = _aggregate_relative_profile(tbl_a)
        top_taxa = sorted(prof.items(), key=lambda kv: (-kv[1], kv[0]))[: max(1, int(top_k))]
        return {
            "mode": "within_cohort",
            "source_kind": tbl_a["source_kind"],
            "n_samples": tbl_a["shape"][0],
            "n_taxa": tbl_a["shape"][1],
            "mean_richness": div["mean_richness"],
            "mean_shannon": div["mean_shannon"],
            "beta": div["beta"],
            "top_taxa": [{"taxon": tx, "mean_relative_abundance": round(v, 6)} for tx, v in top_taxa],
        }

    tbl_b = load_abundance_table(source_b, force_gene_fallback=force_gene_fallback, cell_mask=cell_mask_b)
    prof_a, valid_a = _aggregate_relative_profile(tbl_a)
    prof_b, valid_b = _aggregate_relative_profile(tbl_b)
    all_taxa = sorted(set(prof_a.keys()) | set(prof_b.keys()))
    shared = sorted(set(prof_a.keys()) & set(prof_b.keys()))
    only_a = sorted(set(prof_a.keys()) - set(prof_b.keys()))
    only_b = sorted(set(prof_b.keys()) - set(prof_a.keys()))
    jaccard = round(len(shared) / len(all_taxa), 6) if all_taxa else 1.0
    overlap = sum(min(prof_a.get(tx, 0.0), prof_b.get(tx, 0.0)) for tx in shared)
    bc = round(max(0.0, min(1.0, 1.0 - overlap)), 6) if (valid_a and valid_b) else (0.0 if (not valid_a and not valid_b) else 1.0)
    diffs = [
        {
            "taxon": tx,
            "rel_a": round(prof_a.get(tx, 0.0), 6),
            "rel_b": round(prof_b.get(tx, 0.0), 6),
            "delta_b_minus_a": round(prof_b.get(tx, 0.0) - prof_a.get(tx, 0.0), 6),
        }
        for tx in all_taxa
    ]
    diffs.sort(key=lambda r: (-abs(r["delta_b_minus_a"]), r["taxon"]))
    return {
        "mode": "two_source",
        "source_a_kind": tbl_a["source_kind"],
        "source_b_kind": tbl_b["source_kind"],
        "n_samples_a": tbl_a["shape"][0],
        "n_samples_b": tbl_b["shape"][0],
        "n_taxa_a": len(prof_a),
        "n_taxa_b": len(prof_b),
        "n_shared_taxa": len(shared),
        "n_only_a": len(only_a),
        "n_only_b": len(only_b),
        "jaccard": jaccard,
        "bray_curtis": bc,
        "top_differential_taxa": diffs[: max(1, int(top_k))],
    }
