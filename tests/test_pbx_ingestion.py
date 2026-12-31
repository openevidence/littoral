"""Self-contained pytest suite for LITTORAL PBX v1 (.pbx) ingestion, diversity, and comparison."""
from __future__ import annotations

import base64
import functools
import http.server
import json
import math
import struct
import threading
import zlib
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import littoral
from littoral._pbx import (
    CODEC_DEFLATE,
    CODEC_NONE,
    ESCAPE,
    HEADER,
    HEADER_LENGTH,
    MAGIC,
    PbxError,
    PbxReader,
    VERSION,
)


def _shuffle(arr: np.ndarray) -> bytes:
    w = arr.dtype.itemsize
    if w == 1:
        return arr.tobytes()
    b = np.frombuffer(arr.tobytes(), dtype=np.uint8).reshape(-1, w)
    return np.ascontiguousarray(b.T).tobytes()


def _compress_deflate_raw(raw: bytes) -> bytes:
    co = zlib.compressobj(level=6, method=zlib.DEFLATED, wbits=-15)
    return co.compress(raw) + co.flush()


def _encode_shard(
    rows: list[list[tuple[int, float]]],
    width: int,
    val_to_code: dict[float, int],
) -> bytes:
    sizes = np.array([len(r) for r in rows], dtype="<u4")
    dt = np.dtype("<u2") if width == 2 else np.dtype("<u4")
    idxs = [idx for r in rows for idx, _ in r]
    vals = [val for r in rows for _, val in r]
    if idxs:
        idx_arr = np.array(idxs, dtype=dt)
        gaps = np.empty_like(idx_arr)
        gaps[0] = idx_arr[0]
        if idx_arr.size > 1:
            gaps[1:] = idx_arr[1:] - idx_arr[:-1]
    else:
        gaps = np.empty(0, dtype=dt)
    codes = np.empty(len(vals), dtype=np.uint8)
    escapes: list[float] = []
    for i, v in enumerate(vals):
        c = val_to_code.get(float(v))
        if c is None:
            codes[i] = ESCAPE
            escapes.append(float(v))
        else:
            codes[i] = c
    esc_bytes = _shuffle(np.array(escapes, dtype="<f4")) if escapes else b""
    return _shuffle(sizes) + _shuffle(gaps) + codes.tobytes() + esc_bytes


def _write_synthetic_pbx(
    path: Path,
    matrix: np.ndarray,
    samples: list[str],
    taxa: list[str],
    taxon_ids: list[str] | None = None,
    sample_groups: list[str] | None = None,
    meta: dict[str, Any] | None = None,
    cell_chunk_codec: int = CODEC_NONE,
) -> Path:
    """Write a complete, CRC-32-verified PBX1 v1 binary file with both cell chunks and deflate-raw gene shards."""
    mat = np.asarray(matrix, dtype=np.float32)
    n_cells, n_genes = mat.shape
    assert len(samples) == n_cells and len(taxa) == n_genes
    tids = taxon_ids if taxon_ids is not None else [f"taxid:{1000 + j}" for j in range(n_genes)]

    # Build value dictionary leaving one float32 out to exercise ESCAPE path!
    uniq_vals = sorted({float(v) for v in mat[mat > 0.0]})
    dict_vals = uniq_vals[:-1] if len(uniq_vals) > 2 else uniq_vals
    dict_vals = dict_vals[:255]
    val_to_code = {v: i for i, v in enumerate(dict_vals)}
    dict_b64 = base64.b64encode(np.array(dict_vals, dtype="<f4").tobytes()).decode("ascii")

    data_buf = bytearray()
    blocks: list[dict[str, Any]] = []

    def add_utf8_block(name: str, values: list[str]) -> None:
        raw = "\n".join(values).encode("utf-8") if values else b""
        packed = _compress_deflate_raw(raw)
        off = len(data_buf)
        data_buf.extend(packed)
        blocks.append({
            "name": name,
            "offset": off,
            "size": len(packed),
            "raw": len(raw),
            "codec": CODEC_DEFLATE,
            "crc": zlib.crc32(packed) & 0xFFFFFFFF,
            "arrays": [{"name": name, "dtype": "utf8", "shape": [len(values)], "at": 0, "bytes": len(raw)}],
        })

    add_utf8_block("cell/barcode", samples)
    add_utf8_block("gene/name", taxa)
    add_utf8_block("gene/id", tids)

    if sample_groups is not None:
        cats = sorted(set(sample_groups))
        cat_idx = {c: i for i, c in enumerate(cats)}
        codes = np.array([cat_idx[g] for g in sample_groups], dtype="|u1")
        raw = codes.tobytes()
        packed = _compress_deflate_raw(raw)
        off = len(data_buf)
        data_buf.extend(packed)
        blocks.append({
            "name": "cell/cohort",
            "offset": off,
            "size": len(packed),
            "raw": len(raw),
            "codec": CODEC_DEFLATE,
            "crc": zlib.crc32(packed) & 0xFFFFFFFF,
            "categories": cats,
            "arrays": [{"name": "cohort", "dtype": "u8", "shape": [n_cells], "at": 0, "bytes": len(raw)}],
        })

    # Add numeric per-sample metadata block (host_fraction)
    host_frac = np.linspace(0.05, 0.90, n_cells, dtype="<f4")
    raw_hf = _shuffle(host_frac)
    packed_hf = _compress_deflate_raw(raw_hf)
    off_hf = len(data_buf)
    data_buf.extend(packed_hf)
    blocks.append({
        "name": "cell/host_fraction",
        "offset": off_hf,
        "size": len(packed_hf),
        "raw": len(raw_hf),
        "codec": CODEC_DEFLATE,
        "crc": zlib.crc32(packed_hf) & 0xFFFFFFFF,
        "arrays": [{"name": "host_fraction", "dtype": "f32", "filter": "shuffle", "shape": [n_cells], "at": 0, "bytes": len(raw_hf)}],
    })

    # Cell chunks (split into 2 chunks)
    c_mid = max(1, n_cells // 2)
    c_starts = [0, c_mid, n_cells] if c_mid < n_cells else [0, n_cells]
    c_width = 2 if n_genes <= 65535 else 4
    c_offs, c_sizes, c_raws, c_crcs, c_vals = [], [], [], [], []
    for i in range(len(c_starts) - 1):
        a, b = c_starts[i], c_starts[i + 1]
        rows = [[(j, float(mat[r, j])) for j in range(n_genes) if math.isnan(float(mat[r, j])) or mat[r, j] > 0.0] for r in range(a, b)]
        raw = _encode_shard(rows, c_width, val_to_code)
        packed = _compress_deflate_raw(raw) if cell_chunk_codec == CODEC_DEFLATE else raw
        c_offs.append(len(data_buf))
        data_buf.extend(packed)
        c_sizes.append(len(packed))
        c_raws.append(len(raw))
        c_crcs.append(zlib.crc32(packed) & 0xFFFFFFFF)
        c_vals.append(sum(len(r) for r in rows))

    # Deflate-raw gene shards (split into 2 shards)
    g_mid = max(1, n_genes // 2)
    g_starts = [0, g_mid, n_genes] if g_mid < n_genes else [0, n_genes]
    g_width = 2 if n_cells <= 65535 else 4
    g_offs, g_sizes, g_raws, g_crcs, g_vals = [], [], [], [], []
    for i in range(len(g_starts) - 1):
        a, b = g_starts[i], g_starts[i + 1]
        cols = [[(r, float(mat[r, g])) for r in range(n_cells) if math.isnan(float(mat[r, g])) or mat[r, g] > 0.0] for g in range(a, b)]
        raw = _encode_shard(cols, g_width, val_to_code)
        packed = _compress_deflate_raw(raw)
        g_offs.append(len(data_buf))
        data_buf.extend(packed)
        g_sizes.append(len(packed))
        g_raws.append(len(raw))
        g_crcs.append(zlib.crc32(packed) & 0xFFFFFFFF)
        g_vals.append(sum(len(c) for c in cols))

    directory = {
        "meta": meta or {"dataset": "synthetic_mngs", "assay": "shotgun_metagenomics"},
        "blocks": blocks,
        "counts": {
            "dictionary": dict_b64,
            "cells": {
                "start": c_starts, "offset": c_offs, "size": c_sizes, "raw": c_raws,
                "crc": c_crcs, "values": c_vals, "index_width": c_width, "codec": cell_chunk_codec,
            },
            "genes": {
                "start": g_starts, "offset": g_offs, "size": g_sizes, "raw": g_raws,
                "crc": g_crcs, "values": g_vals, "index_width": g_width, "codec": CODEC_DEFLATE,
            },
        },
    }
    dir_raw = json.dumps(directory, separators=(",", ":")).encode("utf-8")
    dir_packed = _compress_deflate_raw(dir_raw)
    dir_offset = HEADER_LENGTH
    data_offset = dir_offset + len(dir_packed)
    file_length = data_offset + len(data_buf)
    front_length = min(file_length, data_offset)
    dir_crc = zlib.crc32(dir_packed) & 0xFFFFFFFF

    hdr_no_crc = struct.pack(
        "<8sHHIQIIIIIIQI",
        MAGIC, VERSION, HEADER_LENGTH, 0,
        n_cells, n_genes,
        dir_offset, len(dir_packed), len(dir_raw), dir_crc,
        data_offset, file_length, front_length,
    )
    hdr_crc = zlib.crc32(hdr_no_crc) & 0xFFFFFFFF
    header = HEADER.pack(
        MAGIC, VERSION, HEADER_LENGTH, 0,
        n_cells, n_genes,
        dir_offset, len(dir_packed), len(dir_raw), dir_crc,
        data_offset, file_length, front_length, hdr_crc,
    )
    path.write_bytes(header + dir_packed + bytes(data_buf))
    return path


def _dense_from_csr(d: dict[str, Any]) -> np.ndarray:
    n_s, n_t = d["shape"]
    out = np.zeros((n_s, n_t), dtype=np.float32)
    data, indices, indptr = d["data"], d["indices"], d["indptr"]
    for i in range(n_s):
        for k in range(int(indptr[i]), int(indptr[i + 1])):
            out[i, int(indices[k])] = data[k]
    return out


def test_pbx_roundtrip_bit_exact_and_metadata(tmp_path: Path) -> None:
    mat = np.array([
        [120.0, 0.0, 30.0, 0.0, 12.5],
        [0.0, 80.0, 80.0, 40.0, 0.0],
        [50.0, 50.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0],
    ], dtype=np.float32)
    samples = ["CSF_01", "CSF_02", "BAL_01", "NEG_CTRL"]
    taxa = [
        "Streptococcus pneumoniae",
        "Klebsiella pneumoniae",
        "Escherichia coli",
        "Pseudomonas aeruginosa",
        "Staphylococcus aureus",
    ]
    groups = ["csf", "csf", "bal", "negative"]
    pbx_path = _write_synthetic_pbx(
        tmp_path / "cohort.pbx", mat, samples, taxa, sample_groups=groups, cell_chunk_codec=CODEC_DEFLATE
    )

    assert littoral.is_pbx_source(pbx_path)
    assert not littoral.is_pbx_source(tmp_path / "species.tsv")

    d_cell = littoral.load_pbx(pbx_path, force_gene_fallback=False)
    d_gene = littoral.load_pbx(pbx_path, force_gene_fallback=True)
    np.testing.assert_array_equal(_dense_from_csr(d_cell), mat)
    np.testing.assert_array_equal(_dense_from_csr(d_gene), mat)
    assert d_cell["samples"] == samples
    assert d_cell["taxa"] == taxa
    assert list(d_cell["obs"]["cohort"]) == groups
    assert d_cell["obs"]["host_fraction"].shape == (4,)
    assert d_cell["uns"]["pbx"]["assay"] == "shotgun_metagenomics"


def test_pbx_diversity_compare_and_tsv_interop(tmp_path: Path) -> None:
    mat = np.array([
        [50.0, 50.0, 0.0],
        [100.0, 0.0, 0.0],
        [0.0, 0.0, 100.0],
    ], dtype=np.float32)
    taxa = ["Escherichia coli", "Klebsiella pneumoniae", "Candida albicans"]
    pbx_path = _write_synthetic_pbx(tmp_path / "mngs.pbx", mat, ["S1", "S2", "S3"], taxa)

    div = littoral.diversity(pbx_path)
    assert div["source_kind"] == "pbx"
    assert div["n_samples"] == 3 and div["n_taxa"] == 3
    # S1 is 50/50 -> Shannon == ln(2), Simpson == 0.5, Pielou == 1.0
    assert div["alpha"][0]["richness"] == 2
    assert math.isclose(div["alpha"][0]["shannon"], math.log(2.0), rel_tol=1e-5)
    assert math.isclose(div["alpha"][0]["simpson"], 0.5, rel_tol=1e-5)
    assert math.isclose(div["alpha"][0]["pielou_evenness"], 1.0, rel_tol=1e-5)
    # S2 vs S3 are completely disjoint -> Bray-Curtis == 1.0; S1 vs S2 share 0.5 -> Bray-Curtis == 0.5
    bc = div["beta"]["bray_curtis"]
    assert math.isclose(bc[0][1], 0.5, abs_tol=1e-6)
    assert math.isclose(bc[1][2], 1.0, abs_tol=1e-6)

    # Cross-format comparison: .pbx vs standard LITTORAL species.tsv!
    out_dir = tmp_path / "lit_out"
    out_dir.mkdir()
    (out_dir / "species.tsv").write_text(
        "species_taxid\torganism_name\tcalled\tsequence_abundance\testimated_reads\n"
        "562\tEscherichia coli\t1\t0.5\t500\n"
        "573\tKlebsiella pneumoniae\t1\t0.5\t500\n",
        encoding="utf-8",
    )
    cmp_res = littoral.compare(pbx_path, out_dir)
    assert cmp_res["mode"] == "two_source"
    assert cmp_res["source_a_kind"] == "pbx" and cmp_res["source_b_kind"] == "tsv"
    assert cmp_res["n_shared_taxa"] == 2
    assert cmp_res["n_only_a"] == 1 and cmp_res["n_only_b"] == 0
    assert math.isclose(cmp_res["jaccard"], 2.0 / 3.0, abs_tol=1e-5)


def test_pbx_cli_diversity_and_compare_roundtrip(tmp_path: Path) -> None:
    from littoral.cli import main as cli_main

    taxa = ["E. coli", "S. aureus", "P. aeruginosa"]
    p1 = _write_synthetic_pbx(tmp_path / "a.pbx", np.array([[80.0, 20.0, 0.0]], dtype=np.float32), ["A1"], taxa)
    p2 = _write_synthetic_pbx(tmp_path / "b.pbx", np.array([[20.0, 20.0, 60.0]], dtype=np.float32), ["B1"], taxa)

    div_json = tmp_path / "div.json"
    div_tsv = tmp_path / "alpha.tsv"
    rc1 = cli_main(["diversity", "--input", str(p1), "--out", str(div_json), "--tsv", str(div_tsv)])
    assert rc1 == 0
    dj = json.loads(div_json.read_text(encoding="utf-8"))
    assert dj["n_samples"] == 1 and dj["alpha"][0]["richness"] == 2
    assert "A1\t2\t" in div_tsv.read_text(encoding="utf-8")

    cmp_json = tmp_path / "cmp.json"
    rc2 = cli_main(["compare", "--input", str(p1), "--other", str(p2), "--out", str(cmp_json), "--top-k", "3"])
    assert rc2 == 0
    cj = json.loads(cmp_json.read_text(encoding="utf-8"))
    assert cj["mode"] == "two_source"
    # Overlap = min(0.8,0.2) + min(0.2,0.2) = 0.4 -> Bray-Curtis = 0.6
    assert math.isclose(cj["bray_curtis"], 0.6, abs_tol=1e-6)


def test_pbx_http_range_streaming(tmp_path: Path) -> None:
    mat = np.array([[10.0, 0.0], [0.0, 25.5]], dtype=np.float32)
    pbx = _write_synthetic_pbx(tmp_path / "remote.pbx", mat, ["R1", "R2"], ["TaxA", "TaxB"])

    class RangeHandler(http.server.SimpleHTTPRequestHandler):
        def do_GET(self) -> None:
            rng = self.headers.get("Range")
            raw = pbx.read_bytes()
            if rng and rng.startswith("bytes="):
                a_s, b_s = rng[6:].split("-", 1)
                a = int(a_s)
                b = min(len(raw) - 1, int(b_s)) if b_s else len(raw) - 1
                chunk = raw[a : b + 1]
                self.send_response(206)
                self.send_header("Content-Range", f"bytes {a}-{b}/{len(raw)}")
                self.send_header("Content-Length", str(len(chunk)))
                self.end_headers()
                self.wfile.write(chunk)
            else:
                self.send_response(200)
                self.send_header("Content-Length", str(len(raw)))
                self.end_headers()
                self.wfile.write(raw)

        def log_message(self, *_: Any) -> None:
            pass

    handler = functools.partial(RangeHandler, directory=str(tmp_path))
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    port = srv.server_address[1]
    th = threading.Thread(target=srv.serve_forever, daemon=True)
    th.start()
    try:
        url = f"http://127.0.0.1:{port}/remote.pbx"
        assert littoral.is_pbx_source(url)
        d = littoral.load_pbx(url)
        np.testing.assert_array_equal(_dense_from_csr(d), mat)
    finally:
        srv.shutdown()
        srv.server_close()


def test_pbx_corrupt_and_truncated_errors(tmp_path: Path) -> None:
    mat = np.array([[5.0, 2.0], [1.0, 0.0]], dtype=np.float32)
    good = _write_synthetic_pbx(tmp_path / "good.pbx", mat, ["C1", "C2"], ["T1", "T2"])
    raw = bytearray(good.read_bytes())

    # 1. Bad magic
    p_magic = tmp_path / "bad_magic.pbx"
    p_magic.write_bytes(b"NOPE0000" + bytes(raw[8:]))
    with pytest.raises(PbxError, match="Not a PBX"):
        littoral.load_pbx(p_magic)

    # 2. Header CRC-32 corruption
    p_hcrc = tmp_path / "bad_hcrc.pbx"
    b1 = bytearray(raw)
    b1[63] ^= 0xFF
    p_hcrc.write_bytes(bytes(b1))
    with pytest.raises(PbxError, match="header CRC-32"):
        littoral.load_pbx(p_hcrc)

    # 3. Directory CRC-32 corruption
    p_dcrc = tmp_path / "bad_dcrc.pbx"
    b2 = bytearray(raw)
    b2[HEADER_LENGTH + 2] ^= 0xFF
    p_dcrc.write_bytes(bytes(b2))
    with pytest.raises(PbxError, match="directory CRC-32"):
        littoral.load_pbx(p_dcrc)

    # 4. Truncated file
    p_trunc = tmp_path / "trunc.pbx"
    p_trunc.write_bytes(bytes(raw[:-10]))
    with pytest.raises(PbxError):
        littoral.load_pbx(p_trunc)

    # 5. Block / shard CRC corruption
    p_bcrc = tmp_path / "bad_bcrc.pbx"
    b3 = bytearray(raw)
    b3[-1] ^= 0xFF
    p_bcrc.write_bytes(bytes(b3))
    with pytest.raises(PbxError, match="CRC-32"):
        with PbxReader(p_bcrc) as r:
            r.read_counts_csr_arrays(force_gene_fallback=True)


def test_pbx_strips_all_7_held_back_legacy_blocks(tmp_path: Path) -> None:
    """PBX v1 reader contract: NEVER expose the 7 held-back legacy blocks, rheon_* sources, or meta['flow']."""
    from littoral._pbx import CODEC_DEFLATE, HEADER, HEADER_LENGTH, HELD_BACK_BLOCKS, MAGIC, VERSION, PbxReader

    p_base = tmp_path / "base.pbx"
    mat = np.array([[10.0, 5.0], [3.0, 7.0]], dtype=np.float32)
    _write_synthetic_pbx(p_base, mat, ["S1", "S2"], ["TaxA", "TaxB"])

    # Rebuild with all 7 held-back legacy blocks + a rheon_ source block + meta["flow"]!
    with PbxReader(p_base) as r:
        directory = json.loads(json.dumps(r.directory))
        old_data = p_base.read_bytes()[r.data_offset :]

    directory["meta"]["flow"] = {"velocity": [1.0, 2.0]}
    directory["meta"]["tools"] = {"vernier": "1.0", "rheon": "0.1"}
    extra_blobs = bytearray(old_data)
    dummy_raw = np.array([1.0, 2.0], dtype="<f4").tobytes()
    dummy_z = zlib.compress(dummy_raw, 6)[2:-4]
    dummy_crc = zlib.crc32(dummy_z) & 0xFFFFFFFF

    for blk_name in sorted(HELD_BACK_BLOCKS):
        off = len(extra_blobs)
        extra_blobs.extend(dummy_z)
        directory["blocks"].append({
            "name": blk_name,
            "offset": off,
            "size": len(dummy_z),
            "raw": len(dummy_raw),
            "codec": CODEC_DEFLATE,
            "crc": dummy_crc,
            "arrays": [{"name": blk_name.split("/")[-1], "dtype": "f32", "shape": [2], "at": 0, "bytes": len(dummy_raw)}],
        })
    # Also add a custom rheon_* source block!
    off_r = len(extra_blobs)
    extra_blobs.extend(dummy_z)
    directory["blocks"].append({
        "name": "cell/custom_traj",
        "source": "rheon_v0",
        "offset": off_r,
        "size": len(dummy_z),
        "raw": len(dummy_raw),
        "codec": CODEC_DEFLATE,
        "crc": dummy_crc,
        "arrays": [{"name": "custom_traj", "dtype": "f32", "shape": [2], "at": 0, "bytes": len(dummy_raw)}],
    })

    dir_raw = json.dumps(directory, separators=(",", ":")).encode("utf-8")
    dir_z = zlib.compress(dir_raw, 6)[2:-4]
    dir_off = HEADER_LENGTH
    data_off = dir_off + len(dir_z)
    file_len = data_off + len(extra_blobs)
    hdr_no_crc = struct.pack(
        "<8sHHIQIIIIIIQI",
        MAGIC, VERSION, 0, 0, 2, 2,
        dir_off, len(dir_z), len(dir_raw), zlib.crc32(dir_z) & 0xFFFFFFFF,
        data_off, file_len, data_off,
    )
    hdr = hdr_no_crc + struct.pack("<I", zlib.crc32(hdr_no_crc) & 0xFFFFFFFF)
    p_leg = tmp_path / "legacy_7blocks.pbx"
    p_leg.write_bytes(hdr + dir_z + bytes(extra_blobs))

    with PbxReader(p_leg) as r:
        for blk_name in HELD_BACK_BLOCKS:
            assert blk_name not in r.blocks, f"Held-back legacy block {blk_name} leaked!"
        assert "cell/custom_traj" not in r.blocks, "rheon_* source block leaked!"
        assert "flow" not in r.meta, "meta['flow'] leaked!"
        with pytest.raises(KeyError):
            r.cell_column("pseudotime")
        d = r.to_dict()
        for k in ("pseudotime", "flow", "branch", "fates", "fate_entropy", "cyclic_phase", "growth_rate", "custom_traj"):
            assert k not in d["obs"], f"Held-back obs key {k} leaked!"
            assert k not in d["obsm"] and f"X_{k}" not in d["obsm"], f"Held-back obsm key {k} leaked!"
        assert "flow" not in d["uns"]["pbx"]
        assert "rheon" not in d["uns"]["pbx"].get("tools", {})
        assert d["uns"]["pbx"].get("tools", {}).get("vernier") == "1.0"


def test_pbx_uint32_overflow_oob_and_http_truncated_eof_raise_pbx_error(tmp_path: Path) -> None:
    """Strict uint32/int32 header overflow, OOB directory/block/index, and HTTP truncated-EOF all raise PbxError."""
    from littoral._pbx import HEADER, HEADER_LENGTH, MAGIC, VERSION, PbxError, PbxReader

    p_ok = tmp_path / "ok.pbx"
    _write_synthetic_pbx(p_ok, np.array([[5.0, 1.0], [2.0, 3.0]], dtype=np.float32), ["S1", "S2"], ["T1", "T2"])
    raw_ok = bytearray(p_ok.read_bytes())

    def _repack_header(mut_fields: dict[int, int]) -> Path:
        h = list(HEADER.unpack(bytes(raw_ok[:HEADER_LENGTH])))
        for idx, val in mut_fields.items():
            h[idx] = val
        no_crc = struct.pack("<8sHHIQIIIIIIQI", *h[:13])
        crc = zlib.crc32(no_crc) & 0xFFFFFFFF
        out = tmp_path / f"bad_{'_'.join(f'{k}_{v}' for k, v in mut_fields.items())}.pbx"
        out.write_bytes(no_crc + struct.pack("<I", crc) + bytes(raw_ok[HEADER_LENGTH:]))
        return out

    # 1. n_cells > MAX_I32 (0x80000005 hostile uint32 pin)
    with pytest.raises(PbxError):
        PbxReader(_repack_header({4: 0x80000005}))
    # 2. n_genes > MAX_I32
    with pytest.raises(PbxError):
        PbxReader(_repack_header({5: 0x80000001}))
    # 3. dir_offset + dir_length > data_offset (uint32 overflow / OOB)
    with pytest.raises(PbxError):
        PbxReader(_repack_header({6: 0xFFFFFFF0, 7: 64}))
    # 4. data_offset > file_length
    with pytest.raises(PbxError):
        PbxReader(_repack_header({10: 0xFFFFFFF0}))
    # 5. HTTP truncated-EOF on Range read wraps cleanly into PbxError
    class _TruncatingHandler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            self.send_response(206)
            self.send_header("Content-Length", "100")
            self.end_headers()
            self.wfile.write(bytes(raw_ok[:20]))  # truncated mid-header!
        def log_message(self, *args):
            pass

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _TruncatingHandler)
    port = srv.server_address[1]
    th = threading.Thread(target=srv.serve_forever, daemon=True)
    th.start()
    try:
        with pytest.raises(PbxError):
            littoral.load_pbx(f"http://127.0.0.1:{port}/trunc.pbx")
    finally:
        srv.shutdown()
        srv.server_close()


def test_pbx_fractional_em_nan_feature_name_matching_and_cell_mask(tmp_path: Path) -> None:
    """Verify fractional EM counts preserved, NaN proteomics safe, name-based alignment, and cell_mask honored."""
    # 1. Fractional EM counts (never floor/astype(int)!) + NaN missing entry in float proteomics
    mat_a = np.array([
        [1.999, 0.35, 12.75],
        [4.50,  np.nan, 2.25],
        [9.00,  1.00, 0.00],
    ], dtype=np.float32)
    taxa_a = ["Escherichia coli", "Klebsiella pneumoniae", "Staphylococcus aureus"]
    samples = ["S0", "S1", "S2"]
    p_a = tmp_path / "frac_nan_a.pbx"
    _write_synthetic_pbx(p_a, mat_a, samples, taxa_a)

    # Permuted taxon column order -> MUST align by feature name (exact 0.0 Bray-Curtis & 1.0 Jaccard!)
    perm = [2, 0, 1]
    p_b = tmp_path / "frac_nan_b_perm.pbx"
    _write_synthetic_pbx(p_b, mat_a[:, perm], samples, [taxa_a[j] for j in perm])

    def _to_dense(d: dict) -> np.ndarray:
        if d["X"] is not None:
            return d["X"].toarray()
        arr = np.zeros(d["shape"], dtype=np.float32)
        indptr, indices, data = d["indptr"], d["indices"], d["data"]
        for r in range(d["shape"][0]):
            a, b = int(indptr[r]), int(indptr[r + 1])
            arr[r, indices[a:b]] = data[a:b]
        return arr

    da = littoral.load_pbx(p_a)
    # Fractional EM count 1.999 preserved exact (NOT floored to 1.0!) and NaN preserved!
    dense_a = _to_dense(da)
    assert abs(float(dense_a[0, 0]) - 1.999) < 1e-5
    assert abs(float(dense_a[0, 1]) - 0.35) < 1e-5
    assert math.isnan(float(dense_a[1, 1]))

    # Explicit np.rint rounding rounds 1.999 -> 2.0 (NOT floor 1.0!) and reports loss fraction
    da_rnd = littoral.load_pbx(p_a, round_counts=True)
    dense_r = _to_dense(da_rnd)
    assert float(dense_r[0, 0]) == 2.0
    assert float(dense_r[0, 1]) == 0.0
    assert float(dense_r[0, 2]) == 13.0
    assert 0.0 < float(da_rnd["uns"]["pbx_round_loss_fraction"]) < 0.05

    # Diversity handles NaN cleanly (zero NaN Shannon/Simpson/Bray-Curtis!)
    div = littoral.diversity(p_a)
    for row in div["alpha"]:
        assert math.isfinite(row["shannon"]) and math.isfinite(row["simpson"])
    assert div["alpha"][1]["richness"] == 2  # NaN ignored, 4.50 and 2.25 counted!

    # Name-based comparison across permuted taxon order -> exact Bray-Curtis == 0.0, Jaccard == 1.0!
    cmp = littoral.compare(p_a, p_b)
    assert cmp["bray_curtis"] == 0.0
    assert cmp["jaccard"] == 1.0

    # cell_mask: boolean array AND packed-bit manifest dict!
    mask_bool = np.array([True, False, True], dtype=bool)
    dm1 = littoral.load_pbx(p_a, cell_mask=mask_bool)
    assert dm1["shape"] == (2, 3)
    assert dm1["samples"] == ["S0", "S2"]

    mask_path = tmp_path / "passed.bin"
    mask_path.write_bytes(np.packbits(mask_bool, bitorder="big").tobytes())
    dm2 = littoral.load_pbx(p_a, cell_mask={"uri": str(mask_path), "offset": 0, "kept": 2})
    assert dm2["shape"] == (2, 3)
    assert dm2["samples"] == ["S0", "S2"]
    assert np.array_equal(dm1["data"], dm2["data"], equal_nan=True)
    div_m = littoral.diversity(p_a, cell_mask=mask_bool)
    assert div_m["n_samples"] == 2


def test_pbx_hostile_total_nnz_raises_pbx_error_not_memory_error(tmp_path: Path) -> None:
    """Hostile directory declaring huge chunk values=[10**14] with valid CRCs must raise PbxError, never MemoryError."""
    samples = ["s0", "s1"]
    taxa = ["t0", "t1"]
    mat = np.array([[1.0, 0.0], [0.0, 2.0]], dtype=np.float32)
    base_pbx = tmp_path / "base.pbx"
    _write_synthetic_pbx(base_pbx, mat, samples, taxa)

    hdr_s = struct.Struct('<8sHHIQIIIIIIQII')
    raw_bytes = bytearray(base_pbx.read_bytes())
    h = list(hdr_s.unpack_from(raw_bytes, 0))
    dir_off, dir_len, dir_raw = int(h[6]), int(h[7]), int(h[8])
    directory = json.loads(zlib.decompress(bytes(raw_bytes[dir_off : dir_off + dir_len]), -15).decode("utf-8"))

    def _repack_with_dir(d_obj: dict, name: str) -> Path:
        d_raw = json.dumps(d_obj, separators=(",", ":")).encode("utf-8")
        c_obj = zlib.compressobj(level=6, wbits=-15)
        d_cmp = c_obj.compress(d_raw) + c_obj.flush()
        body = bytes(raw_bytes[int(h[10]) :])
        new_data_off = HEADER_LENGTH + len(d_cmp)
        out = bytearray(new_data_off + len(body))
        out[HEADER_LENGTH:new_data_off] = d_cmp
        out[new_data_off:] = body
        nh = list(h)
        nh[6] = HEADER_LENGTH
        nh[7] = len(d_cmp)
        nh[8] = len(d_raw)
        nh[9] = zlib.crc32(d_cmp) & 0xFFFFFFFF
        nh[10] = new_data_off
        nh[11] = len(out)
        nh[12] = new_data_off
        nh[13] = 0
        packed = hdr_s.pack(*nh)
        nh[13] = zlib.crc32(packed[: HEADER_LENGTH - 4]) & 0xFFFFFFFF
        hdr_s.pack_into(out, 0, *nh)
        p = tmp_path / name
        p.write_bytes(bytes(out))
        return p

    # Cell-chunk path: 10**14 declared values with valid header & directory CRCs -> PbxError!
    d_cell = json.loads(json.dumps(directory))
    d_cell["counts"]["cells"]["values"] = [10**14]
    p_cell = _repack_with_dir(d_cell, "hostile_cell_nnz.pbx")
    with PbxReader(p_cell) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr_arrays(force_gene_fallback=False)

    # Gene-shard fallback path: 10**14 declared values with valid header & directory CRCs -> PbxError!
    d_gene = json.loads(json.dumps(directory))
    d_gene["counts"]["genes"]["values"] = [10**14]
    p_gene = _repack_with_dir(d_gene, "hostile_gene_nnz.pbx")
    with PbxReader(p_gene) as r:
        with pytest.raises(PbxError):
            r.read_counts_csr_arrays(force_gene_fallback=True)


def test_pbx_deflate_bomb_prealloc_dos_rejected(tmp_path: Path):
    """Crafted <=2 KB .pbx claiming raw_size > 1032x comp_size / nnz=10^9 rejects in <50 ms before allocating."""
    import time
    from littoral._pbx import _decompress, CODEC_DEFLATE

    c_obj = zlib.compressobj(level=9, wbits=-15)
    tiny = c_obj.compress(b"A" * 64) + c_obj.flush()
    t0 = time.monotonic()
    with pytest.raises(PbxError, match=r"impossible|1032x"):
        _decompress(tiny, CODEC_DEFLATE, 1 << 30)
    assert (time.monotonic() - t0) < 0.05

    # Full <=2 KB .pbx file with large matrix dims so nnz=10^9 passes n_cells*n_genes yet violates RFC-1951 1032x bound
    samples = ["s0", "s1"]
    taxa = ["g0", "g1"]
    mat = np.array([[1.0, 0.0], [0.0, 2.0]], dtype=np.float32)
    base_pbx = tmp_path / "base_bomb.pbx"
    _write_synthetic_pbx(base_pbx, mat, samples, taxa)
    hdr_s = struct.Struct("<8sHHIQIIIIIIQII")
    raw_bytes = bytearray(base_pbx.read_bytes())
    h = list(hdr_s.unpack_from(raw_bytes, 0))
    dir_off, dir_len = int(h[6]), int(h[7])
    directory = json.loads(zlib.decompress(bytes(raw_bytes[dir_off : dir_off + dir_len]), -15).decode("utf-8"))
    for k_tab in ("cells", "genes"):
        directory["counts"][k_tab]["codec"] = CODEC_DEFLATE
        directory["counts"][k_tab]["start"] = [0, 100000]
        directory["counts"][k_tab]["offset"] = [0]
        directory["counts"][k_tab]["crc"] = [0]
        directory["counts"][k_tab]["values"] = [10**9]
        directory["counts"][k_tab]["size"] = [len(tiny)]
        directory["counts"][k_tab]["raw"] = [4 * 100000 + 3 * 10**9]
    d_raw = json.dumps(directory, separators=(",", ":")).encode("utf-8")
    co = zlib.compressobj(level=6, wbits=-15)
    d_cmp = co.compress(d_raw) + co.flush()
    body = bytes(raw_bytes[int(h[10]) :])
    new_data_off = HEADER_LENGTH + len(d_cmp)
    out = bytearray(new_data_off + len(body))
    out[HEADER_LENGTH:new_data_off] = d_cmp
    out[new_data_off:] = body
    nh = list(h)
    nh[4] = 100000  # n_cells
    nh[5] = 100000  # n_genes
    nh[6] = HEADER_LENGTH
    nh[7] = len(d_cmp)
    nh[8] = len(d_raw)
    nh[9] = zlib.crc32(d_cmp) & 0xFFFFFFFF
    nh[10] = new_data_off
    nh[11] = len(out)
    nh[12] = new_data_off
    nh[13] = 0
    nh[13] = zlib.crc32(hdr_s.pack(*nh)[: HEADER_LENGTH - 4]) & 0xFFFFFFFF
    hdr_s.pack_into(out, 0, *nh)
    bomb_p = tmp_path / "bomb_1kb.pbx"
    bomb_p.write_bytes(bytes(out))
    assert bomb_p.stat().st_size <= 2048
    t1 = time.monotonic()
    with PbxReader(bomb_p) as r:
        with pytest.raises(PbxError, match=r"impossible|1032x"):
            r.read_counts_csr_arrays(force_gene_fallback=False)
        with pytest.raises(PbxError, match=r"impossible|1032x"):
            r.read_counts_csr_arrays(force_gene_fallback=True)
    assert (time.monotonic() - t1) < 0.05
