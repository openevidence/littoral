"""Differential tests for the streaming reader and native worker team."""
from __future__ import annotations

import gzip
import os
import random
import shutil
import struct
import subprocess
import sys
import zlib
from pathlib import Path

import pytest

import littoral


@pytest.fixture(scope="module")
def probe(tmp_path_factory: pytest.TempPathFactory) -> Path:
    root = tmp_path_factory.mktemp("stream")
    compiler = os.environ.get("CXX") or shutil.which("c++") or "g++"
    include = Path(littoral.__file__).resolve().parent / "_native"
    prefix = Path(os.environ.get("CONDA_PREFIX", sys.prefix))
    target = root / "stream_probe"
    subprocess.run(
        [compiler, "-std=c++20", "-O2", "-pthread", "-ffp-contract=off",
         "-Wall", "-Wextra", "-Werror", "-I", str(include),
         "-I", str(prefix / "include"), str(Path(__file__).with_name("stream_probe.cpp")),
         "-L", str(prefix / "lib"), "-lz", "-o", str(target)],
        check=True,
    )
    return target


def test_record_work(probe: Path) -> None:
    subprocess.run([str(probe)], check=True, timeout=60)


def _stored(raw: bytes) -> bytes:
    # Byte-aligned, stored DEFLATE blocks and explicit empty flush markers.
    # This fixture has deterministic boundaries across compressor versions.
    out = bytearray(b"\x1f\x8b\x08\x00" + bytes(6))
    for pos in range(0, len(raw), 32768):
        block = raw[pos:pos + 32768]
        out.extend(struct.pack("<BHH", 0, len(block), 65535 ^ len(block)))
        out.extend(block)
        out.extend(b"\x00\x00\x00\xff\xff")
    out.extend(struct.pack("<BHHII", 1, 0, 65535, zlib.crc32(raw), len(raw)))
    return bytes(out)


def test_gzip_transport(tmp_path: Path, probe: Path) -> None:
    rng = random.Random(48761)
    letters = bytes(x & 63 for x in rng.randbytes(1 << 20))
    raw = b"@" + letters[:-1] + letters[-32768:] + letters[::-1]
    path = tmp_path / "records.gz"

    def run(stream: bytes, expected: bytes | None, chunk: int = 8191,
            cache_limit: int | None = None) -> int:
        path.write_bytes(stream)
        args = [str(probe), str(path), str(chunk)]
        if cache_limit is not None:
            args.append(str(cache_limit))
        p = subprocess.run(args, capture_output=True, timeout=60)
        if expected is None:
            assert p.returncode == 2, p.stderr
            return 0
        assert p.returncode == 0, p.stderr
        assert p.stdout == expected
        return int(p.stderr)

    stored = _stored(raw)
    # Check actual direct transport, not only a correct serial fallback.
    if sys.byteorder == "little":
        assert run(stored, raw, 7) == len(raw)
    else:
        assert run(stored, raw, 7) == 0
    # Span more than two aligned input blocks and reuse both slots under
    # a simulated tight file-cache limit. The fallback must work as well.
    extended = raw * 4
    large = _stored(extended)
    assert run(large, extended, cache_limit=1) == (len(extended) if sys.byteorder == "little" else 0)
    run(large + stored, extended + raw, cache_limit=1)
    run(large[:-2], None, cache_limit=1)
    run(gzip.compress(b""), b"")
    run(gzip.compress(raw), raw, 32767)
    run(stored + gzip.compress(b"") + stored, raw + raw)
    run(stored + gzip.compress(letters)[:-2], None)
    for mode in (zlib.Z_SYNC_FLUSH, zlib.Z_BLOCK, zlib.Z_FULL_FLUSH):
        encoder = zlib.compressobj(wbits=31)
        stream = bytearray()
        for i in range(0, len(raw), 65536):
            # The prefix can borrow from prior history after a flush.
            stream.extend(encoder.compress(raw[i:i + 65536]))
            stream.extend(encoder.flush(mode))
        stream.extend(encoder.flush())
        run(bytes(stream), raw, 32771)
    # An interval too large for a worker must be replayed, not dropped.
    long_run = raw + bytes(12 << 20) + raw
    run(gzip.compress(long_run), long_run)
    for cut in (1, 8, 4097):
        run(stored[:-cut], None)
    for i in (-8, -4):
        damaged = bytearray(stored)
        damaged[i] ^= 1
        run(bytes(damaged), None)


def test_cache_tracks_native_dependencies(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    from littoral import _backend

    native = tmp_path / "source"
    shutil.copytree(_backend.NATIVE_DIR, native)
    monkeypatch.setattr(_backend, "NATIVE_DIR", native)
    monkeypatch.setattr(_backend, "ZLIB_NG_DIR", native / "zlib_ng")
    before = _backend._source_digest()
    header = native / "new_dependency.hpp"
    header.write_bytes(b"#pragma once\n")
    added = _backend._source_digest()
    assert added != before
    header.write_bytes(b"#pragma once\nusing Count = unsigned;\n")
    assert _backend._source_digest() not in (before, added)
    header.unlink()
    assert _backend._source_digest() == before


@pytest.mark.skipif(sys.platform != "linux" or not shutil.which("g++"),
                    reason="requires a Linux GCC sanitizer toolchain")
def test_work_buffer_alignment(tmp_path: Path) -> None:
    # Sanitized stack frames can differ from optimized ones. Exercise the
    # very same mixed scalar/vector and page-replay controls in both.
    compiler = shutil.which("g++")
    assert compiler is not None
    flags = [compiler, "-std=c++20", "-O1", "-g", "-ffp-contract=off", "-pthread",
             "-fsanitize=address,undefined", "-fno-sanitize-recover=all",
             "-fno-omit-frame-pointer", "-no-pie"]
    target = tmp_path / "sanitized"
    supported = subprocess.run([*flags, "-x", "c++", "-", "-o", str(target)],
                               input=b"int main() {}", capture_output=True)
    if supported.returncode or subprocess.run([str(target)], capture_output=True).returncode:
        pytest.skip("the GCC sanitizer runtime is not installed or virtual memory is capped")
    include = Path(littoral.__file__).resolve().parent / "_native"
    prefix = Path(os.environ.get("CONDA_PREFIX", sys.prefix))
    source = Path(__file__).with_name("stream_probe.cpp")
    subprocess.run([*flags, "-I", str(include), "-I", str(prefix / "include"),
                    str(source), "-L", str(prefix / "lib"), "-lz", "-o", str(target)],
                   check=True)
    subprocess.run([str(target)], check=True, timeout=60)
