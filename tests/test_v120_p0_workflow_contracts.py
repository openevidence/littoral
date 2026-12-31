"""Contracts of the everyday workflows around a profile: standard report formats, extracted
read files, thread defaults, per-read output on many threads, gzip input at scale, cohorts,
and building an index from GTDB, NCBI or a folder of genomes."""
from __future__ import annotations

import base64
import csv
import gzip
import hashlib
import json
import os
import random
import shutil
import struct
import subprocess
import sys
import time
import tracemalloc
import zlib
from pathlib import Path
from types import SimpleNamespace

import pytest

import littoral



def _rc(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def _mutate(rng: random.Random, s: str, p: float) -> str:
    return "".join(rng.choice("ACGT") if rng.random() < p else c for c in s)


def _cli(*args: object, ok: int = 0, env: dict | None = None, stdin: bytes | None = None) -> subprocess.CompletedProcess:
    p = subprocess.run([str(littoral.get_binary()), *map(str, args)], capture_output=True, input=stdin,
                       env=dict(os.environ, **(env or {})), timeout=600)
    assert p.returncode == ok, (p.returncode, args, p.stderr.decode()[-2000:])
    return p


def _table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _records(path: Path) -> list[str]:
    lines = gzip.decompress(path.read_bytes()).decode().split("\n")[:-1]
    k = 4 if lines and lines[0].startswith("@") else 2
    assert len(lines) % k == 0
    return ["\n".join(lines[i:i + k]) for i in range(0, len(lines), k)]


def _digests(od: Path, skip: tuple[str, ...] = ("summary.json",)) -> dict[str, str]:
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(od.iterdir()) if p.name not in skip}


@pytest.fixture(scope="module")
def world(tmp_path_factory: pytest.TempPathFactory) -> SimpleNamespace:
    """Three families of two genera of one or two species, a host, and one genus-level stranger."""
    root = tmp_path_factory.mktemp("world")
    rng = random.Random(1201)
    seq = lambda n: "".join(rng.choices("ACGT", k=n))  # noqa: E731
    host = seq(300_000)
    genomes: dict[str, str] = {}
    gtdb, man = [], ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    tax = ["taxid\tparent_taxid\trank\tname", "1\t1\tno rank\troot", "9\t1\tno rank\tcellular organisms",
           "2\t9\tsuperkingdom\tBacteria", "1224\t2\tphylum\tPseudomonadota", "1236\t1224\tclass\tGammaproteobacteria",
           "91347\t1236\torder\tEnterobacterales"]
    (root / "fna" / "nested").mkdir(parents=True)
    for f in range(3):
        fam = 5000 + f
        tax.append(f"{fam}\t91347\tfamily\tFamily{f}")
        for g in range(2):
            gen = 6000 + 10 * f + g
            tax.append(f"{gen}\t{fam}\tgenus\tGenus{f}{g}")
            base = seq(120_000)
            for sp in range(1 + (g == 0)):
                st = 7000 + 100 * f + 10 * g + sp
                tax.append(f"{st}\t{gen}\tspecies\tGenus{f}{g} species{sp}")
                acc = f"GCF_{st:09d}.1"
                genomes[acc] = _mutate(rng, base, 0.09) if sp else base
                path = root / "fna" / ("nested" if g else "") / f"{acc}_ASM{st}v1_genomic.fna.gz"
                path.write_bytes(gzip.compress(f">NZ_{st}.1 Genus{f}{g} species{sp} strain T{st}, complete genome\n{genomes[acc]}\n".encode(), 1))
                man.append(f"{acc}\t{path}\t{st}\t{st}\t{gen}\t{fam}\tbacteria\t{len(genomes[acc])}\tGenus{f}{g} species{sp}")
                gtdb.append(f"RS_{acc}\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;"
                            f"f__Family{f};g__Genus{f}{g};s__Genus{f}{g} species{sp}")
    for name, text in (("tax.tsv", tax), ("man.tsv", man), ("gtdb.tsv", gtdb)):
        (root / name).write_text("\n".join(text) + "\n")
    (root / "host.fa").write_text(f">chr1\n{host}\n")
    idx = root / "db.lit"
    _cli("build", "--manifest", root / "man.tsv", "--taxonomy", root / "tax.tsv", "--host", root / "host.fa", "--out", idx)
    sources = {"host": host, "stranger": _mutate(rng, genomes["GCF_000007110.1"], 0.075), **genomes}

    def reads(name: str, mix: dict[str, float], n: int, seed: int, paired: bool = True, fasta: bool = False,
              compress: bool = True) -> list[Path]:
        r = random.Random(seed)
        out: list[list[str]] = [[], []]
        for i in range(n):
            kind = r.choices(list(mix), weights=list(mix.values()))[0]
            if kind == "junk":
                frag = "".join(r.choices("ACGT", k=320))
            elif kind == "simple":
                frag = "AC" * 160
            else:
                p = r.randrange(len(sources[kind]) - 320)
                frag = sources[kind][p:p + 320]
                frag = _rc(frag) if r.random() < 0.5 else frag
            for m, s in enumerate((frag[:150], _rc(frag)[:150])):
                q = "".join(r.choices("F:,#", weights=[90, 6, 3, 1], k=150))
                head = f"{name}.{i}:{kind} {m + 1}:N:0"
                out[m].append(f">{head}\n{s}\n" if fasta else f"@{head}\n{s}\n+\n{q}\n")
        paths = []
        for m in range(1 + paired):
            p = root / f"{name}_{m + 1}.{'fa' if fasta else 'fq'}{'.gz' if compress else ''}"
            text = "".join(out[m]).encode()
            p.write_bytes(gzip.compress(text, 6) if compress else text)
            paths.append(p)
        return paths

    mix = {"GCF_000007000.1": 5, "GCF_000007001.1": 2, "GCF_000007210.1": 3, "stranger": 4, "host": 6, "junk": 3, "simple": 0.5}
    return SimpleNamespace(root=root, idx=idx, reads=reads, mix=mix, genomes=genomes, sample=reads("mix", mix, 24_000, 5))


# ---- standard formats -------------------------------------------------------------------------

def _kreport(path: Path) -> list[SimpleNamespace]:
    rows, stack = [], []
    for line in path.read_text().splitlines():
        pct, clade, own, code, taxid, name = line.split("\t")
        depth = (len(name) - len(name.lstrip(" "))) // 2
        row = SimpleNamespace(pct=float(pct), clade=int(clade), own=int(own), code=code, taxid=int(taxid), name=name.strip(), depth=depth, children=[])
        if code != "U":
            del stack[depth:]
            assert len(stack) == depth, line
            if stack:
                stack[-1].children.append(row)
            stack.append(row)
        rows.append(row)
    return rows


def test_standard_profiles_agree_with_the_called_taxonomy(world: SimpleNamespace, tmp_path: Path) -> None:
    r1, r2 = world.sample
    summary = littoral.profile(world.idx, r1, tmp_path, r2=r2, formats=["kreport", "mpa", "cami"])
    tax = {int(t["taxid"]): t for t in _table(tmp_path / "taxonomy.tsv")}
    called = {i for i, t in tax.items() if t["called"] == "1"}
    assert {7000, 7001, 7210} <= called and 6011 in called and 7110 not in called, "a genus-level call is part of the sample"

    # Parents and lineages make taxonomy.tsv a complete tree on its own; older columns do not move.
    assert list(next(iter(tax.values()))) == ["rank", "taxid", "name", "called", "sequence_abundance", "taxonomic_abundance",
                                              "estimated_reads", "estimated_ani", "q_value", "parent_taxid", "lineage"]
    for i, t in tax.items():
        parent = int(t["parent_taxid"])
        assert (parent in tax) if t["rank"] != "domain" else parent == 1
        prefix = tax[parent]["lineage"] + ";" if parent != 1 else ""
        assert t["lineage"] == prefix + t["rank"][0] + "__" + t["name"], i
    assert tax[7000]["lineage"] == ("d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;"
                                    "f__Family0;g__Genus00;s__Genus00 species0")

    # Kraken report: whole reads, exact sums, one line per called taxon.
    rows = _kreport(tmp_path / "report.kreport")
    assert [rows[0].code, rows[1].code, rows[0].taxid, rows[1].taxid] == ["U", "R", 0, 1]
    assert rows[0].clade + rows[1].clade == summary["n_reads_input"] == 24_000
    assert rows[0].clade >= summary["n_reads_host"] + summary["n_reads_low_complexity"]
    for row in rows:
        assert row.code in "URDPCOFGS" and row.pct == pytest.approx(100 * row.clade / 24_000, abs=0.0051)
        assert row.code == "U" or row.clade == row.own + sum(c.clade for c in row.children)
        if row.code not in "UR":
            assert row.name == tax[row.taxid]["name"] and tax[row.taxid]["rank"][0].upper() == row.code
    assert {r.taxid for r in rows[2:]} == {i for i in called if tax[i]["rank"] != "strain"}
    own = {r.taxid: r.own for r in rows}
    for i in (7000, 7001, 7210):
        assert abs(own[i] - float(tax[i]["estimated_reads"])) <= 1.0
    assert own[6011] > 0, "reads resolved to a genus stay at that genus"

    # MetaPhlAn-style table: full clade names, percent of genome copies, parents hold their children.
    mpa = dict(line.split("\t") for line in (tmp_path / "profile.mpa").read_text().splitlines() if not line.startswith("#"))
    share = {k: float(v) for k, v in mpa.items()}
    assert {k: v for k, v in share.items() if "|" not in k} == {"d__Bacteria": pytest.approx(100.0)}
    assert "d__Bacteria|p__Pseudomonadota|c__Gammaproteobacteria|o__Enterobacterales|f__Family0|g__Genus00|s__Genus00_species0" in share
    for clade, x in share.items():
        kids = [v for k, v in share.items() if k.startswith(clade + "|") and k.count("|") == clade.count("|") + 1]
        assert not kids or sum(kids) <= x + 1e-4
    assert len(share) == len(rows) - 2

    # CAMI profile: every position of a path is a rank, and it ends in the taxon itself.
    lines = (tmp_path / "profile.cami").read_text().splitlines()
    assert lines[0] == "@SampleID:mix_1" and lines[1] == "@Version:0.9.1"
    ranks = lines[2].removeprefix("@Ranks:").split("|")
    assert ranks == ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]
    assert lines[3].split("\t") == ["@@TAXID", "RANK", "TAXPATH", "TAXPATHSN", "PERCENTAGE"]
    by_rank: dict[str, float] = {}
    for line in lines[4:]:
        taxid, rank, path, names, pct = line.split("\t")
        assert path.split("|")[-1] == taxid and len(path.split("|")) == ranks.index(rank) + 1 == len(names.split("|"))
        by_rank[rank] = by_rank.get(rank, 0.0) + float(pct)
    assert by_rank["superkingdom"] == pytest.approx(100.0, abs=1e-4) and by_rank["species"] < by_rank["genus"] <= 100.0001
    assert len(lines) - 4 == len(share)

    _cli("profile", "--index", world.idx, "--r1", r1, "--out-dir", tmp_path / "bad", "--format", "kreport,biom", ok=2)
    empty = tmp_path / "e.fq"
    empty.write_text("")
    littoral.profile(world.idx, empty, tmp_path / "none", formats="all")
    assert [r.clade for r in _kreport(tmp_path / "none" / "report.kreport")] == [0, 0]


# ---- extracted reads --------------------------------------------------------------------------

def test_extracted_reads_keep_pairs_and_format(world: SimpleNamespace, tmp_path: Path) -> None:
    pe = world.sample
    fa = world.reads("fa", world.mix, 2_000, 6, fasta=True)
    cases = {
        "pe": (pe, ["unclassified_R1.fastq.gz", "unclassified_R2.fastq.gz"]),
        "se": (pe[:1], ["unclassified.fastq.gz"]),
        "pe_fa": (fa, ["unclassified_R1.fasta.gz", "unclassified_R2.fasta.gz"]),
        "se_fa": (fa[:1], ["unclassified.fasta.gz"]),
    }
    for name, (paths, expected) in cases.items():
        od = tmp_path / name
        s = littoral.profile(world.idx, paths[0], od, r2=paths[1] if len(paths) == 2 else None, emit_unclassified=True, emit_reads=True)
        assert sorted(p.name for p in od.iterdir() if p.suffix == ".gz") == expected
        unclassified = [r["read_id"] for r in _table(od / "reads.tsv") if r["status"] == "unclassified"]
        assert len(unclassified) > 100
        for m, f in enumerate(expected):
            source = {r.split("\n")[0]: r for r in _records(paths[m])}
            got = _records(od / f)
            assert all(source[r.split("\n")[0]] == r for r in got), "records are copied unchanged"
            assert [r.split("\n")[0][1:].replace(f" {m + 1}:N", " 1:N") for r in got] == unclassified, "same reads, same order"
        assert s["n_reads_input"] == len(_table(od / "reads.tsv"))


def test_nonhost_reads_are_complete_and_free_of_host(world: SimpleNamespace, tmp_path: Path) -> None:
    mix = {"host": 90, "GCF_000007000.1": 6, "GCF_000007210.1": 4}
    paths = world.reads("clinical", mix, 20_000, 7)
    littoral.profile(world.idx, paths[0], tmp_path / "pe", r2=paths[1], emit_nonhost=True, emit_reads=True)
    names = [[r.split(":")[1].split(" ")[0] for r in _records(tmp_path / "pe" / f"nonhost_R{m}.fastq.gz")] for m in (1, 2)]
    assert names[0] == names[1]
    truth = [r.split(":")[1].split(" ")[0] for r in _records(paths[0])]
    microbial = len(truth) - truth.count("host")
    assert names[0].count("host") < 0.001 * truth.count("host")
    assert len(names[0]) - names[0].count("host") >= 0.99 * microbial
    littoral.profile(world.idx, paths[0], tmp_path / "se", emit_nonhost=True)
    assert (tmp_path / "se" / "nonhost.fastq.gz").exists()
    # Without a host filter every read would pass for host-free.
    bare = tmp_path / "bare.lit"
    _cli("build", "--manifest", world.root / "man.tsv", "--taxonomy", world.root / "tax.tsv", "--out", bare)
    p = _cli("profile", "--index", bare, "--r1", paths[0], "--out-dir", tmp_path / "x", "--emit-nonhost", ok=2)
    assert b"--host" in p.stderr


# ---- threads ----------------------------------------------------------------------------------

def test_thread_count_follows_the_scheduler_unless_given(world: SimpleNamespace, tmp_path: Path) -> None:
    base = ["profile", "--index", world.idx, "--r1", world.sample[0], "--out-dir"]
    threads = lambda od: json.loads((od / "summary.json").read_text())["threads"]  # noqa: E731
    openmp = os.environ.get("LITTORAL_NO_OPENMP") != "1" and sys.platform != "darwin"
    clean = {k: v for k, v in os.environ.items() if k not in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT")}
    subprocess.run([str(littoral.get_binary()), *map(str, base), str(tmp_path / "env")],
                   check=True, env={**clean, "OMP_NUM_THREADS": "5"})
    assert threads(tmp_path / "env") == (5 if openmp else 1)
    subprocess.run([str(littoral.get_binary()), *map(str, base), str(tmp_path / "given"), "--threads", "3"],
                   check=True, env={**clean, "OMP_NUM_THREADS": "5"})
    assert threads(tmp_path / "given") == 3
    subprocess.run([str(littoral.get_binary()), *map(str, base), str(tmp_path / "free")], check=True, env=clean)
    usable = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else 1
    assert threads(tmp_path / "free") == (min(1024, usable) if openmp else 1)
    assert _digests(tmp_path / "env") == _digests(tmp_path / "given") == _digests(tmp_path / "free")


def test_every_output_is_identical_for_any_thread_count_and_index_mode(world: SimpleNamespace, tmp_path: Path) -> None:
    r1, r2 = world.sample
    expected = None
    for threads in (1, 2, 4, 7, 16, 60):
        for mode in ("mmap", "stream"):
            od = tmp_path / f"{threads}{mode}"
            littoral.profile(world.idx, r1, od, r2=r2, threads=threads, index_mode=mode, formats="all",
                             emit_reads=True, emit_unclassified=True, emit_nonhost=True)
            got = _digests(od)
            assert len(got) == 12
            expected = expected or got
            assert got == expected, (threads, mode)


# ---- gzip input at scale ----------------------------------------------------------------------

@pytest.fixture(scope="module")
def probe(tmp_path_factory: pytest.TempPathFactory) -> Path:
    target = tmp_path_factory.mktemp("probe") / "stream_probe"
    prefix = Path(os.environ.get("CONDA_PREFIX", sys.prefix))
    subprocess.run([os.environ.get("CXX") or shutil.which("c++") or "g++", "-std=c++20", "-O2", "-pthread", "-ffp-contract=off",
                    "-I", str(Path(littoral.__file__).resolve().parent / "_native"), "-I", str(prefix / "include"),
                    str(Path(__file__).with_name("stream_probe.cpp")), "-L", str(prefix / "lib"), "-lz", "-o", str(target)], check=True)
    return target


def _bgzf(data: bytes) -> bytes:
    out = bytearray()
    for i in range(0, len(data), 65280):
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        part = data[i:i + 65280]
        body = c.compress(part) + c.flush()
        out += b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(body) + 25) + body
        out += struct.pack("<II", zlib.crc32(part), len(part))
    return bytes(out) + bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


@pytest.mark.skipif(sys.byteorder != "little", reason="split decoding is little-endian only")
def test_real_world_gzip_files_are_decoded_in_parallel(tmp_path: Path, probe: Path) -> None:
    """Isolate reads with binned qualities (over 2 MiB of text per 256 KiB), concatenated lanes and
    BGZF must all be split, not handed to one thread."""
    rng = random.Random(11)
    genome = "".join(rng.choices("ACGT", k=8_000))
    text = "".join(f"@A00:1:H:1:{i}\n{genome[p:p + 150]}\n+\n{'F' * 150}\n"
                   for i, p in enumerate(rng.randrange(7_850) for _ in range(60_000))).encode()
    member = gzip.compress(text, 6)
    assert len(text) / len(member) > 9
    path = tmp_path / "x.gz"
    for name, data, want in (("isolate", member, text), ("lanes", member + gzip.compress(text, 4), text + text), ("bgzf", _bgzf(text), text)):
        path.write_bytes(data)
        p = subprocess.run([str(probe), str(path), str(1 << 20)], capture_output=True, check=True)
        assert p.stdout == want, name
        assert int(p.stderr) == len(want), f"{name}: only {int(p.stderr)} of {len(want)} bytes were decoded in parallel"
    # A damaged trailer of an inner member is an error, never silently skipped.
    broken = bytearray(member + member)
    broken[len(member) - 6] ^= 1
    path.write_bytes(broken)
    assert subprocess.run([str(probe), str(path), "65536"], capture_output=True).returncode == 2


# ---- cohorts and lanes ------------------------------------------------------------------------

def test_cohort_outputs_equal_separate_runs(world: SimpleNamespace, tmp_path: Path) -> None:
    samples = [{"sample_id": "mix", "r1": world.sample[0], "r2": world.sample[1]},
               {"sample_id": "single", "r1": world.sample[1]},
               {"sample_id": "fasta", "r1": world.reads("cf", world.mix, 1_500, 21, fasta=True)[0]},
               {"sample_id": "null", "r1": world.reads("cn", {"junk": 1}, 2_000, 22)[0]}]
    for k in range(5):
        p = world.reads(f"c{k}", {**world.mix, "GCF_000007010.1": k, "host": 3 * k}, 3_000 + 1_500 * k, 30 + k)
        samples.append({"sample_id": f"s{k}", "r1": p[0], "r2": p[1], **({"out_dir": tmp_path / "elsewhere"} if k == 2 else {})})
    options = dict(formats="all", emit_reads=True, emit_unclassified=True, emit_nonhost=True)
    alone = {}
    for s in samples:
        od = tmp_path / "alone" / s["sample_id"]
        summary = littoral.profile(world.idx, s["r1"], od, r2=s.get("r2"), threads=2, **options)
        alone[s["sample_id"]] = (_digests(od), summary["n_reads_input"], summary["n_called_species"])
    for mode, threads in (("mmap", 3), ("stream", 3), ("mmap", 16), ("stream", 16)):
        out = tmp_path / f"{mode}{threads}"
        got = littoral.profile_cohort(world.idx, samples, out, threads=threads, index_mode=mode, **options)
        assert list(got) == list(alone)
        for s in samples:
            od = Path(s.get("out_dir", out / s["sample_id"]))
            assert (_digests(od), got[s["sample_id"]]["n_reads_input"], got[s["sample_id"]]["n_called_species"]) == alone[s["sample_id"]], (mode, s)


def test_cohort_table_and_failures(world: SimpleNamespace, tmp_path: Path) -> None:
    r1, r2 = world.sample
    table = tmp_path / "samples.tsv"
    table.write_text(f"# comment\nA\t{r1}\t{r2}\nB\t{r1}\t.\t{tmp_path / 'b_here'}\nC\t{tmp_path / 'absent.fq'}\n")
    p = _cli("profile", "--index", world.idx, "--samples", table, "--out-dir", tmp_path / "o", ok=2)
    assert b"absent.fq" in p.stderr, "a bad sample is reported"
    assert (tmp_path / "o" / "A" / "summary.json").exists() and (tmp_path / "b_here" / "summary.json").exists(), "and the others are finished"
    assert json.loads((tmp_path / "b_here" / "summary.json").read_text())["n_reads_input"] == 24_000
    for text in (f"A\t{r1}\nA\t{r2}\n", f"../A\t{r1}\n", "A\n", "sample_id\tr1\n", f"A\t{r1}\t\tx\nB\t{r2}\t\tx/\n"):
        table.write_text(text)
        _cli("profile", "--index", world.idx, "--samples", table, "--out-dir", tmp_path / "p", ok=2)
    assert not (tmp_path / "p").exists()


def test_lanes_equal_the_concatenated_sample(world: SimpleNamespace, tmp_path: Path) -> None:
    whole = [_records(p) for p in world.sample]
    lanes: list[list[Path]] = [[], []]
    for m, records in enumerate(whole):
        for k, (a, b) in enumerate(((0, 9_000), (9_000, 9_001), (9_001, 24_000))):
            p = tmp_path / f"L{k}_{m}.fq.gz"
            p.write_bytes(gzip.compress(("\n".join(records[a:b]) + ("" if k == 0 else "\n")).encode()))
            lanes[m].append(p)
    options = dict(emit_reads=True, emit_unclassified=True, emit_nonhost=True, formats=("kreport", "mpa"))
    littoral.profile(world.idx, world.sample[0], tmp_path / "one", r2=world.sample[1], **options)
    for threads in (1, 4, 12):
        littoral.profile(world.idx, lanes[0], tmp_path / f"many{threads}", r2=lanes[1], threads=threads, **options)
        assert _digests(tmp_path / f"many{threads}") == _digests(tmp_path / "one")
    _cli("profile", "--index", world.idx, "--r1", f"{lanes[0][0]},{lanes[0][1]}", "--r2", lanes[1][0], "--out-dir", tmp_path / "x", ok=2)
    # Mates are matched lane by lane, not only in total.
    _cli("profile", "--index", world.idx, "--r1", f"{lanes[0][0]},{lanes[0][1]}", "--r2", f"{lanes[1][1]},{lanes[1][0]}", "--out-dir", tmp_path / "y", ok=2)
    comma = tmp_path / "a,b.fq.gz"
    shutil.copy(lanes[0][0], comma)
    assert littoral.profile(world.idx, comma, tmp_path / "comma")["n_reads_input"] == 9_000


# ---- building an index ------------------------------------------------------------------------

def _names(od: Path) -> dict[str, tuple[str, str]]:
    return {t["organism_name"]: (t["called"], t["estimated_reads"]) for t in _table(od / "species.tsv")}


def test_gtdb_lineages_and_a_folder_of_genomes_are_enough(world: SimpleNamespace, tmp_path: Path) -> None:
    r1, r2 = world.sample
    lines = (world.root / "gtdb.tsv").read_text().splitlines()
    halves = [tmp_path / "bac120.tsv", tmp_path / "ar53.tsv.gz"]
    halves[0].write_text("\n".join(lines[:4]) + "\nGB_GCA_999999999.1\td__Bacteria;p__X;c__X;o__X;f__X;g__X;s__X y\n")
    halves[1].write_bytes(gzip.compress(("\n".join(lines[4:]) + "\n").encode()))
    idx = littoral.build_index(genomes_dir=world.root / "fna", gtdb_taxonomy=halves, host=world.root / "host.fa", out=tmp_path / "g.lit")
    again = littoral.build_index(genomes_dir=world.root / "fna", gtdb_taxonomy=world.root / "gtdb.tsv", host=world.root / "host.fa",
                                 out=tmp_path / "h.lit", threads=1)
    assert idx.read_bytes() == again.read_bytes(), "taxids depend on the lineages alone"
    littoral.profile(world.idx, r1, tmp_path / "ref", r2=r2)
    littoral.profile(idx, r1, tmp_path / "gtdb", r2=r2, formats="mpa")
    assert _names(tmp_path / "gtdb") == _names(tmp_path / "ref"), "genome sizes were counted, and the calls are the same"
    drop = lambda od: [{k: v for k, v in t.items() if k != "species_taxid"} for t in _table(od / "strains.tsv")]  # noqa: E731
    assert drop(tmp_path / "gtdb") == drop(tmp_path / "ref")
    taxids = {t["name"]: int(t["taxid"]) for t in _table(tmp_path / "gtdb" / "taxonomy.tsv")}
    assert all(2**52 <= t < 2**53 for t in taxids.values()) and len(set(taxids.values())) == len(taxids)
    want = {t["lineage"] for t in _table(tmp_path / "ref" / "taxonomy.tsv")}
    assert {t["lineage"] for t in _table(tmp_path / "gtdb" / "taxonomy.tsv")} == want

    # A novel genome without a species name is a species of its own.
    blank = tmp_path / "blank.tsv"
    blank.write_text("\n".join(ln.split("s__")[0] + "s__" if "7210" in ln else ln for ln in lines) + "\n")
    littoral.profile(littoral.build_index(genomes_dir=world.root / "fna", gtdb_taxonomy=blank, out=tmp_path / "b.lit"), r1, tmp_path / "blank", r2=r2)
    assert _names(tmp_path / "blank")["Genus21 sp. GCF_000007210.1"][0] == "1"
    # A genome that the taxonomy does not know is an error that names it.
    blank.write_text("\n".join(lines[1:]) + "\n")
    p = _cli("build", "--genomes-dir", world.root / "fna", "--gtdb-taxonomy", blank, "--out", tmp_path / "n.lit", ok=2)
    assert b"GCF_000007000.1" in p.stderr and not (tmp_path / "n.lit").exists()


def test_ncbi_taxdump_places_genomes(world: SimpleNamespace, tmp_path: Path) -> None:
    r1, r2 = world.sample
    dump = tmp_path / "taxdump"
    dump.mkdir()
    nodes, names = [], []
    for t in _table(world.root / "tax.tsv"):
        nodes.append(f"{t['taxid']}\t|\t{t['parent_taxid']}\t|\t{t['rank']}\t|\tXX\t|\t0\t|")
        names += [f"{t['taxid']}\t|\t{t['name']}\t|\t\t|\tscientific name\t|", f"{t['taxid']}\t|\tcalled {t['taxid']}\t|\t\t|\tsynonym\t|"]
    nodes += ["88001\t|\t7000\t|\tstrain\t|\tXX\t|\t0\t|", "2759\t|\t9\t|\tsuperkingdom\t|\tXX\t|\t0\t|"]
    names += ["88001\t|\tGenus00 species0 strain T7000\t|\t\t|\tscientific name\t|", "2759\t|\tEukaryota\t|\t\t|\tscientific name\t|"]
    (dump / "nodes.dmp").write_text("\n".join(nodes) + "\n")
    (dump / "names.dmp").write_text("\n".join(names) + "\n")
    (dump / "merged.dmp").write_text("77001\t|\t7001\t|\n")
    littoral.profile(world.idx, r1, tmp_path / "ref", r2=r2)

    # From the FASTA headers alone; the longest name wins, and a strain is placed under its species.
    littoral.profile(littoral.build_index(genomes_dir=world.root / "fna", ncbi_taxonomy_dir=dump, host=world.root / "host.fa", out=tmp_path / "a.lit"),
                     r1, tmp_path / "headers", r2=r2)
    # From a table that uses a retired taxid.
    table = tmp_path / "taxids.tsv"
    table.write_text("genome\ttaxid\n" + "".join(f"{a}\t{77001 if '7001' in a else int(a[4:13])}\n" for a in world.genomes))
    littoral.profile(littoral.build_index(genomes_dir=world.root / "fna", ncbi_taxonomy_dir=dump, genome_taxids=table, host=world.root / "host.fa",
                                          out=tmp_path / "b.lit"), r1, tmp_path / "table", r2=r2)
    # From a manifest that knows nothing but taxids.
    slim = tmp_path / "slim.tsv"
    slim.write_text("genome_id\tpath\ttaxid\n" + "".join(f"{t['genome_id']}\t{t['path']}\t{t['taxid']}\n" for t in _table(world.root / "man.tsv")))
    littoral.profile(littoral.build_index(slim, ncbi_taxonomy_dir=dump, host=world.root / "host.fa", out=tmp_path / "c.lit"), r1, tmp_path / "slim", r2=r2)
    key = lambda od: [(t["species_taxid"], t["called"], t["estimated_reads"], t["taxonomic_abundance"]) for t in _table(od / "species.tsv")]  # noqa: E731
    assert key(tmp_path / "headers") == key(tmp_path / "table") == key(tmp_path / "slim") == key(tmp_path / "ref")
    lineage = lambda od: {(t["taxid"], t["parent_taxid"], t["lineage"]) for t in _table(od / "taxonomy.tsv") if t["rank"] != "strain"}  # noqa: E731
    assert lineage(tmp_path / "headers") == lineage(tmp_path / "ref") == lineage(tmp_path / "slim")
    assert "88001" in {t["taxid"] for t in _table(tmp_path / "headers" / "taxonomy.tsv")}

    lone = tmp_path / "lone"
    lone.mkdir()
    (lone / "bin.1.fa").write_text(">contig_1\n" + world.genomes["GCF_000007000.1"] + "\n")
    p = _cli("build", "--genomes-dir", lone, "--ncbi-taxonomy-dir", dump, "--out", tmp_path / "d.lit", ok=2)
    assert b"bin.1" in p.stderr and b"--genome-taxids" in p.stderr


# ---- streams and hostile files ----------------------------------------------------------------

def test_reads_from_standard_input(world: SimpleNamespace, tmp_path: Path) -> None:
    path = world.sample[0]
    littoral.profile(world.idx, path, tmp_path / "file")
    for k, data in enumerate((path.read_bytes(), gzip.decompress(path.read_bytes()))):
        _cli("profile", "--index", world.idx, "--r1", "-", "--out-dir", tmp_path / f"in{k}", stdin=data)
        assert _digests(tmp_path / f"in{k}") == _digests(tmp_path / "file")
    _cli("profile", "--index", world.idx, "--r1", "-", "--r2", world.sample[1], "--out-dir", tmp_path / "x", stdin=b"", ok=2)
    _cli("profile", "--index", world.idx, "--r1", "-", "--emit-reads", "--out-dir", tmp_path / "x", stdin=b"", ok=2)


def _pbx(shard: bytes, raw: int, nnz: int, rows: int, cols: int) -> bytes:
    """A minimal PBX v1 file with one deflate gene shard that claims `nnz` values in `raw` bytes."""
    directory = json.dumps({"meta": {}, "blocks": [], "counts": {
        "dictionary": base64.b64encode(struct.pack("<f", 1.0)).decode(),
        "genes": {"start": [0, cols], "index_width": 2, "codec": 2, "offset": [0], "size": [len(shard)], "raw": [raw],
                  "crc": [zlib.crc32(shard)], "values": [nnz]}}}).encode()
    c = zlib.compressobj(9, zlib.DEFLATED, -15)
    packed = c.compress(directory) + c.flush()
    at = 64 + len(packed)
    header = struct.pack("<8sHHIQIIIIIIQI", b"PBX1\0\0\0\0", 1, 64, 0, rows, cols, 64, len(packed), len(directory), zlib.crc32(packed), at,
                         at + len(shard), at)
    return header + struct.pack("<I", zlib.crc32(header)) + packed + shard


def test_pbx_size_claims_are_checked_before_anything_is_allocated(tmp_path: Path) -> None:
    pytest.importorskip("numpy")
    from littoral._pbx import PbxError, PbxReader

    bomb = tmp_path / "bomb.pbx"
    nnz = 10**9
    zeros = zlib.compressobj(9, zlib.DEFLATED, -15)
    shard = zeros.compress(bytes(600_000)) + zeros.flush()
    # The largest claim that fits the header fields, and one that no honest shard could have.
    for raw, values in ((4 * 10 + 3 * nnz, nnz), (600_000, 1_000)):
        bomb.write_bytes(_pbx(shard, raw, values, 2**31 - 1, 10))
        assert bomb.stat().st_size < 2_048
        with PbxReader(bomb) as reader:
            tracemalloc.start()
            t0 = time.perf_counter()
            with pytest.raises(PbxError):
                reader.read_counts_csr_arrays()
            elapsed = time.perf_counter() - t0
            peak = tracemalloc.get_traced_memory()[1]
            tracemalloc.stop()
        assert peak < 1_000_000 and elapsed < 0.05, (elapsed, peak)


def test_pbx_forged_oob_shard_size_rejected_before_allocation(tmp_path: Path) -> None:
    pytest.importorskip("numpy")
    from littoral._pbx import PbxError, PbxReader, _check_expansion

    with pytest.raises(PbxError):
        _check_expansion(-1, 2, 100)

    for layout in ("genes", "cells"):
        forged = tmp_path / f"oob_{layout}.pbx"
        nnz = 50_000_000
        raw = 4 * 10 + 3 * nnz
        fake_sz = raw  # passes expansion check, exceeds actual file_length
        table = {
            "start": [0, 10],
            "index_width": 2,
            "codec": 2,
            "offset": [0],
            "size": [fake_sz],
            "raw": [raw],
            "crc": [0],
            "values": [nnz],
        }
        directory = json.dumps({
            "meta": {},
            "blocks": [],
            "counts": {
                "dictionary": base64.b64encode(struct.pack("<f", 1.0)).decode(),
                layout: table,
            },
        }).encode()
        c = zlib.compressobj(9, zlib.DEFLATED, -15)
        packed = c.compress(directory) + c.flush()
        at = 64 + len(packed)
        rows, cols = (10, 10_000_000) if layout == "cells" else (10_000_000, 10)
        header = struct.pack(
            "<8sHHIQIIIIIIQI", b"PBX1\0\0\0\0", 1, 64, 0, rows, cols, 64,
            len(packed), len(directory), zlib.crc32(packed), at, at + 8, at,
        )
        forged.write_bytes(header + struct.pack("<I", zlib.crc32(header)) + packed + b"\0" * 8)
        assert forged.stat().st_size < 512
        for fn in (lambda p: PbxReader(p).read_counts_csr_arrays(), lambda p: littoral.load_pbx(p)):
            tracemalloc.start()
            t0 = time.perf_counter()
            with pytest.raises(PbxError, match="out of bounds"):
                fn(forged)
            elapsed = time.perf_counter() - t0
            peak = tracemalloc.get_traced_memory()[1]
            tracemalloc.stop()
            assert peak < 1_000_000 and elapsed < 0.05, (layout, elapsed, peak)
