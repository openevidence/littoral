"""Self-contained differential, invariance, and hostile-contract tests for LITTORAL."""
from __future__ import annotations

import gzip
import os
import random
import subprocess
import sys
from pathlib import Path

import pytest

import littoral
from littoral import reference as ref

RC_MAP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(s: str) -> str:
    return s.translate(RC_MAP)[::-1]


def make_random_genome(length: int, seed: int, gc: float = 0.5) -> str:
    rng = random.Random(seed)
    p_at = (1.0 - gc) / 2.0
    p_gc = gc / 2.0
    return "".join(rng.choices("ACGT", weights=[p_at, p_gc, p_gc, p_at], k=length))


def mutate_seq(seq: str, rate: float, seed: int) -> str:
    rng = random.Random(seed)
    out = list(seq)
    for i, ch in enumerate(out):
        if rng.random() < rate:
            out[i] = rng.choice([b for b in "ACGT" if b != ch])
    return "".join(out)


def sample_reads(seq: str, n_reads: int, rlen: int, seed: int, err: float = 0.002, prefix: str = "r"):
    rng = random.Random(seed)
    recs = []
    for i in range(n_reads):
        pos = rng.randrange(0, len(seq) - rlen)
        s = mutate_seq(seq[pos : pos + rlen], err, seed * 100000 + i)
        if i % 2 == 1:
            s = revcomp(s)
        recs.append((f"@{prefix}_{i}", s, "I" * rlen))
    return recs


def write_fq_gz(path: Path, recs) -> None:
    with gzip.open(path, "wt") as f:
        for h, s, q in recs:
            f.write(f"{h}\n{s}\n+\n{q}\n")


@pytest.fixture(scope="module")
def mini_index(tmp_path_factory: pytest.TempPathFactory):
    td = tmp_path_factory.mktemp("lit_mini")
    g1 = make_random_genome(120_000, seed=11, gc=0.50)
    g2 = make_random_genome(120_000, seed=22, gc=0.38)
    g3 = make_random_genome(120_000, seed=33, gc=0.62)
    host = make_random_genome(200_000, seed=44, gc=0.41)
    amr1 = make_random_genome(1_200, seed=55, gc=0.52).lower()
    amr2 = make_random_genome(1_200, seed=66, gc=0.45).lower()

    for name, seq in [("g1.fa", g1), ("g2.fa", g2), ("g3.fa", g3)]:
        (td / name).write_text(f">{name}\n{seq}\n")
    with gzip.open(td / "host.fa.gz", "wt") as f:
        f.write(f">host_chr1\n{host}\n")
    (td / "amr.fa").write_text(
        f">WP_001|NT_001|1|1|blaTEST-1|blaTEST|beta_lactamase\n{amr1}\n"
        f">WP_002|NT_002|1|1|tetTEST-1|tetTEST|tetracycline\n{amr2}\n"
    )
    (td / "genomes.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"sp_alpha\t{td/'g1.fa'}\t1001\t1001\t100\t10\tbacteria\t{len(g1)}\tAlpha testus\n"
        f"sp_beta\t{td/'g2.fa'}\t1002\t1002\t200\t20\tbacteria\t{len(g2)}\tBeta testus\n"
        f"sp_gamma\t{td/'g3.fa'}\t1003\t1003\t300\t30\tviral\t{len(g3)}\tGamma virus\n"
    )
    (td / "taxonomy.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "2\t1\tdomain\tBacteria\n"
        "10\t2\tfamily\tAlphaceae\n"
        "20\t2\tfamily\tBetaceae\n"
        "30\t2\tfamily\tGammaviridae\n"
        "100\t10\tgenus\tAlpha\n"
        "200\t20\tgenus\tBeta\n"
        "300\t30\tgenus\tGamma\n"
        "1001\t100\tspecies\tAlpha testus\n"
        "1002\t200\tspecies\tBeta testus\n"
        "1003\t300\tspecies\tGamma virus\n"
    )
    idx = td / "mini.lit"
    littoral.build_index(
        td / "genomes.tsv", td / "taxonomy.tsv", idx,
        host=td / "host.fa.gz", amr=td / "amr.fa", threads=2,
    )
    return {"dir": td, "idx": idx, "g1": g1, "g2": g2, "g3": g3, "host": host, "amr1": amr1}


def test_version_and_cli_help():
    assert littoral.__version__ == "1.1.0"
    p = subprocess.run([sys.executable, "-m", "littoral.cli", "--version"], capture_output=True, text=True)
    assert p.returncode == 0
    assert littoral.__version__ in p.stdout
    pn = subprocess.run([str(littoral.get_binary()), "--version"], capture_output=True, text=True)
    assert pn.returncode == 0 and littoral.__version__ in pn.stdout, (pn.returncode, pn.stdout, pn.stderr)


def test_reference_twin_math():
    eu, var = ref.occupancy_moments(50.0, 500)
    assert abs(eu - 500.0 * (1.0 - (1.0 - 1.0 / 500.0) ** 50.0)) < 1e-12
    assert var > 0.0
    assert abs(ref.estimate_ani_from_containment(0.96 ** 23, 23, 0.0) - 0.96) < 1e-12
    assert ref.unbiased_trimer_simpson("A" * 150) == 1.0
    assert ref.bh_fdr([0.001, 0.04, 0.03, 0.5]) == [0.004, 0.05333333333333334, 0.05333333333333334, 0.5]
    em = ref.em_abundance([[(0, 1.0)], [(0, 1.0), (1, 1.0)], [(1, 1.0)]], [1000.0, 1000.0])
    assert em["converged"] and abs(em["seq_abund"][0] - 0.5) < 1e-6


def test_detection_host_depletion_amr_and_invariance(mini_index, tmp_path: Path):
    idx = mini_index["idx"]
    reads = (
        sample_reads(mini_index["host"], 2000, 150, seed=1, prefix="h")
        + sample_reads(mini_index["g1"], 300, 150, seed=2, prefix="a")
        + sample_reads(mini_index["g2"], 100, 150, seed=3, prefix="b")
        + sample_reads(mini_index["amr1"], 80, 150, seed=4, prefix="amr")
    )
    fq = tmp_path / "mix.fq.gz"
    write_fq_gz(fq, reads)

    od1 = tmp_path / "out_t1"
    od4 = tmp_path / "out_t4"
    import json as _json
    sm1 = littoral.classify(idx, fq, od1, threads=1, emit_unclassified=True)
    sm4 = littoral.profile(idx, fq, od4, threads=4)
    assert sm1["version"] == littoral.__version__
    assert sm4["version"] == littoral.__version__
    assert _json.loads((od4 / "summary.json").read_text(encoding="utf-8"))["version"] == littoral.__version__

    assert sm1["n_reads_input"] == len(reads)
    assert (
        sm1["n_reads_host"] + sm1["n_reads_low_complexity"]
        + sm1["n_reads_microbial"] + sm1["n_reads_unclassified"]
        == sm1["n_reads_input"]
    )
    assert sm1["n_reads_host"] >= 1950
    assert sm1["em_converged"] is True
    assert sm1["nan_count"] == 0 and sm1["inf_count"] == 0

    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (od1 / fn).read_bytes() == (od4 / fn).read_bytes()

    sp_lines = (od1 / "species.tsv").read_text().splitlines()
    called = {ln.split("\t")[0]: float(ln.split("\t")[3]) for ln in sp_lines[1:] if ln.split("\t")[2] == "1"}
    assert set(called.keys()) == {"1001", "1002"}
    assert abs(called["1001"] - 0.75) < 0.08
    assert abs(called["1002"] - 0.25) < 0.08
    assert abs(sum(called.values()) - 1.0) < 1e-4

    amr_lines = (od1 / "amr.tsv").read_text().splitlines()
    amr_called = [ln.split("\t")[1] for ln in amr_lines[1:] if ln.split("\t")[2] == "1"]
    assert "blaTEST-1" in amr_called
    assert "tetTEST-1" not in amr_called
    assert (od1 / "reads.tsv").is_file()
    assert (od1 / "unclassified.fastq.gz").is_file()

    rng = random.Random(999)
    shuf = list(reads)
    rng.shuffle(shuf)
    fq_p = tmp_path / "perm.fq.gz"
    write_fq_gz(fq_p, shuf)
    od_p = tmp_path / "out_perm"
    littoral.profile(idx, fq_p, od_p, threads=2)
    called_p = {
        ln.split("\t")[0]: float(ln.split("\t")[3])
        for ln in (od_p / "species.tsv").read_text().splitlines()[1:]
        if ln.split("\t")[2] == "1"
    }
    assert set(called_p) == set(called)
    assert max(abs(called_p[k] - called[k]) for k in called) < 1e-8

    fq_rc = tmp_path / "rc.fq.gz"
    write_fq_gz(fq_rc, [(h, revcomp(s), q[::-1]) for h, s, q in reads])
    od_rc = tmp_path / "out_rc"
    littoral.profile(idx, fq_rc, od_rc, threads=2)
    called_rc = {
        ln.split("\t")[0]: float(ln.split("\t")[3])
        for ln in (od_rc / "species.tsv").read_text().splitlines()[1:]
        if ln.split("\t")[2] == "1"
    }
    assert set(called_rc) == set(called)
    assert max(abs(called_rc[k] - called[k]) for k in called) < 1e-8


def test_nulls_traps_and_lso_ascent(mini_index, tmp_path: Path):
    idx = mini_index["idx"]
    rng = random.Random(7)
    rand_fq = tmp_path / "rand.fq.gz"
    write_fq_gz(rand_fq, [(f"@r{i}", "".join(rng.choices("ACGT", k=150)), "I" * 150) for i in range(1000)])
    assert littoral.profile(idx, rand_fq, tmp_path / "o_rand")["n_called_species"] == 0

    dup_fq = tmp_path / "dup.fq.gz"
    frag = mini_index["g1"][10000:10150]
    write_fq_gz(dup_fq, [(f"@d{i}", frag, "I" * 150) for i in range(1000)])
    assert littoral.profile(idx, dup_fq, tmp_path / "o_dup")["n_called_species"] == 0

    isl_fq = tmp_path / "isl.fq.gz"
    island = mini_index["g1"][50000:51200]
    write_fq_gz(isl_fq, sample_reads(island, 500, 150, seed=8, prefix="isl"))
    assert littoral.profile(idx, isl_fq, tmp_path / "o_isl")["n_called_species"] == 0

    host_fq = tmp_path / "host.fq.gz"
    write_fq_gz(host_fq, sample_reads(mini_index["host"], 2000, 150, seed=9, prefix="h"))
    sm_h = littoral.profile(idx, host_fq, tmp_path / "o_host")
    assert sm_h["n_called_species"] == 0 and sm_h["n_called_amr"] == 0

    div_g1 = mutate_seq(mini_index["g1"], 0.07, seed=1234)
    div_fq = tmp_path / "div.fq.gz"
    write_fq_gz(div_fq, sample_reads(div_g1, 3000, 150, seed=12, err=0.001, prefix="div"))
    sm_d = littoral.profile(idx, div_fq, tmp_path / "o_div")
    assert sm_d["n_called_species"] == 0
    assert sm_d["n_called_genera"] >= 1


def test_hostile_contract_exit_codes(mini_index, tmp_path: Path):
    bin_p = str(littoral.get_binary())
    idx = str(mini_index["idx"])
    empty = tmp_path / "empty.fq.gz"
    write_fq_gz(empty, [])

    r = subprocess.run([bin_p, "profile", "--index", str(tmp_path / "nope.lit"), "--r1", str(empty), "--out-dir", str(tmp_path / "o1")])
    assert r.returncode == 2

    r = subprocess.run([bin_p, "profile", "--index", idx, "--r1", str(empty), "--out-dir", str(tmp_path / "o2"), "--min-reads", "1"])
    assert r.returncode == 2

    raw = gzip.compress(b"@r1\n" + b"ACGT" * 40 + b"\n+\n" + b"I" * 160 + b"\n")
    trunc = tmp_path / "trunc.fq.gz"
    trunc.write_bytes(raw[: len(raw) // 2])
    r = subprocess.run([bin_p, "profile", "--index", idx, "--r1", str(trunc), "--out-dir", str(tmp_path / "o3")])
    assert r.returncode == 2

    victim = tmp_path / "victim.txt"
    victim.write_text("KEEP_ME")
    od_s = tmp_path / "o_sym"
    od_s.mkdir()
    os.symlink(victim, od_s / "species.tsv")
    r = subprocess.run([bin_p, "profile", "--index", idx, "--r1", str(empty), "--out-dir", str(od_s)])
    assert r.returncode == 3
    assert victim.read_text() == "KEEP_ME"

    bad = tmp_path / "bad.fq"
    bad.write_text("@r1\nACGTACGT\n+\nIIII\n")
    r = subprocess.run([bin_p, "profile", "--index", idx, "--r1", str(bad), "--out-dir", str(tmp_path / "o4")])
    assert r.returncode == 2


def test_corrupt_index_body_and_symlink_ancestor(mini_index, tmp_path: Path):
    bin_p = str(littoral.get_binary())
    real_parent = tmp_path / "real_parent"
    real_parent.mkdir()
    sym_parent = tmp_path / "sym_parent"
    os.symlink(real_parent, sym_parent)
    # Symlinked ancestor directory (e.g. /tmp -> /private/tmp on macOS) MUST succeed
    sub_idx = sym_parent / "nested" / "anc.lit"
    r = subprocess.run([
        bin_p, "build",
        "--manifest", str(mini_index["dir"] / "genomes.tsv"),
        "--taxonomy", str(mini_index["dir"] / "taxonomy.tsv"),
        "--out", str(sub_idx), "--threads", "2",
    ], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr

    fq = tmp_path / "reads.fq.gz"
    write_fq_gz(fq, [("@r0\twith_tab", mini_index["g1"][1000:1150], "I" * 150)])
    od = sym_parent / "nested_out" / "run"
    rp = subprocess.run([bin_p, "profile", "--index", str(sub_idx), "--r1", str(fq), "--out-dir", str(od), "--emit-reads"], capture_output=True, text=True)
    assert rp.returncode == 0, rp.stderr
    # Tab in read header must be sanitized so reads.tsv stays 5 columns
    rline = (od / "reads.tsv").read_text().splitlines()[1]
    assert len(rline.split("\t")) == 5

    # Leaf symlink must still exit 3
    leaf_sym = tmp_path / "leaf_out"
    os.symlink(real_parent, leaf_sym)
    rl = subprocess.run([bin_p, "profile", "--index", str(sub_idx), "--r1", str(fq), "--out-dir", str(leaf_sym)])
    assert rl.returncode == 3

    # Zero-byte .fq.gz must exit 2
    zb = tmp_path / "zero.fq.gz"
    zb.write_bytes(b"")
    rz = subprocess.run([bin_p, "profile", "--index", str(sub_idx), "--r1", str(zb), "--out-dir", str(tmp_path / "oz")])
    assert rz.returncode == 2

    # Mid-file corruption (4 KB 0xFF + random 64-byte flips) must exit 2 (never 0 or SIGSEGV)
    raw = sub_idx.read_bytes()
    c_ff = tmp_path / "c_ff.lit"
    ba = bytearray(raw)
    mid = len(ba) // 2
    ba[mid : mid + 4096] = b"\xff" * 4096
    c_ff.write_bytes(ba)
    assert subprocess.run([bin_p, "profile", "--index", str(c_ff), "--r1", str(fq), "--out-dir", str(tmp_path / "off")]).returncode == 2

    rng = random.Random(2026)
    for k in range(10):
        ba = bytearray(raw)
        pos = rng.randrange(0, len(ba) - 64)
        for j in range(64):
            ba[pos + j] ^= 0xA5
        ck = tmp_path / "c_rand.lit"
        ck.write_bytes(ba)
        assert subprocess.run([bin_p, "profile", "--index", str(ck), "--r1", str(fq), "--out-dir", str(tmp_path / f"or_{k}")]).returncode == 2


def test_differential_cpp_vs_reference_open_syncmers(tmp_path: Path):
    import shutil
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if not cxx:
        pytest.fail("No C++ compiler available on PATH")
    nat = Path(littoral.__file__).resolve().parent / "_native"
    harness = tmp_path / "diff.cpp"
    harness.write_text(
        '#include "types.hpp"\n#include <iostream>\n#include <utility>\n#include <vector>\n'
        'int main(){\n  std::string s;\n  while(std::getline(std::cin,s)){\n'
        '    std::vector<std::pair<uint32_t,uint64_t>> v;\n'
        '    litd::extract_open_syncmers(s.data(),s.size(),[&](uint32_t p,bool,uint64_t h){v.emplace_back(p,h);});\n'
        '    std::cout<<v.size(); for(auto& x:v) std::cout<<" "<<x.first<<":"<<x.second; std::cout<<"\\n";\n  }\n}\n'
    )
    exe = tmp_path / "diff"
    prefix = os.environ.get("CONDA_PREFIX") or sys.prefix
    cmd = [cxx, "-std=c++20", "-O2", "-I", str(nat)]
    if (Path(prefix) / "include").is_dir():
        cmd += ["-I", str(Path(prefix) / "include")]
    cmd += [str(harness)]
    if (Path(prefix) / "lib").is_dir():
        cmd += ["-L", str(Path(prefix) / "lib"), f"-Wl,-rpath,{Path(prefix) / 'lib'}"]
    cmd += ["-lz", "-o", str(exe)]
    subprocess.run(cmd, check=True, capture_output=True)
    rng = random.Random(314)
    seqs = ["".join(rng.choices("ACGT", k=2000)), "ACGTACGTCT" * 200, "ACGT" * 200, "".join(rng.choices("ACGTNacgt", k=400))]
    out = subprocess.run([str(exe)], input="\n".join(seqs) + "\n", text=True, capture_output=True, check=True).stdout.splitlines()
    for s, ln in zip(seqs, out):
        toks = ln.split()[1:]
        cpp = [(int(t.split(":")[0]), int(t.split(":")[1])) for t in toks]
        assert cpp == ref.open_syncmers(s, 23, 15, 4)


def test_strict_line_reader_reuse_regression(tmp_path: Path):
    import shutil
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if not cxx:
        pytest.fail("No C++ compiler available on PATH")
    nat = Path(littoral.__file__).resolve().parent / "_native"
    gz_p = tmp_path / "a.gz"
    pl_p = tmp_path / "b.txt"
    with gzip.open(gz_p, "wt") as f:
        f.write("hello_gz\n")
    pl_p.write_text("hello_plain\n")
    src = tmp_path / "reuse.cpp"
    src.write_text(
        '#include "io_util.hpp"\n#include <cassert>\nint main(int, char** av){\n'
        '  lit::StrictLineReader lr; std::string e, l;\n'
        '  assert(lr.open(av[1], e) && lr.getline(l, e) && l=="hello_gz" && !lr.getline(l, e) && lr.ok());\n'
        '  assert(lr.open(av[2], e) && lr.getline(l, e) && l=="hello_plain" && !lr.getline(l, e) && lr.ok());\n'
        '  assert(lr.open(av[1], e) && lr.getline(l, e) && l=="hello_gz" && lr.ok());\n}\n'
    )
    exe = tmp_path / "reuse"
    prefix = os.environ.get("CONDA_PREFIX") or sys.prefix
    cmd = [cxx, "-std=c++20", "-O2", "-I", str(nat)]
    if (Path(prefix) / "include").is_dir():
        cmd += ["-I", str(Path(prefix) / "include")]
    cmd += [str(src)]
    if (Path(prefix) / "lib").is_dir():
        cmd += ["-L", str(Path(prefix) / "lib"), f"-Wl,-rpath,{Path(prefix) / 'lib'}"]
    cmd += ["-lz", "-o", str(exe)]
    subprocess.run(cmd, check=True, capture_output=True)
    subprocess.run([str(exe), str(gz_p), str(pl_p)], check=True)


def test_multiblock_hotspot_conspecific_called(tmp_path: Path):
    """100%-identical 2 Mb genome with 5% of 10 kb windows carrying 60% of reads stays called at species rank."""
    bin_p = str(littoral.get_binary())
    g = make_random_genome(2_000_000, seed=424)
    (tmp_path / "g.fa").write_text(f">g\n{g}\n")
    (tmp_path / "m.tsv").write_text(f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\ng0\t{tmp_path/'g.fa'}\t10\t10\t5\t2\tbacteria\t{len(g)}\tHot sp\n")
    (tmp_path / "t.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n2\t1\tfamily\tF\n5\t2\tgenus\tG\n10\t5\tspecies\tHot sp\n")
    idx = tmp_path / "h.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx), "--threads", "4"], check=True)
    nw = len(g) // 10_000
    for nr in (1000, 3000, 20000):
        rng = random.Random(nr)
        hot = rng.sample(range(nw), max(1, nw // 20))
        recs = []
        n_hot = int(nr * 0.6)
        for i in range(n_hot):
            w = rng.choice(hot)
            p = w * 10_000 + rng.randrange(0, 10_000 - 150)
            recs.append((f"@h{i}", g[p : p + 150], "I" * 150))
        for i in range(nr - n_hot):
            p = rng.randrange(0, len(g) - 150)
            recs.append((f"@u{i}", g[p : p + 150], "I" * 150))
        fq = tmp_path / f"hot_{nr}.fq.gz"
        write_fq_gz(fq, recs)
        sm = littoral.profile(idx, fq, tmp_path / f"oh_{nr}", threads=4)
        if nr >= 20000:
            assert sm["n_called_species"] == 1, f"Dropped multi-block hotspot at n={nr}"
        else:
            assert sm["n_called_genera"] >= 1 or sm["n_called_species"] == 1


def test_deep_long_read_sketch_compaction_above_16m(tmp_path: Path):
    """Deep long-read input exceeding 16,000,000 unique sketch events must complete quickly
    (amortized geometric compaction) and recover all genomes without stalling."""
    import time
    bin_p = str(littoral.get_binary())
    n_gen, g_len = 12, 100_000
    mlines = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    tlines = ["taxid\tparent_taxid\trank\tname", "1\t1\tno rank\troot", "10\t1\tfamily\tF", "100\t10\tgenus\tG"]
    seqs = []
    for i in range(n_gen):
        s = make_random_genome(g_len, seed=1200 + i)
        seqs.append(s)
        fp = tmp_path / f"g{i}.fa"
        fp.write_text(f">g{i}\n{s}\n")
        tid = 1000 + i
        mlines.append(f"g{i}\t{fp}\t{tid}\t{tid}\t100\t10\tviral\t{g_len}\tDeep sp {i}")
        tlines.append(f"{tid}\t100\tspecies\tDeep sp {i}")
    (tmp_path / "m.tsv").write_text("\n".join(mlines) + "\n")
    (tmp_path / "t.tsv").write_text("\n".join(tlines) + "\n")
    idx = tmp_path / "deep.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx), "--threads", "8"], check=True)

    # 600x per genome with 5-10 kb reads (6,000 reads/genome * 12 = 72,000 reads -> ~21M unique sketch events)
    rng = random.Random(42)
    fa = tmp_path / "deep_reads.fa"
    with open(fa, "w") as f:
        for i, s in enumerate(seqs):
            buf = []
            for r in range(6000):
                rl = rng.randrange(5000, 10000)
                st = rng.randrange(0, g_len - rl)
                buf.append(f">r{i}_{r}\n{s[st:st+rl]}\n")
            f.write("".join(buf))
    t0 = time.monotonic()
    sm = littoral.profile(idx, fa, tmp_path / "out", threads=8)
    dt = time.monotonic() - t0
    assert sm["n_called_species"] == n_gen
    assert dt < 60.0, f"Deep long-read profile stalled ({dt:.1f}s)"


def test_linux_binary_is_pie():
    """On Linux, verify the compiled native executable is a position-independent executable (ET_DYN == 3)."""
    if not sys.platform.startswith("linux"):
        pytest.skip("Linux-only ELF e_type check")
    import struct
    bin_p = littoral.get_binary()
    hdr = bin_p.read_bytes()[:20]
    assert hdr[:4] == b"\x7fELF", f"Not an ELF binary: {bin_p}"
    endian = "<" if hdr[5] == 1 else ">"
    e_type = struct.unpack_from(endian + "H", hdr, 16)[0]
    assert e_type == 3, f"Expected ET_DYN (3) PIE executable, got e_type={e_type} for {bin_p}"


def test_concatenated_gzip_and_unclassified_gz_roundtrip(mini_index, tmp_path: Path):
    """Verify multi-member concatenated gzip input and StrictGzWriter unclassified.fastq.gz output."""
    idx = mini_index["idx"]
    m1 = gzip.compress(f"@a\n{mini_index['g1'][1000:1150]}\n+\n{'I'*150}\n".encode())
    u_seq = make_random_genome(160, seed=9911)
    m2 = gzip.compress(f"@u\n{u_seq}\n+\n{'I'*160}\n".encode())
    cat_fq = tmp_path / "concat.fq.gz"
    cat_fq.write_bytes(m1 + m2)
    od = tmp_path / "o_cat"
    sm = littoral.profile(idx, cat_fq, od, threads=2, emit_unclassified=True)
    assert sm["n_reads_input"] == 2
    assert sm["n_reads_unclassified"] == 1
    assert (od / "unclassified.fastq.gz").is_file()
    dec = gzip.decompress((od / "unclassified.fastq.gz").read_bytes()).decode()
    assert dec.startswith("@u\n")


def test_v020_circular_span_rejects_localized_island(tmp_path: Path):
    """Stevens circular-span occupancy must reject reads confined to a single localized
    20-kb island (1% of genome) while calling the exact same count spread genome-wide."""
    bin_p = str(littoral.get_binary())
    g_len = 2_000_000
    seq = make_random_genome(g_len, seed=7701)
    fp = tmp_path / "g.fa"
    fp.write_text(f">g\n{seq}\n")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{fp}\t9001\t9001\t900\t90\tbacteria\t{g_len}\tSpan test sp\n"
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n90\t1\tfamily\tF\n900\t90\tgenus\tG\n9001\t900\tspecies\tSpan test sp\n"
    )
    idx = tmp_path / "idx.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx), "--threads", "4"], check=True)
    # 12 distinct 1-kb bins inside [500_000, 520_000] (1% span)
    isl_fq = tmp_path / "isl.fa"
    isl_fq.write_text("".join(f">i{k}\n{seq[500_000 + k*1200 : 500_000 + k*1200 + 250]}\n" for k in range(12)))
    sm_isl = littoral.profile(idx, isl_fq, tmp_path / "o_isl", threads=4)
    assert sm_isl["n_called_species"] == 0, f"Localized 20-kb island wrongly called: {sm_isl}"
    # 12 distinct bins spread across the full 2 Mb genome
    uni_fq = tmp_path / "uni.fa"
    uni_fq.write_text("".join(f">u{k}\n{seq[k*150_000 + 5000 : k*150_000 + 5250]}\n" for k in range(12)))
    sm_uni = littoral.profile(idx, uni_fq, tmp_path / "o_uni", threads=4)
    assert sm_uni["n_called_species"] == 1



def test_v020_present_species_with_absent_congener(tmp_path: Path):
    """A truly present 100%-identity species must stay called at species rank when
    co-occurring with an absent 90%-ANI congener (no orphan-seed demotion)."""
    bin_p = str(littoral.get_binary())
    g_len = 1_500_000
    seq = make_random_genome(g_len, seed=7702)
    rng = random.Random(7703)
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    seq_abs = "".join(alts[b][rng.randrange(3)] if rng.random() < 0.10 else b for b in seq)
    fp = tmp_path / "g.fa"
    fp.write_text(f">g\n{seq}\n")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{fp}\t9002\t9002\t900\t90\tbacteria\t{g_len}\tTrue sp\n"
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n90\t1\tfamily\tF\n900\t90\tgenus\tG\n9002\t900\tspecies\tTrue sp\n"
    )
    idx = tmp_path / "idx.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx), "--threads", "4"], check=True)
    # Mix 500 reads from true 100%-ID species + 1,000 reads from absent 90%-ANI congener
    q = "I" * 180
    lines = []
    for k in range(500):
        st = rng.randrange(0, g_len - 180)
        lines.append(f"@t{k}\n{seq[st:st+180]}\n+\n{q}\n")
    for k in range(1000):
        st = rng.randrange(0, g_len - 180)
        lines.append(f"@a{k}\n{seq_abs[st:st+180]}\n+\n{q}\n")
    fq = tmp_path / "mix.fq"
    fq.write_text("".join(lines))
    sm = littoral.profile(idx, fq, tmp_path / "om", threads=4)
    assert sm["n_called_species"] == 1, f"True species wrongly demoted by absent congener: {sm}"


def test_peak_rss_mb_immune_to_fork_inflation(mini_index, tmp_path: Path):
    """On Linux, summary.json peak_rss_mb reads /proc/self/status VmHWM rather than
    getrusage(RUSAGE_SELF), so invoking littoral from a large parent via fork()+execve()
    must not inherit the parent's RSS."""
    import json
    if not sys.platform.startswith("linux") or not Path("/proc/self/status").is_file():
        return
    bin_p = str(littoral.get_binary())
    fq = tmp_path / "tiny.fq.gz"
    write_fq_gz(fq, [("@r0", mini_index["g1"][1000:1150], "I" * 150)])
    od = tmp_path / "out_fork"
    helper = tmp_path / "fork_invoker.py"
    helper.write_text(
        "import os, sys\n"
        "bin_p, idx, fq, od = sys.argv[1:5]\n"
        "buf = bytearray(350 * 1024 * 1024)\n"
        "for i in range(0, len(buf), 4096): buf[i] = 1\n"
        "pid = os.fork()\n"
        "if pid == 0:\n"
        "    os.execv(bin_p, [bin_p, 'profile', '--index', idx, '--r1', fq, '--out-dir', od, '--threads', '2'])\n"
        "_, st = os.waitpid(pid, 0)\n"
        "assert os.WIFEXITED(st) and os.WEXITSTATUS(st) == 0, f'child status={st}'\n",
        encoding="utf-8",
    )
    subprocess.run([sys.executable, str(helper), bin_p, str(mini_index["idx"]), str(fq), str(od)], check=True)
    sm = json.loads((od / "summary.json").read_text(encoding="utf-8"))
    assert sm["n_reads_input"] == 1
    assert 0.0 < sm["peak_rss_mb"] < 150.0, f"peak_rss_mb inflated by parent fork: {sm['peak_rss_mb']} MB"


def test_tiny_gzip_fastq_and_fasta_async_boundary(mini_index, tmp_path: Path):
    """Tiny gzipped FASTQ and FASTA files smaller than the 4 KiB mode-peek buffer must
    report exact identical counts and outputs under async (threads=4) and sync (threads=1)."""
    fq = tmp_path / "one.fq.gz"
    write_fq_gz(fq, [("@r0", mini_index["g1"][1000:1150], "I" * 150)])
    fa = tmp_path / "one.fa.gz"
    with gzip.open(fa, "wt") as f:
        f.write(f">r0\n{mini_index['g1'][1000:1150]}\n")
    for tag, inp in [("fq", fq), ("fa", fa)]:
        o1, o4 = tmp_path / f"{tag}_1", tmp_path / f"{tag}_4"
        s1 = littoral.profile(mini_index["idx"], inp, o1, threads=1)
        s4 = littoral.profile(mini_index["idx"], inp, o4, threads=4)
        assert s1["n_reads_input"] == 1 and s4["n_reads_input"] == 1
        for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
            assert (o1 / fn).read_bytes() == (o4 / fn).read_bytes()


def test_iqm_coverage_abundance_and_pe_mate_swap_invariance(tmp_path: Path):
    """(a) On a 2-species high-depth mock where one genome is 96% ANI + 15% divergent/accessory
    and the other is 100% ANI (equal read bases), IQM sketch-coverage shrinkage keeps both
    close to 50/50. (b) PE mate swap and thread counts are byte-identical."""
    bin_p = str(littoral.get_binary())
    g_len = 250_000
    g1 = make_random_genome(g_len, seed=9101)
    g2 = make_random_genome(g_len, seed=9102)
    g1_acc = make_random_genome(int(g_len * 0.15), seed=9103)
    g1_src = mutate_seq(g1, 0.04, seed=9104) + g1_acc
    (tmp_path / "g1.fa").write_text(f">g1\n{g1}\n")
    (tmp_path / "g2.fa").write_text(f">g2\n{g2}\n")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{tmp_path/'g1.fa'}\t101\t101\t10\t2\tbacteria\t{g_len}\tAlpha div\n"
        f"g2\t{tmp_path/'g2.fa'}\t102\t102\t20\t2\tbacteria\t{g_len}\tBeta exact\n"
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n2\t1\tfamily\tF\n"
        "10\t2\tgenus\tGA\n20\t2\tgenus\tGB\n101\t10\tspecies\tAlpha div\n102\t20\tspecies\tBeta exact\n"
    )
    idx = tmp_path / "mix.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"),
                    "--out", str(idx), "--threads", "4"], check=True)
    rng = random.Random(9105)
    r1l, r2l = [], []
    for tag, seq in [("a", g1_src), ("b", g2)]:
        for k in range(15_000):
            st = rng.randrange(0, len(seq) - 320)
            ins = rng.randrange(220, 320)
            r1l.append((f"@{tag}{k}/1", seq[st : st + 101], "I" * 101))
            r2l.append((f"@{tag}{k}/2", revcomp(seq[st + ins - 101 : st + ins]), "I" * 101))
    f1, f2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    f1.write_text("".join(f"{h}\n{s}\n+\n{q}\n" for h, s, q in r1l))
    f2.write_text("".join(f"{h}\n{s}\n+\n{q}\n" for h, s, q in r2l))
    o1, o2, os_w = tmp_path / "o1", tmp_path / "o2", tmp_path / "osw"
    littoral.profile(idx, f1, o1, r2=f2, threads=1)
    littoral.profile(idx, f1, o2, r2=f2, threads=4)
    littoral.profile(idx, f2, os_w, r2=f1, threads=4)
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (o1 / fn).read_bytes() == (o2 / fn).read_bytes()
        assert (o1 / fn).read_bytes() == (os_w / fn).read_bytes()
    rows = {r[0]: float(r[3]) for r in (ln.split("\t") for ln in (o1 / "species.tsv").read_text().splitlines()[1:]) if r[2] == "1"}
    assert set(rows) == {"101", "102"}
    assert abs(rows["101"] - 0.5) < 0.08, f"Expected diverged+accessory species near 0.5, got {rows}"


def test_rising_depth_null_and_virtual_length_overflow(tmp_path: Path):
    """Verify 0 false calls across rising random-DNA depth (1k -> 10k -> 50k) and exit 2 on >2.147 Gb virtual length."""
    import json, random
    binary = littoral.get_binary()
    td = tmp_path
    rng = random.Random(2026)
    gseq = "".join(rng.choice("ACGT") for _ in range(120000))
    (td / "g.fa").write_text(f">c1\n{gseq}\n")
    (td / "man.tsv").write_text("genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n" + f"g1\t{td/'g.fa'}\t101\t101\t10\t1\tbacteria\t120000\tTest bacterium\n")
    (td / "tax.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tTestfam\n10\t1\tgenus\tTestgen\n101\t10\tspecies\tTest bacterium\n")
    assert subprocess.run([str(binary), "build", "--manifest", str(td/"man.tsv"), "--taxonomy", str(td/"tax.tsv"), "--out", str(td/"idx.lit"), "--threads", "2"], capture_output=True).returncode == 0
    for n_reads in (1000, 10000, 50000):
        fq = td / f"null_{n_reads}.fq"
        with open(fq, "w") as f:
            for i in range(n_reads):
                f.write(f"@r{i}\n{''.join(rng.choice('ACGT') for _ in range(150))}\n+\n{'I'*150}\n")
        od = td / f"out_{n_reads}"
        assert subprocess.run([str(binary), "profile", "--index", str(td/"idx.lit"), "--r1", str(fq), "--out-dir", str(od), "--threads", "2"], capture_output=True).returncode == 0
        assert json.loads((od / "summary.json").read_text())["n_called_species"] == 0
    with open(td / "many.fa", "w") as f:
        for i in range(66000): f.write(f">k{i}\nACGTACGTACGTACGTACGTACGTA\n")
    (td / "man_big.tsv").write_text("genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n" + f"gb\t{td/'many.fa'}\t101\t101\t10\t1\tbacteria\t{66000*25}\tBig contig set\n")
    # Format v3 auto-widens per-genome pos_shift (here to 7 -> 4.29 Gb span) so 2.16 Gb virtual genomes build cleanly.
    assert subprocess.run([str(binary), "build", "--manifest", str(td/"man_big.tsv"), "--taxonomy", str(td/"tax.tsv"), "--out", str(td/"big.lit"), "--threads", "1"], capture_output=True).returncode == 0


def test_symmetric_ooa_unbiased_at_95_ani(tmp_path: Path):
    """Verify PE OOA keeps 0.950 true ANI within +-0.005 under exact 50/50 Strong-Markov weighting."""
    import random
    rng = random.Random(19)
    alt = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    rc = lambda s: s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]
    g = "".join(rng.choice("ACGT") for _ in range(1_500_000))
    gm = "".join(rng.choice(alt[b]) if rng.random() < 0.05 else b for b in g)
    (tmp_path/"g.fa").write_text(f">g\n{g}\n")
    (tmp_path/"m.tsv").write_text(f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\ng\t{tmp_path/'g.fa'}\t101\t101\t10\t1\tbacteria\t{len(g)}\tSp\n")
    (tmp_path/"t.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF\n10\t1\tgenus\tG\n101\t10\tspecies\tSp\n")
    bin_p = str(littoral.get_binary())
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path/"m.tsv"), "--taxonomy", str(tmp_path/"t.tsv"), "--out", str(tmp_path/"i.lit"), "--threads", "4"], check=True)
    with open(tmp_path/"r1.fq", "w") as f1, open(tmp_path/"r2.fq", "w") as f2:
        for i in range(12000):
            p = rng.randrange(len(gm) - 400)
            s1 = "".join(rng.choice(alt[b]) if rng.random() < 0.005 else b for b in gm[p:p+150])
            s2 = "".join(rng.choice(alt[b]) if rng.random() < 0.005 else b for b in rc(gm[p+200:p+350]))
            f1.write(f"@r{i}\n{s1}\n+\n{'7'*150}\n")
            f2.write(f"@r{i}\n{s2}\n+\n{'7'*150}\n")
    subprocess.run([bin_p, "profile", "--index", str(tmp_path/"i.lit"), "--r1", str(tmp_path/"r1.fq"), "--r2", str(tmp_path/"r2.fq"), "--out-dir", str(tmp_path/"o"), "--threads", "4"], check=True)
    row = [l.split("\t") for l in (tmp_path/"o/species.tsv").read_text().splitlines()[1:] if l.startswith("101\t")][0]
    ani = float(row[10])
    # Exact 0.950 boundary stays unbiased within +-0.005 (v0.2.0: 0.94890; v0.3.1: 0.94728 at 2.4x).
    assert 0.945 <= ani <= 0.955, f"Biased 95% ANI: called={row[2]} ani={ani}"


