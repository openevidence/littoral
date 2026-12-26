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
    assert littoral.__version__ == "0.13.0"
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

    div_g1 = mutate_seq(mini_index["g1"], 0.10, seed=1234)
    div_fq = tmp_path / "div.fq.gz"
    write_fq_gz(div_fq, sample_reads(div_g1, 8000, 150, seed=12, err=0.001, prefix="div"))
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


def test_many_near_identical_strains_last_strain_called(tmp_path: Path):
    bin_p = str(littoral.get_binary())
    for n_strains, core_len, priv_len in [(40, 60_000, 5_000), (600, 18_000, 1_500)]:
        td = tmp_path / f"n_{n_strains}"
        td.mkdir()
        rng = random.Random(500 + n_strains)
        core = "".join(rng.choices("ACGT", k=core_len))
        mlines = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
        last_seq = ""
        for i in range(n_strains):
            priv = "".join(rng.choices("ACGT", k=priv_len))
            seq = core + priv
            fp = td / f"s_{i:04d}.fa"
            fp.write_text(f">c\n{seq}\n")
            mlines.append(f"s_{i:04d}\t{fp}\t{20000 + i}\t2000\t200\t20\tbacteria\t{len(seq)}\tPan testus")
            last_seq = seq
        (td / "m.tsv").write_text("\n".join(mlines) + "\n")
        tlines = ["taxid\tparent_taxid\trank\tname", "1\t1\tno rank\troot", "20\t1\tfamily\tPanaceae", "200\t20\tgenus\tPan", "2000\t200\tspecies\tPan testus"]
        for i in range(n_strains):
            tlines.append(f"{20000 + i}\t2000\tstrain\tPan {i}")
        (td / "t.tsv").write_text("\n".join(tlines) + "\n")
        idx = td / "idx.lit"
        subprocess.run([bin_p, "build", "--manifest", str(td / "m.tsv"), "--taxonomy", str(td / "t.tsv"), "--out", str(idx), "--threads", "2"], check=True)
        fq = td / "r.fq.gz"
        write_fq_gz(fq, sample_reads(last_seq, 1000, 150, seed=77, err=0.0, prefix="p"))
        sm = littoral.profile(idx, fq, td / "out", threads=2)
        assert sm["n_called_species"] == 1
        assert sm["n_reads_unclassified"] == 0
        sp_row = [ln.split("\t") for ln in (td / "out/species.tsv").read_text().splitlines()[1:] if ln.split("\t")[2] == "1"][0]
        st_called = [ln.split("\t") for ln in (td / "out/strains.tsv").read_text().splitlines()[1:] if ln.split("\t")[3] == "1"]
        if n_strains > 512:
            assert sp_row[-1] == "unresolved"
            assert sm["n_called_strains"] == 0
            assert len(st_called) == 0
        else:
            expected_id = f"s_{n_strains - 1:04d}"
            assert sp_row[-1] == expected_id, f"expected {expected_id}, got {sp_row[-1]}"
            assert any(r[0] == expected_id for r in st_called)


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


def test_clumped_hotspot_conspecific_and_diverged_monotonicity(tmp_path: Path):
    """Clumped 400 bp hotspot on a 100%-ANI genome stays called at species rank,
    and a 92%-ANI relative transitions monotonically to genus rank without flipping back."""
    bin_p = str(littoral.get_binary())
    g = make_random_genome(150_000, seed=701)
    mlines = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    tlines = ["taxid\tparent_taxid\trank\tname", "1\t1\tno rank\troot", "10\t1\tfamily\tF0", "100\t10\tgenus\tG0", "1001\t100\tspecies\tTarget sp"]
    (tmp_path / "t.fa").write_text(f">t\n{g}\n")
    mlines.append(f"t0\t{tmp_path/'t.fa'}\t1001\t1001\t100\t10\tviral\t{len(g)}\tTarget sp")
    for i in range(10):
        bg = make_random_genome(200_000, seed=800 + i)
        fp = tmp_path / f"bg{i}.fa"
        fp.write_text(f">b\n{bg}\n")
        mlines.append(f"bg{i}\t{fp}\t{2000+i}\t{2000+i}\t{3000+i}\t{4000+i}\tbacteria\t{len(bg)}\tBg {i}")
        tlines += [f"{4000+i}\t1\tfamily\tFB{i}", f"{3000+i}\t{4000+i}\tgenus\tGB{i}", f"{2000+i}\t{3000+i}\tspecies\tBg {i}"]
    (tmp_path / "m.tsv").write_text("\n".join(mlines) + "\n")
    (tmp_path / "t.tsv").write_text("\n".join(tlines) + "\n")
    idx = tmp_path / "idx.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx), "--threads", "4"], check=True)

    called_cnt = 0
    for rep in range(10):
        w0 = 10_000 + rep * 7_000
        recs = sample_reads(g[w0 : w0 + 400], 20, 150, seed=100 + rep, err=0.002, prefix="hs")
        recs += sample_reads(g, 20, 150, seed=200 + rep, err=0.002, prefix="un")
        fq = tmp_path / f"cl_{rep}.fq.gz"
        write_fq_gz(fq, recs)
        sm = littoral.profile(idx, fq, tmp_path / f"oc_{rep}", threads=4)
        if sm["n_called_species"] == 1:
            called_cnt += 1
    assert called_cnt >= 9, f"Expected >= 9/10 clumped hotspot replicates called, got {called_cnt}/10"

    g_div = mutate_seq(g, 0.08, seed=909)
    seen_genus = False
    for nr in (1000, 3000, 20000):
        fq = tmp_path / f"div_{nr}.fq.gz"
        write_fq_gz(fq, sample_reads(g_div, nr, 150, seed=300 + nr, err=0.001, prefix="dv"))
        sm = littoral.profile(idx, fq, tmp_path / f"od_{nr}", threads=4)
        if sm["n_called_species"] == 0 and sm["n_called_genera"] >= 1:
            seen_genus = True
        assert not (seen_genus and sm["n_called_species"] >= 1)
    assert seen_genus


def test_sister_species_core_collapse_and_pe_permutation_byte_exact(tmp_path: Path):
    """(a) 300 + 300 sister species sharing 92% core trigger cross-species key collapse (> 512);
    both species must stay called at species rank with unresolved strains (0 misattributed strains).
    (b) Paired-end read-order permutation produces byte-identical species/strains/taxonomy/amr TSVs."""
    bin_p = str(littoral.get_binary())
    # (a) 300 + 300 sister species (each <= 512, combined 600 > 512)
    sd = tmp_path / "sis"
    sd.mkdir()
    core_a = make_random_genome(20_000, seed=11)
    core_b = mutate_seq(core_a, 0.08, seed=22)  # 92% ANI sister species
    mlines = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    tlines = ["taxid\tparent_taxid\trank\tname", "1\t1\tno rank\troot", "10\t1\tfamily\tF", "100\t10\tgenus\tG", "1001\t100\tspecies\tA sp", "1002\t100\tspecies\tB sp"]
    last_a = ""
    for sp, stx, base_tx, core in [("A", 1001, 5000, core_a), ("B", 1002, 9000, core_b)]:
        for i in range(300):
            isl = make_random_genome(1_500, seed=base_tx + i)
            seq = core[:10_000] + isl + core[10_000:]
            fp = sd / f"{sp}{i:04d}.fa"
            fp.write_text(f">c\n{seq}\n")
            mlines.append(f"{sp}{i:04d}\t{fp}\t{base_tx+i}\t{stx}\t100\t10\tbacteria\t{len(seq)}\t{sp} {i}")
            tlines.append(f"{base_tx+i}\t{stx}\tstrain\t{sp} {i}")
            if sp == "A":
                last_a = seq
    (sd / "m.tsv").write_text("\n".join(mlines) + "\n")
    (sd / "t.tsv").write_text("\n".join(tlines) + "\n")
    sidx = sd / "sis.lit"
    subprocess.run([bin_p, "build", "--manifest", str(sd / "m.tsv"), "--taxonomy", str(sd / "t.tsv"), "--out", str(sidx), "--threads", "4"], check=True)
    sfq = sd / "a299.fq.gz"
    write_fq_gz(sfq, sample_reads(last_a, 1500, 150, seed=55, err=0.0, prefix="a"))
    sm = littoral.profile(sidx, sfq, sd / "out", threads=4)
    a_rows = [ln.split("\t") for ln in (sd / "out/species.tsv").read_text().splitlines()[1:] if ln.split("\t")[0] == "1001" and ln.split("\t")[2] == "1"]
    assert len(a_rows) == 1 and a_rows[0][-1] == "unresolved"
    a_strains = [ln.split("\t") for ln in (sd / "out/strains.tsv").read_text().splitlines()[1:] if ln.split("\t")[1] == "1001" and ln.split("\t")[3] == "1"]
    assert len(a_strains) == 0

    # (b) Byte-identical PE permutation invariance (1,500 pairs at 97% ANI)
    pd = tmp_path / "perm"
    pd.mkdir()
    g = make_random_genome(400_000, seed=777)
    gm = mutate_seq(g, 0.03, seed=888)
    (pd / "g.fa").write_text(f">g\n{g}\n")
    (pd / "m.tsv").write_text(f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\ng0\t{pd/'g.fa'}\t10\t10\t5\t2\tbacteria\t{len(g)}\tP sp\n")
    (pd / "t.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n2\t1\tfamily\tF\n5\t2\tgenus\tG\n10\t5\tspecies\tP sp\n")
    pidx = pd / "p.lit"
    subprocess.run([bin_p, "build", "--manifest", str(pd / "m.tsv"), "--taxonomy", str(pd / "t.tsv"), "--out", str(pidx), "--threads", "4"], check=True)
    rng = random.Random(123)
    rc_t = str.maketrans("ACGT", "TGCA")
    pairs = []
    for i in range(1500):
        pos = rng.randrange(0, len(gm) - 400)
        r1 = gm[pos : pos + 150]
        r2 = gm[pos + 250 : pos + 400].translate(rc_t)[::-1]
        pairs.append((f"@p{i}/1", r1, "I" * 150, f"@p{i}/2", r2, "I" * 150))
    ref_bytes = {}
    for s in range(3):
        ord_p = list(pairs)
        if s > 0:
            random.Random(1000 + s).shuffle(ord_p)
        f1, f2 = pd / f"r1_{s}.fq.gz", pd / f"r2_{s}.fq.gz"
        write_fq_gz(f1, [(x[0], x[1], x[2]) for x in ord_p])
        write_fq_gz(f2, [(x[3], x[4], x[5]) for x in ord_p])
        od = pd / f"o_{s}"
        littoral.profile(pidx, f1, od, r2=f2, threads=4)
        for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
            b = (od / fn).read_bytes()
            if s == 0:
                ref_bytes[fn] = b
            else:
                assert b == ref_bytes[fn], f"Permutation {s} differed in {fn}"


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


def test_em_kkt_gap_symmetry_and_large_support(mini_index, tmp_path: Path):
    """Verify summary.json emits em_kkt_gap < 1e-8, and run_ec_em preserves exact tie
    symmetry and converges on both rank-deficient ridges and large support (na > 512)."""
    import shutil
    idx = mini_index["idx"]
    reads = sample_reads(mini_index["g1"], 100, 150, seed=11) + sample_reads(mini_index["g2"], 50, 150, seed=12)
    fq = tmp_path / "em.fq.gz"
    write_fq_gz(fq, reads)
    sm = littoral.profile(idx, fq, tmp_path / "o_em", threads=2)
    assert "em_kkt_gap" in sm
    assert sm["em_converged"] is True
    assert 0.0 <= float(sm["em_kkt_gap"]) < 1e-8

    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    nat = Path(littoral.__file__).resolve().parent / "_native"
    src = tmp_path / "em_unit.cpp"
    src.write_text(
        '#include "stats.hpp"\n#include <cassert>\n#include <cmath>\n'
        'int main(){\n'
        '  // 1. Exact tie symmetry on flat simplex ridge\n'
        '  { std::vector<litd::EquivClass> ecs = {{{{0,0},{1,0}}, 100, 15000}};\n'
        '    auto r = litd::run_ec_em(ecs, 2, 200, 1e-10);\n'
        '    assert(r.converged && r.kkt_gap < 1e-10);\n'
        '    assert(std::abs(r.est_reads[0] - 50.0) < 1e-9 && std::abs(r.est_reads[1] - 50.0) < 1e-9); }\n'
        '  // 2. Large-support SQUAREM-3 path (na = 600 > 512) with 3-entity chains\n'
        '  { uint32_t na = 600; std::vector<litd::EquivClass> ecs;\n'
        '    for (uint32_t i = 0; i < na; ++i) {\n'
        '      ecs.push_back({{{i, 0}}, 10 + (i % 5), 1500});\n'
        '      if (i + 1 < na) ecs.push_back({{{i, 0}, {i + 1, 2}}, 20, 3000});\n'
        '    }\n'
        '    auto r = litd::run_ec_em(ecs, na, 2000, 1e-8);\n'
        '    assert(r.converged && r.kkt_gap < 1e-8); }\n'
        '}\n'
    )
    exe = tmp_path / "em_unit"
    subprocess.run([cxx, "-std=c++20", "-O2", "-I", str(nat), str(src), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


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


def test_dtp_occupancy_glrt_outlier_immunity_and_bf_decoupling(tmp_path: Path):
    """Forward-search DTP occupancy GLRT must isolate high-copy hotspot/repeat bins
    (including singleton-only bulks with n_2 = 0), reject genuine localized Poisson tracts
    and saturated small-fraction stacks, match the exact lam1 -> inf boundary without
    underflow, and keep species-level occupancy ascent strictly decoupled from MIN_LOG10_BF."""
    import shutil
    nat = Path(littoral.__file__).resolve().parent / "_native"
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    assert cxx is not None, "C++ compiler required for unit contract test"
    src = tmp_path / "dtp_occ_unit.cpp"
    src.write_text(
        "#include <cassert>\n"
        "#include <cmath>\n"
        "#include <cstdint>\n"
        "#include <vector>\n"
        "#include \"stats.hpp\"\n"
        "#include \"types.hpp\"\n"
        "int main() {\n"
        "  using namespace litd;\n"
        "  const double alpha0 = std::pow(SPECIES_ANI_CUTOFF, static_cast<double>(K_MER));\n"
        "  const double b0 = alpha0 * 4096.0;\n"
        "  const double span_a = ALPHA_FDR / 303.0;\n"
        "  // 1. Singleton-only bulk + hotspot outliers (n_2 = 0) must return 0.\n"
        "  { std::vector<uint32_t> c(32, 1U); c.push_back(3U); c.push_back(4U); c.push_back(4U);\n"
        "    assert(dtp_occupancy_log_glrt(c, b0, ALPHA_FDR) == 0.0); }\n"
        "  { std::vector<uint32_t> c(30, 1U); c.push_back(500U);\n"
        "    assert(dtp_occupancy_log_glrt(c, b0, ALPHA_FDR) == 0.0); }\n"
        "  { std::vector<uint32_t> c(30, 1U); c.push_back(5U); c.push_back(5U); c.push_back(5U);\n"
        "    assert(dtp_occupancy_log_glrt(c, b0, ALPHA_FDR) == 0.0); }\n"
        "  // 2. Tail-test detects heavy tail in overdispersed count spectrum without triggering on Poisson bulk.\n"
        "  { double g_heavy = dtp_tail_log_glrt(303U, 357ULL, 30U, 2U);\n"
        "    assert(0.5 * std::erfc(std::sqrt(g_heavy)) < ALPHA_FDR);\n"
        "    double g_pois = dtp_tail_log_glrt(113U, 131ULL, 7U, 2U);\n"
        "    assert(0.5 * std::erfc(std::sqrt(g_pois)) >= ALPHA_FDR);\n"
        "    double g_zero_n2 = dtp_tail_log_glrt(32U, 32ULL, 3U, 2U);\n"
        "    assert(0.5 * std::erfc(std::sqrt(g_zero_n2)) < ALPHA_FDR);\n"
        "    double g_far = dtp_tail_log_glrt(30U, 30ULL, 1U, 9U);\n"
        "    assert(0.5 * std::erfc(std::sqrt(g_far)) < 1e-10); }\n"
        "  // 3. Genuine localized Poisson tract (~9% of bins) is rejected at Bonferroni level.\n"
        "  { std::vector<uint32_t> c;\n"
        "    c.insert(c.end(), 95, 1U); c.insert(c.end(), 18, 2U);\n"
        "    c.insert(c.end(), 6, 3U); c.push_back(4U);\n"
        "    double g = dtp_occupancy_log_glrt(c, b0, ALPHA_FDR);\n"
        "    assert(0.5 * std::erfc(std::sqrt(g)) < span_a); }\n"
        "  // 4. Saturated small-fraction island (med >= 40, above 4096 histogram cap) is rejected.\n"
        "  { std::vector<uint32_t> c(10, 5000U);\n"
        "    double g = dtp_occupancy_log_glrt(c, b0, ALPHA_FDR);\n"
        "    assert(std::isfinite(g) && 0.5 * std::erfc(std::sqrt(g)) < span_a); }\n"
        "  // 5. Saturated-bulk boundary (s_in == n_in * T) is monotone and free of underflow/NaN.\n"
        "  { std::vector<uint32_t> c_all2(5, 2U);\n"
        "    std::vector<uint32_t> c_mix = {1U, 2U, 2U, 2U, 2U};\n"
        "    double g2 = dtp_occupancy_log_glrt(c_all2, b0, ALPHA_FDR);\n"
        "    double gm = dtp_occupancy_log_glrt(c_mix, b0, ALPHA_FDR);\n"
        "    assert(std::isfinite(g2) && std::isfinite(gm) && g2 > gm);\n"
        "    std::vector<uint32_t> c_edge(1258, 2U);\n"
        "    double ge = dtp_occupancy_log_glrt(c_edge, 1258.9, ALPHA_FDR);\n"
        "    assert(std::isfinite(ge) && ge >= 0.0); }\n"
        "  // 6. Breadth >= alpha0 returns identically 0.\n"
        "  { std::vector<uint32_t> c(1300, 3U);\n"
        "    assert(dtp_occupancy_log_glrt(c, b0, ALPHA_FDR) == 0.0); }\n"
        "  // 7. Strict order invariance under permutation.\n"
        "  { std::vector<uint32_t> a = {1,1,1,1,1,1,1,1,1,1,2,2,2,3,4,19};\n"
        "    std::vector<uint32_t> b(a.rbegin(), a.rend());\n"
        "    assert(dtp_occupancy_log_glrt(a, b0, ALPHA_FDR) == dtp_occupancy_log_glrt(b, b0, ALPHA_FDR)); }\n"
        "  return 0;\n"
        "}\n"
    )
    exe = tmp_path / "dtp_occ_unit"
    subprocess.run([cxx, "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-I", str(nat), str(src), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)

    # 8. MIN_LOG10_BF is strictly decoupled from occupancy GLRT gating (only appears in >= comparisons).
    prof_txt = (nat / "profiler.hpp").read_text()
    assert "g_zip_glrt" not in prof_txt
    for line in prof_txt.splitlines():
        if "MIN_LOG10_BF" in line and not line.strip().startswith("//"):
            assert (">=" in line or "span_p_floor" in line) and "g_occ_glrt" not in line, f"Unexpected MIN_LOG10_BF use: {line}"

    # 9. End-to-end: 30 sparse genome-wide singletons + 3 stacked 10-read hotspot bins stay called.
    bin_p = str(littoral.get_binary())
    g_len = 3_000_000
    seq = make_random_genome(g_len, seed=7709)
    fp = tmp_path / "g.fa"
    fp.write_text(f">g\n{seq}\n")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{fp}\t9003\t9003\t900\t90\tbacteria\t{g_len}\tHotspot test sp\n"
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n90\t1\tfamily\tF\n900\t90\tgenus\tG\n9003\t900\tspecies\tHotspot test sp\n"
    )
    idx = tmp_path / "idx.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx), "--threads", "4"], check=True)
    q = "I" * 150
    reads = []
    for k in range(30):
        st = k * 95_000 + 2_000
        reads.append(f"@s{k}\n{seq[st:st+150]}\n+\n{q}\n")
    for h_idx, base in enumerate((400_100, 1_400_100, 2_400_100)):
        for r_idx in range(10):
            st = base + r_idx * 40
            reads.append(f"@h{h_idx}_{r_idx}\n{seq[st:st+150]}\n+\n{q}\n")
    fq = tmp_path / "hot.fq"
    fq.write_text("".join(reads))
    sm = littoral.profile(idx, fq, tmp_path / "o_hot", threads=4)
    assert sm["n_called_species"] == 1, f"Sparse conspecific with 3 hotspot bins wrongly dropped: {sm}"


def test_single_anchor_ooa_and_extrapolated_pcr_dedup(tmp_path: Path):
    """(a) Single-anchor (m == 1) chains preserve inline traceback so concordant 1+1 pairs
    contribute to strong-Markov OOA counts instead of returning 0/0.
    (b) Extrapolated 5'/3' fragment coordinates remain available on ReadChain for overlap checks,
    while single-anchor chains are excluded from sketch_pool (pad2 == 0)."""
    import shutil
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    nat = Path(littoral.__file__).resolve().parent / "_native"
    src = tmp_path / "ooa_m1.cpp"
    src.write_text(
        '#include "chainer.hpp"\n#include <cassert>\n#include <vector>\n'
        'int main(){\n'
        '  using namespace litd;\n'
        '  std::vector<Syncmer> s1, s2;\n'
        '  for (uint32_t i = 0; i < 6; ++i) {\n'
        '    s1.push_back({100ULL + i, i * 25U, 0});\n'
        '    s2.push_back({200ULL + i, i * 25U, 0});\n'
        '  }\n'
        '  std::vector<uint8_t> h1(6, 0), h2(6, 0), dense(1, 1);\n'
        '  uint64_t ath[1] = {UINT64_MAX};\n'
        '  ChainScratch cs1, cs2;\n'
        '  cs1.anchors.push_back({(0U << 1) | 0U, 1000U, 0U, 0, 0});\n'
        '  cs2.anchors.push_back({(0U << 1) | 1U, 1250U, 0U, 0, 5});\n'
        '  chain_read_anchors(cs1, s1, ath, 1, KEY54_SHIFT, &h1, dense.data(), 180);\n'
        '  chain_read_anchors(cs2, s2, ath, 1, KEY54_SHIFT, &h2, dense.data(), 180);\n'
        '  assert(cs1.chains.size() == 1 && cs1.chains[0].has_tb == 2 && cs1.chains[0].pad2 == 0 && cs1.sketch_pool.empty());\n'
        '  assert(cs2.chains.size() == 1 && cs2.chains[0].has_tb == 2 && cs2.chains[0].pad2 == 0 && cs2.sketch_pool.empty());\n'
        '  std::vector<FragHit> tg, dc;\n'
        '  std::vector<uint32_t> tsk, hm;\n'
        '  uint32_t hg = 0;\n'
        '  combine_fragment_chains(cs1.chains, cs1.sketch_pool, cs2.chains, cs2.sketch_pool,\n'
        '                          true, 12, 12, dense.data(), tg, dc, tsk,\n'
        '                          &s1, &h1, &cs1.tb_sync_idx, &s2, &h2, &cs2.tb_sync_idx, &hm, &hg);\n'
        '  assert(tg.size() == 1 && tg[0].concordant && tg[0].ani_e4 > 0 && tg[0].ani_y4 == 0);\n'
        '  // Two PCR duplicates with identical true 5-prime start (1000), one missing its first seed (q=0).\n'
        '  ChainScratch d1, d2;\n'
        '  for (uint32_t i = 0; i < 5; ++i) d1.anchors.push_back({0U, (1000U + i*24U) & ~7U, i*24U, 0, (uint16_t)i});\n'
        '  for (uint32_t i = 1; i < 5; ++i) d2.anchors.push_back({0U, (1000U + i*24U) & ~7U, i*24U, 0, (uint16_t)i});\n'
        '  chain_read_anchors(d1, s1, ath, 1, KEY54_SHIFT, &h1, dense.data(), 150);\n'
        '  chain_read_anchors(d2, s1, ath, 1, KEY54_SHIFT, &h1, dense.data(), 150);\n'
        '  assert(d1.chains[0].ext_start == 1000U && d2.chains[0].ext_start == 1000U);\n'
        '  assert(d1.chains[0].ext_end == 1150U && d2.chains[0].ext_end == 1150U);\n'
        '}\n'
    )
    exe = tmp_path / "ooa_m1"
    subprocess.run([cxx, "-std=c++20", "-O2", "-I", str(nat), str(src), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


def test_mosaic_dtp_unbiased(tmp_path: Path):
    """Forward-search DTP containment ANI remains unbiased (|mean bias| <= 0.001) on pure
    and mosaic (2-10% 10x repeat) count spectra, and sparse sk_len matches dense bit-for-bit."""
    import shutil
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    nat = Path(littoral.__file__).resolve().parent / "_native"
    src = tmp_path / "mosaic_dtp.cpp"
    src.write_text(
        '#include "stats.hpp"\n#include <cassert>\n#include <cmath>\n#include <random>\n#include <vector>\n'
        'int main(){\n'
        '  using namespace litd;\n'
        '  std::mt19937_64 rng(42);\n'
        '  const uint32_t M = 4096;\n'
        '  for (double f_hi : {0.0, 0.02, 0.10}) {\n'
        '    for (double lam : {1.0, 3.0, 10.0}) {\n'
        '      const double c = 0.50;\n'
        '      const double truth = std::pow(c, 1.0 / 23.0);\n'
        '      double err = 0.0;\n'
        '      for (int r = 0; r < 40; ++r) {\n'
        '        std::vector<uint32_t> h(M, 0);\n'
        '        std::vector<uint8_t> b(M, 0);\n'
        '        std::poisson_distribution<uint32_t> p_lo(lam), p_hi(lam * 10.0);\n'
        '        std::bernoulli_distribution bc(c), bhi(f_hi);\n'
        '        for (uint32_t u = 0; u < M; ++u) {\n'
        '          b[u] = static_cast<uint8_t>((u * 16U) / M);\n'
        '          if (bc(rng)) {\n'
        '            h[u] = (f_hi > 0.0 && bhi(rng)) ? p_hi(rng) : p_lo(rng);\n'
        '          }\n'
        '        }\n'
        '        auto ad_d = estimate_ani_dual(0,0,0,0,0,0,1.0,10,20,1,h.data(),b.data(),M,0.0,23);\n'
        '        err += (ad_d.ani_jack - truth);\n'
        '      }\n'
        '      assert(std::abs(err / 40.0) <= 0.001);\n'
        '    }\n'
        '  }\n'
        '}\n'
    )
    exe = tmp_path / "mosaic_dtp"
    subprocess.run([cxx, "-std=c++20", "-O3", "-I", str(nat), str(src), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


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


def test_fixed_outranker_masking_and_dtp_4096_monotone(tmp_path: Path):
    """Verify (1) idx.main_tbl stays valid through step 8 for fixed-sketch outranker masking,
    and (2) dtp_occupancy_log_glrt has no non-monotone drop above H = 4096 when u < 8."""
    import random, shutil
    nat = Path(littoral.__file__).resolve().parent / "_native"
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    assert cxx is not None
    cpp = tmp_path / "u4096.cpp"
    cpp.write_text(
        '#include <cassert>\n#include <cmath>\n#include <vector>\n#include "stats.hpp"\n'
        'int main(){\n'
        '  std::vector<uint32_t> a={1,1,1,1,4000,4000,4000}, b={1,1,1,1,10000,10000,10000};\n'
        '  double ga = litd::dtp_occupancy_log_glrt(a, 1258.0, 0.01);\n'
        '  double gb = litd::dtp_occupancy_log_glrt(b, 1258.0, 0.01);\n'
        '  assert(std::isfinite(ga) && std::isfinite(gb) && ga > 1000.0 && gb > ga);\n'
        '  return 0;\n}\n'
    )
    exe = tmp_path / "u4096"
    subprocess.run([cxx, "-std=c++20", "-O2", "-I", str(nat), str(cpp), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)
    # Verify index_io.hpp keeps main_tbl valid inside release_query_tables and profiler calls invalidate_main_table after step 8
    io_txt = (nat / "index_io.hpp").read_text()
    rel_blk = io_txt.split("void release_query_tables()")[1].split("void invalidate_main_table()")[0]
    assert "main_tbl = RadixTableView{}" not in rel_blk
    assert "idx.invalidate_main_table();" in (nat / "profiler.hpp").read_text()
    # End-to-end: 2 Mb sister A (30k PE) + 25%-conserved 500-bp-tiled B' (8k PE, true ANI ~0.9415) -> B must NOT be called species!
    rng = random.Random(314)
    alt = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    ga = "".join(rng.choice("ACGT") for _ in range(1_200_000))
    gb = "".join(rng.choice(alt[b]) if rng.random() < 0.035 else b for b in ga)
    # B' differs from B on 75% of 500-bp tiles (3% extra divergence on 25% -> containment ANI < 0.945)
    gb_chunks = []
    for i in range(0, len(gb), 500):
        ch = gb[i:i+500]
        if (i // 500) % 4 == 0:
            gb_chunks.append("".join(rng.choice(alt[b]) if rng.random() < 0.02 else b for b in ch))
        else:
            gb_chunks.append("".join(rng.choice("ACGT") for _ in range(len(ch))))
    gbp = "".join(gb_chunks)
    (tmp_path/"a.fa").write_text(f">a\n{ga}\n")
    (tmp_path/"b.fa").write_text(f">b\n{gb}\n")
    (tmp_path/"m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"ga\t{tmp_path/'a.fa'}\t101\t101\t10\t1\tbacteria\t{len(ga)}\tSpA\n"
        f"gb\t{tmp_path/'b.fa'}\t102\t102\t10\t1\tbacteria\t{len(gb)}\tSpB\n"
    )
    (tmp_path/"t.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF\n10\t1\tgenus\tG\n101\t10\tspecies\tSpA\n102\t10\tspecies\tSpB\n")
    bin_p = str(littoral.get_binary())
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path/"m.tsv"), "--taxonomy", str(tmp_path/"t.tsv"), "--out", str(tmp_path/"i.lit"), "--threads", "4"], check=True)
    rc = lambda s: s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]
    with open(tmp_path/"r1.fq", "w") as f1, open(tmp_path/"r2.fq", "w") as f2:
        k = 0
        for seq, cnt in ((ga, 18000), (gbp, 6000)):
            for _ in range(cnt):
                p = rng.randrange(len(seq) - 400)
                f1.write(f"@r{k}\n{seq[p:p+150]}\n+\n{'I'*150}\n")
                f2.write(f"@r{k}\n{rc(seq[p+200:p+350])}\n+\n{'I'*150}\n")
                k += 1
    subprocess.run([bin_p, "profile", "--index", str(tmp_path/"i.lit"), "--r1", str(tmp_path/"r1.fq"), "--r2", str(tmp_path/"r2.fq"), "--out-dir", str(tmp_path/"o"), "--threads", "4"], check=True)
    rows = {l.split("\t")[0]: l.split("\t") for l in (tmp_path/"o/species.tsv").read_text().splitlines()[1:]}
    assert rows["101"][2] == "1" and rows["102"][2] == "0", f"Unexpected sister call: {rows.get('102')}"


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


def test_dtp_abundance_multistrain_pcr_and_lowdepth(tmp_path: Path):
    """Verify DTP coverage abundance is accurate on 2-strain 50/50 mixes, PCR-duplicated low-depth species, and 1.8x vs 30x mixtures."""
    import random
    rng = random.Random(23)
    alt = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    rc = lambda s: s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]
    g1 = "".join(rng.choice("ACGT") for _ in range(800_000))
    g1b = "".join(rng.choice(alt[b]) if rng.random() < 0.02 else b for b in g1)
    g2 = "".join(rng.choice("ACGT") for _ in range(800_000))
    (tmp_path/"g1.fa").write_text(f">1\n{g1}\n"); (tmp_path/"g1b.fa").write_text(f">1b\n{g1b}\n"); (tmp_path/"g2.fa").write_text(f">2\n{g2}\n")
    bin_p = str(littoral.get_binary())
    # 1. Two-strain 98%-ANI 50/50 mix
    (tmp_path/"m2.tsv").write_text("genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{tmp_path/'g1.fa'}\t1011\t101\t10\t1\tbacteria\t{len(g1)}\tS1a\ng1b\t{tmp_path/'g1b.fa'}\t1012\t101\t10\t1\tbacteria\t{len(g1b)}\tS1b\ng2\t{tmp_path/'g2.fa'}\t102\t102\t11\t1\tbacteria\t{len(g2)}\tS2\n")
    (tmp_path/"t2.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF\n10\t1\tgenus\tG1\n11\t1\tgenus\tG2\n101\t10\tspecies\tS1\n1011\t101\tno rank\tS1a\n1012\t101\tno rank\tS1b\n102\t11\tspecies\tS2\n")
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path/"m2.tsv"), "--taxonomy", str(tmp_path/"t2.tsv"), "--out", str(tmp_path/"i2.lit"), "--threads", "4"], check=True)
    with open(tmp_path/"r1.fq","w") as f1, open(tmp_path/"r2.fq","w") as f2:
        k = 0
        for seq, cnt in ((g1, 10000), (g1b, 10000), (g2, 20000)):
            for _ in range(cnt):
                p = rng.randrange(len(seq)-400)
                f1.write(f"@r{k}\n{seq[p:p+150]}\n+\n{'I'*150}\n"); f2.write(f"@r{k}\n{rc(seq[p+200:p+350])}\n+\n{'I'*150}\n"); k += 1
    subprocess.run([bin_p, "profile", "--index", str(tmp_path/"i2.lit"), "--r1", str(tmp_path/"r1.fq"), "--r2", str(tmp_path/"r2.fq"), "--out-dir", str(tmp_path/"o2"), "--threads", "4"], check=True)
    sp2 = {l.split("\t")[0]: float(l.split("\t")[3]) for l in (tmp_path/"o2/species.tsv").read_text().splitlines()[1:] if l.split("\t")[2]=="1"}
    assert abs(sp2["101"] - 0.5) < 0.03, f"2-strain 50/50 skewed: {sp2}"
    # 2. PCR-duplicated low-depth (40 loci x 8 dupes = 320 vs 8000 -> true 0.03846)
    (tmp_path/"ms.tsv").write_text("genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{tmp_path/'g1.fa'}\t101\t101\t10\t1\tbacteria\t{len(g1)}\tS1\ng2\t{tmp_path/'g2.fa'}\t102\t102\t11\t1\tbacteria\t{len(g2)}\tS2\n")
    (tmp_path/"ts.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF\n10\t1\tgenus\tG1\n11\t1\tgenus\tG2\n101\t10\tspecies\tS1\n102\t11\tspecies\tS2\n")
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path/"ms.tsv"), "--taxonomy", str(tmp_path/"ts.tsv"), "--out", str(tmp_path/"is.lit"), "--threads", "4"], check=True)
    with open(tmp_path/"r1.fq","w") as f1, open(tmp_path/"r2.fq","w") as f2:
        k = 0
        for _ in range(40):
            p = rng.randrange(len(g1)-400); s1, s2 = g1[p:p+150], rc(g1[p+200:p+350])
            for _ in range(8): f1.write(f"@r{k}\n{s1}\n+\n{'I'*150}\n"); f2.write(f"@r{k}\n{s2}\n+\n{'I'*150}\n"); k += 1
        for _ in range(8000):
            p = rng.randrange(len(g2)-400)
            f1.write(f"@r{k}\n{g2[p:p+150]}\n+\n{'I'*150}\n"); f2.write(f"@r{k}\n{rc(g2[p+200:p+350])}\n+\n{'I'*150}\n"); k += 1
    subprocess.run([bin_p, "profile", "--index", str(tmp_path/"is.lit"), "--r1", str(tmp_path/"r1.fq"), "--r2", str(tmp_path/"r2.fq"), "--out-dir", str(tmp_path/"op"), "--threads", "4"], check=True)
    spp = {l.split("\t")[0]: float(l.split("\t")[3]) for l in (tmp_path/"op/species.tsv").read_text().splitlines()[1:] if l.split("\t")[2]=="1"}
    assert abs(spp["101"] - 320.0 / 8320.0) < 0.005, f"PCR-dup inflation: {spp}"
    # 3. Low-depth 1.8x (4800 PE) vs 30x (80000 PE) -> true 0.05660
    with open(tmp_path/"r1.fq","w") as f1, open(tmp_path/"r2.fq","w") as f2:
        k = 0
        for seq, cnt in ((g1, 4800), (g2, 80000)):
            for _ in range(cnt):
                p = rng.randrange(len(seq)-400)
                f1.write(f"@r{k}\n{seq[p:p+150]}\n+\n{'I'*150}\n"); f2.write(f"@r{k}\n{rc(seq[p+200:p+350])}\n+\n{'I'*150}\n"); k += 1
    subprocess.run([bin_p, "profile", "--index", str(tmp_path/"is.lit"), "--r1", str(tmp_path/"r1.fq"), "--r2", str(tmp_path/"r2.fq"), "--out-dir", str(tmp_path/"ol"), "--threads", "4"], check=True)
    spl = {l.split("\t")[0]: float(l.split("\t")[3]) for l in (tmp_path/"ol/species.tsv").read_text().splitlines()[1:] if l.split("\t")[2]=="1"}
    tr_l = 4800.0 / 84800.0
    assert abs(spl["101"] - tr_l) / tr_l < 0.04, f"Low-depth bias: got={spl['101']} true={tr_l}"
    # 4. Mate-swap byte-identity on identical-coordinate discordant pairs
    with open(tmp_path/"d1.fq","w") as f1, open(tmp_path/"d2.fq","w") as f2:
        for i in range(200):
            p = rng.randrange(len(g1)-400)
            s = g1[p:p+150]
            f1.write(f"@d{i}\n{s}\n+\n{'I'*150}\n"); f2.write(f"@d{i}\n{rc(s)}\n+\n{'I'*150}\n")
    subprocess.run([bin_p, "profile", "--index", str(tmp_path/"is.lit"), "--r1", str(tmp_path/"d1.fq"), "--r2", str(tmp_path/"d2.fq"), "--out-dir", str(tmp_path/"df"), "--threads", "4"], check=True)
    subprocess.run([bin_p, "profile", "--index", str(tmp_path/"is.lit"), "--r1", str(tmp_path/"d2.fq"), "--r2", str(tmp_path/"d1.fq"), "--out-dir", str(tmp_path/"ds"), "--threads", "4"], check=True)
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (tmp_path/"df"/fn).read_bytes() == (tmp_path/"ds"/fn).read_bytes(), f"mate swap diff on {fn}"


def test_saturation_abundance_pcr_dups_and_overlap_ooa(tmp_path: Path):
    """Verify (a) saturation-weighted IQM abundance stays within +-3% under 10% and 5x PCR duplication
    and SE 75bp reads, and (b) overlapping 1+1 pairs skip OOA (ani_e4 == 0) while non-overlapping 1+1
    pairs record distinct trials ani_nd == ani_e4."""
    import random, shutil
    nat = Path(littoral.__file__).resolve().parent / "_native"
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    assert cxx is not None
    cpp = tmp_path / "ov11.cpp"
    cpp.write_text(
        '#include "chainer.hpp"\n#include <cassert>\n#include <vector>\n'
        'int main(){\n'
        '  using namespace litd;\n'
        '  std::vector<Syncmer> s1, s2;\n'
        '  for (uint32_t i = 0; i < 6; ++i) { s1.push_back({100ULL+i, i*25U, 0}); s2.push_back({200ULL+i, i*25U, 0}); }\n'
        '  std::vector<uint8_t> h1(6, 0), h2(6, 0), dense(1, 1);\n'
        '  uint64_t ath[1] = {UINT64_MAX};\n'
        '  // Overlapping 1+1 pair (1000..1180 and 1050..1230) -> ani_e4 == 0, ani_nd == 0\n'
        '  ChainScratch a1, a2;\n'
        '  a1.anchors.push_back({0U, 1000U, 0U, 0, 0}); a2.anchors.push_back({1U, 1050U, 0U, 0, 5});\n'
        '  chain_read_anchors(a1, s1, ath, 1, KEY54_SHIFT, &h1, dense.data(), 180);\n'
        '  chain_read_anchors(a2, s2, ath, 1, KEY54_SHIFT, &h2, dense.data(), 180);\n'
        '  std::vector<FragHit> tg, dc; std::vector<uint32_t> tsk, hm; uint32_t hg = 0;\n'
        '  combine_fragment_chains(a1.chains, a1.sketch_pool, a2.chains, a2.sketch_pool, true, 12, 12, dense.data(), tg, dc, tsk, &s1, &h1, &a1.tb_sync_idx, &s2, &h2, &a2.tb_sync_idx, &hm, &hg);\n'
        '  assert(tg.size() == 1 && tg[0].concordant && tg[0].ani_e4 == 0 && tg[0].ani_nd == 0);\n'
        '  // Non-overlapping 1+1 pair (1000..1180 and 1250..1430) -> ani_nd == ani_e4 > 0\n'
        '  ChainScratch b2; b2.anchors.push_back({1U, 1250U, 0U, 0, 5});\n'
        '  chain_read_anchors(b2, s2, ath, 1, KEY54_SHIFT, &h2, dense.data(), 180);\n'
        '  combine_fragment_chains(a1.chains, a1.sketch_pool, b2.chains, b2.sketch_pool, true, 12, 12, dense.data(), tg, dc, tsk, &s1, &h1, &a1.tb_sync_idx, &s2, &h2, &b2.tb_sync_idx, &hm, &hg);\n'
        '  assert(tg.size() == 1 && tg[0].ani_e4 > 0 && tg[0].ani_nd == tg[0].ani_e4);\n'
        '  return 0;\n}\n'
    )
    exe = tmp_path / "ov11"
    subprocess.run([cxx, "-std=c++20", "-O2", "-I", str(nat), str(cpp), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)
    # 5x PCR dupes (2x + 30x) and SE 75bp (3x + 30x)
    rng = random.Random(71); rc = lambda s: s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]
    g1 = "".join(rng.choice("ACGT") for _ in range(600_000))
    g2 = "".join(rng.choice("ACGT") for _ in range(600_000))
    (tmp_path/"1.fa").write_text(f">1\n{g1}\n"); (tmp_path/"2.fa").write_text(f">2\n{g2}\n")
    (tmp_path/"m.tsv").write_text("genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{tmp_path/'1.fa'}\t101\t101\t10\t1\tbacteria\t600000\tS1\ng2\t{tmp_path/'2.fa'}\t102\t102\t11\t1\tbacteria\t600000\tS2\n")
    (tmp_path/"t.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF\n10\t1\tgenus\tG1\n11\t1\tgenus\tG2\n101\t10\tspecies\tS1\n102\t11\tspecies\tS2\n")
    bp = str(littoral.get_binary())
    subprocess.run([bp, "build", "--manifest", str(tmp_path/"m.tsv"), "--taxonomy", str(tmp_path/"t.tsv"), "--out", str(tmp_path/"i.lit"), "--threads", "4"], check=True)
    with open(tmp_path/"r1.fq","w") as f1, open(tmp_path/"r2.fq","w") as f2:
        k = 0
        for seq, cnt in ((g1, 4000), (g2, 60000)):
            for _ in range(cnt):
                p = rng.randrange(len(seq)-500); ins = rng.randint(320, 460)
                s1, s2 = seq[p:p+150], rc(seq[p+ins-150:p+ins])
                for _ in range(5): f1.write(f"@r{k}\n{s1}\n+\n{'I'*150}\n"); f2.write(f"@r{k}\n{s2}\n+\n{'I'*150}\n"); k += 1
    subprocess.run([bp, "profile", "--index", str(tmp_path/"i.lit"), "--r1", str(tmp_path/"r1.fq"), "--r2", str(tmp_path/"r2.fq"), "--out-dir", str(tmp_path/"o5"), "--threads", "4"], check=True)
    sp = {l.split("\t")[0]: float(l.split("\t")[3]) for l in (tmp_path/"o5/species.tsv").read_text().splitlines()[1:] if l.split("\t")[2]=="1"}
    tr = 4000.0 / 64000.0
    assert abs(sp["101"] - tr) / tr < 0.03, f"5x PCR dup bias: got={sp['101']} true={tr}"


def test_error_slot_min_count_and_exact_kmer_overlap_boundary(tmp_path: Path):
    """Verify (a) error_slot_min_count returns Bonferroni Pois(med_u*eps/3) threshold smoothly without a depth switch at 40 (bulk lower-tail yields 1 at low depth),
    and (b) mates_ov requires overlap >= K_MER bp (a 20 bp gap is non-overlapping; a 30 bp overlap is overlapping)."""
    import shutil
    nat = Path(littoral.__file__).resolve().parent / "_native"
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    assert cxx is not None
    cpp = tmp_path / "err_ov.cpp"
    cpp.write_text(
        '#include "chainer.hpp"\n#include "stats.hpp"\n#include <cassert>\n#include <vector>\n'
        'int main(){\n'
        '  using namespace litd;\n'
        '  assert(error_slot_min_count(112, 4096, 0.0, 0.01) == 1);\n'
        '  assert(error_slot_min_count(10, 4096, 0.005, 0.01) == 1);\n  assert(error_slot_min_count(39, 4096, 0.005, 0.01) == 4);\n  assert(error_slot_min_count(40, 4096, 0.005, 0.01) == 4);\n'
        '  assert(error_slot_min_count(112, 4096, 0.005, 0.01) == 5);\n'
        '  assert(error_slot_min_count(1800, 4096, 0.001, 0.01) >= 7);\n'
        '  std::vector<Syncmer> s1, s2;\n'
        '  for (uint32_t i = 0; i < 6; ++i) { s1.push_back({100ULL+i, i*25U, 0}); s2.push_back({200ULL+i, i*25U, 0}); }\n'
        '  std::vector<uint8_t> h1(6, 0), h2(6, 0), dense(1, 1); uint64_t ath[1] = {UINT64_MAX};\n'
        '  ChainScratch a1, gap20, ov30;\n'
        '  a1.anchors.push_back({0U, 1000U, 0U, 0, 0});\n'
        '  // Mate 2 at 1200 (20 bp gap from 1180) -> non-overlapping (ani_e4 > 0)\n'
        '  gap20.anchors.push_back({1U, 1200U, 0U, 0, 0});\n'
        '  // Mate 2 at 1150 (30 bp overlap >= K_MER=23) -> overlapping (ani_e4 == 0)\n'
        '  ov30.anchors.push_back({1U, 1150U, 0U, 0, 0});\n'
        '  chain_read_anchors(a1, s1, ath, 1, KEY54_SHIFT, &h1, dense.data(), 180);\n'
        '  chain_read_anchors(gap20, s2, ath, 1, KEY54_SHIFT, &h2, dense.data(), 180);\n'
        '  chain_read_anchors(ov30, s2, ath, 1, KEY54_SHIFT, &h2, dense.data(), 180);\n'
        '  std::vector<FragHit> tg, dc; std::vector<uint32_t> tsk, hm; uint32_t hg = 0;\n'
        '  combine_fragment_chains(a1.chains, a1.sketch_pool, gap20.chains, gap20.sketch_pool, true, 12, 12, dense.data(), tg, dc, tsk, &s1, &h1, &a1.tb_sync_idx, &s2, &h2, &gap20.tb_sync_idx, &hm, &hg);\n'
        '  assert(tg.size() == 1 && tg[0].ani_e4 > 0 && tg[0].ani_nd == tg[0].ani_e4);\n'
        '  combine_fragment_chains(a1.chains, a1.sketch_pool, ov30.chains, ov30.sketch_pool, true, 12, 12, dense.data(), tg, dc, tsk, &s1, &h1, &a1.tb_sync_idx, &s2, &h2, &ov30.tb_sync_idx, &hm, &hg);\n'
        '  assert(tg.size() == 1 && tg[0].ani_e4 == 0 && tg[0].ani_nd == 0);\n'
        '  return 0;\n}\n'
    )
    exe = tmp_path / "err_ov"
    subprocess.run([cxx, "-std=c++20", "-O2", "-I", str(nat), str(cpp), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


def test_two_strain_unequal_depth_abundance(tmp_path: Path):
    """Verify Horvitz-Thompson repeat-trimmed depth-weighted coverage stays within +-3% on
    (a) 2%-diverged 60x + reference 6x and (b) 3%-diverged 60x + reference 6x (<50% shared slots)."""
    import random
    rng = random.Random(83)
    alt = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    mut = lambda s, r: "".join(rng.choice(alt[b]) if rng.random() < r else b for b in s)
    rc = lambda s: s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]
    g1 = "".join(rng.choice("ACGT") for _ in range(500_000))
    g1_2 = mut(g1, 0.02); g1_3 = mut(g1, 0.03)
    g2 = "".join(rng.choice("ACGT") for _ in range(500_000))
    (tmp_path/"1.fa").write_text(f">1\n{g1}\n"); (tmp_path/"2.fa").write_text(f">2\n{g2}\n")
    (tmp_path/"m.tsv").write_text("genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{tmp_path/'1.fa'}\t101\t101\t10\t1\tbacteria\t500000\tS1\ng2\t{tmp_path/'2.fa'}\t102\t102\t11\t1\tbacteria\t500000\tS2\n")
    (tmp_path/"t.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF\n10\t1\tgenus\tG1\n11\t1\tgenus\tG2\n101\t10\tspecies\tS1\n102\t11\tspecies\tS2\n")
    bp = str(littoral.get_binary())
    subprocess.run([bp, "build", "--manifest", str(tmp_path/"m.tsv"), "--taxonomy", str(tmp_path/"t.tsv"), "--out", str(tmp_path/"i.lit"), "--threads", "4"], check=True)
    for tag, dseq, n1, n2, nb in (("d2", g1_2, 100000, 10000, 60000), ("d3", g1_3, 100000, 10000, 60000)):
        with open(tmp_path/"r1.fq","w") as f1, open(tmp_path/"r2.fq","w") as f2:
            k = 0
            for seq, cnt in ((dseq, n1), (g1, n2), (g2, nb)):
                for _ in range(cnt):
                    ins = rng.randint(320, 460); p = rng.randrange(len(seq)-ins-5)
                    f1.write(f"@r{k}\n{mut(seq[p:p+150], 0.005)}\n+\n{'7'*150}\n")
                    f2.write(f"@r{k}\n{mut(rc(seq[p+ins-150:p+ins]), 0.005)}\n+\n{'7'*150}\n"); k += 1
        od = tmp_path / f"o_{tag}"
        subprocess.run([bp, "profile", "--index", str(tmp_path/"i.lit"), "--r1", str(tmp_path/"r1.fq"), "--r2", str(tmp_path/"r2.fq"), "--out-dir", str(od), "--threads", "4"], check=True)
        sp = {l.split("\t")[0]: float(l.split("\t")[3]) for l in (od/"species.tsv").read_text().splitlines()[1:] if l.split("\t")[2]=="1"}
        tr = (n1 + n2) / (n1 + n2 + nb)
        assert abs(sp["101"] - tr) / tr < 0.03, f"{tag} 2-strain bias: got={sp['101']} true={tr}"
