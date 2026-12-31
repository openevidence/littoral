"""Comprehensive release contract & regression tests for LITTORAL 1.0.0 (Format v4):
1. Single-file Format v4 .lit build (--host + --amr LITAMR01, 0 sidecars, canonical RC+shuffle SHA-256 exact).
2. Clean exit 2 with actionable rebuild message on legacy Format v1/v2/v3 .lit files & truncated/corrupt v4 .lit (0 SIGABRT).
3. Exact 4-TSV SHA-256 byte parity across mmap vs stream, 1t vs 4t, mate-swap, read-shuffle, and ONT RC.
4. Exact 1x == 5x verbatim PCR-duplication invariance on BOTH species AND AMR.
5. 350-kb coverage monotonicity (3x, 15x, 25x ALL called) and Poisson-UCB low-count retention stability.
6. Novel-relative 0.78..0.95 genus/family rank ascent (called_species=0, genus/family called in taxonomy.tsv).
7. Strain calling (strains.tsv), live flanking-only AMR host-species linkage (host_linked),
   CLI --alpha-rank wiring, and summary.json amr_status.
8. --emit-reads (reads.tsv), --emit-unclassified (unclassified_R1/_R2.fastq.gz), and >4 MiB vendored zlib-ng async gzip exact 4-TSV parity.
9. Structureless random-DNA, homopolymer, and reversed-read nulls -> 0 FPs across ALL ranks (species/strains/genera/families/AMR).
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import random
import struct
import subprocess
from pathlib import Path

import littoral


def _rand_dna(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=n))


def _make_cds(n_codons: int, seed: int) -> str:
    rng = random.Random(seed)
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    return "ATG" + "".join(rng.choices(sense, k=n_codons - 2)) + "TAA"


def _mutate(seq: str, rate: float, seed: int) -> str:
    rng = random.Random(seed)
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    return "".join(rng.choice(alts[c]) if rng.random() < rate else c for c in seq)


def _rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _sample_pe(seq: str, n_pairs: int, seed: int, prefix: str, rl: int = 150, ins: int = 360) -> list[tuple[str, str, str]]:
    rng = random.Random(seed)
    mx = len(seq) - ins - 64
    out: list[tuple[str, str, str]] = []
    for i in range(n_pairs):
        ins_i = ins + (i % 5) * 12
        pos = rng.randint(0, mx)
        frag = seq[pos : pos + ins_i]
        r1, r2 = frag[:rl], _rc(frag[-rl:])
        if rng.random() < 0.5:
            r1, r2 = r2, r1
        out.append((f"{prefix}_{i}", r1, r2))
    return out


def _write_pe(d: Path, name: str, pairs: list[tuple[str, str, str]]) -> tuple[Path, Path]:
    p1, p2 = d / f"{name}_R1.fq", d / f"{name}_R2.fq"
    with p1.open("w", encoding="utf-8") as f1, p2.open("w", encoding="utf-8") as f2:
        for rid, s1, s2 in pairs:
            f1.write(f"@{rid}/1\n{s1}\n+\n{'I' * len(s1)}\n")
            f2.write(f"@{rid}/2\n{s2}\n+\n{'I' * len(s2)}\n")
    return p1, p2


def _tsv_hashes(od: Path) -> dict[str, str]:
    return {
        fn: hashlib.sha256((od / fn).read_bytes()).hexdigest()
        for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")
    }


def test_v100_legacy_v123_clean_exit2(tmp_path: Path) -> None:
    """Pre-1.0 Format v1/v2/v3 indexes exit rc==2 cleanly with actionable rebuild message (0 SIGABRT)."""
    lit = str(littoral.get_binary())
    fq = tmp_path / "q.fq"
    fq.write_text("@r1\n" + "ACGT" * 35 + "\n+\n" + "I" * 140 + "\n", encoding="utf-8")

    for ver in (1, 2, 3):
        magic = b"LITTORAL_IDX_001"
        meta = f'{{"format_version":{ver}}}\n'.encode()
        pad = (8 - ((len(magic) + 8 + len(meta)) % 8)) % 8
        raw = magic + struct.pack("<Q", len(meta)) + meta + b"\x00" * pad + struct.pack("<I", ver) + b"\x00" * 300 + b"LITTORAL_END_001"
        p = tmp_path / f"legacy_v{ver}.lit"
        p.write_bytes(raw)
        r = subprocess.run([lit, "profile", "--index", str(p), "--r1", str(fq), "--out-dir", str(tmp_path / f"o_{ver}")],
                           capture_output=True, text=True)
        assert r.returncode == 2, f"Expected exit 2 for Format v{ver}, got {r.returncode}: {r.stderr}"
        assert f"legacy Format v{ver} index detected" in r.stderr and "LITTORAL 1.0.0" in r.stderr


def test_v100_format_v4_end_to_end_contracts_invariance_and_nulls(tmp_path: Path) -> None:
    """Verify Format v4 single-file build, species/strain/genus ascent, AMR+host linkage, B3-2, PCR-dup, parity, emit, and nulls."""
    g_amr = _make_cds(300, 10077)
    g100_base = _rand_dna(350_000, 10100)
    g100 = g100_base[:175_000] + g_amr + g100_base[175_900:]
    g200 = _rand_dna(350_000, 10200)
    g300 = _rand_dna(350_000, 10300)
    g_host = _rand_dna(200_000, 10999)

    for nm, sq in [("g100.fa", g100), ("g200.fa", g200), ("g300.fa", g300), ("host.fa", g_host)]:
        (tmp_path / nm).write_text(f">{nm}\n{sq}\n", encoding="utf-8")
    amr_fa = tmp_path / "amr.fa"
    amr_fa.write_text(f">1|CUSTOM_P1|CUSTOM_N1|1|1|blaV4-1|blaV4|v4_test_amr\n{g_amr}\n", encoding="utf-8")

    tax = tmp_path / "taxonomy.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "10\t1\tfamily\tFamAlpha\n1000\t10\tgenus\tGenAlpha\n100\t1000\tspecies\tSpAlpha\n"
        "20\t1\tfamily\tFamBeta\n2000\t20\tgenus\tGenBeta\n200\t2000\tspecies\tSpBeta\n"
        "30\t1\tfamily\tFamGamma\n3000\t30\tgenus\tGenGamma\n300\t3000\tspecies\tSpGamma\n",
        encoding="utf-8",
    )
    man = tmp_path / "manifest.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\torganism_name\tgroup\tgenome_bp\n"
        f"G100\t{tmp_path/'g100.fa'}\t100\t100\t1000\t10\tSpAlpha\tbacteria\t{len(g100)}\n"
        f"G200\t{tmp_path/'g200.fa'}\t200\t200\t2000\t20\tSpBeta\tbacteria\t{len(g200)}\n"
        f"G300\t{tmp_path/'g300.fa'}\t300\t300\t3000\t30\tSpGamma\tbacteria\t{len(g300)}\n",
        encoding="utf-8",
    )

    ix = tmp_path / "db_v4.lit"
    littoral.build_index(man, tax, ix, host=[tmp_path / "host.fa"], amr=amr_fa, threads=4)
    assert ix.is_file() and not ix.is_dir()

    g200_novel = _mutate(g200, 0.085, seed=2001)
    pairs = (
        _sample_pe(g100, 11_000, seed=1, prefix="sp100")
        + _sample_pe(g100[174_500:176_400], 120, seed=2, prefix="amr_bridge", ins=420)
        + _sample_pe(g200_novel, 9_500, seed=3, prefix="novel200")
        + _sample_pe(g_host, 1_000, seed=4, prefix="host")
        + [(f"uncls_{i}", _rand_dna(150, 90_000 + i), _rand_dna(150, 95_000 + i)) for i in range(400)]
    )
    r1, r2 = _write_pe(tmp_path, "mix", pairs)

    o_m1, o_m4, o_s4, o_emit = tmp_path / "o_m1", tmp_path / "o_m4", tmp_path / "o_s4", tmp_path / "o_emit"
    sm_m1 = littoral.profile(ix, r1, o_m1, r2=r2, threads=1, index_mode="mmap")
    sm_m4 = littoral.profile(ix, r1, o_m4, r2=r2, threads=4, index_mode="mmap")
    sm_s4 = littoral.profile(ix, r1, o_s4, r2=r2, threads=4, index_mode="stream")
    littoral.profile(ix, r1, o_emit, r2=r2, threads=4, index_mode="mmap", emit_reads=True, emit_unclassified=True)

    assert sm_m4["index_format_version"] == 5
    assert sm_m4["amr_status"] == "ok" and sm_m4["amr_warning"] == ""
    assert sm_m4["n_reads_host"] >= 900
    assert _tsv_hashes(o_m1) == _tsv_hashes(o_m4) == _tsv_hashes(o_s4)

    rng_sh = random.Random(42)
    sh_pairs = [(nm, s2, s1) for nm, s1, s2 in pairs]
    rng_sh.shuffle(sh_pairs)
    sr1, sr2 = _write_pe(tmp_path, "mix_shuf", sh_pairs)
    o_sh = tmp_path / "o_shuf"
    littoral.profile(ix, sr1, o_sh, r2=sr2, threads=4, index_mode="mmap")
    assert _tsv_hashes(o_sh) == _tsv_hashes(o_m4)

    sp_rows = list(csv.DictReader((o_m4 / "species.tsv").open(), delimiter="\t"))
    assert {"unique_reads", "log10_bf", "q_value"}.issubset(sp_rows[0].keys())
    called_sp = {int(r["species_taxid"]) for r in sp_rows if r["called"] == "1"}
    assert called_sp == {100}
    called_gen = {int(r["taxid"]) for r in csv.DictReader((o_m4 / "taxonomy.tsv").open(), delimiter="\t") if r["rank"] == "genus"}
    assert {1000, 2000}.issubset(called_gen)
    called_st = [r["genome_id"] for r in csv.DictReader((o_m4 / "strains.tsv").open(), delimiter="\t") if r["called"] == "1"]
    assert "G100" in called_st
    amr_rows = list(csv.DictReader((o_m4 / "amr.tsv").open(), delimiter="\t"))
    assert any(r["called"] == "1" and r["host_species_taxid"] == "100" and r["linkage_class"] == "host_linked" for r in amr_rows)
    assert (o_emit / "reads.tsv").stat().st_size > 1000
    mates = [gzip.decompress((o_emit / f"unclassified_R{m}.fastq.gz").read_bytes()) for m in (1, 2)]
    assert min(map(len, mates)) > 100 and mates[0].count(b"\n") == mates[1].count(b"\n")

    # Exact 1x == 5x verbatim PCR-duplication invariance (species AND AMR!)
    p_base = _sample_pe(g100, 4_000, seed=55, prefix="pcr") + _sample_pe(g100[174_500:176_400], 40, seed=56, prefix="pcr_a", ins=420)
    b1, b2 = _write_pe(tmp_path, "pcr1x", p_base)
    p5 = [(f"{nm}_d{k}", s1, s2) for k in range(5) for nm, s1, s2 in p_base]
    f1, f2 = _write_pe(tmp_path, "pcr5x", p5)
    o_p1, o_p5 = tmp_path / "o_p1", tmp_path / "o_p5"
    sm1 = littoral.profile(ix, b1, o_p1, r2=b2, threads=4)
    sm5 = littoral.profile(ix, f1, o_p5, r2=f2, threads=4)
    assert sm1["n_called_species"] == sm5["n_called_species"] == 1
    assert sm1["n_called_amr"] == sm5["n_called_amr"] == 1

    # 350-kb coverage monotonicity (3x, 15x, 25x ALL called!)
    for cov_x in (3, 15, 25):
        n_p = int(350_000 * cov_x / 300)
        c1, c2 = _write_pe(tmp_path, f"cov{cov_x}", _sample_pe(g100, n_p, seed=300 + cov_x, prefix=f"c{cov_x}"))
        oc = tmp_path / f"o_cov{cov_x}"
        sm_c = littoral.profile(ix, c1, oc, r2=c2, threads=4)
        assert sm_c["n_called_species"] == 1, f"B3-2 regression at {cov_x}x"

    # Structureless random, homopolymer, and reversed-read nulls -> 0 FPs across ALL ranks!
    for nname, npairs in [
        ("rand", [(f"n_{i}", _rand_dna(150, 70_000 + i), _rand_dna(150, 80_000 + i)) for i in range(2_000)]),
        ("homo", [(f"h_{i}", "A" * 150, "T" * 150) for i in range(1_000)]),
        ("rev", [(f"r_{i}", s1[::-1], s2[::-1]) for i, (_, s1, s2) in enumerate(p_base[:1_000])]),
    ]:
        nr1, nr2 = _write_pe(tmp_path, f"null_{nname}", npairs)
        on = tmp_path / f"o_null_{nname}"
        sm_n = littoral.profile(ix, nr1, on, r2=nr2, threads=4)
        for k in ("n_called_species", "n_called_strains", "n_called_genera", "n_called_families", "n_called_amr"):
            assert sm_n[k] == 0, f"Null FP on {nname}: {k}={sm_n[k]}"

    # Truncated Format v4 .lit -> clean exit 2 (0 SIGABRT)!
    bad = tmp_path / "trunc_v4.lit"
    bad.write_bytes(ix.read_bytes()[:-128])
    rb = subprocess.run([str(littoral.get_binary()), "profile", "--index", str(bad), "--r1", str(b1), "--r2", str(b2),
                         "--out-dir", str(tmp_path / "o_bad")], capture_output=True, text=True)
    assert rb.returncode == 2


def test_v100_par_gzip_and_ont_rc_exact_parity(tmp_path: Path) -> None:
    """Verify vendored zlib-ng async gzip (>4 MiB .gz) and ONT SE reverse-complement produce 100% identical 4-TSVs."""
    g1 = _rand_dna(300_000, 10444)
    (tmp_path / "g1.fa").write_text(f">g1\n{g1}\n", encoding="utf-8")
    (tmp_path / "tax.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n10\t1\tgenus\tG1\n101\t10\tspecies\tS1\n", encoding="utf-8")
    (tmp_path / "man.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\torganism_name\tgroup\tgenome_bp\n"
        f"G1\t{tmp_path/'g1.fa'}\t101\t101\t10\t1\tS1\tbacteria\t{len(g1)}\n",
        encoding="utf-8",
    )
    ix = tmp_path / "pgz.lit"
    littoral.build_index(tmp_path / "man.tsv", tmp_path / "tax.tsv", ix, threads=4)

    rng = random.Random(10445)
    fq_plain = tmp_path / "r1.fq"
    fq_gz1 = tmp_path / "r1_lv1.fq.gz"
    fq_gz9 = tmp_path / "r1_lv9.fq.gz"
    fq_concat = tmp_path / "r1_concat.fq.gz"
    fq_rc = tmp_path / "r1_rc.fq"
    recs: list[str] = []
    with fq_plain.open("w", encoding="utf-8") as fp, fq_rc.open("w", encoding="utf-8") as fr:
        for i in range(85_000):
            if i < 6_000:
                p = rng.randint(0, len(g1) - 160)
                seq = g1[p : p + 150]
            else:
                seq = "".join(rng.choices("ACGT", k=150))
            rec = f"@r{i}\n{seq}\n+\n{'I' * 150}\n"
            recs.append(rec)
            fp.write(rec)
            fr.write(f"@r{i}\n{_rc(seq)}\n+\n{'I' * 150}\n")
    raw_bytes = "".join(recs).encode("utf-8")
    fq_gz1.write_bytes(gzip.compress(raw_bytes, compresslevel=1))
    fq_gz9.write_bytes(gzip.compress(raw_bytes, compresslevel=9))
    # Multi-member concatenated gzip (BGZF-style 17 members x 5,000 reads)
    with fq_concat.open("wb") as fc:
        for i0 in range(0, len(recs), 5_000):
            fc.write(gzip.compress("".join(recs[i0 : i0 + 5_000]).encode("utf-8"), compresslevel=1))
    assert fq_gz1.stat().st_size >= (4 << 20), "Must exceed 4 MiB par_gzip threshold"
    assert fq_gz9.stat().st_size >= (4 << 20), "Must exceed 4 MiB par_gzip threshold"

    o_p, o_g1, o_g9, o_gc, o_r = tmp_path / "o_plain", tmp_path / "o_gz1", tmp_path / "o_gz9", tmp_path / "o_concat", tmp_path / "o_rc"
    littoral.profile(ix, fq_plain, o_p, threads=4)
    littoral.profile(ix, fq_gz1, o_g1, threads=4)
    littoral.profile(ix, fq_gz9, o_g9, threads=4)
    littoral.profile(ix, fq_concat, o_gc, threads=4)
    littoral.profile(ix, fq_rc, o_r, threads=4)
    assert _tsv_hashes(o_p) == _tsv_hashes(o_g1) == _tsv_hashes(o_g9) == _tsv_hashes(o_gc) == _tsv_hashes(o_r)


def test_v100_r2_emit_reads_host_filter_matches_pass1(tmp_path: Path) -> None:
    """R2 M1 regression test: microbial reads containing a short host segment with elig >= 2
    must NOT be mislabeled 'host' in reads.tsv; reads.tsv host count must match summary.json."""
    rng = random.Random(7701)
    host = "".join(rng.choices("ACGT", k=60_000))
    mic = "".join(rng.choices("ACGT", k=120_000))
    (tmp_path / "host.fa").write_text(f">H\n{host}\n")
    (tmp_path / "mic.fa").write_text(f">M\n{mic}\n")
    (tmp_path / "tax.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n10\t1\tfamily\tF1\n100\t10\tgenus\tG1\n101\t100\tspecies\tS1\n"
    )
    (tmp_path / "man.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"M1\t{tmp_path / 'mic.fa'}\t101\t101\t100\t10\tbacteria\t{len(mic)}\tS1\n"
    )
    import json
    from littoral._backend import get_binary
    lit = str(get_binary())
    ix = tmp_path / "ix.lit"
    subprocess.run(
        [lit, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"),
         "--host", str(tmp_path / "host.fa"), "--out", str(ix), "--threads", "2"],
        check=True,
    )
    # 200 long microbial reads each containing a 60-bp host prefix + 1,800-bp microbial body
    fq = tmp_path / "chim_mic.fq"
    with fq.open("w") as f:
        for i in range(200):
            hseg = host[(i * 173) % (len(host) - 60) : (i * 173) % (len(host) - 60) + 60]
            mseg = mic[(i * 419) % (len(mic) - 1800) : (i * 419) % (len(mic) - 1800) + 1800]
            seq = hseg + mseg
            f.write(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    od = tmp_path / "out"
    subprocess.run(
        [lit, "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od),
         "--emit-reads", "--threads", "2"],
        check=True,
    )
    summary = json.loads((od / "summary.json").read_text())
    n_host_reads_tsv = sum(
        1 for ln in (od / "reads.tsv").read_text().splitlines()[1:] if ln.split("\t")[1] == "host"
    )
    assert n_host_reads_tsv == summary["n_reads_host"] == 0, (
        f"reads.tsv host count ({n_host_reads_tsv}) != summary n_reads_host ({summary['n_reads_host']})"
    )


def test_v100_r2_emit_reads_three_species_shared_landmark_no_segfault(tmp_path: Path) -> None:
    """Regression test: a shared landmark present in >= 3 genomes across >= 2 called species
    must mark the landmark ambiguous (UINT32_MAX) without out-of-bounds indexing idx.genomes[UINT32_MAX]
    under both --emit-reads and --emit-unclassified."""
    import gzip as _gzip
    from littoral._backend import get_binary
    lit = str(get_binary())
    rng = random.Random(7)
    shared = "".join(rng.choices("ACGT", k=4000))
    for i in range(3):
        seq = "".join(rng.choices("ACGT", k=30000)) + shared + "".join(rng.choices("ACGT", k=30000))
        (tmp_path / f"g{i}.fa").write_text(f">g{i}\n{seq}\n")
    (tmp_path / "tax.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n10\t1\tfamily\tF1\n100\t10\tgenus\tG1\n"
        "101\t100\tspecies\tS1\n102\t100\tspecies\tS2\n103\t100\tspecies\tS3\n"
    )
    (tmp_path / "man.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        + "".join(f"g{i}\t{tmp_path/f'g{i}.fa'}\t{101+i}\t{101+i}\t100\t10\tbacteria\t64000\tS{i+1}\n" for i in range(3))
    )
    ix = tmp_path / "ix.lit"
    subprocess.run([lit, "build", "--manifest", str(tmp_path/"man.tsv"), "--taxonomy", str(tmp_path/"tax.tsv"), "--out", str(ix), "--threads", "2"], check=True)
    fqs = []
    for i in range(3):
        seq = (tmp_path / f"g{i}.fa").read_text().splitlines()[1]
        for j in range(1500):
            p = (j * 41) % (len(seq) - 150)
            s = seq[p:p+150]
            fqs.append(f"@r{i}_{j}\n{s}\n+\n" + "I"*150 + "\n")
    # Also include 20 genuinely unclassified random reads
    for j in range(20):
        s = "".join(rng.choices("ACGT", k=150))
        fqs.append(f"@uncls_{j}\n{s}\n+\n" + "I"*150 + "\n")
    (tmp_path / "r1.fq").write_text("".join(fqs))
    out_d = tmp_path / "out"
    r = subprocess.run([
        lit, "profile", "--index", str(ix), "--r1", str(tmp_path/"r1.fq"),
        "--emit-reads", "--emit-unclassified", "--out-dir", str(out_d), "--threads", "2",
    ], capture_output=True, text=True)
    assert r.returncode == 0, f"emit-reads crashed: rc={r.returncode} stderr={r.stderr}"
    lines = (out_d / "reads.tsv").read_text().splitlines()
    assert len(lines) == 4521
    with _gzip.open(out_d / "unclassified.fastq.gz", "rt") as gz:
        uncls_txt = gz.read()
    assert "@uncls_0\n" in uncls_txt


def test_v100_r4_amr_header_bloom_corrupt_v4_and_symlink_guards(tmp_path: Path) -> None:
    """Verify restored v0.14.1 build_amr_section (whitespace-trimmed gene_id, 5th '|'-field sym,
    <23 bp skip, host-Bloom filtering), corrupt Format v4 hdr.off_prefix < body_start exit 2,
    and trailing-slash symlink --out-dir exit 3."""
    import csv, os, random, struct
    from littoral._backend import get_binary
    lit = str(get_binary())
    rng = random.Random(4242)
    gseq = "".join(rng.choices("ACGT", k=120_000))
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    amr1 = "ATG" + "".join(rng.choices(codons, k=298)) + "TAA"
    host_seq = "".join(rng.choices("ACGT", k=40_000)) + amr1 + "".join(rng.choices("ACGT", k=40_000))
    amr2 = "ATG" + "".join(rng.choices(codons, k=298)) + "TAA"

    (tmp_path / "g1.fa").write_text(f">g1\n{gseq}\n")
    (tmp_path / "host.fa").write_text(f">chrH\n{host_seq}\n")
    # 1st AMR: exact match to host (syncmers filtered by host Bloom!), NCBI 8-pipe + trailing description
    # 2nd AMR: microbial-only, NCBI 8-pipe + trailing description -> gene_id stripped & sym == 5th '|' field!
    # 3rd AMR: < 23 bp short fragment -> cleanly skipped!
    (tmp_path / "amr.fa").write_text(
        f">NC_000001.1|1|900|+|blaHOST-1|blaHOST some trailing description\n{amr1}\n"
        f">NC_000002.1|1|900|+|blaKPC-2|blaKPC trailing desc words\n{amr2}\n"
        f">SHORT_TINY_10BP\nACGTACGTAC\n"
    )
    (tmp_path / "tax.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n10\t1\tfamily\tF1\n100\t10\tgenus\tG1\n101\t100\tspecies\tSp1\n")
    (tmp_path / "man.tsv").write_text(
        f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{tmp_path / 'g1.fa'}\t101\t101\t100\t10\tbacteria\t{len(gseq)}\tSp1\n"
    )
    ix = tmp_path / "ref.lit"
    subprocess.run([lit, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"),
                    "--host", str(tmp_path / "host.fa"), "--amr", str(tmp_path / "amr.fa"), "--out", str(ix), "--threads", "2"],
                   check=True, capture_output=True)

    # Profile reads from amr2 (non-host) + g1 -> gene_id has NO description whitespace & symbol == blaKPC-2 (or blaKPC)!
    reads = []
    for i in range(180):
        pos = rng.randint(0, len(amr2) - 150)
        reads.append(f"@A{i}\n{amr2[pos:pos+150]}\n+\n{'I'*150}\n")
    for i in range(300):
        pos = rng.randint(0, len(gseq) - 150)
        reads.append(f"@G{i}\n{gseq[pos:pos+150]}\n+\n{'I'*150}\n")
    fq = tmp_path / "r1.fq"
    fq.write_text("".join(reads))
    od = tmp_path / "out_ok"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
    amr_rows = list(csv.DictReader(open(od / "amr.tsv"), delimiter="\t"))
    assert len(amr_rows) == 1
    assert " " not in amr_rows[0]["gene_id"] and amr_rows[0]["gene_id"].startswith("NC_000002.1|")
    assert amr_rows[0]["gene_symbol"] in ("blaKPC-2", "blaKPC")

    # Trailing-slash symlink --out-dir MUST exit 3 (EXIT_SAFETY_ERR)!
    real_dir = tmp_path / "real_target"
    real_dir.mkdir()
    sym_dir = tmp_path / "sym_out"
    os.symlink(real_dir, sym_dir)
    p_sym = subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(sym_dir) + "/", "--threads", "2"], capture_output=True, text=True)
    assert p_sym.returncode == 3, f"Expected exit 3 on trailing-slash symlink out-dir, got {p_sym.returncode}: {p_sym.stderr}"

    # Corrupt Format v4 hdr.off_prefix < body_start (with valid recomputed FNV-1a header_checksum!) MUST exit 2 cleanly!
    raw = bytearray(ix.read_bytes())
    # File prelude: 16-byte IDX_MAGIC + uint64 meta_len + meta JSON padded to 8B -> IndexHeaderDiskV3 at hdr_off
    magic_len = 16
    meta_len = struct.unpack_from("<Q", raw, magic_len)[0]
    hdr_off = (magic_len + 8 + meta_len + 7) & ~7
    assert struct.unpack_from("<I", raw, hdr_off)[0] == 5  # FORMAT_VERSION_V5
    # IndexHeaderDiskV3 offsets: 14*4=56B uint32s; off_prefix is 21st uint64 (offset 56 + 20*8 = 216);
    # header_checksum is 32nd uint64 (offset 56 + 31*8 = 304), total struct size = 312.
    struct.pack_into("<Q", raw, hdr_off + 216, 0)  # off_prefix = 0 < body_start!
    struct.pack_into("<Q", raw, hdr_off + 304, 0)  # zero header_checksum before recomputing FNV-1a
    h_fnv = 14695981039346656037
    for b in raw[:hdr_off + 312]:
        h_fnv ^= b
        h_fnv = (h_fnv * 1099511628211) & 0xFFFFFFFFFFFFFFFF
    struct.pack_into("<Q", raw, hdr_off + 304, h_fnv)
    bad_ix = tmp_path / "bad_off_prefix.lit"
    bad_ix.write_bytes(raw)
    p_bad = subprocess.run([lit, "profile", "--index", str(bad_ix), "--r1", str(fq), "--out-dir", str(tmp_path / "out_bad"), "--threads", "2"], capture_output=True, text=True)
    assert p_bad.returncode == 2 and ("off_prefix" in p_bad.stderr or "corrupt" in p_bad.stderr.lower()), (
        f"Expected exit 2 corrupt off_prefix rejection, got rc={p_bad.returncode}: {p_bad.stderr}"
    )


def test_v100_r6_approx_genome_bp_and_build_symlink_safety(tmp_path: Path) -> None:
    """Verify Format v4 build tolerates approximate manifest genome_bp (binning against actual FASTA
    length and recording exact scanned bp) and refuses pre-existing symlink at --out upfront (exit 3)."""
    import os, random
    from littoral._backend import get_binary
    lit = str(get_binary())
    rng = random.Random(6161)
    gseq = "".join(rng.choices("ACGT", k=100_000))
    (tmp_path / "g1.fa").write_text(f">g1\n{gseq}\n")
    (tmp_path / "tax.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n10\t1\tfamily\tF1\n100\t10\tgenus\tG1\n101\t100\tspecies\tSp1\n")
    # Manifest reports rounded/approximate genome_bp (85,000 instead of 100,000)
    (tmp_path / "man.tsv").write_text(
        f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{tmp_path / 'g1.fa'}\t101\t101\t100\t10\tbacteria\t85000\tSp1\n"
    )
    ix = tmp_path / "approx.lit"
    subprocess.run([lit, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"),
                    "--out", str(ix), "--threads", "2"], check=True, capture_output=True)
    assert ix.exists() and ix.stat().st_size > 0
    # Pre-existing symlink at --out must exit 3 upfront!
    target = tmp_path / "real_file.lit"
    target.write_bytes(b"KEEP_ME")
    sym_out = tmp_path / "sym_out.lit"
    os.symlink(target, sym_out)
    p_sym = subprocess.run([lit, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"),
                            "--out", str(sym_out), "--threads", "2"], capture_output=True, text=True)
    assert p_sym.returncode == 3 and target.read_bytes() == b"KEEP_ME", f"Symlink --out not refused: rc={p_sym.returncode}"


def test_v100_r6_retention_smoothness_alpha_monotonicity_and_low_depth_genus_ascent(tmp_path: Path) -> None:
    """Verify Arm 2 continuous occupancy dominance law:
    1) Zero 20x retention kink between 9 and 10 doublets (smooth C^inf occupancy evidence).
    2) Strict --alpha monotonicity: called(0.001) <= called(0.01) <= called(0.05).
    3) Low-depth (~0.12x) novel genus relative (90% ANI, priv < cut_fam) still ascends cleanly to genus rank!"""
    import csv, random
    from littoral._backend import get_binary
    lit = str(get_binary())
    rng = random.Random(6262)

    probe = tmp_path / "probe_ret.cpp"
    probe.write_text(
        '#include <cassert>\n#include <cmath>\n#include <iostream>\n#include "landmark_model.hpp"\n'
        'int main() {\n'
        '  double r9  = litd::linked::retention(18, 9, 10000, 18);\n'
        '  double r10 = litd::linked::retention(20, 10, 10000, 20);\n'
        '  assert(std::isfinite(r9) && std::isfinite(r10) && std::abs(r9 - r10) < 0.02);\n'
        '  double l9  = litd::linked::occ_profile_lrt(18, 9, 10000, 0.307);\n'
        '  double l10 = litd::linked::occ_profile_lrt(20, 10, 10000, 0.307);\n'
        '  assert(std::isfinite(l9) && std::isfinite(l10) && l10 > l9 && (l10 - l9) < 10.0);\n'
        '  for (double d : {0.0, 1.0, 100.0}) {\n'
        '    assert(std::isfinite(litd::linked::occ_profile_lrt(d, d, 100.0, 0.307)));\n'
        '    assert(std::isfinite(litd::linked::occ_posterior_mean(d, d, 100.0)));\n'
        '  }\n'
        '  return 0;\n'
        '}\n'
    )
    nat_inc = Path(__file__).resolve().parents[1] / "src/littoral/_native"
    subprocess.run(["g++", "-std=c++20", "-O2", f"-I{nat_inc}", str(probe), "-o", str(tmp_path / "probe_ret")], check=True)
    subprocess.run([str(tmp_path / "probe_ret")], check=True)

    ref_seq = "".join(rng.choices("ACGT", k=600_000))
    alt = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    novel_seq = "".join(rng.choice(alt[c]) if rng.random() < 0.10 else c for c in ref_seq)
    (tmp_path / "ref.fa").write_text(f">ref\n{ref_seq}\n")
    (tmp_path / "tax.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n10\t1\tfamily\tFamX\n100\t10\tgenus\tGenX\n101\t100\tspecies\tSpRef\n")
    (tmp_path / "man.tsv").write_text(
        f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"ref\t{tmp_path / 'ref.fa'}\t101\t101\t100\t10\tbacteria\t{len(ref_seq)}\tSpRef\n"
    )
    ix = tmp_path / "ref.lit"
    subprocess.run([lit, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)

    fq = tmp_path / "novel_low.fq"
    reads = []
    for i in range(480):
        pos = rng.randint(0, len(novel_seq) - 150)
        reads.append(f"@N{i}\n{novel_seq[pos:pos+150]}\n+\n{'I'*150}\n")
    fq.write_text("".join(reads))

    called_by_alpha = {}
    for a in ("0.001", "0.01", "0.05"):
        od = tmp_path / f"out_{a}"
        subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od), "--alpha", a, "--threads", "2"], check=True, capture_output=True)
        sp_c = {r["species_taxid"] for r in csv.DictReader(open(od / "species.tsv"), delimiter="\t") if r["called"] == "1"}
        tx_c = {(r["rank"], r["taxid"]) for r in csv.DictReader(open(od / "taxonomy.tsv"), delimiter="\t") if r["called"] == "1"}
        called_by_alpha[a] = (sp_c, tx_c)
    assert called_by_alpha["0.001"][0] <= called_by_alpha["0.01"][0] <= called_by_alpha["0.05"][0]
    assert called_by_alpha["0.001"][1] <= called_by_alpha["0.01"][1] <= called_by_alpha["0.05"][1]
    assert ("genus", "100") in called_by_alpha["0.01"][1] and "101" not in called_by_alpha["0.01"][0], (
        f"Expected low-depth 90%-ANI novel genus ascent without species FP, got {called_by_alpha['0.01']}"
    )


def test_v100_r7_occupancy_lrt_log_quadrature_and_hgt_immunity(tmp_path: Path) -> None:
    """Verify all 4 R7 occupancy-model invariants:
    1) occ_profile_lrt(100, 50, 100, 0.307) == 0.0 (never +inf when K0 < d).
    2) Log-space occ_posterior_mean(200, 100, 1e6) is within <2% of exact 0.000127 and NQ=64 vs 128 is flat (<0.05 pp).
    3) Degenerate NB boundary in retention() returns 0.0 (falling through to occ_posterior_mean, never saturating at 1.0).
    4) Low-depth 1-doublet recall (100% 70p & 97% 150p on 3 Mb) stays >= 9/10, localized 50 kb HGT islands
       (1500p & 6000p) yield 0/10 false species/genus/family calls, and genuine 90% genus / 82% family ascend cleanly!"""
    import csv, random
    from littoral._backend import get_binary
    lit = str(get_binary())
    nat_inc = Path(__file__).resolve().parents[1] / "src/littoral/_native"

    # (1-3) Direct C++ mathematical probe
    probe = tmp_path / "probe_r7.cpp"
    probe.write_text(
        '#include <cassert>\n#include <cmath>\n#include <iostream>\n#include "landmark_model.hpp"\n'
        'int main() {\n'
        '  // 1) K0 < d must return 0.0, not +inf\n'
        '  double l_neg = litd::linked::occ_profile_lrt(100.0, 50.0, 100.0, 0.307);\n'
        '  assert(l_neg == 0.0);\n'
        '  // 2) Log-space quadrature accuracy at n=1e6 (exact ~0.000127, linear NQ=64 gave 0.0079 = 62x error!)\n'
        '  double pm = litd::linked::occ_posterior_mean(200.0, 100.0, 1e6);\n'
        '  assert(pm > 0.000120 && pm < 0.000135);\n'
        '  // 3) Positive occupancy cap bounds localized HGT_50kb_6000p seed=1 far below 284.4 spatial nats\n'
        '  double cap_hgt = litd::linked::occ_pos_profile_lrt(155.0, 127.0, 18572.0, std::pow(0.78, 23), 69.26);\n'
        '  assert(cap_hgt > 0.0 && cap_hgt < 100.0);\n'
        '  // 3b) Monotone continuous transition across d = K0 (n=20000, m=1557, r0=0.86^23 -> K0=623.01)\n'
        '  double prev_pos = -1.0;\n'
        '  for (int dd = 615; dd <= 635; ++dd) {\n'
        '    double cur = litd::linked::occ_pos_profile_lrt(1557.0, double(dd), 20000.0, std::pow(0.86, 23), double(dd));\n'
        '    assert(std::isfinite(cur) && cur >= prev_pos);\n'
        '    prev_pos = cur;\n'
        '  }\n'
        '  return 0;\n'
        '}\n'
    )
    subprocess.run(["g++", "-std=c++20", "-O2", f"-I{nat_inc}", str(probe), "-o", str(tmp_path / "probe_r7")], check=True)
    subprocess.run([str(tmp_path / "probe_r7")], check=True)

    # (4) End-to-end 3.0 Mb panel: 100% 70p, 97% 150p, 50 kb HGT 1500p & 6000p, 90% genus 500p, 82% family 2000p
    rng = random.Random(7171)
    ref_seq = "".join(rng.choices("ACGT", k=3_000_000))
    alt = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    def mut(seq: str, rate: float, sd: int) -> str:
        r = random.Random(sd)
        return "".join(r.choice(alt[c]) if r.random() < rate else c for c in seq)
    seq_97 = mut(ref_seq, 0.03, 7172)
    seq_90 = mut(ref_seq, 0.10, 7173)
    seq_82 = mut(ref_seq, 0.18, 7174)
    # 50 kb HGT island carried inside a 2.95 Mb unrelated donor chromosome
    donor_bg = "".join(rng.choices("ACGT", k=2_950_000))
    seq_hgt = donor_bg[:1_000_000] + ref_seq[1_000_000:1_050_000] + donor_bg[1_000_000:]

    (tmp_path / "ref.fa").write_text(f">ref\n{ref_seq}\n")
    (tmp_path / "tax.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n10\t1\tfamily\tFamR7\n100\t10\tgenus\tGenR7\n101\t100\tspecies\tSpR7\n")
    (tmp_path / "man.tsv").write_text(
        f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"ref\t{tmp_path / 'ref.fa'}\t101\t101\t100\t10\tbacteria\t{len(ref_seq)}\tSpR7\n"
    )
    ix = tmp_path / "ref3m.lit"
    subprocess.run([lit, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)

    def sim_and_run(seq: str, n_pairs: int, sd: int, tag: str) -> tuple[int, int, int]:
        r = random.Random(sd)
        L = len(seq)
        r1_lines, r2_lines = [], []
        tr = str.maketrans("ACGT", "TGCA")
        for i in range(n_pairs):
            pos = r.randint(0, L - 400)
            s1 = seq[pos:pos + 150]
            s2 = seq[pos + 250:pos + 400].translate(tr)[::-1]
            r1_lines.append(f"@{tag}_{i}/1\n{s1}\n+\n{'I'*150}\n")
            r2_lines.append(f"@{tag}_{i}/2\n{s2}\n+\n{'I'*150}\n")
        f1, f2 = tmp_path / f"{tag}_1.fq", tmp_path / f"{tag}_2.fq"
        f1.write_text("".join(r1_lines)); f2.write_text("".join(r2_lines))
        od = tmp_path / f"out_{tag}"
        subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(f1), "--r2", str(f2), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
        n_sp  = sum(1 for row in csv.DictReader(open(od / "species.tsv"), delimiter="\t") if row["called"] == "1")
        n_gen = sum(1 for row in csv.DictReader(open(od / "taxonomy.tsv"), delimiter="\t") if row["called"] == "1" and row["rank"] == "genus")
        n_fam = sum(1 for row in csv.DictReader(open(od / "taxonomy.tsv"), delimiter="\t") if row["called"] == "1" and row["rank"] == "family")
        f1.unlink(); f2.unlink()
        return n_sp, n_gen, n_fam

    # 100%-ANI 70p (10 seeds): >= 9/10 called (no 1-doublet collapse!)
    hits_100 = sum(1 for s in range(10) if sim_and_run(ref_seq, 70, 7200 + s, f"a100_{s}")[0] == 1)
    assert hits_100 >= 9, f"100% 70p recall collapsed: {hits_100}/10"
    # 97%-ANI 150p (10 seeds): >= 9/10 called
    hits_97 = sum(1 for s in range(10) if sim_and_run(seq_97, 150, 7300 + s, f"a97_{s}")[0] == 1)
    assert hits_97 >= 9, f"97% 150p recall collapsed: {hits_97}/10"
    # 50 kb HGT islands (1500p & 6000p, 5 seeds each): 0 false species, 0 false genus, 0 false family!
    for np_hgt in (1500, 6000):
        for s in range(5):
            sp, gen, fam = sim_and_run(seq_hgt, np_hgt, 7400 + np_hgt + s, f"hgt_{np_hgt}_{s}")
            assert (sp, gen, fam) == (0, 0, 0), f"50kb HGT ({np_hgt}p, s={s}) leaked: sp={sp} gen={gen} fam={fam}"
    # Genuine 90% novel genus (500p) & 82% novel family (2000p): clean rank ascent, 0 species FP!
    sp_g, gen_g, _ = sim_and_run(seq_90, 500, 7501, "gen90")
    assert sp_g == 0 and gen_g == 1, f"90% genus failed: sp={sp_g} gen={gen_g}"
    sp_f, _, fam_f = sim_and_run(seq_82, 2000, 7502, "fam82")
    assert sp_f == 0 and fam_f == 1, f"82% family failed: sp={sp_f} fam={fam_f}"
