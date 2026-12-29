"""Permanent regression tests for v1.1.0 extraction fixes:
  - B1: O(ng * n_active_donors) infer() scaling at 50,000 species (< 300 ms vs 1,785 ms quadratic)
  - B2: 2-stage Karlin-Altschul pre-filter contract on 6 Mb AMR catalog + small query (26-bp segments)
  - B3-D1: Single-species low-link (3-4 clean links) AMR host linkage -> host_linked (never ambiguous_host)
  - B3-D3b: Asymmetric shared mobile plasmid (100:8, 0 chimeras) -> ambiguous_host (never host_linked)
"""
from __future__ import annotations

import csv
import os
import random
import subprocess
from pathlib import Path

from littoral._backend import get_binary

_B1_CPP = '#include "landmark_model.hpp"\n#include <chrono>\n#include <cstdio>\n#include <vector>\n\nint main() {\n    using namespace litd::linked;\n    constexpr size_t N = 50000;\n    Experiment sample{};\n    sample.fragments = 100000.0; sample.bases = 30000000.0; sample.mates = 2.0;\n    sample.qual_total = 100000.0; sample.qual_expected = 99500.0 * 1e6;\n    Evidence ev;\n    ev.values.resize(N); ev.reference.resize(N); ev.overlap.assign(N, 0.0);\n    std::vector<Reference> sources(N);\n    for (size_t i = 0; i < N; ++i) {\n        sources[i] = {3000000ULL, static_cast<uint32_t>(i)};\n        ev.values[i].n = 10000.0; ev.values[i].an = 10000.0;\n        if (i < 10) {\n            ev.values[i].d = 500.0; ev.values[i].m = 600.0;\n            ev.values[i].ad = 500.0; ev.values[i].am = 600.0;\n            ev.values[i].div = 500.0; ev.values[i].bin_d2 = 500.0;\n            ev.values[i].eq = 15000.0; ev.values[i].ne = 30.0;\n            ev.values[i].loc_eq = 15000.0; ev.values[i].loc_ne = 30.0;\n            ev.values[i].peer_eq = 15000.0; ev.values[i].peer_ne = 30.0;\n        }\n    }\n    const auto t0 = std::chrono::steady_clock::now();\n    const auto inf = infer(sample, ev, sources, N, 0.01);\n    const auto t1 = std::chrono::steady_clock::now();\n    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();\n    std::printf("MS=%.2f CALLS=%zu\\n", ms, inf.genomes.size());\n    return 0;\n}\n'


def _rc(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def _make_orf(codons: int, rng: random.Random) -> str:
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if (a + b + c) not in ("TAA", "TAG", "TGA")]
    return "ATG" + "".join(rng.choice(sense) for _ in range(codons - 2)) + "TAA"


def test_b1_50k_species_infer_scales_linearly_in_active_donors(tmp_path: Path) -> None:
    """50,000 species with 10 active donors must complete infer() in O(ng * n_active) (< 300 ms, never O(ng * species))."""
    nat = Path(__file__).resolve().parents[1] / "src/littoral/_native"
    cpp = tmp_path / "bench_b1.cpp"
    cpp.write_text(_B1_CPP)
    exe = tmp_path / "bench_b1"
    cxx = os.environ.get("CXX", "g++")
    subprocess.run([cxx, "-std=c++20", "-O2", f"-I{nat}", str(cpp), "-o", str(exe)], check=True)
    out = subprocess.check_output([str(exe)], text=True)
    ms = float(out.split("MS=")[1].split()[0])
    limit_ms = 1200.0 if "ASAN_OPTIONS" in os.environ else 300.0
    assert ms < limit_ms, f"50k-species infer() took {ms:.1f} ms (expected < {limit_ms:.0f} ms, O(ng * n_active))"


def test_b2_large_catalog_small_query_26bp_amr_prefilter_contract(tmp_path: Path) -> None:
    """On a 6-Mb AMR catalog with a small query (~65 kb), 26-bp AMR segments clearing KA_final must NOT be dropped by KA_pre."""
    rng = random.Random(20261260)
    bin_p = str(get_binary())
    env = dict(os.environ, LD_LIBRARY_PATH=os.path.dirname(bin_p))

    host_fa = tmp_path / "host.fa"
    host_fa.write_text(">h1\n" + "".join(rng.choices("ACGT", k=120000)) + "\n")
    man_p = tmp_path / "manifest.tsv"
    man_p.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G0\t{host_fa}\t5001\t5001\t5000\t500\tbacteria\t120000\tHost sp\n"
    )
    tax_p = tmp_path / "taxonomy.tsv"
    tax_p.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n2\t1\tsuperkingdom\tBacteria\n"
        "500\t2\tfamily\tF500\n5000\t500\tgenus\tG5000\n5001\t5000\tspecies\tHost sp\n"
    )

    target_orf = _make_orf(300, rng)
    amr_fa = tmp_path / "big_amr.fa"
    with open(amr_fa, "w") as fa:
        fa.write(f">TARGET_B2|NODE_B2|FAM_B2\n{target_orf}\n")
        block = "".join(rng.choices("ACGT", k=60000))
        for k in range(100):
            fa.write(f">DEC_{k}|ND_{k}|FD_{k}\n{block}\n")

    idx_p = tmp_path / "big_amr.lit"
    subprocess.run(
        [bin_p, "build", "--manifest", str(man_p), "--taxonomy", str(tax_p),
         "--amr", str(amr_fa), "--out", str(idx_p), "--threads", "2"],
        env=env, check=True,
    )

    fq_p = tmp_path / "q26.fq"
    seg_len = 26
    with open(fq_p, "w") as fq:
        for st in range(0, len(target_orf) - seg_len + 1, 2):
            flank = "".join(rng.choices("ACGT", k=150 - seg_len))
            r = target_orf[st : st + seg_len] + flank
            fq.write(f"@r{st}\n{r}\n+\n" + "I" * 150 + "\n")

    out_d = tmp_path / "out_b2"
    subprocess.run(
        [bin_p, "profile", "--index", str(idx_p), "--r1", str(fq_p), "--out-dir", str(out_d), "--threads", "2"],
        env=env, check=True,
    )
    with open(out_d / "amr.tsv") as fh:
        called = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("called") == "1"]
    assert any(r["gene_symbol"] == "TARGET_B2" for r in called), f"KA pre-filter dropped 26-bp AMR segments: {called}"


def test_b3_single_species_low_links_and_asymmetric_shared_plasmid_host_linkage(tmp_path: Path) -> None:
    """B3-D1: 1-species 4 clean unique links -> host_linked. B3-D3b: 100:8 shared plasmid -> ambiguous_host."""
    rng = random.Random(20261261)
    bin_p = str(get_binary())
    env = dict(os.environ, LD_LIBRARY_PATH=os.path.dirname(bin_p))

    chr_a = "".join(rng.choices("ACGT", k=240000))
    chr_b = "".join(rng.choices("ACGT", k=240000))
    amr = _make_orf(300, rng)
    fa_a = tmp_path / "sp_a.fa"; fa_a.write_text(f">a\n{chr_a}\n")
    fa_b = tmp_path / "sp_b.fa"; fa_b.write_text(f">b\n{chr_b}\n")
    amr_fa = tmp_path / "amr.fa"; amr_fa.write_text(f">BLA_B3|N_B3|FAM_B3\n{amr}\n")

    man_p = tmp_path / "man.tsv"
    man_p.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"GA\t{fa_a}\t7001\t7001\t700\t70\tbacteria\t240000\tDomSpA\n"
        f"GB\t{fa_b}\t7002\t7002\t701\t70\tbacteria\t240000\tCoHostB\n"
    )
    tax_p = tmp_path / "tax.tsv"
    tax_p.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n2\t1\tsuperkingdom\tBacteria\n70\t2\tfamily\tF70\n"
        "700\t70\tgenus\tG700\n701\t70\tgenus\tG701\n"
        "7001\t700\tspecies\tDomSpA\n7002\t701\tspecies\tCoHostB\n"
    )
    idx_p = tmp_path / "idx.lit"
    subprocess.run(
        [bin_p, "build", "--manifest", str(man_p), "--taxonomy", str(tax_p),
         "--amr", str(amr_fa), "--out", str(idx_p), "--threads", "2"],
        env=env, check=True,
    )

    def _pe_from(seq: str, n: int, tag: str) -> tuple[list[str], list[str]]:
        r1s, r2s = [], []
        for i in range(n):
            st = rng.randrange(0, len(seq) - 350)
            f = seq[st : st + 350]
            r1s.append(f"@{tag}_{i}/1\n{f[:150]}\n+\n{'I'*150}\n")
            r2s.append(f"@{tag}_{i}/2\n{_rc(f[-150:])}\n+\n{'I'*150}\n")
        return r1s, r2s

    def _link_pairs(chr_seq: str, n: int, tag: str) -> tuple[list[str], list[str]]:
        r1s, r2s = [], []
        for i in range(n):
            s1 = amr[(i * 7) % (len(amr) - 150) : (i * 7) % (len(amr) - 150) + 150]
            st = 5000 + ((i * 977) % (len(chr_seq) - 10000))
            s2 = _rc(chr_seq[st : st + 350])
            r1s.append(f"@{tag}_{i}/1\n{s1}\n+\n{'I'*len(s1)}\n")
            r2s.append(f"@{tag}_{i}/2\n{s2}\n+\n{'I'*len(s2)}\n")
        return r1s, r2s

    r1_a, r2_a = _pe_from(chr_a, 4000, "A")
    r1_amr, r2_amr = _pe_from(amr, 150, "AMR")
    r1_la, r2_la = _link_pairs(chr_a, 3, "LA")
    f1 = tmp_path / "d1_1.fq"; f2 = tmp_path / "d1_2.fq"
    f1.write_text("".join(r1_a + r1_amr + r1_la))
    f2.write_text("".join(r2_a + r2_amr + r2_la))
    od1 = tmp_path / "out_d1"
    subprocess.run([bin_p, "profile", "--index", str(idx_p), "--r1", str(f1), "--r2", str(f2), "--out-dir", str(od1), "--threads", "2"], env=env, check=True)
    with open(od1 / "amr.tsv") as fh:
        rows1 = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("called") == "1"]
    assert len(rows1) == 1 and rows1[0]["linkage_class"] == "host_linked" and rows1[0]["host_species_name"] == "DomSpA", (
        f"D1 failed: 1-species 3-link AMR was not host_linked: {rows1}"
    )

    r1_b, r2_b = _pe_from(chr_b, 2000, "B")
    r1_la2, r2_la2 = _link_pairs(chr_a, 100, "LA2")
    r1_lb2, r2_lb2 = _link_pairs(chr_b, 8, "LB2")
    f1b = tmp_path / "d3b_1.fq"; f2b = tmp_path / "d3b_2.fq"
    f1b.write_text("".join(r1_a + r1_b + r1_amr + r1_la2 + r1_lb2))
    f2b.write_text("".join(r2_a + r2_b + r2_amr + r2_la2 + r2_lb2))
    od2 = tmp_path / "out_d3b"
    subprocess.run([bin_p, "profile", "--index", str(idx_p), "--r1", str(f1b), "--r2", str(f2b), "--out-dir", str(od2), "--threads", "2"], env=env, check=True)
    with open(od2 / "amr.tsv") as fh:
        rows2 = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("called") == "1"]
    assert len(rows2) == 1 and rows2[0]["linkage_class"] == "ambiguous_host", (
        f"D3b failed: asymmetric 100:8 shared plasmid falsely host_linked: {rows2}"
    )
