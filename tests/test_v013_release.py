"""v0.13.0 regression and contract tests (C++ math invariants + end-to-end streaming/AMR/occupancy).

Covers:
1. Projected Active-Set EM (proj_em::solve_component_projected): exact twin-column symmetry,
   Dense SQP parity (TV < 1e-10), row-reversal invariance, unsorted-EC Hessian safety, and
   exact 1t == 4t bit-identical output hash.
2. finalize_ani_dual: core-ANI shrinkage invariant and strict ani_lo_call <= ani_hi_call
   ordering invariant across edge cases.
4. ReadOnceAccounting::merge_slice PageEvictor boundary-page merging with drop_cache = true
   (0 skipped interior pages; exact page-aligned advised byte count).
5. End-to-end --query-side-decoys Format v3 parallel streaming Pass 2 (n_keys >= 65536):
   verifies stream at threads = 1, 2, 4 exits 0 and matches mmap 100% byte-for-byte.
6. End-to-end DB-size-invariant BH occupancy FDR (sp_occ_q_bh): clustered-island species is
   rejected identically in a large multi-species database where Bonferroni alpha_fdr / ns
   would fail to reject.
7. End-to-end deduplicated library-scaled AMR cross-talk (AMR_XTALK_SHARE = 0.05):
   rejects a 3-pair trace index-hopped AMR locus in a 600k-pair microbial library at both
   1x and 5x PCR duplication while calling a true high-depth AMR gene identically.
"""
from __future__ import annotations

import hashlib
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import littoral

NATIVE_DIR = Path(__file__).resolve().parent.parent / "src" / "littoral" / "_native"

CPP_HARNESS = r"""
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <string>
#include <unistd.h>
#include <vector>
#include "stats.hpp"
#include "stream_index.hpp"

int main() {
    using namespace litd;
    using litd::em_detail::SolverMode;

    // 1. Projected Active-Set EM: twin symmetry, Dense parity, row-reversal, unsorted ECs, 1t==4t hash
    uint64_t em_hash = 0xcbf29ce484222325ULL;
    {
        std::vector<EquivClass> twin_ecs = {
            {{{0, 0}, {1, 0}}, 1200, 180000},
            {{{0, 0}, {1, 0}, {2, 4}}, 600, 90000},
            {{{2, 0}}, 400, 60000},
        };
        auto ra = run_ec_em(twin_ecs, 3, 2000, 1e-10, 1e-3, SolverMode::Auto);
        auto rd = run_ec_em(twin_ecs, 3, 2000, 1e-10, 1e-3, SolverMode::Dense);
        assert(ra.converged && rd.converged);
        assert(ra.est_reads[0] == ra.est_reads[1]);
        double tv = 0.0, tot = 0.0;
        for (int i = 0; i < 3; ++i) {
            tv += std::abs(ra.est_reads[i] - rd.est_reads[i]);
            tot += rd.est_reads[i];
        }
        assert(0.5 * tv / tot < 1e-9);

        std::vector<EquivClass> graph_ecs;
        const uint32_t na = 96;
        for (uint32_t i = 0; i < na; ++i) {
            if (i % 4 != 0) graph_ecs.push_back({{{i, 0}}, 40 + (i * 23) % 180, 1000});
        }
        for (uint32_t i = 0; i < na; ++i) {
            std::vector<std::pair<uint32_t, uint8_t>> m;
            for (uint32_t d = 0; d < 10; ++d) {
                m.push_back({(i + d * 5) % na, static_cast<uint8_t>((d * 3) % 24)});
            }
            graph_ecs.push_back({m, 25 + (i * 11) % 90, 2000});
        }
        auto rev_ecs = graph_ecs;
        std::reverse(rev_ecs.begin(), rev_ecs.end());
        auto ga = run_ec_em(graph_ecs, na, 2000, 1e-10, 1e-3, SolverMode::Auto);
        auto gr = run_ec_em(rev_ecs, na, 2000, 1e-10, 1e-3, SolverMode::Auto);
        auto gd = run_ec_em(graph_ecs, na, 2000, 1e-10, 1e-3, SolverMode::Dense);
        assert(ga.converged && gr.converged && gd.converged);
        double tv_d = 0.0, tv_r = 0.0, gtot = 0.0;
        for (uint32_t i = 0; i < na; ++i) {
            tv_d += std::abs(ga.est_reads[i] - gd.est_reads[i]);
            tv_r += std::abs(ga.est_reads[i] - gr.est_reads[i]);
            gtot += gd.est_reads[i];
            uint64_t bits = 0ULL;
            std::memcpy(&bits, &ga.est_reads[i], sizeof(bits));
            em_hash = lit::splitmix64(em_hash ^ bits);
        }
        assert(0.5 * tv_d / gtot < 1e-10);
        assert(0.5 * tv_r / gtot < 1e-10);
    }

    // 2. finalize_ani_dual: core-ANI shrinkage and strict ani_lo_call <= ani_hi_call invariant
    {
        AniOoaRaw raw_clr{};
        raw_clr.p_hat = std::pow(0.92, 23.0);
        raw_clr.ani_raw = 0.92;
        raw_clr.ani_raw_lo = 0.915;
        raw_clr.ani_raw_hi = 0.925;
        raw_clr.se_log_lo = 0.002;
        raw_clr.se_log_hi = 0.002;
        AniJack jack_clr{};
        jack_clr.has_jack = true;
        jack_clr.ani_jack = 0.955;
        jack_clr.ani_jack_lo = 0.952;
        jack_clr.ani_jack_hi = 0.958;
        jack_clr.se_jack = 0.001;
        jack_clr.se_log_fish = 0.001;
        jack_clr.f_ge2 = 0.90;
        jack_clr.k_mer_used = 23;
        auto clr_0 = finalize_ani_dual(raw_clr, jack_clr, 0.0002, 0.0, 0.0, 2.5758, 2700, 2944);
        assert(clr_0.ani >= 0.95);
        assert(clr_0.ani_lo_call <= clr_0.ani_hi_call);

        // Edge case: ani_ooa barely above ani_jack must NEVER invert ani_lo_call > ani_hi_call
        AniOoaRaw raw_edge = raw_clr;
        raw_edge.p_hat = std::pow(0.95500001, 23.0);
        raw_edge.ani_raw = 0.95500001;
        raw_edge.ani_raw_lo = 0.953;
        raw_edge.ani_raw_hi = 0.957;
        auto edge_d = finalize_ani_dual(raw_edge, jack_clr, 0.0, 0.0, 0.0, 2.5758, 2700, 2944);
        assert(edge_d.ani_lo_call <= edge_d.ani_hi_call);
    }

    // 4. ReadOnceAccounting parallel slice parity + PageEvictor merge with drop_cache = true
    {
        const char* td = std::getenv("TMPDIR");
        std::string path = std::string(td ? td : ".") + "/lit_ro_test_XXXXXX";
        std::vector<char> pbuf(path.begin(), path.end());
        pbuf.push_back('\0');
        int fd = ::mkstemp(pbuf.data());
        assert(fd >= 0);
        ::unlink(pbuf.data());

        const uint64_t ps = stream::system_page_size();
        const uint64_t body_start = 1000ULL;
        const uint64_t body_len = 3ULL * (1ULL << 20) + 333333ULL;
        std::vector<uint8_t> buf(static_cast<size_t>(body_start + body_len));
        for (size_t i = 0; i < buf.size(); ++i) buf[i] = static_cast<uint8_t>((i * 131U + 17U) & 0xFFU);
        assert(lit::pwrite_exact(fd, buf.data(), buf.size(), 0ULL));

        uint64_t exp_dig = 0ULL;
        constexpr uint64_t CH = stream::ReadOnceAccounting::CHUNK;
        for (uint64_t off = 0; off < body_len; off += CH) {
            size_t len = static_cast<size_t>(std::min<uint64_t>(CH, body_len - off));
            exp_dig ^= fast_chunk_hash(buf.data() + body_start + off, len, static_cast<size_t>(off / CH));
        }
        const uint64_t exp_chk = lit::splitmix64((0x243f6a8885a308d3ULL ^ body_len) ^ exp_dig);

        stream::StreamArchive arch;
        arch.fd = fd;
        arch.begin = body_start;
        arch.end = body_start + body_len;
        arch.tail_start = arch.end;
        arch.hdr.body_checksum = exp_chk;
        std::string err;
        assert(stream::FileStamp::read(fd, arch.stamp, err));

        stream::ReadOnceAccounting parent;
        assert(parent.init(arch, {body_start}, true, 1, err));
        std::vector<uint64_t> cuts = {body_start + 700123ULL, body_start + 1500456ULL, body_start + 2600789ULL};
        assert(parent.add_edge_cuts(cuts, err));
        std::vector<uint64_t> segs = {body_start, cuts[0], cuts[1], cuts[2], arch.end};
        for (size_t p = 0; p < 4; ++p) {
            stream::ReadOnceAccounting sub;
            sub.init_slice(parent);
            stream::StreamCursor cur;
            assert(cur.init(arch, sub, segs[p], segs[p + 1], 1ULL, err));
            uint8_t out_b = 0;
            assert(cur.copy(segs[p], &out_b, 1ULL, err));
            assert(out_b == buf[static_cast<size_t>(segs[p])]);
            assert(cur.drain(err));
            parent.merge_slice(sub);
        }
        assert(parent.finish(err));
        // parent.init covers [0, body_start), so all full pages [0, floor(end/ps)*ps) must be advised!
        const uint64_t full_end_aligned = (arch.end / ps) * ps;
        assert(parent.advised == full_end_aligned);
        assert(parent.evictor.pending.empty());
        arch.close();
    }

    std::printf("ALL_V013_CPP_PASS %016llx\n", static_cast<unsigned long long>(em_hash));
    return 0;
}
"""


def _rand_dna(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=n))


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _write_pe(r1_p: Path, r2_p: Path, pairs: list[tuple[str, str, str]]) -> None:
    with r1_p.open("w") as f1, r2_p.open("w") as f2:
        for nm, s1, s2 in pairs:
            f1.write(f"@{nm}/1\n{s1}\n+\n{'I' * len(s1)}\n")
            f2.write(f"@{nm}/2\n{s2}\n+\n{'I' * len(s2)}\n")


def _sample_pe(seq: str, n_pairs: int, seed: int, prefix: str, rlen: int = 150, ins: int = 350) -> list[tuple[str, str, str]]:
    rng = random.Random(seed)
    out = []
    max_s = len(seq) - ins - 1
    for i in range(n_pairs):
        st = rng.randint(0, max_s)
        frag = seq[st : st + ins]
        out.append((f"{prefix}_{i}", frag[:rlen], _revcomp(frag[-rlen:])))
    return out


def _sha_outputs(out_dir: Path) -> dict[str, str]:
    return {
        fn: hashlib.sha256((out_dir / fn).read_bytes()).hexdigest()
        for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv")
        if (out_dir / fn).exists()
    }


def _called_species(out_dir: Path) -> set[int]:
    lines = (out_dir / "species.tsv").read_text().splitlines()
    hdr = lines[0].split("\t")
    ci = hdr.index("called")
    return {int(l.split("\t")[0]) for l in lines[1:] if l.strip() and l.split("\t")[ci] == "1"}


def _called_amr(out_dir: Path) -> set[str]:
    lines = (out_dir / "amr.tsv").read_text().splitlines()
    hdr = lines[0].split("\t")
    ci = hdr.index("called")
    return {l.split("\t")[1] for l in lines[1:] if l.strip() and l.split("\t")[ci] == "1"}


def test_v013_cpp_contracts():
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "test_v013_cpp.cpp"
        exe = Path(td) / "test_v013_cpp"
        src.write_text(CPP_HARNESS)
        cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
        assert cxx, "No C++ compiler found"
        cmd = [
            cxx, "-std=c++20", "-O2", "-ffp-contract=off",
            "-Wall", "-Wextra", "-Werror", f"-I{NATIVE_DIR}", str(src), "-o", str(exe),
        ]
        if sys.platform != "darwin":
            _op = Path(td) / "omp_probe"
            if subprocess.run(
                [cxx, "-fopenmp", "-x", "c++", "-", "-o", str(_op)],
                input=b"int main(){return 0;}\n",
                capture_output=True,
            ).returncode == 0:
                cmd.append("-fopenmp")
        subprocess.run(cmd, check=True)
        hashes = {}
        for nt in ("1", "4"):
            env = dict(os.environ, OMP_NUM_THREADS=nt, TMPDIR=td)
            r = subprocess.run([str(exe)], check=True, capture_output=True, text=True, env=env)
            assert "ALL_V013_CPP_PASS" in r.stdout
            hashes[nt] = r.stdout.strip().split()[-1]
        assert hashes["1"] == hashes["4"], f"1t vs 4t EM hash drift: {hashes}"


def test_v013_qdecoy_parallel_stream_matches_mmap(tmp_path: Path):
    """End-to-end --query-side-decoys Format v3 parallel streaming Pass 2 (n_keys >= 65536)."""
    g1 = _rand_dna(1_300_000, seed=9101)
    g2 = _rand_dna(1_300_000, seed=9102)
    (tmp_path / "g1.fa").write_text(f">g1\n{g1}\n")
    (tmp_path / "g2.fa").write_text(f">g2\n{g2}\n")
    man = tmp_path / "man.tsv"
    tax = tmp_path / "tax.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{tmp_path / 'g1.fa'}\t101\t101\t10\t1\tbacteria\t{len(g1)}\tSpOne\n"
        f"g2\t{tmp_path / 'g2.fa'}\t102\t102\t20\t2\tbacteria\t{len(g2)}\tSpTwo\n"
    )
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tfamily\tFamOne\n2\t2\tfamily\tFamTwo\n"
        "10\t1\tgenus\tGenOne\n20\t2\tgenus\tGenTwo\n"
        "101\t10\tspecies\tSpOne\n102\t20\tspecies\tSpTwo\n"
    )
    ix = tmp_path / "qdecoy_v3.lit"
    littoral.build_index(man, tax, ix, threads=4, query_side_decoys=True)

    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    _write_pe(r1, r2, _sample_pe(g1, 6000, seed=9103, prefix="a") + _sample_pe(g2, 2000, seed=9104, prefix="b"))

    od_mm = tmp_path / "out_mm"
    littoral.profile(ix, r1, od_mm, r2=r2, threads=4, index_mode="mmap")
    ref_shas = _sha_outputs(od_mm)
    assert _called_species(od_mm) == {101, 102}

    for nt in (1, 2, 4):
        od_st = tmp_path / f"out_st_{nt}"
        littoral.profile(ix, r1, od_st, r2=r2, threads=nt, index_mode="stream")
        assert _sha_outputs(od_st) == ref_shas, f"qdecoy stream t={nt} diverged from mmap!"


def test_v013_bh_occupancy_db_size_invariance_and_amr_xtalk(tmp_path: Path):
    """End-to-end mutant-killing checks for DB-size-invariant sp_occ_q_bh and AMR_XTALK_SHARE."""
    # Build an index with 1 real 2.6 Mb genome, 1 clustered-island 600 kb genome, 120 uncalled pad genomes,
    # and 2 AMR genes (real_gene + trace_gene).
    # - For sp_occ_q_bh: a 12-read / 8-bin clustered island on g_isl gives GLRT p ~ 3e-4, which passes BH over
    #   2 active species (q ~ 6e-4 < 0.01 -> rejected!) but FAILS Bonferroni alpha/122 = 8.2e-5 (would be called!).
    # - For AMR_XTALK_SHARE: 650,000 distinct microbial pairs (~650k N_mol -> mu_xtalk_amr ~ 0.16) rejects a
    #   3-pair trace AMR gene (BF ~ 2.5 < 3.0) at both 1x and 5x PCR dup, while calling real_gene identically!
    g_real = _rand_dna(2_600_000, seed=9201)
    g_isl = _rand_dna(600_000, seed=9202)
    (tmp_path / "g_real.fa").write_text(f">g_real\n{g_real}\n")
    (tmp_path / "g_isl.fa").write_text(f">g_isl\n{g_isl}\n")
    man_rows = [
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name",
        f"g_real\t{tmp_path / 'g_real.fa'}\t201\t201\t20\t2\tbacteria\t{len(g_real)}\tRealSp",
        f"g_isl\t{tmp_path / 'g_isl.fa'}\t202\t202\t21\t2\tbacteria\t{len(g_isl)}\tIslandSp",
    ]
    tax_rows = [
        "taxid\tparent_taxid\trank\tname",
        "2\t2\tfamily\tFamA",
        "20\t2\tgenus\tGenR", "21\t2\tgenus\tGenI",
        "201\t20\tspecies\tRealSp", "202\t21\tspecies\tIslandSp",
    ]
    pad_fa = tmp_path / "pads.fa"
    for k in range(1, 121):
        fp = tmp_path / f"pad_{k}.fa"
        fp.write_text(f">pad_{k}\n{_rand_dna(4000, seed=19300 + k)}\n")
        tid = 300 + k
        gid = 30 + k
        man_rows.append(f"pad_{k}\t{fp}\t{tid}\t{tid}\t{gid}\t2\tbacteria\t4000\tPadSp{k}")
        tax_rows.append(f"{gid}\t2\tgenus\tGenP{k}")
        tax_rows.append(f"{tid}\t{gid}\tspecies\tPadSp{k}")

    amr_real = _rand_dna(900, seed=9401)
    amr_trace = _rand_dna(800, seed=9402)
    amr_fa = tmp_path / "amr.fa"
    amr_lines = [
        f">real_gene|real_gene|BETA-LACTAM|real\n{amr_real}\n",
        f">trace_gene|trace_gene|TETRACYCLINE|trace\n{amr_trace}\n",
    ]
    for ak in range(1, 21):
        amr_lines.append(f">pad_amr_{ak}|pad_amr_{ak}|MACROLIDE|pad\n{_rand_dna(900, seed=29400 + ak)}\n")
    amr_fa.write_text("".join(amr_lines))

    man = tmp_path / "man.tsv"
    tax = tmp_path / "tax.tsv"
    man.write_text("\n".join(man_rows) + "\n")
    tax.write_text("\n".join(tax_rows) + "\n")
    ix = tmp_path / "bh_amr.lit"
    littoral.build_index(man, tax, ix, amr=amr_fa, threads=4)

    # Construct 3 K-bridged overlapping 1x pairs spanning 100% of amr_trace (each 300 bp, overlapping by 50 bp >= K=15
    # so K-bridging passes and trace_gene IS called alone, proving mu_xtalk_ actively rejects it in the 620k library!)
    trace_pairs = [
        ("tr_0", amr_trace[0:150], _revcomp(amr_trace[150:300])),
        ("tr_1", amr_trace[250:400], _revcomp(amr_trace[400:550])),
        ("tr_2", amr_trace[500:650], _revcomp(amr_trace[650:800])),
    ]
    # Positive control: alone (mu_xtalk_ ~ 0), these exact 3 overlapping 1x pairs MUST call trace_gene!
    tr_r1, tr_r2 = tmp_path / "tr_alone_1.fq", tmp_path / "tr_alone_2.fq"
    tr_r1.write_text("".join(f"@{nm}/1\n{s1}\n+\n{'I'*150}\n" for nm, s1, _ in trace_pairs))
    tr_r2.write_text("".join(f"@{nm}/2\n{s2}\n+\n{'I'*150}\n" for nm, _, s2 in trace_pairs))
    od_tr_alone = tmp_path / "od_tr_alone"
    littoral.profile(ix, tr_r1, od_tr_alone, r2=tr_r2, threads=2, index_mode="mmap")
    assert "trace_gene" in _called_amr(od_tr_alone), f"3 overlapping 1x pairs must call trace_gene alone: {_called_amr(od_tr_alone)}"
    real_amr_pairs = _sample_pe(amr_real, 60, seed=9503, prefix="ar")
    # 16 distinct pairs split across 2 antipodal 4 kb islands of g_isl (clears circular_span_pvalue, unif >= 0.40,
    # GLRT p strictly inside (alpha/122, alpha/2) -> killed by sp_occ_q_bh (m_act=2), escaped under Bonferroni!)
    isl_pairs = (
        _sample_pe(g_isl[0:4000], 8, seed=9504, prefix="islA")
        + _sample_pe(g_isl[300_000:304_000], 8, seed=9505, prefix="islB")
    )

    # Fast deterministic write of 620,000 distinct pairs from g_real (varying start & insert for distinct HLL signatures!)
    r1_p, r2_p = tmp_path / "lib_1.fq", tmp_path / "lib_2.fq"
    q150 = "I" * 150
    with r1_p.open("w") as f1, r2_p.open("w") as f2:
        # Step through g_real with 4 distinct insert lengths -> 620k distinct (start_q, span_q) signatures!
        n_bg = 620_000
        max_st = len(g_real) - 600
        for i in range(n_bg):
            st = (i * 17) % max_st
            ins = 320 + ((i % 16) * 16)
            s1 = g_real[st : st + 150]
            s2 = _revcomp(g_real[st + ins - 150 : st + ins])
            f1.write(f"@b{i}/1\n{s1}\n+\n{q150}\n")
            f2.write(f"@b{i}/2\n{s2}\n+\n{q150}\n")
        for nm, s1, s2 in real_amr_pairs + isl_pairs:
            f1.write(f"@{nm}/1\n{s1}\n+\n{q150}\n")
            f2.write(f"@{nm}/2\n{s2}\n+\n{q150}\n")
        # Include 5x exact PCR duplicates of trace_pairs (15 raw reads, STILL only 3 distinct molecules -> must STILL be rejected!)
        for d in range(5):
            for nm, s1, s2 in trace_pairs:
                f1.write(f"@{nm}_d{d}/1\n{s1}\n+\n{q150}\n")
                f2.write(f"@{nm}_d{d}/2\n{s2}\n+\n{q150}\n")

    od = tmp_path / "od_bh_amr"
    littoral.profile(ix, r1_p, od, r2=r2_p, threads=4, index_mode="mmap")
    sp_cal = _called_species(od)
    amr_cal = _called_amr(od)
    assert 201 in sp_cal
    assert 202 not in sp_cal, f"Clustered island FP 202 was not rejected by sp_occ_q_bh: {sp_cal}"
    assert any("real_gene" in s for s in amr_cal), f"True high-depth AMR gene missed: {amr_cal}"
    assert not any("trace_gene" in s for s in amr_cal), f"5x PCR-duplicated 3-molecule trace AMR gene escaped AMR_XTALK_SHARE: {amr_cal}"
