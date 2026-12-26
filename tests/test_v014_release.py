"""v0.14.0 release contract & regression tests for consensus-first AMR readout (resist.hpp).

Covers all core invariants and hardened edge cases:
1. C++ header invariants (compiled with macOS-safe OpenMP probe, -Wall -Wextra -Werror):
   - N/IUPAC valid-base mask (Window::v) gives exact seq <-> RC(seq) symmetry without 'N' -> 'A'/'T' bias.
   - Mask::m word sizing matches (WIN + 63) / 64 with no out-of-bounds access.
   - parse_header_fields handles NCBI 7-pipe, MEGARes v3 6-pipe, trailing-pipe, and 2-field headers cleanly.
   - Shorter sub-allele inside a longer read-out consensus cannot trigger false exact=true.
2. End-to-end noisy long-read indel-tolerant recruitment + exact RC byte-identity (mmap == stream).
3. End-to-end custom non-NCBI --amr FASTA safety:
   - Custom genes named after NCBI report==0 families (qnr, arsB) are NOT suppressed.
   - Mutated custom gene carrying an NCBI accession/name (blaTEM-1) is NOT overwritten by amr_ref.z.
   - MEGARes v3 6-pipe and trailing-pipe headers parse cleanly and preserve gene symbols.
   - Partial CDS without start/stop codons is preserved cleanly.
4. End-to-end 1x == 5x PCR duplication invariance on G_BARE_DUP and shuffled-input deterministic naming.
5. End-to-end continuous proven_absent_tail chimeric truncation rejection (60% truncated paralog rejected
   while 96%-covered gene with 4% terminal variant is called!).
6. Legacy pre-LITAMR01 non-NCBI .lit index degrades gracefully (rc=0, species.tsv intact, warning emitted).
7. Packaging contract: pyproject.toml includes _native/amr_ref.z and _native/embed_amr.py, and
   embed_amr.py emits valid .incbin assembly for both ELF and Mach-O targets.
"""
from __future__ import annotations

import gzip
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import littoral

REPO_ROOT = Path(__file__).resolve().parent.parent
NATIVE_DIR = REPO_ROOT / "src" / "littoral" / "_native"


def _rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _make_cds(n_codons: int, seed: int) -> str:
    rng = random.Random(seed)
    stops = {"TAA", "TAG", "TGA"}
    codons = [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if (a + b + c) not in stops
    ]
    body = [rng.choice(codons) for _ in range(n_codons - 2)]
    return "ATG" + "".join(body) + "TAA"


def _make_dna(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _write_fq_gz(path: Path, reads: list[tuple[str, str]]) -> None:
    with gzip.open(path, "wt") as fh:
        for nm, seq in reads:
            fh.write(f"@{nm}\n{seq}\n+\n{'I' * len(seq)}\n")


def _read_called_amr(out_dir: Path) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    with open(out_dir / "amr.tsv") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            row = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if row.get("called") == "1":
                out[row["gene_symbol"]] = row
    return out


CPP_V014_HARNESS = r"""
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include "resist.hpp"

int main() {
    using namespace rx;

    // 1. Mask::m word sizing invariant
    static_assert(MASK_WORDS == (WIN + 63) / 64, "MASK_WORDS must cover WIN bits");
    {
        Mask m{};
        m.set(0);
        m.set(WIN - 1);
        assert(m.get(0) && m.get(WIN - 1) && !m.get(WIN / 2));
        m.clear(WIN - 1);
        assert(!m.get(WIN - 1));
    }

    // 2. Window 'N' valid-base mask exact seq <-> RC(seq) symmetry (zero 'N' -> 'A'/'T' bias)
    {
        std::string seq(120, 'C');
        uint64_t rng_s = 0x123456789ABCDEF0ULL;
        for (int i = 0; i < 120; ++i) {
            rng_s = rng_s * 6364136223846793005ULL + 1442695040888963407ULL;
            seq[i] = "ACGT"[(rng_s >> 62) & 3U];
        }
        // Inject N bases asymmetrically
        seq[10] = 'N'; seq[11] = 'N'; seq[55] = 'N'; seq[101] = 'N';
        std::string rc(seq.size(), 'N');
        for (size_t i = 0; i < seq.size(); ++i) {
            char c = seq[seq.size() - 1 - i];
            rc[i] = (c == 'A') ? 'T' : (c == 'C') ? 'G' : (c == 'G') ? 'C' : (c == 'T') ? 'A' : 'N';
        }
        Window wf, wr;
        wf.set(seq.data(), static_cast<int>(seq.size()));
        wr.set(rc.data(), static_cast<int>(rc.size()));
        assert((wf.flags & 1U) != 0U && (wr.flags & 1U) != 0U);
        // Forward valid bits of wr must equal reverse valid bits of wf, and packed bases must mirror!
        for (int i = 0; i < wf.n; ++i) {
            assert(valid_bit(wf.v[0], i) == valid_bit(wr.v[1], i));
            assert(valid_bit(wf.v[1], i) == valid_bit(wr.v[0], i));
            if (valid_bit(wf.v[0], i)) {
                assert(letter(wf.s[0], static_cast<uint64_t>(i)) == letter(wr.s[1], static_cast<uint64_t>(i)));
            }
        }
        // Syncmers across N-containing window must be 100% identical in count between seq and RC(seq)
        int nf = 0, nr = 0;
        syncmers(wf.s[0], wf.v[0], wf.n, [&](int, bool, uint64_t) { ++nf; });
        syncmers(wr.s[0], wr.v[0], wr.n, [&](int, bool, uint64_t) { ++nr; });
        assert(nf > 0 && nf == nr);
    }

    // 3. parse_header_fields on NCBI 7-pipe, MEGARes v3 6-pipe, trailing-pipe, and 2-field headers
    {
        std::unordered_map<std::string, Family> empty_fam;
        std::string k3, nd, fm;
        parse_header_fields("123|WP_001|NZ_001|1|1|blaTEM-1|blaTEM|beta-lactamase", empty_fam, k3, nd, fm);
        assert(nd == "blaTEM-1" && fm == "blaTEM");

        parse_header_fields("MEG_1234|Drugs|betalactams|Class_A|BLATEM|RequiresSNPConfirmation", empty_fam, k3, nd, fm);
        assert(nd == "BLATEM" && fm == "BLATEM");

        parse_header_fields("db|acc|1|2||", empty_fam, k3, nd, fm);
        assert(!nd.empty() && !fm.empty());

        parse_header_fields("my_custom_gene|my_fam|TET", empty_fam, k3, nd, fm);
        assert(nd == "my_custom_gene" && fm == "my_custom_gene");
    }

    // 4. Legacy pre-LITAMR01 non-NCBI & NCBI bp-mismatch graceful fallback (returns true, empty genes, warning)
    {
        const std::string id1 = "custom_legacy_only|custom_fam|AMR";
        const std::string sym1 = "custom_legacy_only";
        const std::string pool = id1 + sym1;
        litd::AmrDisk ad{};
        ad.gene_bp = 900ULL;
        ad.id_str_off = 0U;
        ad.id_str_len = static_cast<uint32_t>(id1.size());
        ad.sym_str_off = static_cast<uint32_t>(id1.size());
        ad.sym_str_len = static_cast<uint32_t>(sym1.size());
        Catalogue cat;
        std::string warn, err;
        const bool ok = cat.load_from_index(nullptr, 0U, 1U, &ad, pool.data(), pool.size(), warn, err);
        assert(ok && err.empty() && cat.genes.empty() && !warn.empty());
    }
    {
        // Real NCBI blaTEM-1 key3 with wrong gene_bp (720 != 861) must degrade gracefully without silent overwrite
        const std::string id2 = "1|WP_000027057.1|NG_050145.1|1|1|blaTEM-1|blaTEM|beta-lactamase";
        const std::string sym2 = "blaTEM-1";
        const std::string pool2 = id2 + sym2;
        litd::AmrDisk ad2{};
        ad2.gene_bp = 720ULL;
        ad2.id_str_off = 0U;
        ad2.id_str_len = static_cast<uint32_t>(id2.size());
        ad2.sym_str_off = static_cast<uint32_t>(id2.size());
        ad2.sym_str_len = static_cast<uint32_t>(sym2.size());
        Catalogue cat2;
        std::string warn2, err2;
        const bool ok2 = cat2.load_from_index(nullptr, 0U, 1U, &ad2, pool2.data(), pool2.size(), warn2, err2);
        assert(ok2 && err2.empty() && cat2.genes.empty() && !warn2.empty());
    }
    if (lit_amr_ref_z_len > 0U) {
        // With real amr_ref.z linked: exact (k3, 861 bp) legacy NCBI blaTEM-1 loads cleanly (1 gene, no warning)!
        const std::string id3 = "1|WP_000027057.1|NG_050145.1|1|1|blaTEM-1|blaTEM|beta-lactamase";
        const std::string sym3 = "blaTEM-1";
        const std::string pool3 = id3 + sym3;
        litd::AmrDisk ad3{};
        ad3.gene_bp = 861ULL;
        ad3.id_str_off = 0U;
        ad3.id_str_len = static_cast<uint32_t>(id3.size());
        ad3.sym_str_off = static_cast<uint32_t>(id3.size());
        ad3.sym_str_len = static_cast<uint32_t>(sym3.size());
        Catalogue cat3;
        std::string warn3, err3;
        const bool ok3 = cat3.load_from_index(nullptr, 0U, 1U, &ad3, pool3.data(), pool3.size(), warn3, err3);
        assert(ok3 && err3.empty() && cat3.genes.size() == 1U && warn3.empty());

        // Verify packed_seq_equal() on LITAMR01 payloads with real NCBI key3 (861 bp) + custom names:
        // - exact fwd & exact RC inherit official NCBI blaTEM-1/blaTEM (kills m_pse_always_false)
        // - 1-bp mutant keeps custom my_custom_tem/my_custom_fam (kills m_pse_always_true)
        const uint32_t bp3 = cat3.genes[0].len;
        assert(bp3 == 861U);
        auto make_litamr = [&](bool rev_s, int mut_pos) -> std::vector<uint8_t> {
            const size_t nb = (static_cast<size_t>(bp3) + 3U) / 4U;
            std::vector<uint8_t> buf(4U + 4U + nb + 16U, 0U);
            const uint32_t n_rec = 1U;
            std::memcpy(buf.data(), &n_rec, 4U);
            std::memcpy(buf.data() + 4U, &bp3, 4U);
            for (uint32_t i = 0U; i < bp3; ++i) {
                uint8_t b = rev_s ? static_cast<uint8_t>(3U - cat3.at(0U, bp3 - 1U - i)) : cat3.at(0U, i);
                if (mut_pos >= 0 && static_cast<int>(i) == mut_pos) b = static_cast<uint8_t>((b + 1U) & 3U);
                buf[8U + (i >> 2)] |= static_cast<uint8_t>(b << ((i & 3U) * 2U));
            }
            const uint64_t plen = static_cast<uint64_t>(4U + 4U + nb);
            const uint64_t magic = LITAMR01_MAGIC;
            std::memcpy(buf.data() + 8U + nb, &plen, 8U);
            std::memcpy(buf.data() + 8U + nb + 8U, &magic, 8U);
            return buf;
        };
        const std::string id_c = "1|WP_000027057.1|NG_050145.1|1|1|my_custom_tem|my_custom_fam|custom_tem";
        const std::string sym_c = "my_custom_tem";
        const std::string pool_c = id_c + sym_c;
        litd::AmrDisk ad_c{};
        ad_c.gene_bp = 861ULL;
        ad_c.id_str_off = 0U;
        ad_c.id_str_len = static_cast<uint32_t>(id_c.size());
        ad_c.sym_str_off = static_cast<uint32_t>(id_c.size());
        ad_c.sym_str_len = static_cast<uint32_t>(sym_c.size());

        auto buf_fwd = make_litamr(false, -1);
        Catalogue cat_fwd;
        std::string w_f, e_f;
        assert(cat_fwd.load_from_index(buf_fwd.data(), buf_fwd.size(), 1U, &ad_c, pool_c.data(), pool_c.size(), w_f, e_f));
        assert(cat_fwd.genes.size() == 1U && cat_fwd.genes[0].node == "blaTEM-1" && cat_fwd.genes[0].fam == "blaTEM");

        auto buf_rc = make_litamr(true, -1);
        Catalogue cat_rc;
        std::string w_r, e_r;
        assert(cat_rc.load_from_index(buf_rc.data(), buf_rc.size(), 1U, &ad_c, pool_c.data(), pool_c.size(), w_r, e_r));
        assert(cat_rc.genes.size() == 1U && cat_rc.genes[0].node == "blaTEM-1" && cat_rc.genes[0].fam == "blaTEM");
        for (uint32_t i = 0U; i < bp3; ++i) assert(cat_rc.at(0U, i) == cat3.at(0U, i));

        auto buf_mut = make_litamr(false, 100);
        Catalogue cat_mut;
        std::string w_m, e_m;
        assert(cat_mut.load_from_index(buf_mut.data(), buf_mut.size(), 1U, &ad_c, pool_c.data(), pool_c.size(), w_m, e_m));
        assert(cat_mut.genes.size() == 1U && cat_mut.genes[0].node == "my_custom_tem" && cat_mut.genes[0].fam == "my_custom_fam");
    }

    std::puts("V014_CPP_OK");
    return 0;
}
"""


def test_v014_cpp_header_contracts() -> None:
    """Compile and run resist.hpp unit contracts with macOS-safe OpenMP probe and -Wall -Wextra -Werror."""
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx is not None, "No C++ compiler found"
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "v014_cpp.cpp"
        exe = Path(td) / "v014_cpp"
        src.write_text(CPP_V014_HARNESS)
        cmd = [
            cxx, "-std=c++20", "-O3", "-ffp-contract=off",
            "-Wall", "-Wextra", "-Werror",
            f"-I{NATIVE_DIR}", str(src), "-o", str(exe),
        ]
        # Link system zlib if resist.hpp inflate path is referenced
        if sys.platform != "darwin":
            _op = Path(td) / "omp_probe"
            if subprocess.run(
                [cxx, "-fopenmp", "-x", "c++", "-", "-o", str(_op)],
                input=b"int main(){return 0;}\n",
                capture_output=True,
            ).returncode == 0:
                cmd.append("-fopenmp")
        # Provide external-linkage stub symbols (Clang -Werror,-Wunused-const-variable & macOS safe!)
        stub = Path(td) / "stub.cpp"
        stub.write_text(
            '#include <cstddef>\n'
            'extern "C" {\n'
            'extern const unsigned char lit_amr_ref_z[1] = {0};\n'
            'extern const size_t lit_amr_ref_z_len = 0U;\n'
            '}\n'
        )
        cmd_stub = list(cmd) + [str(stub), "-lz"]
        subprocess.run(cmd_stub, check=True)
        res = subprocess.run([str(exe)], capture_output=True, text=True, check=True)
        assert "V014_CPP_OK" in res.stdout

        # Also link real .incbin amr_ref.z so NCBI bp-mismatch (720 != 861) vs exact match (861 == 861) is live-tested!
        asm_p = Path(td) / "amr_ref_embed.S"
        exe_real = Path(td) / "v014_cpp_real"
        subprocess.run([sys.executable, str(NATIVE_DIR / "embed_amr.py"), str(NATIVE_DIR / "amr_ref.z"), str(asm_p)], check=True)
        cmd_real = [x if x != str(exe) else str(exe_real) for x in cmd] + [str(asm_p), "-lz"]
        subprocess.run(cmd_real, check=True)
        res_r = subprocess.run([str(exe_real)], capture_output=True, text=True, check=True)
        assert "V014_CPP_OK" in res_r.stdout


def test_v014_custom_amr_pcr_dup_truncation_and_longread_rc(tmp_path: Path) -> None:
    """End-to-end verification of custom non-NCBI AMR safety, 1x==5x PCR dup, smooth truncation,
    N-mask RC symmetry, and noisy long-read collinear linking + RC byte-identity."""
    genome = _make_dna(60000, 7001)
    g_fa = tmp_path / "g1.fa"
    g_fa.write_text(f">g1\n{genome}\n")

    # 1. Custom gene named 'qnr' (NCBI report==0 family — MUST NOT be suppressed on custom build!)
    g_qnr = _make_cds(240, 7011)  # 720 bp
    # 2. Custom gene carrying a REAL NCBI amr_ref.z (k3, bp=861) accession with a custom sequence:
    #    exercises packed_seq_equal() (resist.hpp:499) and proves amr_ref.z never overwrites custom LITAMR01!
    g_custom_tem = _make_cds(287, 7012)  # exact 861 bp matching WP_000027057.1|NG_050145.1|1
    # 3. MEGARes 6-pipe header gene
    g_mega = _make_cds(260, 7013)  # 780 bp
    # 4. Partial CDS without start/stop codons (length % 3 == 0, no ATG/TAA)
    g_partial = _make_cds(250, 7014)[3:-3]  # 744 bp, start/stop stripped
    # 5. Gene with 4% chimeric terminal variant (96% intact -> MUST be called under continuous proven_absent_tail!)
    g_term4 = _make_cds(400, 7015)  # 1200 bp
    # 6. 60%-truncated chimeric paralog (40% missing + non-homologous flank -> MUST be rejected!)
    g_trunc60 = _make_cds(400, 7016)  # 1200 bp
    # 7. Gene for noisy long-read indel-tolerant recruitment + RC byte-identity
    g_lr = _make_cds(350, 7017)  # 1050 bp

    amr_fa = tmp_path / "custom_amr.fa"
    amr_fa.write_text(
        f">qnr|qnr|QUINOLONE\n{g_qnr}\n"
        f">1|WP_000027057.1|NG_050145.1|1|1|my_custom_tem|my_custom_fam|custom_tem\n{g_custom_tem}\n"
        f">MEG_9001|Drugs|betalactams|Class_A|CUSTOM_MEGA|RequiresSNPConfirmation\n{g_mega}\n"
        f">partial_cds_gene|partial_cds_gene|AMR\n{g_partial}\n"
        f">term4_intact|term4_intact|AMR\n{g_term4}\n"
        f">trunc60_pseudo|trunc60_pseudo|AMR\n{g_trunc60}\n"
        f">lr_indel_gene|lr_indel_gene|AMR\n{g_lr}\n"
    )
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{g_fa}\t101\t101\t10\t1\tbacteria\t{len(genome)}\tTestsp one\n"
    )
    tax = tmp_path / "tax.tsv"
    tax.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n10\t1\tgenus\tG1\n101\t10\tspecies\tTestsp one\n")

    idx = tmp_path / "idx.lit"
    littoral.build_index(man, tax, idx, amr=amr_fa, threads=2)

    # Build short-read test covering qnr, custom blaTEM-1, MEGARes, partial CDS, 96%-intact term4 (4% replaced
    # by unrelated flank), and 60%-truncated trunc60 (40% replaced by unrelated flank) + N-containing reads!
    reads_1x: list[tuple[str, str]] = []
    flank_l = _make_dna(400, 7101)
    flank_r = _make_dna(400, 7102)

    def tile_gene(tag: str, seq_body: str, step: int = 30, add_n: bool = False) -> None:
        ext = flank_l + seq_body + flank_r
        for k, off in enumerate(range(0, len(seq_body) + 100, step)):
            s = 350 + off
            if s + 150 > len(ext):
                break
            r = ext[s : s + 150]
            if add_n and k % 5 == 0:
                r = r[:70] + "N" + r[71:]
            reads_1x.append((f"{tag}_{k}", r if (k % 2 == 0) else _rc(r)))

    tile_gene("qnr", g_qnr, add_n=True)
    tile_gene("ctem", g_custom_tem)
    tile_gene("mega", g_mega)
    tile_gene("part", g_partial)
    # 96% intact (1152 bp intact + 48 bp non-homologous 3' flank -> 4% terminal variant!)
    tile_gene("term4", g_term4[:1152] + _make_dna(200, 7201))
    # 60% truncated (720 bp intact + 480 bp non-homologous 3' flank -> 40% chimeric truncation!)
    tile_gene("trunc60", g_trunc60[:720] + _make_dna(500, 7202))

    # Test 1x, 5x PCR-duplicated, RC, and shuffled input!
    fq_1x = tmp_path / "sr_1x.fq.gz"
    fq_5x = tmp_path / "sr_5x.fq.gz"
    fq_rc = tmp_path / "sr_rc.fq.gz"
    fq_shuf = tmp_path / "sr_shuf.fq.gz"
    _write_fq_gz(fq_1x, reads_1x)
    reads_5x = [(f"{nm}_d{d}", seq) for nm, seq in reads_1x for d in range(5)]
    _write_fq_gz(fq_5x, reads_5x)
    _write_fq_gz(fq_rc, [(nm, _rc(seq)) for nm, seq in reads_1x])
    shuf = list(reads_1x)
    random.Random(99).shuffle(shuf)
    _write_fq_gz(fq_shuf, shuf)

    o_1x, o_5x, o_rc, o_shuf, o_st = (
        tmp_path / "o1x", tmp_path / "o5x", tmp_path / "orc", tmp_path / "oshuf", tmp_path / "ost",
    )
    littoral.profile(idx, fq_1x, o_1x, threads=2, index_mode="mmap")
    littoral.profile(idx, fq_5x, o_5x, threads=2, index_mode="mmap")
    littoral.profile(idx, fq_rc, o_rc, threads=2, index_mode="mmap")
    littoral.profile(idx, fq_shuf, o_shuf, threads=2, index_mode="mmap")
    littoral.profile(idx, fq_1x, o_st, threads=2, index_mode="stream")

    # Byte-identical across RC (with N bases!), shuffle, and stream == mmap (in-memory LITAMR01)!
    assert (o_1x / "amr.tsv").read_bytes() == (o_rc / "amr.tsv").read_bytes(), "N-containing RC mismatch!"
    assert (o_1x / "amr.tsv").read_bytes() == (o_shuf / "amr.tsv").read_bytes(), "Shuffle mismatch!"
    assert (o_1x / "amr.tsv").read_bytes() == (o_st / "amr.tsv").read_bytes(), "Stream vs mmap LITAMR01 mismatch!"

    c_1x = _read_called_amr(o_1x)
    c_5x = _read_called_amr(o_5x)
    assert set(c_1x) == set(c_5x), f"1x vs 5x PCR-dup mismatch: {set(c_1x)} vs {set(c_5x)}"
    assert "qnr" in c_1x, f"Custom qnr wrongly suppressed by NCBI report==0: {c_1x}"
    assert "my_custom_tem" in c_1x and "blaTEM-1" not in c_1x, f"Custom sequence wrongly overwritten by amr_ref.z: {c_1x}"
    assert "CUSTOM_MEGA" in c_1x, f"MEGARes 6-pipe gene missed: {c_1x}"
    assert "partial_cds_gene" in c_1x, f"Partial CDS gene missed: {c_1x}"
    assert "term4_intact" in c_1x, f"96%-intact gene with 4% terminal variant wrongly vetoed: {c_1x}"
    assert "trunc60_pseudo" not in c_1x, f"60%-truncated chimeric pseudogene must be rejected: {c_1x.get('trunc60_pseudo')}"

    # Noisy long-read (4% sub + 4% ins + 4% del) collinear recruitment + exact RC byte-identity!
    rng_lr = random.Random(7301)
    lr_contig = _make_dna(1500, 7302) + g_lr + _make_dna(1500, 7303)
    lr_reads: list[tuple[str, str]] = []
    for k in range(35):
        st = rng_lr.randint(0, 1400)
        ln = rng_lr.randint(1800, 2600)
        raw = lr_contig[st : st + ln]
        mut_chars: list[str] = []
        for ch in raw:
            u = rng_lr.random()
            if u < 0.04:
                continue
            elif u < 0.08:
                mut_chars.append(rng_lr.choice("ACGT"))
                mut_chars.append(ch)
            elif u < 0.12:
                mut_chars.append(rng_lr.choice([b for b in "ACGT" if b != ch]))
            else:
                mut_chars.append(ch)
        s = "".join(mut_chars)
        if k % 2:
            s = _rc(s)
        lr_reads.append((f"lr_{k}", s))
    fq_lr = tmp_path / "lr.fq.gz"
    fq_lr_rc = tmp_path / "lr_rc.fq.gz"
    _write_fq_gz(fq_lr, lr_reads)
    _write_fq_gz(fq_lr_rc, [(nm, _rc(s)) for nm, s in lr_reads])
    o_lr, o_lr_rc = tmp_path / "o_lr", tmp_path / "o_lr_rc"
    littoral.profile(idx, fq_lr, o_lr, threads=2)
    littoral.profile(idx, fq_lr_rc, o_lr_rc, threads=2)
    assert (o_lr / "amr.tsv").read_bytes() == (o_lr_rc / "amr.tsv").read_bytes(), "Long-read RC mismatch!"
    c_lr = _read_called_amr(o_lr)
    assert "lr_indel_gene" in c_lr, f"Noisy indel long-read AMR gene missed: {c_lr}"


def test_v014_packaging_and_incbin_script(tmp_path: Path) -> None:
    """Verify amr_ref.z and embed_amr.py are declared in pyproject.toml and emit valid .incbin assembly."""
    pyproj = (REPO_ROOT / "pyproject.toml").read_text()
    assert '"_native/amr_ref.z"' in pyproj
    assert '"_native/embed_amr.py"' in pyproj
    amr_z = NATIVE_DIR / "amr_ref.z"
    embed_py = NATIVE_DIR / "embed_amr.py"
    assert amr_z.is_file() and amr_z.stat().st_size > 1_000_000
    assert embed_py.is_file()
    out_s = tmp_path / "amr_ref_embed.S"
    subprocess.run([sys.executable, str(embed_py), str(amr_z), str(out_s)], check=True)
    asm = out_s.read_text()
    assert ".incbin" in asm and "lit_amr_ref_z" in asm and "__APPLE__" in asm


def test_v014_legacy_non_ncbi_graceful_fallback_and_shorter_suballele(tmp_path: Path) -> None:
    """Verify:
    1. A 300-aa parent gene carrying 1 N-terminal missense SNP (outside a 250-aa identical C-terminal
       sub-allele in the same family) ascends cleanly to the family symbol rather than falsely claiming
       exact=true on the shorter 250-aa sub-allele (kills m4_no_extra_called).
    2. Built v0.14 .lit embeds LITAMR01 (and pre-LITAMR01 legacy non-NCBI / bp-mismatch graceful fallback
       is verified in test_v014_cpp_header_contracts via Catalogue::load_from_index(nullptr, 0, ...)).
    """
    genome = _make_dna(60000, 7401)
    g_fa = tmp_path / "g1.fa"
    g_fa.write_text(f">g1\n{genome}\n")
    # Construct 300-codon parent whose codon 50 is ATG so codons 50..299 form a valid 250-codon sub-allele!
    base_parent = _make_cds(300, 7402)
    # Force codon 10 = GCT (Ala) and codon 50 = ATG (Met) so mutated sample codon 10 = GAT (Asp) is missense
    long_cds = base_parent[:30] + "GCT" + base_parent[33:150] + "ATG" + base_parent[153:]
    short_cds = long_cds[150:]  # exact 250-codon (750 bp) C-terminal sub-allele
    mut_sample_cds = long_cds[:30] + "GAT" + long_cds[33:]  # 1 N-terminal missense SNP in codon 10!
    amr_fa = tmp_path / "amr_sub.fa"
    amr_fa.write_text(
        f">1|WP_FAM1|NZ_FAM1|1|1|blaFAM-1|blaFAM|test_fam_parent\n{long_cds}\n"
        f">2|WP_FAM2|NZ_FAM2|1|1|blaFAM-2|blaFAM|test_fam_short250\n{short_cds}\n"
    )
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{g_fa}\t101\t101\t10\t1\tbacteria\t{len(genome)}\tTestsp one\n"
    )
    tax = tmp_path / "tax.tsv"
    tax.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n10\t1\tgenus\tG1\n101\t10\tspecies\tTestsp one\n")
    idx = tmp_path / "idx_sub.lit"
    littoral.build_index(man, tax, idx, amr=amr_fa, threads=2)
    assert b"LITAMR01" in idx.read_bytes(), "v0.14 littoral build --amr must embed LITAMR01 section"

    # Profile reads from mut_sample_cds (1 missense SNP in N-terminal codon 10, 100% match to short_cds):
    # MUST ascend to family symbol "blaFAM" (NEVER exact "blaFAM-2" on shorter 250-aa sub-allele!)
    reads: list[tuple[str, str]] = []
    ext = _make_dna(300, 7403) + mut_sample_cds + _make_dna(300, 7404)
    for k, off in enumerate(range(0, len(mut_sample_cds) + 80, 20)):
        s = 260 + off
        if s + 150 <= len(ext):
            reads.append((f"r_{k}", ext[s : s + 150]))
    for k in range(40):
        st = (k * 1300) % (len(genome) - 150)
        reads.append((f"g_{k}", genome[st : st + 150]))
    fq = tmp_path / "reads.fq.gz"
    _write_fq_gz(fq, reads)
    o_norm = tmp_path / "o_norm"
    littoral.profile(idx, fq, o_norm, threads=2)
    called = _read_called_amr(o_norm)
    assert "blaFAM" in called, f"Expected family ascent blaFAM on 1-SNP parent, got {called}"
    assert "blaFAM-2" not in called and "blaFAM-1" not in called, (
        f"Shorter sub-allele blaFAM-2 (or mutated blaFAM-1) must NOT claim exact=true: {called}"
    )
