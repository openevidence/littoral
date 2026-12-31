"""Index format v5: more landmarks for short genomes, an uncapped host filter, wider genome ids, and v4 archives."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import lzma
import random
import subprocess
from pathlib import Path

import pytest

import littoral

_HERE = Path(__file__).resolve().parent
_NATIVE = _HERE.parent / "src/littoral/_native"
_OTHER = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
_TABLES = ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")


def _dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def _mutate(rng: random.Random, seq: str, rate: float) -> str:
    return "".join(rng.choice(_OTHER[b]) if rng.random() < rate else b for b in seq)


def _reads(rng: random.Random, seq: str, n: int, length: int = 150) -> list[str]:
    out = []
    for _ in range(n):
        p = rng.randrange(max(1, len(seq) - length))
        r = seq[p:p + length]
        out.append(r[::-1].translate(str.maketrans("ACGT", "TGCA")) if rng.random() < 0.5 else r)
    return out


def _fastq(path: Path, reads: list[str]) -> Path:
    path.write_text("".join(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n" for i, r in enumerate(reads)))
    return path


def _panel(root: Path, genomes: dict[str, str], declared: dict[str, int] | None = None) -> tuple[Path, Path]:
    declared = declared or {}
    tax = ["taxid\tparent_taxid\trank\tname", "1\t1\tfamily\tF"]
    man = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    for i, (name, seq) in enumerate(genomes.items()):
        (root / f"{name}.fa").write_text(f">{name}\n{seq}\n")
        tax += [f"{5000 + i}\t1\tgenus\tG{i}", f"{9000 + i}\t{5000 + i}\tspecies\t{name}"]
        man.append(f"{name}\t{root / name}.fa\t{9000 + i}\t{9000 + i}\t{5000 + i}\t1\tany\t"
                   f"{declared.get(name, len(seq))}\t{name}")
    (root / "tax.tsv").write_text("\n".join(tax) + "\n")
    (root / "man.tsv").write_text("\n".join(man) + "\n")
    return root / "man.tsv", root / "tax.tsv"


def _called(out: Path) -> set[str]:
    with open(out / "species.tsv") as f:
        return {r["organism_name"] for r in csv.DictReader(f, delimiter="\t") if r["called"] == "1"}


def _run_cpp(root: Path, body: str) -> str:
    src, exe = root / "unit.cpp", root / "unit"
    src.write_text('#include "landmark.hpp"\n#include <cassert>\n#include <iostream>\nusing namespace litd;\nint main() {\n' + body + "\n}\n")
    subprocess.run(["c++", "-std=c++20", "-O1", "-Wall", "-Wextra", "-Werror", "-I", str(_NATIVE), str(src), "-o", str(exe), "-lz"], check=True)
    return subprocess.run([str(exe)], check=True, capture_output=True, text=True, cwd=root).stdout


def _v4_archive() -> bytes:
    """A real archive of the v4 builder. The checksums of its 234,465 mostly empty buckets do not compress, so they
    are stored as zero and filled in here; the SHA-256 is that of the original file."""
    stored = json.loads((_HERE / "data/v4_meta.json").read_text())
    raw = bytearray(lzma.decompress((_HERE / "data/v4_panel.lit.xz").read_bytes()))
    mask = (1 << 64) - 1

    def mix(x: int) -> int:
        x = (x + 0x9E3779B97F4A7C15) & mask
        x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & mask
        x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & mask
        return x ^ (x >> 31)

    seed = mix(0xBF58476D1CE4E5B9 ^ (0x94D049BB133111EB >> 17)) ^ mix(0xD6E8FEB86659FD93)
    for i in range(stored["buckets"]):
        at = stored["directory"] + 40 * i
        if raw[at + 8:at + 24] == bytes(16):
            h = mix(seed ^ mix(0x9E3779B97F4A7C15 ^ i) ^ ((i * 0x9E3779B97F4A7C15) & mask))
            raw[at + 16:at + 24] = h.to_bytes(8, "little")
    assert hashlib.sha256(raw).hexdigest() == stored["sha256"]
    return bytes(raw)


def test_five_reads_find_a_tiny_genome(tmp_path: Path) -> None:
    """HBV, HDV, an influenza segment and a small plasmid have 10 to 25 landmarks at 1 per 161 bp: too few to be hit."""
    rng = random.Random(77)
    sizes = {"HBV": 3200, "HDV": 1700, "FLU": 1800, "PLASMID": 4000}
    genomes = {f"{k}{i}": _dna(rng, n) for k, n in sizes.items() for i in range(6)}
    small = list(genomes)
    genomes["BACTERIUM"] = _dna(rng, 900_000)
    man, tax = _panel(tmp_path, genomes)
    littoral.build_index(man, tax, tmp_path / "i.lit", threads=2)
    reads = _reads(rng, genomes["BACTERIUM"], 4000)
    for name in small:
        reads += _reads(rng, _mutate(rng, genomes[name], 0.01), 5)
    fq = _fastq(tmp_path / "r.fq", reads)
    littoral.profile(tmp_path / "i.lit", fq, tmp_path / "o", threads=2, index_mode="mmap")
    littoral.profile(tmp_path / "i.lit", fq, tmp_path / "s", threads=2, index_mode="stream")
    called = _called(tmp_path / "o")
    assert called <= set(genomes) and "BACTERIUM" in called
    assert len(called & set(small)) >= len(small) - 1, sorted(set(small) - called)
    for name in _TABLES:
        assert (tmp_path / "o" / name).read_bytes() == (tmp_path / "s" / name).read_bytes()


def test_a_genome_inside_a_longer_one_is_not_called_with_it(tmp_path: Path) -> None:
    """A bacterium is not indexed at the phage's extra landmarks, yet its reads hit them. They must not look private."""
    rng = random.Random(78)
    phage = _dna(rng, 40_000)
    host = _dna(rng, 600_000)
    genomes = {"PHAGE": phage, "LYSOGEN": host[:300_000] + phage + host[300_000:], "OTHER": _dna(rng, 600_000)}
    # A 5 kb plasmid keeps every landmark, the 60 kb one that contains it only some.
    small, large = _dna(rng, 5_000), _dna(rng, 55_000)
    genomes |= {"SMALL_PLASMID": small, "LARGE_PLASMID": large[:20_000] + small + large[20_000:]}
    fq = _fastq(tmp_path / "r.fq", _reads(rng, genomes["LYSOGEN"], 9000) + _reads(rng, genomes["LARGE_PLASMID"], 1000))
    # Manifest lengths are approximate: wrong ones must not hide the prophage from the builder.
    for i, declared in enumerate(({}, {"PHAGE": 2_000_000}, {"LYSOGEN": 1000})):
        root = tmp_path / str(i)
        root.mkdir()
        man, tax = _panel(root, genomes, declared)
        littoral.build_index(man, tax, root / "i.lit", threads=2)
        littoral.profile(root / "i.lit", fq, root / "o", threads=2)
        assert _called(root / "o") == {"LYSOGEN", "LARGE_PLASMID"}, declared


def test_v4_archive_profiles_as_before(tmp_path: Path) -> None:
    """A Format v4 archive built by v1.2.0 loads directly without rebuild and matches pinned v1.3.0 tables across mmap and stream."""
    data = _HERE / "data"
    index, fq = tmp_path / "v4.lit", tmp_path / "r.fq"
    index.write_bytes(_v4_archive())
    fq.write_bytes(lzma.decompress((data / "v4_reads.fq.xz").read_bytes()))
    expected = json.loads((data / "v4_expected.json").read_text())
    for mode in ("mmap", "stream"):
        summary = littoral.profile(index, fq, tmp_path / mode, threads=2, index_mode=mode)
        assert summary["index_format_version"] == 4
        for name in _TABLES:
            got = [line.split("\t") for line in (tmp_path / mode / name).read_text().splitlines()]
            want = [line.split("\t") for line in expected[name]]
            assert len(got) == len(want), name
            for g, w in zip(got, want):
                assert len(g) == len(w), name
                for a, b in zip(g, w):
                    if a != b:
                        assert float(a) == pytest.approx(float(b), rel=1e-6), (name, a, b)


def test_genome_ids_up_to_24_bits(tmp_path: Path) -> None:
    out = _run_cpp(tmp_path, r"""
    using linked::Locus;
    static_assert(sizeof(linked::Landmark) == 16);
    assert(Locus::fit(1).id_bits == 20 && Locus::fit(1U << 20).id_bits == 20);
    assert(Locus::fit((1U << 20) + 1).id_bits == 21 && Locus::fit(1U << 24).id_bits == 24);
    assert(LITTORAL_MAX_ENTITIES == 1ULL << 24);
    for (uint32_t n : {1U << 20, (1U << 20) + 1, 1U << 22, 1U << 24}) {
        const auto at = Locus::fit(n);
        assert(at.genomes() >= n && at.windows() >= 256);
        for (uint32_t g : {0U, 1U, n / 3, n - 1}) for (uint32_t b : {0U, 1U, at.windows() - 1}) {
            const auto x = at.pack(g, b);
            assert(at.genome(x) == g && at.bin(x) == b);
        }
    }
    assert(Locus{}.windows() == MAX_GENOME_BINS);
    std::cout << "ok";
    """)
    assert out == "ok"


def test_every_landmark_has_its_own_key_and_owner_rule(tmp_path: Path) -> None:
    """The key alone must tell whether a genome of a given length keeps the landmark."""
    out = _run_cpp(tmp_path, r"""
    using namespace linked;
    uint64_t kept = 0;
    for (uint64_t length : {1700ULL, 9216ULL, 9217ULL, 31000ULL, 100000ULL, 164000ULL, 5000000ULL}) {
        GenomeDisk g{};
        g.sample_thresh = top_hash(length);
        for (uint64_t h : {sampled_top + 1ULL, (sampled_top | ((1ULL << dense_shift) - 1ULL))}) {
            const uint64_t key = dense_key(h);
            assert(!selected(h) && bystander(static_cast<uint32_t>(key >> 32), static_cast<uint32_t>(key), g) == (h > g.sample_thresh));
        }
        for (uint64_t i = 0; i < 20000; ++i) {
            const uint64_t h = lit::splitmix64(i), key = dense_key(h);
            const auto bucket = static_cast<uint32_t>(key >> 32);
            assert(bucket >= buckets && bucket < max_buckets);
            assert(((uint64_t(bucket - buckets) << 32) | uint32_t(key)) == h >> dense_shift);
            if (selected(h)) continue;
            assert(bystander(bucket, uint32_t(key), g) == (h > g.sample_thresh));
            kept += h <= g.sample_thresh;
        }
    }
    assert(top_hash(1700) == UINT64_MAX && top_hash(5000000) == sampled_top && kept > 20000);
    std::cout << "ok";
    """)
    assert out == "ok"


def test_host_filter_grows_with_the_host_and_streams_in_fixed_memory(tmp_path: Path) -> None:
    out = _run_cpp(tmp_path, r"""
    // A pangenome with 400 M distinct syncmers needs more than 2^32 bits.
    assert(bloom_blocks(4e8) * 512 > (1ULL << 32));
    DistinctCounter counter;
    for (uint64_t i = 0; i < 2000000; ++i) counter.add(lit::splitmix64(i % 1000000));
    assert(std::fabs(counter.estimate() / 1e6 - 1.) < 0.02);
    BlockedBloomBuilder b;
    b.init(bloom_blocks(1e6));
    for (uint64_t i = 0; i < 1000000; ++i) b.insert_atomic(lit::splitmix64(i));
    assert(b.compute_exact_fpr() <= 1e-3);
    const auto full = b.view();
    FILE* f = std::fopen("filter", "w+b");
    assert(f && std::fwrite(full.words, 64, b.n_blocks(), f) == b.n_blocks() && !std::fflush(f));
    // Memory for four, three and one word per block, and for a third of a word: always the full filter's answer.
    for (uint64_t budget : {b.n_blocks() * 4, b.n_blocks() * 3, b.n_blocks(), b.n_blocks() / 3}) {
        BloomTail tail;
        tail.plan(b.n_blocks(), budget);
        assert(tail.rows * tail.keep <= budget);
        std::vector<uint64_t> resident(tail.rows * tail.keep);
        BloomView v = full;
        tail.fd = fileno(f);
        v.tail = &tail;
        for (uint64_t k = 0; k < b.n_blocks(); ++k)
            for (uint32_t w = 0; w < tail.keep; ++w) resident[v.resident(k) + w] |= full.words[k * 8 + w];
        v.words = resident.data();
        uint64_t hits = 0;
        for (uint64_t i = 999000; i < 1030000; ++i) {
            const auto h = lit::splitmix64(i);
            assert(v.contains(h) == full.contains(h));
            hits += v.contains(h);
        }
        assert(hits >= 1000 && hits < 1100 && v.readable());
    }
    std::fclose(f);
    std::cout << "ok";
    """)
    assert out == "ok"



def test_genomes_dir_gtdb_cohort_and_read_classification_on_v5(tmp_path: Path) -> None:
    """--genomes-dir (unknown manifest lengths) gives short viruses full density, keeps bacteria sparse,
    classifies viral reads via --emit-reads / --emit-unclassified, and matches single-sample runs in --samples."""
    rng = random.Random(5130)
    gdir = tmp_path / "genomes"
    gdir.mkdir()
    hbv = _dna(rng, 3200)
    bact = _dna(rng, 450_000)
    (gdir / "HBV.fna").write_text(f">hbv\n{hbv}\n")
    (gdir / "BACT.fna").write_text(f">bact\n{bact}\n")
    gtdb = tmp_path / "gtdb.tsv"
    gtdb.write_text(
        "HBV\td__Viruses;p__Hepadna;c__HepC;o__HepO;f__Hepadnaviridae;g__Orthohepadnavirus;s__Hepatitis B virus\n"
        "BACT\td__Bacteria;p__Firmicutes;c__Bacilli;o__Bacillales;f__Staphylococcaceae;g__Staphylococcus;s__Staphylococcus testus\n"
    )
    idx = tmp_path / "gdir.lit"
    littoral.build_index(out=idx, genomes_dir=gdir, gtdb_taxonomy=gtdb, threads=2)

    r_vir = _fastq(tmp_path / "vir.fq", _reads(rng, hbv, 6))
    r_mix = _fastq(tmp_path / "mix.fq", _reads(rng, hbv, 6) + _reads(rng, bact, 400))

    # Serial runs with --emit-reads and --emit-unclassified
    littoral.profile(idx, r_vir, tmp_path / "s_vir", threads=2, emit_reads=True, emit_unclassified=True, formats="all")
    littoral.profile(idx, r_mix, tmp_path / "s_mix", threads=2, emit_reads=True, emit_unclassified=True, formats="all")

    assert _called(tmp_path / "s_vir") == {"Hepatitis B virus"}
    assert _called(tmp_path / "s_mix") == {"Hepatitis B virus", "Staphylococcus testus"}
    # All 6 viral reads hit dense landmarks and must be classified (0 unclassified reads).
    assert len(gzip.decompress((tmp_path / "s_vir/unclassified.fastq.gz").read_bytes())) == 0
    reads_rows = list(csv.DictReader((tmp_path / "s_vir/reads.tsv").open(), delimiter="\t"))
    assert len(reads_rows) == 6 and all(r["status"] == "classified" for r in reads_rows)

    # Cohort run (--samples) must match serial runs across all tables (mmap and stream).
    samples = tmp_path / "samples.tsv"
    samples.write_text(f"sample_id\tr1\nvir\t{r_vir}\nmix\t{r_mix}\n")
    for mode in ("mmap", "stream"):
        coh = tmp_path / f"coh_{mode}"
        littoral.profile_cohort(idx, samples, coh, threads=2, index_mode=mode,
                                emit_reads=True, emit_unclassified=True, formats="all")
        for sid in ("vir", "mix"):
            for fn in (*_TABLES, "reads.tsv", "report.kreport", "profile.mpa", "profile.cami", "unclassified.fastq.gz"):
                assert (coh / sid / fn).read_bytes() == (tmp_path / f"s_{sid}" / fn).read_bytes(), (mode, sid, fn)


def test_omp_thread_limit_is_honored_in_containers(tmp_path: Path) -> None:
    """When OMP_THREAD_LIMIT is exported by a container or scheduler, thread selection never exceeds it."""
    rng = random.Random(5131)
    g = tmp_path / "g.fa"
    seq = _dna(rng, 60_000)
    g.write_text(f">g\n{seq}\n")
    man = tmp_path / "m.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g\t{g}\t101\t101\t10\t1\tbacteria\t{len(seq)}\tSp\n"
    )
    tax = tmp_path / "t.tsv"
    tax.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF\n10\t1\tgenus\tG\n101\t10\tspecies\tSp\n")
    idx = tmp_path / "i.lit"
    littoral.build_index(man, tax, idx, threads=2)
    fq = _fastq(tmp_path / "r.fq", _reads(rng, seq, 200))

    bin_path = littoral._backend.get_binary()
    env = dict(os.environ, OMP_NUM_THREADS="8", OMP_THREAD_LIMIT="2")
    for name, extra in (("auto", []), ("explicit", ["--threads", "8"])):
        od = tmp_path / name
        subprocess.run([str(bin_path), "profile", "--index", str(idx), "--r1", str(fq), "--out-dir", str(od), *extra],
                       env=env, check=True, capture_output=True, text=True)
        sm = json.loads((od / "summary.json").read_text())
        assert sm["threads"] <= 2 and _called(od) == {"Sp"}



def test_uncalled_rows_have_zero_estimated_reads_across_all_tables(tmp_path: Path) -> None:
    """Every row with called == 0 in species.tsv, strains.tsv, and taxonomy.tsv must report 0 abundance and 0 estimated_reads,
    even when an unrepresented ~91%-ANI congener ascends to genus rank with non-zero genus abundance."""
    rng = random.Random(5132)
    ref_a = _dna(rng, 220_000)
    novel_a = _mutate(rng, ref_a, 0.085)  # ~91.5% ANI congener: ascends to GenusA, called == 0 at species rank
    ref_b = _dna(rng, 220_000)
    bg_list = [_dna(rng, 180_000) for _ in range(10)]

    (tmp_path / "a.fa").write_text(f">a\n{ref_a}\n")
    (tmp_path / "b.fa").write_text(f">b\n{ref_b}\n")
    tax = [
        "taxid\tparent_taxid\trank\tname",
        "1\t1\tno rank\troot",
        "10\t1\tfamily\tFamA",
        "11\t10\tgenus\tGenA",
        "101\t11\tspecies\tSpA",
        "20\t1\tfamily\tFamB",
        "21\t20\tgenus\tGenB",
        "201\t21\tspecies\tSpB",
    ]
    man = [
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name",
        f"GA\t{tmp_path/'a.fa'}\t101\t101\t11\t10\tbacteria\t{len(ref_a)}\tSpA",
        f"GB\t{tmp_path/'b.fa'}\t201\t201\t21\t20\tbacteria\t{len(ref_b)}\tSpB",
    ]
    for i, seq in enumerate(bg_list):
        p = tmp_path / f"bg{i}.fa"
        p.write_text(f">bg{i}\n{seq}\n")
        tid = 5000 + i * 10
        tax += [f"{tid}\t1\tfamily\tFB{i}", f"{tid+1}\t{tid}\tgenus\tGB{i}", f"{tid+2}\t{tid+1}\tspecies\tSB{i}"]
        man.append(f"BG{i}\t{p}\t{tid+2}\t{tid+2}\t{tid+1}\t{tid}\tbacteria\t{len(seq)}\tSB{i}")

    (tmp_path / "tax.tsv").write_text("\n".join(tax) + "\n")
    (tmp_path / "man.tsv").write_text("\n".join(man) + "\n")
    idx = tmp_path / "idx.lit"
    littoral.build_index(tmp_path / "man.tsv", tmp_path / "tax.tsv", idx, threads=2)

    fq = _fastq(tmp_path / "r.fq", _reads(rng, novel_a, 8000) + _reads(rng, ref_b, 8000))
    od = tmp_path / "out"
    littoral.profile(idx, fq, od, threads=2)

    sp_rows = list(csv.DictReader((od / "species.tsv").open(), delimiter="\t"))
    assert any(r["species_taxid"] == "101" and r["called"] == "0" for r in sp_rows)
    tx_rows = list(csv.DictReader((od / "taxonomy.tsv").open(), delimiter="\t"))
    assert any(r["rank"] == "genus" and r["taxid"] == "11" and r["called"] == "1" and float(r["estimated_reads"]) > 100.0 for r in tx_rows)

    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv"):
        rows = list(csv.DictReader((od / fn).open(), delimiter="\t"))
        assert any(r["called"] == "0" for r in rows), fn
        for r in rows:
            if r["called"] == "0":
                assert float(r["sequence_abundance"]) == 0.0, (fn, r)
                assert float(r["taxonomic_abundance"]) == 0.0, (fn, r)
                assert float(r["estimated_reads"]) == 0.0, (fn, r)
