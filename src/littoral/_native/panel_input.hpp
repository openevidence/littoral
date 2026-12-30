#pragma once
// Everything that names the reference genomes of an index and places them in
// a taxonomy. Genomes come from a manifest or a directory of FASTA files; the
// taxonomy from a taxonomy.tsv, GTDB lineage strings, or an NCBI taxdump.
// Whatever the source, the result is the same pair of tables.
#include "io_util.hpp"
#include "types.hpp"
#include <algorithm>
#include <array>
#include <cctype>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace litd::detail {

inline bool parse_u64(const std::string& s, uint64_t& out) noexcept {
    if (s.empty()) { out = 0; return true; }
    char* end = nullptr;
    errno = 0;
    unsigned long long v = std::strtoull(s.c_str(), &end, 10);
    if (errno != 0 || end == s.c_str() || *end != '\0') return false;
    out = static_cast<uint64_t>(v);
    return true;
}

struct ManifestRow {
    std::string genome_id;
    std::string path;
    uint64_t taxid = 0;
    uint64_t species_taxid = 0;
    uint64_t genus_taxid = 0;
    uint64_t family_taxid = 0;
    std::string group;
    uint64_t genome_bp = 0; // zero: count it while the genome is read
    std::string organism_name;
};

struct TaxonRow {
    uint64_t tid = 0, pid = 0;
    uint8_t rank_code = 8;
    std::string name;
};

// Calls fn(line) for every line of a plain or gzipped text file.
template<class Fn>
inline void for_each_line(const std::string& path, const char* what, Fn fn) {
    lit::StrictLineReader lr;
    std::string err, line;
    if (!lr.open(path, err)) throw std::runtime_error(err);
    while (lr.getline(line, err)) fn(line);
    if (!lr.ok()) throw std::runtime_error(std::string("cannot read ") + what + ": " + err);
}

inline std::string examples(const std::vector<std::string>& names) {
    std::string out;
    for (size_t i = 0; i < std::min<size_t>(3, names.size()); ++i) out += (i ? ", " : "") + names[i];
    return names.size() > 3 ? out + ", ..." : out;
}

inline std::vector<TaxonRow> read_taxonomy_table(const std::string& path) {
    std::vector<TaxonRow> taxa;
    size_t it = 0, ip = 0, ir = 0, in = 0;
    bool header = true;
    for_each_line(path, "taxonomy", [&](const std::string& line) {
        const auto cols = lit::split_tab(line);
        if (header) {
            header = false;
            std::unordered_map<std::string, size_t> cmap;
            for (size_t i = 0; i < cols.size(); ++i) cmap[cols[i]] = i;
            if (!cmap.count("taxid") || !cmap.count("parent_taxid") || !cmap.count("rank") || !cmap.count("name")) {
                throw std::runtime_error("taxonomy.tsv missing required columns");
            }
            it = cmap["taxid"]; ip = cmap["parent_taxid"]; ir = cmap["rank"]; in = cmap["name"];
            return;
        }
        if (line.empty() || cols.size() <= std::max({it, ip, ir, in})) return;
        uint64_t tid = 0, pid = 0;
        if (!parse_u64(cols[it], tid) || !parse_u64(cols[ip], pid)) return;
        taxa.push_back({tid, pid, rank_to_code(cols[ir]), cols[in]});
    });
    if (header) throw std::runtime_error("empty taxonomy file");
    return taxa;
}

// `required` columns must be present; the others are read when they are.
inline std::vector<ManifestRow> read_manifest(const std::string& path, const std::vector<std::string>& required) {
    std::vector<ManifestRow> rows;
    static const std::array<const char*, 9> names{"genome_id", "path", "taxid", "species_taxid", "genus_taxid",
                                                  "family_taxid", "group", "genome_bp", "organism_name"};
    std::array<size_t, 9> at{};
    size_t width = 0;
    bool header = true;
    for_each_line(path, "manifest", [&](const std::string& line) {
        const auto cols = lit::split_tab(line);
        if (header) {
            header = false;
            for (size_t k = 0; k < names.size(); ++k) {
                at[k] = static_cast<size_t>(std::find(cols.begin(), cols.end(), names[k]) - cols.begin());
                if (at[k] < cols.size()) width = std::max(width, at[k] + 1);
                else if (std::find(required.begin(), required.end(), names[k]) != required.end()) {
                    throw std::runtime_error(std::string("manifest missing column ") + names[k]);
                } else at[k] = SIZE_MAX;
            }
            return;
        }
        if (line.empty()) return;
        if (cols.size() < width) throw std::runtime_error("malformed manifest row");
        const auto text = [&](size_t k) { return at[k] == SIZE_MAX ? std::string() : cols[at[k]]; };
        ManifestRow mr;
        mr.genome_id = text(0);
        mr.path = text(1);
        if (!parse_u64(text(2), mr.taxid) || !parse_u64(text(3), mr.species_taxid) || !parse_u64(text(4), mr.genus_taxid) ||
            !parse_u64(text(5), mr.family_taxid) || !parse_u64(text(7), mr.genome_bp)) {
            throw std::runtime_error("invalid integer in manifest for " + mr.genome_id);
        }
        mr.group = text(6);
        mr.organism_name = text(8);
        rows.push_back(std::move(mr));
    });
    if (header) throw std::runtime_error("empty manifest file");
    if (rows.empty()) throw std::runtime_error("manifest has 0 genomes");
    return rows;
}

// The NCBI assembly accession inside a name ("GCF_000005845.2"), or empty.
inline std::string assembly_accession(std::string_view s) {
    const auto digit = [&](size_t i) { return i < s.size() && std::isdigit(static_cast<unsigned char>(s[i])); };
    for (size_t i = 0; i + 13 <= s.size(); ++i) {
        if (s.compare(i, 4, "GCF_") != 0 && s.compare(i, 4, "GCA_") != 0) continue;
        size_t j = i + 4;
        while (digit(j)) ++j;
        if (j != i + 13) continue;
        if (j < s.size() && s[j] == '.' && digit(j + 1)) {
            for (++j; digit(j);) ++j;
        }
        return std::string(s.substr(i, j - i));
    }
    return {};
}

// Every FASTA file under a directory is one genome, named by its assembly
// accession if it has one and else by its file name.
inline std::vector<ManifestRow> discover_genomes(const std::string& dir) {
    namespace fs = std::filesystem;
    std::error_code ec;
    if (!fs::is_directory(dir, ec)) throw std::runtime_error("genome directory not found: " + dir);
    std::vector<ManifestRow> rows;
    for (auto it = fs::recursive_directory_iterator(dir, ec); !ec && it != fs::recursive_directory_iterator(); it.increment(ec)) {
        if (!it->is_regular_file()) continue;
        std::string stem = it->path().filename().string();
        if (stem.empty() || stem[0] == '.') continue;
        if (lit::ends_with_ci(stem, ".gz")) stem.resize(stem.size() - 3);
        bool fasta = false;
        for (const char* e : {".fna", ".fa", ".fasta"}) {
            if (!lit::ends_with_ci(stem, e)) continue;
            stem.resize(stem.size() - std::string_view(e).size());
            fasta = true;
            break;
        }
        if (!fasta) continue;
        ManifestRow r;
        r.path = it->path().string();
        r.genome_id = assembly_accession(stem);
        if (r.genome_id.empty()) r.genome_id = stem;
        rows.push_back(std::move(r));
    }
    if (ec) throw std::runtime_error("cannot list genome directory " + dir + ": " + ec.message());
    if (rows.empty()) throw std::runtime_error("no .fna, .fa or .fasta files (optionally .gz) under " + dir);
    return rows;
}

// Finds the row a taxonomy or taxid table refers to: by genome name, or by
// assembly accession with or without its version and GTDB's RS_/GB_ prefix.
class GenomeNames {
    std::unordered_map<std::string, std::vector<size_t>> rows_;
    static std::string unversioned(const std::string& a) { return a.substr(0, a.find('.')); }
public:
    explicit GenomeNames(const std::vector<ManifestRow>& rows) {
        for (size_t i = 0; i < rows.size(); ++i) {
            const auto accession = assembly_accession(rows[i].genome_id);
            std::set<std::string> names{rows[i].genome_id};
            if (!accession.empty()) {
                names.insert(accession);
                if (accession.find('.') == std::string::npos) names.insert(unversioned(accession) + ".*");
            }
            for (const auto& n : names) rows_[n].push_back(i);
        }
    }
    std::vector<size_t> find(const std::string& name) const {
        if (const auto it = rows_.find(name); it != rows_.end()) return it->second;
        const auto accession = assembly_accession(name);
        if (accession.empty()) return {};
        if (const auto it = rows_.find(accession); it != rows_.end()) return it->second;
        if (const auto it = rows_.find(unversioned(accession) + ".*"); it != rows_.end()) return it->second;
        return {};
    }
};

// Taxids for taxa that only have names. An identifier is a hash of the whole
// lineage down to the taxon, so it is the same in every index that holds that
// lineage. All lie in [2^52, 2^53): far above NCBI's numbers, and exact in
// JSON, R and spreadsheets.
class NamedTaxa {
    std::map<std::string, TaxonRow> by_lineage_;
    std::map<std::string, std::string> parents_;
    std::map<std::string, uint64_t> ids_;
public:
    void add(const std::string& lineage, const std::string& parent, uint8_t rank, const std::string& name) {
        by_lineage_.try_emplace(lineage, TaxonRow{0, 0, rank, name});
        parents_.try_emplace(lineage, parent);
    }
    void number() {
        std::set<uint64_t> taken;
        for (auto& [lineage, row] : by_lineage_) {
            uint64_t h = fnv1a_64(lineage.data(), lineage.size());
            do {
                h = lit::splitmix64(h);
                row.tid = (1ULL << 52) | (h >> 12);
            } while (!taken.insert(row.tid).second);
            ids_[lineage] = row.tid;
        }
        for (auto& [lineage, row] : by_lineage_) row.pid = id(parents_.at(lineage));
    }
    uint64_t id(const std::string& lineage) const {
        const auto it = ids_.find(lineage);
        return it == ids_.end() ? (lineage.empty() ? 1ULL : 0ULL) : it->second;
    }
    std::vector<TaxonRow> rows() const {
        std::vector<TaxonRow> out{{1, 1, 8, "root"}};
        for (const auto& [lineage, row] : by_lineage_) out.push_back(row);
        return out;
    }
};

// GTDB: "<accession>\td__Bacteria;p__...;s__Escherichia coli". Only the
// genomes of the index are kept. A blank species (as GTDB-Tk writes for a
// novel genome) becomes a species of its own.
inline std::vector<TaxonRow> apply_gtdb(std::vector<ManifestRow>& rows, const std::vector<std::string>& files) {
    constexpr std::string_view order = "dpcofgs";
    const GenomeNames names(rows);
    NamedTaxa taxa;
    std::vector<std::array<std::string, 8>> place(rows.size()); // lineage by rank code
    for (const auto& file : files) {
        for_each_line(file, "GTDB taxonomy", [&](const std::string& line) {
            const auto tab = line.find('\t');
            if (tab == std::string::npos) return;
            const auto targets = names.find(line.substr(0, tab));
            if (targets.empty()) return;
            std::array<std::string, 8> name{};
            const auto text = line.substr(tab + 1, line.find('\t', tab + 1) - tab - 1);
            for (size_t at = 0; at < text.size();) {
                const auto end = std::min(text.find(';', at), text.size());
                auto field = text.substr(at, end - at);
                at = end + 1;
                field.erase(0, field.find_first_not_of(' '));
                field.erase(field.find_last_not_of(' ') + 1);
                const auto rank = field.size() >= 3 && field[1] == '_' && field[2] == '_' ? order.find(field[0]) : std::string_view::npos;
                if (rank == std::string_view::npos) throw std::runtime_error("unexpected rank '" + field + "' in GTDB taxonomy for " + line.substr(0, tab));
                name[7 - rank] = field.substr(3);
            }
            for (const auto row : targets) {
                auto own = name;
                if (own[1].empty()) {
                    std::string above;
                    for (size_t rc = 2; rc < 8 && above.empty(); ++rc) above = own[rc];
                    own[1] = (above.empty() ? std::string("unnamed") : above) + " sp. " + rows[row].genome_id;
                }
                std::string lineage;
                for (int rc = 7; rc >= 1; --rc) {
                    if (own[rc].empty()) continue;
                    const auto parent = lineage;
                    lineage += (lineage.empty() ? "" : ";") + std::string(1, order[7 - rc]) + "__" + own[rc];
                    taxa.add(lineage, parent, static_cast<uint8_t>(rc), own[rc]);
                    place[row][rc] = lineage;
                }
                rows[row].organism_name = own[1];
                rows[row].group = own[7];
            }
        });
    }
    std::vector<std::string> missing;
    for (size_t i = 0; i < rows.size(); ++i) if (place[i][1].empty()) missing.push_back(rows[i].genome_id);
    if (!missing.empty()) {
        throw std::runtime_error(std::to_string(missing.size()) + " of " + std::to_string(rows.size()) +
                                 " genomes have no line in the GTDB taxonomy: " + examples(missing));
    }
    taxa.number();
    for (size_t i = 0; i < rows.size(); ++i) {
        rows[i].taxid = rows[i].species_taxid = taxa.id(place[i][1]);
        rows[i].genus_taxid = place[i][2].empty() ? 0 : taxa.id(place[i][2]);
        rows[i].family_taxid = place[i][3].empty() ? 0 : taxa.id(place[i][3]);
    }
    return taxa.rows();
}

inline std::vector<std::string> split_dump(const std::string& line) {
    std::vector<std::string> out; // fields are separated by "\t|\t" and end with "\t|"
    for (size_t at = 0; at < line.size();) {
        auto end = line.find("\t|", at);
        if (end == std::string::npos) end = line.size();
        out.push_back(line.substr(at, end - at));
        at = end + 2 + (end + 2 < line.size() && line[end + 2] == '\t' ? 1 : 0);
    }
    return out;
}

// NCBI taxdump: nodes.dmp and names.dmp, and merged.dmp for retired taxids.
class NcbiDump {
    std::string dir_;
    std::vector<uint32_t> parent_; // zero: no such taxid
    std::vector<uint8_t> rank_;
    std::unordered_map<uint64_t, uint64_t> merged_;

    std::string file(const char* name) const {
        const auto p = dir_ + "/" + name;
        return lit::path_exists(p) ? p : (lit::path_exists(p + ".gz") ? p + ".gz" : std::string());
    }
    static uint64_t number(const std::vector<std::string>& cols, size_t i, const char* where) {
        uint64_t v = 0;
        if (cols.size() <= i || !parse_u64(cols[i], v) || v == 0 || v > INT32_MAX) throw std::runtime_error(std::string("malformed line in ") + where);
        return v;
    }
public:
    explicit NcbiDump(const std::string& dir) : dir_(dir) {
        if (file("nodes.dmp").empty() || file("names.dmp").empty()) {
            throw std::runtime_error("NCBI taxonomy directory needs nodes.dmp and names.dmp (unpack taxdump.tar.gz there): " + dir);
        }
        for_each_line(file("nodes.dmp"), "nodes.dmp", [&](const std::string& line) {
            if (line.empty()) return;
            const auto cols = split_dump(line);
            const auto id = number(cols, 0, "nodes.dmp"), up = number(cols, 1, "nodes.dmp");
            if (cols.size() < 3) throw std::runtime_error("malformed line in nodes.dmp");
            if (id >= parent_.size()) {
                parent_.resize(id + 1 + id / 4);
                rank_.resize(parent_.size(), 8);
            }
            parent_[id] = static_cast<uint32_t>(up);
            // Viruses lost their superkingdom in 2025; their top node plays that part.
            rank_[id] = cols[2] == "acellular root" ? uint8_t{7} : rank_to_code(cols[2]);
        });
        if (const auto f = file("merged.dmp"); !f.empty()) {
            for_each_line(f, "merged.dmp", [&](const std::string& line) {
                if (line.empty()) return;
                const auto cols = split_dump(line);
                merged_[number(cols, 0, "merged.dmp")] = number(cols, 1, "merged.dmp");
            });
        }
    }
    bool known(uint64_t id) const { return id < parent_.size() && parent_[id] != 0; }
    uint64_t current(uint64_t id) const {
        if (known(id)) return id;
        const auto it = merged_.find(id);
        return it != merged_.end() && known(it->second) ? it->second : 0;
    }
    // The taxid and everything above it, up to the root.
    std::vector<uint64_t> path(uint64_t id) const {
        std::vector<uint64_t> up;
        for (size_t step = 0; known(id) && step < 256; ++step) {
            up.push_back(id);
            if (parent_[id] == id) break;
            id = parent_[id];
        }
        return up;
    }
    uint8_t rank(uint64_t id) const { return rank_[id]; }
    uint64_t parent(uint64_t id) const { return parent_[id]; }
    uint64_t ancestor(uint64_t id, uint8_t rank) const {
        for (const auto t : path(id)) if (rank_[t] == rank) return t;
        return 0;
    }
    // fn(taxid, name, name class)
    template<class Fn>
    void names(Fn fn) const {
        for_each_line(file("names.dmp"), "names.dmp", [&](const std::string& line) {
            if (line.empty()) return;
            const auto cols = split_dump(line);
            if (cols.size() < 4) throw std::runtime_error("malformed line in names.dmp");
            fn(number(cols, 0, "names.dmp"), cols[1], cols[3]);
        });
    }
};

// "<genome>\t<taxid>" lines, or an NCBI assembly_summary.txt.
inline void read_genome_taxids(const std::string& path, std::vector<ManifestRow>& rows) {
    const GenomeNames names(rows);
    size_t key = 0, value = 1;
    for_each_line(path, "genome taxids", [&](const std::string& line) {
        if (line.empty()) return;
        const auto cols = lit::split_tab(line);
        if (line[0] == '#') {
            if (cols[0].find("assembly_accession") == std::string::npos) return;
            const auto it = std::find(cols.begin(), cols.end(), "taxid");
            if (it != cols.end()) value = static_cast<size_t>(it - cols.begin());
            return;
        }
        if (cols.size() <= std::max(key, value)) throw std::runtime_error("malformed line in " + path);
        uint64_t taxid = 0;
        if (!parse_u64(cols[value], taxid)) return; // a header without '#'
        for (const auto row : names.find(cols[key])) if (!rows[row].taxid) rows[row].taxid = taxid;
    });
}

// Taxids for genomes that no table names, from their first FASTA header:
// Kraken's "kraken:taxid|<n>", else the longest leading part of the
// description that is a name in names.dmp at species rank or below, as in
// "NC_000913.3 Escherichia coli str. K-12 substr. MG1655, complete genome".
inline void read_header_taxids(std::vector<ManifestRow>& rows, const NcbiDump& dump) {
    struct Match { uint64_t taxid = 0; bool scientific = false, ambiguous = false; };
    std::unordered_map<std::string, Match> wanted;
    std::vector<std::vector<std::string>> phrases(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        if (rows[i].taxid) continue;
        lit::StrictLineReader lr;
        std::string err, line;
        if (!lr.open(rows[i].path, err)) throw std::runtime_error(err);
        if (!lr.getline(line, err) || line.empty() || line[0] != '>') continue;
        if (const auto k = line.find("kraken:taxid|"); k != std::string::npos) {
            rows[i].taxid = std::strtoull(line.c_str() + k + 13, nullptr, 10);
            if (rows[i].taxid) continue;
        }
        auto at = line.find(' ');
        if (at == std::string::npos) continue;
        auto text = line.substr(at + 1);
        for (const char* tag : {"MAG: ", "TPA_asm: ", "TPA: ", "UNVERIFIED_ORG: ", "UNVERIFIED: "}) {
            if (text.rfind(tag, 0) == 0) text.erase(0, std::string_view(tag).size());
        }
        for (at = text.find(' '); at != std::string::npos; at = text.find(' ', at + 1)) phrases[i].push_back(text.substr(0, at));
        phrases[i].push_back(text);
        for (auto& p : phrases[i]) {
            while (!p.empty() && (p.back() == ',' || p.back() == ';')) p.pop_back();
            wanted.try_emplace(p);
        }
    }
    if (wanted.empty()) return;
    dump.names([&](uint64_t id, const std::string& name, const std::string& kind) {
        const auto it = wanted.find(name);
        if (it == wanted.end() || !dump.known(id) || !dump.ancestor(id, 1)) return;
        auto& m = it->second;
        const bool scientific = kind == "scientific name";
        if (m.taxid && m.taxid != id && scientific == m.scientific) m.ambiguous = true;
        if (!m.taxid || (scientific && !m.scientific)) m = {id, scientific, false};
    });
    for (size_t i = 0; i < rows.size(); ++i) {
        for (auto p = phrases[i].rbegin(); p != phrases[i].rend() && !rows[i].taxid; ++p) {
            const auto& m = wanted.at(*p);
            if (m.taxid && !m.ambiguous) rows[i].taxid = m.taxid;
        }
    }
}

inline std::vector<TaxonRow> apply_ncbi(std::vector<ManifestRow>& rows, const std::string& dir,
                                        const std::string& genome_taxids, const std::string& genomes_dir) {
    const NcbiDump dump(dir);
    if (!genome_taxids.empty()) read_genome_taxids(genome_taxids, rows);
    const auto unknown = [&] {
        std::vector<std::string> ids;
        for (const auto& r : rows) if (!r.taxid) ids.push_back(r.genome_id);
        return ids;
    };
    for (const auto& d : {genomes_dir, dir}) {
        for (const char* name : {"assembly_summary.txt", "assembly_summary_refseq.txt", "assembly_summary_genbank.txt"}) {
            const auto p = d + "/" + name;
            if (!d.empty() && !unknown().empty() && lit::path_exists(p)) read_genome_taxids(p, rows);
        }
    }
    if (!unknown().empty()) read_header_taxids(rows, dump);
    if (const auto ids = unknown(); !ids.empty()) {
        throw std::runtime_error("no taxid for " + std::to_string(ids.size()) + " of " + std::to_string(rows.size()) + " genomes (" + examples(ids) +
                                 "); give --genome-taxids a table of genome and taxid, or an NCBI assembly_summary.txt");
    }
    std::map<uint64_t, std::string> used;
    std::vector<std::string> absent;
    for (auto& r : rows) {
        const auto id = dump.current(r.taxid);
        if (!id) { absent.push_back(r.genome_id + " (" + std::to_string(r.taxid) + ")"); continue; }
        r.taxid = id;
        const auto species = dump.ancestor(id, 1);
        r.species_taxid = species ? species : id;
        r.genus_taxid = dump.ancestor(id, 2);
        r.family_taxid = dump.ancestor(id, 3);
        for (const auto t : dump.path(id)) used.try_emplace(t);
    }
    if (!absent.empty()) throw std::runtime_error(std::to_string(absent.size()) + " taxids are not in nodes.dmp: " + examples(absent));
    dump.names([&](uint64_t id, const std::string& name, const std::string& kind) {
        if (kind != "scientific name") return;
        if (const auto it = used.find(id); it != used.end()) it->second = name;
    });
    std::vector<TaxonRow> taxa;
    for (const auto& [id, name] : used) taxa.push_back({id, dump.parent(id), dump.rank(id), name});
    for (auto& r : rows) {
        if (r.organism_name.empty()) r.organism_name = used.at(r.taxid);
        if (r.group.empty()) if (const auto top = dump.ancestor(r.taxid, 7)) r.group = used.at(top);
    }
    return taxa;
}

} // namespace litd::detail
