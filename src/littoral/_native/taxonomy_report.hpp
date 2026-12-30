#pragma once
// Standard community-profile formats, written from the called taxonomy:
//   report.kreport  Kraken 2 report (reads, hierarchical)
//   profile.mpa     MetaPhlAn-style clade table (relative genome copies)
//   profile.cami    CAMI Bioboxes profiling format 0.9.1 (relative genome copies)
// Only the ranks domain to species appear. A called species carries its own
// reads and copies; an organism resolved only to genus or family carries them
// there. Every clade is the exact sum of its children and itself.
#include "types.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace litd::report {

struct Formats {
    bool kreport = false, mpa = false, cami = false;
    bool parse(const std::string& list, std::string& err) {
        for (size_t at = 0; at <= list.size();) {
            const auto end = std::min(list.find(',', at), list.size());
            const auto word = list.substr(at, end - at);
            const bool all = word == "all";
            if (!all && word != "kreport" && word != "mpa" && word != "cami") {
                err = "unknown format '" + word + "' (expected kreport, mpa, cami or all)";
                return false;
            }
            kreport |= all || word == "kreport";
            mpa |= all || word == "mpa";
            cami |= all || word == "cami";
            at = end + 1;
        }
        return true;
    }
};

constexpr uint8_t SPECIES = 1, DOMAIN_RANK = 7;
constexpr uint64_t ROOT = 1;

class Tree {
    struct Node {
        uint64_t parent = ROOT;
        uint8_t rank = 8;
        std::string name;
        double reads = 0.0, copies = 0.0; // assigned here
        uint64_t own = 0, clade = 0;      // whole reads
        double share = 0.0;               // copies of the clade
        std::vector<uint64_t> children;
    };
    std::map<uint64_t, Node> nodes_;
    std::vector<uint64_t> top_;
    double root_reads_ = 0.0, copies_ = 0.0;
    uint64_t root_own_ = 0, root_clade_ = 0;

    static char letter(uint8_t rank) noexcept { return "tsgfocpd"[rank & 7]; }
    static std::string clean(std::string s, std::string_view reserved = {}) {
        for (char& c : s) if (static_cast<unsigned char>(c) < 0x20 || reserved.find(c) != std::string_view::npos) c = '_';
        return s;
    }
    static std::string percent(double part, double whole) {
        char b[64];
        std::snprintf(b, sizeof(b), "%.6f", 100.0 * part / whole);
        return b;
    }
    // From the highest rank down to the node itself.
    std::vector<uint64_t> path(uint64_t id) const {
        std::vector<uint64_t> p;
        for (auto it = nodes_.find(id); it != nodes_.end(); it = nodes_.find(it->second.parent)) p.push_back(it->first);
        std::reverse(p.begin(), p.end());
        return p;
    }
    std::string joined(uint64_t id, char separator, std::string_view reserved) const {
        std::string out;
        for (const auto t : path(id)) {
            const auto& n = nodes_.at(t);
            if (!out.empty()) out += separator;
            out += letter(n.rank);
            out += "__";
            out += clean(n.name, reserved);
        }
        return out;
    }
    // Depth first; siblings by the given order, then by taxid.
    template<class Keep, class Before, class Fn>
    void walk(Keep keep, Before before, Fn fn) const {
        struct Item { uint64_t id; size_t depth; };
        std::vector<Item> stack;
        const auto push = [&](std::vector<uint64_t> ids, size_t depth) {
            // Last on the stack comes first, so sort in reverse.
            std::sort(ids.begin(), ids.end(), [&](uint64_t a, uint64_t b) {
                const auto &x = nodes_.at(a), &y = nodes_.at(b);
                if (before(y, x)) return true;
                if (before(x, y)) return false;
                return a > b;
            });
            for (const auto id : ids) if (keep(nodes_.at(id))) stack.push_back({id, depth});
        };
        push(top_, 1);
        while (!stack.empty()) {
            const auto [id, depth] = stack.back();
            stack.pop_back();
            fn(id, nodes_.at(id), depth);
            push(nodes_.at(id).children, depth + 1);
        }
    }

public:
    // Indexed by rank code (species 1 to domain 7); zero where a rank is missing.
    using Lineage = std::array<uint64_t, 8>;

    void add(uint64_t id, uint8_t rank, const std::string& name) {
        if (id <= ROOT || rank > DOMAIN_RANK) return;
        auto& n = nodes_[id];
        n.rank = rank;
        n.name = name;
    }
    // Call after every add(). A parent always has a strictly higher rank, so
    // even contradictory input cannot form a cycle; the first link stands.
    void link(const Lineage& up, uint64_t strain = 0) {
        uint64_t below = strain;
        for (uint8_t r = SPECIES; r <= DOMAIN_RANK; ++r) {
            const auto parent = nodes_.find(up[r]);
            if (parent == nodes_.end() || up[r] == below) continue;
            const auto child = nodes_.find(below);
            if (child != nodes_.end() && child->second.parent == ROOT && parent->second.rank > child->second.rank) {
                child->second.parent = up[r];
            }
            below = up[r];
        }
    }
    void assign(uint64_t id, double reads, double copies) {
        const auto it = nodes_.find(id);
        if (it == nodes_.end()) { root_reads_ += reads; return; }
        it->second.reads += reads;
        it->second.copies += copies;
    }
    uint64_t parent(uint64_t id) const {
        const auto it = nodes_.find(id);
        return it == nodes_.end() ? ROOT : it->second.parent;
    }
    std::string lineage(uint64_t id) const { return joined(id, ';', ";"); }

    // Sum whole reads and copies over clades. At most `available` reads can
    // belong to a taxon. Estimates are rounded to whole reads by largest
    // remainder, so none is counted twice or lost.
    void finish(uint64_t available) {
        std::vector<std::pair<uint64_t, double>> leaf{{ROOT, root_reads_}};
        double sum = root_reads_;
        for (const auto& [id, n] : nodes_) {
            if (n.rank == 0 || !(n.reads > 0.0)) continue;
            leaf.emplace_back(id, n.reads);
            sum += n.reads;
        }
        const auto own = [&](uint64_t id) -> uint64_t& { return id == ROOT ? root_own_ : nodes_[id].own; };
        const uint64_t total = std::min<uint64_t>(available, static_cast<uint64_t>(std::llround(std::min(sum, 1e18))));
        uint64_t placed = 0;
        std::vector<std::pair<double, uint64_t>> rest;
        for (const auto& [id, reads] : leaf) {
            const double exact = sum > 0.0 ? reads * (static_cast<double>(total) / sum) : 0.0;
            const uint64_t whole = std::min<uint64_t>(static_cast<uint64_t>(exact), total - placed);
            own(id) = whole;
            placed += whole;
            if (reads > 0.0) rest.emplace_back(static_cast<double>(whole) - exact, id);
        }
        std::sort(rest.begin(), rest.end());
        for (size_t i = 0; placed < total; ++placed, i = (i + 1) % rest.size()) ++own(rest[i].second);

        std::vector<uint64_t> order;
        for (auto& [id, n] : nodes_) {
            if (n.rank == 0) continue;
            n.clade = n.own;
            n.share = n.copies;
            order.push_back(id);
        }
        std::stable_sort(order.begin(), order.end(), [&](uint64_t a, uint64_t b) { return nodes_[a].rank < nodes_[b].rank; });
        root_clade_ = root_own_;
        for (const auto id : order) { // every child before its parent
            const auto& n = nodes_[id];
            if (n.parent == ROOT) {
                top_.push_back(id);
                root_clade_ += n.clade;
                copies_ += n.share;
            } else {
                auto& p = nodes_[n.parent];
                p.children.push_back(id);
                p.clade += n.clade;
                p.share += n.share;
            }
        }
    }

    std::string kreport(uint64_t n_reads) const {
        std::string out;
        const auto line = [&](uint64_t clade, uint64_t own, char code, uint64_t id, size_t depth, const std::string& name) {
            char b[96];
            std::snprintf(b, sizeof(b), "%6.2f\t%llu\t%llu\t%c\t%llu\t",
                          n_reads ? 100.0 * static_cast<double>(clade) / static_cast<double>(n_reads) : 0.0,
                          static_cast<unsigned long long>(clade), static_cast<unsigned long long>(own), code,
                          static_cast<unsigned long long>(id));
            out += b;
            out.append(2 * depth, ' ');
            out += clean(name);
            out += '\n';
        };
        line(n_reads - root_clade_, n_reads - root_clade_, 'U', 0, 0, "unclassified");
        line(root_clade_, root_own_, 'R', ROOT, 0, "root");
        walk([](const Node& n) { return n.share > 0.0 || n.clade > 0; },
             [](const Node& a, const Node& b) { return a.clade != b.clade ? a.clade > b.clade : a.share > b.share; },
             [&](uint64_t id, const Node& n, size_t depth) {
                 line(n.clade, n.own, static_cast<char>(letter(n.rank) - 'a' + 'A'), id, depth, n.name);
             });
        return out;
    }

    std::string mpa() const {
        std::string out = "#clade_name\trelative_abundance\n";
        walk([](const Node& n) { return n.share > 0.0; }, [](const Node& a, const Node& b) { return a.share > b.share; },
             [&](uint64_t id, const Node& n, size_t) { out += joined(id, '|', "| ") + '\t' + percent(n.share, copies_) + '\n'; });
        return out;
    }

    std::string cami(const std::string& sample) const {
        static constexpr std::array<const char*, 8> names{"strain", "species", "genus", "family", "order", "class", "phylum", "superkingdom"};
        std::string out = "@SampleID:" + clean(sample) + "\n@Version:0.9.1\n"
                          "@Ranks:superkingdom|phylum|class|order|family|genus|species\n"
                          "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE\n";
        std::array<std::vector<std::pair<double, uint64_t>>, 8> rows;
        for (const auto& [id, n] : nodes_) if (n.rank && n.share > 0.0) rows[n.rank].emplace_back(-n.share, id);
        for (int r = DOMAIN_RANK; r >= SPECIES; --r) {
            std::sort(rows[r].begin(), rows[r].end());
            for (const auto& [minus, id] : rows[r]) {
                Lineage at{};
                for (const auto t : path(id)) at[nodes_.at(t).rank] = t;
                std::string ids, labels;
                for (int k = DOMAIN_RANK; k >= r; --k) {
                    if (k != DOMAIN_RANK) { ids += '|'; labels += '|'; }
                    if (!at[k]) continue;
                    ids += std::to_string(at[k]);
                    labels += clean(nodes_.at(at[k]).name, "|");
                }
                out += std::to_string(id) + '\t' + names[r] + '\t' + ids + '\t' + labels + '\t' + percent(-minus, copies_) + '\n';
            }
        }
        return out;
    }
};

// The sample name of a read file: its own name without directory or format suffixes.
inline std::string sample_name(const std::string& path) {
    if (path == "-") return "stdin";
    std::string s = path.substr(path.find_last_of('/') + 1);
    if (lit::ends_with_ci(s, ".gz")) s.resize(s.size() - 3);
    for (const char* e : {".fastq", ".fq", ".fasta", ".fa", ".fna"}) {
        if (lit::ends_with_ci(s, e)) { s.resize(s.size() - std::string_view(e).size()); break; }
    }
    return s;
}

} // namespace litd::report
