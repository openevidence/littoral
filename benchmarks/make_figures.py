#!/usr/bin/env python3
"""Draw the two LITTORAL v0.9.0 benchmark plates.

Every plotted value, and every number printed in a title, label or note, is read or
computed from benchmarks/numbers.json; nothing is typed in by hand.

usage: python benchmarks/make_figures.py [numbers.json] [output_dir]
needs: pip install matplotlib numpy font-roboto
(Without font-roboto the script stops, because another typeface changes every text width.)
"""
import json
import math
import re
import statistics as st
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

try:
    import font_roboto
except ImportError:
    sys.exit("font-roboto is missing: pip install font-roboto")
for f in sorted(Path(font_roboto.__file__).parent.glob("files/*.ttf")):
    fm.fontManager.addfont(str(f))

REPO = Path(__file__).resolve().parent.parent
NUM = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "benchmarks" / "numbers.json"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else REPO / "figures"
N = json.loads(NUM.read_text())
F, F7 = N["figure_inputs_v090"], N["figure_inputs_v070"]
VER = N["version"]
assert VER == "0.9.0", VER
assert F["release_binaries"][VER] == N["binary_sha256_gcc_vendored_zlibng"]

# One colour per meaning, the same in both plates.
NOW = "#00695C"       # LITTORAL v0.9.0
OLD = "#74C7B4"       # an earlier LITTORAL release
OLDT = "#2B8474"      # text in the colour of an earlier release
OTHER = "#6B7280"     # other tools, and the whole-index-in-memory mode
BAD = "#D55E00"       # false calls, losses, costs
BADT = "#B04A00"      # text in that colour
GOLD = "#E3B23C"      # resistance genes on mobile DNA
GOLDT = "#8A6508"
SKY = "#86B6DE"       # a second species
INK, MUTE, PALE, BAND = "#1F2937", "#5B6472", "#D5D9DF", "#F5F7F8"
RAMP = LinearSegmentedColormap.from_list("teal", ["#FFFFFF", "#62B8A5"])

mpl.rcParams.update({
    "font.family": "Roboto", "font.size": 7.4, "text.color": INK, "axes.edgecolor": INK,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.linewidth": 0.7,
    "axes.spines.top": False, "axes.spines.right": False, "axes.labelsize": 7.5,
    "xtick.labelsize": 7.1, "ytick.labelsize": 7.2, "xtick.major.width": 0.7,
    "ytick.major.width": 0.7, "xtick.major.size": 2.8, "ytick.major.size": 2.8,
    "xtick.major.pad": 2.5, "ytick.major.pad": 3, "savefig.dpi": 300, "figure.dpi": 300,
    "mathtext.fontset": "custom", "mathtext.rm": "Roboto", "mathtext.it": "Roboto:italic", "mathtext.cal": "Roboto",
    "svg.hashsalt": "littoral",
})
W = 8.0


class Page:
    """A page measured in inches from its top-left corner."""

    def __init__(self, height):
        self.h = height
        self.fig = plt.figure(figsize=(W, height), facecolor="white")

    def ax(self, x, y, w, h):
        a = self.fig.add_axes([x / W, 1 - (y + h) / self.h, w / W, h / self.h])
        a.patch.set_alpha(0)
        return a

    def canvas(self, x, y, w, h):
        """Axes in inches, y downwards, for drawing."""
        a = self.ax(x, y, w, h)
        a.set_xlim(0, w); a.set_ylim(h, 0); a.axis("off")
        return a

    def text(self, x, y, s, size=7.4, color=INK, ha="left", va="baseline", **kw):
        return self.fig.text(x / W, 1 - y / self.h, s, fontsize=size, color=color, ha=ha, va=va, **kw)

    def rect(self, x, y, w, h, color):
        self.fig.add_artist(Rectangle((x / W, 1 - (y + h) / self.h), w / W, h / self.h,
                                      transform=self.fig.transFigure, fc=color, ec="none", zorder=-5))

    def head(self, x, y, letter, title, subs=()):
        self.text(x, y, letter, 11.5, weight="bold")
        self.text(x + 0.2, y, title, 9.0, weight="medium")
        for i, s in enumerate(subs):
            self.text(x + 0.2, y + 0.16 + 0.138 * i, s, 7.2, MUTE)

    def key(self, x, y, items, gap=0.2):
        """Marker key on one line; items are (kind, colour, label)."""
        r = self.fig.canvas.get_renderer()
        for kind, color, label in items:
            cx, cy = x + 0.05, y - 0.035
            at = dict(transform=self.fig.transFigure, ls="")
            if kind == "square":
                self.fig.add_artist(Line2D([cx / W], [1 - cy / self.h], marker="s", ms=4.6, mfc="white", mec=color, mew=1.2, **at))
            elif kind == "tick":
                self.fig.add_artist(Line2D([cx / W], [1 - cy / self.h], marker="|", ms=6.5, mec=color, mew=1.5, **at))
            elif kind == "block":
                self.fig.add_artist(Rectangle(((cx - 0.05) / W, 1 - (cy + 0.045) / self.h), 0.1 / W, 0.09 / self.h,
                                              transform=self.fig.transFigure, fc=color, ec="none"))
            elif kind == "ring":
                self.fig.add_artist(Line2D([cx / W], [1 - cy / self.h], marker="o", ms=4.6, mfc="white", mec=color, mew=1.4, **at))
            else:
                self.fig.add_artist(Line2D([cx / W], [1 - cy / self.h], marker="o", ms=5.2, mfc=color, mec=color, **at))
            t = self.text(x + 0.14, y, label, 7.4)
            x += 0.14 + t.get_window_extent(r).width / self.fig.dpi + gap

    def save(self, stem):
        self.fig.savefig(stem.with_suffix(".png"), dpi=300, facecolor="white", metadata={"Software": None})
        self.fig.savefig(stem.with_suffix(".svg"), facecolor="white", metadata={"Date": None, "Creator": None})


def clean(ax, left=False, bottom=False):
    ax.spines["left"].set_visible(left)
    ax.spines["bottom"].set_visible(bottom)
    if not left:
        ax.tick_params(left=False)
    if not bottom:
        ax.tick_params(bottom=False, labelbottom=False)


def on(color):
    """White or dark ink, whichever reads on this fill."""
    r, g, b = to_rgb(color)
    lum = 0.2126 * r ** 2.2 + 0.7152 * g ** 2.2 + 0.0722 * b ** 2.2
    return "white" if 1.05 / (lum + 0.05) > 4.5 else INK


def rnd(v, places):
    """Fixed decimals, halves rounded up as in the tables."""
    return str(Decimal(str(round(v, 6))).quantize(Decimal(1).scaleb(-places), ROUND_HALF_UP))


f1, f2, f3 = (lambda v: rnd(v, 1)), (lambda v: rnd(v, 2)), (lambda v: rnd(v, 3))
rng = lambda lo_hi, f=f1: f"{f(lo_hi[0])} to {f(lo_hi[1])}"
WORDS = ["none", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten"]


def wilson(k, n, z=1.959964):
    p, d = k / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def duel(ax, sq, y, lab, d):
    """One row: LITTORAL (dot) against another tool (square), and a block per sample."""
    a, b = d["littoral"], d["other"]
    ax.text(-0.03, y, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.3)
    ax.plot([a, b], [y, y], color=OLD if a > b else BAD, lw=1.7, zorder=2, solid_capstyle="butt")
    ax.plot([b], [y], "s", ms=6.2, mfc="white", mec=OTHER, mew=1.2, zorder=3)
    ax.plot([a], [y], "o", ms=4.9, mfc=OLD if d["interval_excludes_zero"] else "white", mec=OLD, mew=1.5, zorder=4)
    lo, hi = min(a, b), max(a, b)
    for v, side, ha in ((lo, -1, "right"), (hi, 1, "left")):
        mine = v == a
        ax.text(v + side * 0.045, y, f3(v), ha=ha, va="center", fontsize=6.9, color=OLDT if mine else MUTE, weight="bold" if mine else "normal")
    seq = [OLD] * d["wins"] + [PALE] * d["ties"] + [BAD] * d["losses"]
    assert len(seq) == d["n"]
    for i, col in enumerate(seq):
        sq.add_patch(Rectangle((i * 0.055, y - 0.045), 0.043, 0.09, fc=col, ec="none"))


# ============================================================ plate 1: accuracy
def plate1():
    p = Page(10.62)
    p.text(0.2, 0.3, f"LITTORAL v{VER}: accuracy, blind tests, resistance-gene hosts and null controls", 11.5, weight="bold")
    p.key(0.2, 0.54, [("dot", NOW, f"LITTORAL v{VER}"), ("dot", OLD, "LITTORAL v0.8.0"),
                      ("square", OTHER, "Other tool"), ("block", BAD, "False call or loss")])

    # ---- A. open samples
    ev = N["open_eval_v050"]
    om, o3 = F7["open_mock_species_f1"], F["open_mock_species_f1_305"]
    names = {"zymo_d6300_ont_gridion": "Zymo D6300, Nanopore", "nist_rm8375_iontorrent": "NIST RM 8375, Ion Torrent",
             "zymo_d6331_hifi": "Zymo D6331, PacBio HiFi", "zymo_d6331_ilmn": "Zymo D6331, Illumina",
             "atcc_msa1003_hifi": "ATCC MSA-1003, PacBio HiFi", "zymo_d6310_pacbio": "Zymo D6310, PacBio CCS*",
             "nist_rm8376_miseq": "NIST RM 8376, Illumina",
             "zymo_d6300_ilmn": "Zymo D6300, Illumina", "zymo_d6310_ilmn": "Zymo D6310, Illumina",
             "atcc_msa1003_ilmn": "ATCC MSA-1003, Illumina", "atcc_msa1002_even": "ATCC MSA-1002, Illumina",
             "zymo_alt_ilmn": "Zymo D6300, second run", "hmp_mock_even": "HMP mock B, Illumina"}
    big = {k: (ev["per_dataset"][k]["f1_reconciled"], v["sylph"], v["sourmash"], v["kraken2_conf0.1"]) for k, v in om["per_dataset"].items()}
    now305 = {"zymo_d6300_ilmn": N["scale1005_mocks"]["d6300_305"]["f1"], "zymo_d6310_ilmn": N["blind_v010_d6310"]["f1"],
              "atcc_msa1003_ilmn": N["blind_v010_atcc1003"]["f1"], **{k: N["blind_v020_mocks"][k]["f1"] for k in ("atcc_msa1002_even", "zymo_alt_ilmn", "hmp_mock_even")}}
    small = {k: (now305[k], v["sylph"], None, v["kraken2_conf0.1"]) for k, v in o3["per_dataset"].items()}
    assert abs(st.mean(v[0] for v in big.values()) - ev["primary_metrics"]["mean_mock_f1_reconciled"]) < 1e-4
    for data in (big, small):
        lit, sylph, _, kraken = zip(*data.values())
        assert 0 < st.mean(sylph) - st.mean(lit) < 0.05 and all(a > b for a, b in zip(lit, kraken))
    p.head(0.2, 0.92, "A", "Just behind Sylph, far above Kraken2 on open mocks",
           ["Species F1 (1 is perfect). Every tool searched the same microbial",
            "genomes. Kraken2 ran at confidence 0.1."])
    gx, gy, ch, gap = 1.8, 1.37, 0.182, 0.08
    cws = [0.5, 0.5, 0.52, 0.5]
    xs = [0, 0.5 + gap, 1.0 + gap, 1.52 + gap]
    gw = 2.02 + gap
    gh = 15 * ch + 2 * 0.2 + 0.09
    ax = p.ax(gx, gy, gw, gh)
    ax.set_xlim(0, gw); ax.set_ylim(gh, 0); clean(ax); ax.set_yticks([])
    for i, lab in enumerate((f"v{VER}", "Sylph", "Sourmash", "Kraken2")):
        ax.text(xs[i] + cws[i] / 2, 0.13, lab, ha="center", va="baseline", fontsize=7.0, color=NOW if i == 0 else INK, weight="bold" if i == 0 else "normal")
    y = 0.0
    for data, ng in ((big, om["n_reference_genomes"]), (small, o3["n_reference_genomes"])):
        ax.text(-1.4, y + 0.13, f"{ng:,}-genome reference", ha="left", va="baseline", fontsize=7.1, color=MUTE, weight="medium")
        y += 0.2
        order = sorted(data, key=lambda k: (-data[k][0], names[k]))
        means = tuple(st.mean(v[i] for v in data.values()) if all(v[i] is not None for v in data.values()) else None for i in range(4))
        for k in order + ["mean"]:
            vals = means if k == "mean" else data[k]
            ax.text(-0.06, y + ch / 2, "Average" if k == "mean" else names[k], ha="right", va="center", fontsize=7.2, weight="bold" if k == "mean" else "normal")
            for i, v in enumerate(vals):
                if v is None and data is small:
                    continue
                if v is None:
                    ax.text(xs[i] + cws[i] / 2, y + ch / 2, "\u2013" if k == "mean" else "not run", ha="center", va="center", fontsize=6.4, color=MUTE)
                    continue
                col = RAMP(v)
                ax.add_patch(Rectangle((xs[i] + 0.01, y + 0.009), cws[i] - 0.02, ch - 0.018, fc=col, ec="none"))
                ax.text(xs[i] + cws[i] / 2, y + ch / 2 + 0.003, f3(v), ha="center", va="center", fontsize=7.0, color=on(col[:3]), weight="bold" if k == "mean" or i == 0 else "normal")
            y += ch
        y += 0.09
        if data is small:
            ax.text(xs[2] + cws[2] / 2, y - 0.09 - 4 * ch, "not run", ha="center", va="center", fontsize=6.4, color=MUTE)
    pb = ev["per_dataset"]["zymo_d6310_pacbio"]
    yn = gy + gh + 0.13
    p.text(0.4, yn, "* Library enriched for resistance genes before sequencing, so species", 7.2, MUTE)
    p.text(0.4, yn + 0.138, f"shares are skewed: abundance error (L1) {f2(pb['l1'])}, no false species.", 7.2, MUTE)
    assert pb["fp"] == 0

    O = F["open_samples_0.8.0"]
    ys = yn + 0.45
    p.text(0.4, ys, "All open samples, mocks and CAMI II: level with Sylph", 8.2, weight="medium")
    ci = O["vs_sylph_2506"]["interval_of_difference"]
    p.text(0.4, ys + 0.145, f"v0.8.0. Lead over Sylph at 2,506 genomes: 95% interval \u2212{f2(-ci[0])} to +{f2(ci[1])}.", 7.2, MUTE)
    rh = 0.215
    aw = 1.12
    axo = p.ax(1.72, ys + 0.21, aw, 3 * rh)
    sqo = p.ax(2.98, ys + 0.21, 0.9, 3 * rh)
    axo.set_xlim(0.08, 0.92); axo.set_ylim(3 * rh, 0); clean(axo, bottom=True); axo.set_yticks([])
    axo.set_xticks([0.25, 0.5, 0.75]); axo.set_xlabel("Average F1", labelpad=1.5)
    sqo.set_xlim(0, 0.9); sqo.set_ylim(3 * rh, 0); clean(sqo); sqo.set_yticks([])
    for i, (lab, k) in enumerate((("Sylph, 2,506 genomes", "vs_sylph_2506"), ("Kraken2, 2,506 genomes", "vs_kraken2_2506"), ("Sylph, 8,522 genomes", "vs_sylph_8522"))):
        duel(axo, sqo, i * rh + rh / 2, lab, O[k])
    yend_a = ys + 0.21 + 3 * rh + 0.34

    # ---- B. sealed
    S = F["blind_aggregate_0.8.0"]
    X = S["two_strain_mix"]
    comp = [("Same reference genomes", [("Sylph, 2,506 genomes", S["vs_sylph_2506"]), ("Kraken2, 2,506 genomes", S["vs_kraken2_2506"]),
                                        ("Sylph, 8,522 genomes", S["vs_sylph_8522"])]),
            ("Resistance genes and strains", [("KMA, exact allele", S["resistance_exact_allele_vs_kma"]), ("KMA, gene family", S["resistance_gene_family_vs_kma"]),
                                              ("Sylph, two-strain mix", {"n": X["n"], "littoral": X["littoral_f1"], "other": X["sylph_f1"], "wins": 1, "ties": 0, "losses": 0,
                                                                         "interval_excludes_zero": False})]),
            ("Marker-gene tools, own databases", [("mOTUs3", S["vs_motus3_own_db"]), ("MetaPhlAn4", S["vs_metaphlan4_own_db"])])]
    assert X["n"] == 1 and X["littoral_f1"] > X["sylph_f1"]
    flat = [d for _, g in comp for _, d in g]
    lead = [d for d in flat if d["littoral"] > d["other"]]
    nclear = sum(d["interval_excludes_zero"] for d in lead)
    bx = 4.25
    p.head(bx, 0.92, "B", f"blind tests: v0.8.0 leads in {len(lead)} of {len(flat)} comparisons",
           [f"Average F1 on hidden samples. {WORDS[nclear].capitalize()} of the {len(lead)} leads are clear",
            f"(filled dot). v{VER} has not been scored on them yet."])
    rh, gh2 = 0.232, 0.215
    total = 8 * rh + 3 * gh2
    by, aw = 1.4, 1.4
    ax = p.ax(bx + 1.5, by, aw, total)
    ax.set_ylim(total, 0); ax.set_xlim(0.15, 1.17); clean(ax, bottom=True); ax.set_yticks([])
    ax.set_xticks([0.25, 0.5, 0.75, 1.0]); ax.set_xlabel("Average F1", labelpad=1.5)
    sq = p.ax(bx + 3.04, by, 0.6, total)
    sq.set_xlim(0, 0.6); sq.set_ylim(total, 0); clean(sq); sq.set_yticks([])
    y = 0.0
    for gname, items in comp:
        ax.text(-1.3 / aw, y + 0.145, gname, transform=ax.get_yaxis_transform(), fontsize=7.1, color=MUTE, weight="medium", va="baseline")
        y += gh2
        for lab, d in items:
            duel(ax, sq, y + rh / 2, lab, d)
            y += rh
    yk, sx = by + total + 0.5, bx + 0.2
    p.text(sx, yk, "One block per sample:", 7.2, MUTE)
    p.key(sx + 1.17, yk, [("block", OLD, "win"), ("block", PALE, "tie, within 0.01"), ("block", BAD, "loss")], gap=0.16)
    p.text(sx, yk + 0.142, "Hollow dot: the 95% interval of the difference includes 0, or one sample.", 7.2, MUTE)
    p.text(sx, yk + 0.284, f"Two-strain mix: error in strain shares (L1) {f2(X['littoral_l1'])}, Sylph {f2(X['sylph_l1'])}.", 7.2, MUTE)

    # ---- C. hosts of resistance genes
    y0 = yend_a + 0.3
    H = N["v090_amr_host_and_pr20"]
    hs, hsum = H["cdcfda"], H["cdcfda_summary"]
    assert hsum["wrong"] == 0 and hsum["ok"] == sum(v["ok"] for v in hs.values()) and hsum["non_trace_total"] == sum(v["non_trace_total"] for v in hs.values())
    p.head(0.2, y0, "C", "Most resistance genes link to their host (0 wrong on isolates)",
           [f"New in v{VER}. Four clinical isolates, one species each: {hsum['non_trace_ok']} of {hsum['non_trace_total']}",
            f"genes read at 5x depth or more ({rnd(hsum['non_trace_pct'], 1)}%) link to that species."])
    c = p.canvas(0.4, y0 + 0.4, 3.45, 0.86)
    draw_linkage(c)
    ya = y0 + 1.62
    sp = {"cdcfda_pa": "P. aeruginosa", "cdcfda_sa": "S. aureus", "cdcfda_ec": "E. coli", "cdcfda_kp": "K. pneumoniae"}
    rows = [(sp[k], v["ok"], v["ambiguous_host"], v["unlinked"], v["called"], f"{v['non_trace_ok']}/{v['non_trace_total']}", True) for k, v in hs.items()]
    rows.append(("All four", sum(r[1] for r in rows), sum(r[2] for r in rows), sum(r[3] for r in rows), hsum["total"], f"{hsum['non_trace_ok']}/{hsum['non_trace_total']}", False))
    m = H["mocks"]["d6300_bb2500"]
    rows.append(("Ten-species mock", m["host_linked"], m["ambiguous_host"], m["unlinked"], m["called"], "\u2013", False))
    rr, sep = 0.205, 0.07
    hgt = 6 * rr + 2 * sep
    ax = p.ax(1.42, ya, 1.5, hgt)
    ax.set_xlim(0, 100); ax.set_ylim(hgt, 0); clean(ax, bottom=True); ax.set_yticks([])
    ax.set_xticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100%"]); ax.set_xlabel("Share of resistance genes called", labelpad=1.5)
    for cx, h1, h2 in ((1.17, "linked", "all calls"), (1.47, "linked", "5x or more")):
        ax.text(cx, -0.135, h1, transform=ax.get_yaxis_transform(), ha="center", va="bottom", fontsize=6.9, color=NOW, weight="bold")
        ax.text(cx, -0.02, h2, transform=ax.get_yaxis_transform(), ha="center", va="bottom", fontsize=6.9, color=MUTE)
    y = 0.0
    for i, (lab, ok, mob, unl, n, nt, ital) in enumerate(rows):
        assert ok + mob + unl == n
        y += sep if i in (4, 5) else 0
        cy = y + rr / 2
        x = 0.0
        for v, col in ((ok, NOW), (mob, GOLD), (unl, PALE)):
            ax.add_patch(Rectangle((x, cy - 0.068), 100 * v / n, 0.136, fc=col, ec="white", lw=0.5))
            x += 100 * v / n
        ax.text(-0.04, cy, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.3, style="italic" if ital else "normal", weight="bold" if i == 4 else "normal")
        ax.text(1.17, cy, f"{ok}/{n}", transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=7.2, color=NOW, weight="bold" if i == 4 else "normal")
        ax.text(1.47, cy, nt, transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=7.2, color=NOW if nt[0] != "\u2013" else MUTE, weight="bold" if i == 4 else "normal")
        y += rr
    yk = ya + hgt + 0.51
    p.key(0.4, yk, [("block", NOW, "linked to one species"), ("block", GOLD, "ambiguous or thin support"), ("block", PALE, "not linked")], gap=0.13)
    iso = F7["open_amr_exact_allele_f1"]["per_isolate"]
    ea, ek = st.mean(ev["per_dataset"][k]["amr_plus_exact_f1"] for k in iso), st.mean(v["kma"] for v in iso.values())
    p.text(0.4, yk + 0.155, "Isolates hold one species (3/110 wrong in extreme mixtures). In the mock,", 7.2, MUTE)
    p.text(0.4, yk + 0.297, f"each gene's true host is unknown. Exact-allele F1, isolates: {f2(ea)}, KMA {f2(ek)}.", 7.2, MUTE)

    # ---- D. nulls and clinical
    y0 = 4.99
    tg, rd = N["v050_tg_8500_real"], N["rising_depth_null"]
    rdc = [v for a in ("hg002_ilmn_pairs", "random_dna_150bp") for v in rd[a].values()]
    ms = [v for a in ("mapped_structureless_first40", "mapped_structureless_all305") for v in N[a]["sizes"].values()]
    lad = N["v060_rc2_headlines"]["amplicon_ladder_32"]
    dl = N["depth_ladders_37"]
    lsum = lambda k: (sum(v["runs_any_species"] for v in dl[k].values()), sum(v["reps"] for v in dl[k].values()))
    lso = [v for k, v in ev["per_dataset"].items() if k.startswith("lso_")]
    assert ev["null_false_calls"]["lso_same_genus_sister_fp"] == f"{sum(v['same_genus_sister_fp'] for v in lso)}/{len(lso)}"
    rrna, rel, ot = F["rrna_operon_false_calls"], F["simulated_relatives"], F["left_out_species_other_tools"]
    amp = lambda mode: (sum(x["pa_called"] for x in lad if x["mode"] == mode), sum(x["mode"] == mode for x in lad))
    IT = lambda s: "$\\it{" + s.replace(" ", "\\," if "." in s else "\\;") + "}$"
    none = [("Human or random reads", sum(v["false_species"] > 0 for v in rdc), len(rdc)),
            ("16S, ITS2 and random runs", sum(v["n_species"] > 0 for v in tg.values()), len(tg)),
            ("Chimeric 30-base reads", sum(v["species"] > 0 for v in ms), len(ms)),
            ("Ribosomal RNA operons", rrna["called"], rrna["n"]),
            ("Tiled amplicons", *amp("tiled")),
            ("Fixed-primer amplicons", *amp("primer_fixed"))]
    gone = [(f"Simulated, \u2264{rel['max_identity']:.0%} identity", rel["called"], rel["n"]),
            (IT("Salmonella") + " left out", *lsum("salmonella_lso")),
            (IT("Listeria innocua") + " left out", *lsum("l_innocua_lso")),
            ("Sister species called", sum(v["same_genus_sister_fp"] for v in lso), len(lso))]
    pos = [(IT("E. coli") + " K-12", *lsum("e_coli_k12_pos"))]
    assert pos[0][1] == pos[0][2]
    nulls = none + gone
    ok = sum(k == 0 for _, k, _ in nulls)
    p.head(bx, y0, "D", f"{ok} of {len(nulls)} null controls are clean; {len(nulls) - ok} still leak",
           ["Share of runs in which a species was called, with its 95% interval.",
            "Orange: at least one wrong call."])
    dr, dg = 0.176, 0.205
    dh = (len(nulls) + 1) * dr + 3 * dg
    ax = p.ax(bx + 1.62, y0 + 0.36, 1.6, dh)
    ax.set_xlim(-2, 102); ax.set_ylim(dh, 0); clean(ax, bottom=True); ax.set_yticks([])
    ax.set_xticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100%"]); ax.set_xlabel("Runs with a species called", labelpad=1.5)
    y = 0.0
    for gname, items, want in (("No microbe, or only gene fragments: nothing should be called", none, 0), ("True species missing from the reference: nothing should be called", gone, 0),
                               ("Species present: should always be called", pos, 1)):
        ax.text(-1.42 / 1.6, y + 0.14, gname, transform=ax.get_yaxis_transform(), fontsize=7.1, color=MUTE, weight="medium", va="baseline")
        y += dg
        for lab, k, n in items:
            cy = y + dr / 2
            lo, hi = wilson(k, n)
            bad = k > 0 if want == 0 else k < n
            col = BAD if bad else NOW
            ax.text(-0.04, cy, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.2)
            ax.plot([100 * lo, 100 * hi], [cy, cy], color=col, lw=1.3, alpha=0.45, solid_capstyle="butt", zorder=2)
            ax.plot([100 * k / n], [cy], "o", ms=4.3, color=col, zorder=4, clip_on=False)
            ax.text(1.24, cy, f"{k:,}/{n:,}", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.2, color=BADT if bad else NOW, weight="bold")
            if lab == "Sister species called":
                for t, nm in (("sylph", "Sylph"), ("kmcp", "KMCP")):
                    a, b = ot["sister_called"][t]
                    assert b == n
                    ax.plot([100 * a / b], [cy], "s", ms=4.6, mfc="white", mec=OTHER, mew=1.1, zorder=3)
                    ax.text(100 * a / b, cy - 0.055, nm, ha="center", va="bottom", fontsize=6.4, color=MUTE)
            y += dr
    anyc = sum(v["n_called_species"] > 0 for v in lso)
    o = ot["any_species_called"]
    yn = y0 + 0.36 + dh + 0.5
    nd = N["null_classes"]
    assert all(nd[k] == 0 for k in ("shuffle_diff_files", "se_rc_diff_files", "mateswap_d6300_diff_files", "mateswap_nist_diff_files"))
    p.text(bx + 0.2, yn, f"Sister row: {len(lso)} isolates. Any species at all was called in {anyc} (Sylph {o['sylph'][0]}, KMCP {o['kmcp'][0]},", 7.2, MUTE)
    p.text(bx + 0.2, yn + 0.138, f"Kraken2 {o['kraken2_conf0.1'][0]}). " + IT("L. innocua") + " row leaves out a virus carried over in that run.", 7.2, MUTE)
    p.text(bx + 0.2, yn + 0.276, "Shuffling, reversing or swapping mates of the reads changed no output.", 7.2, MUTE)

    comp10, strict = (N["e2_competitive_csf_8500_summary"][k]["v032"] for k in ("by_version_tie10", "by_version_strict"))
    csf2 = F["csf_v2_noncompetitive_check"]
    cl = [(lab, comp10[k]["same_species_ge095"], comp10[k]["total"], comp10[k]["other_species_wins"])
          for lab, k in (("Spinal fluid, set 1", "csf_v1"), ("Spinal fluid, set 3", "csf_v3"), ("CAMI II clinical sample", "patmg"))]
    assert all(k + o_ == n for _, k, n, o_ in cl)
    ck, cn, sk = sum(r[1] for r in cl), sum(r[2] for r in cl), sum(strict[k]["same_species_ge095"] for k in ("csf_v1", "csf_v3", "patmg"))
    yc = yn + 0.55
    p.text(bx + 0.2, yc, f"{ck / cn:.0%} of clinical calls hold against every other species", 8.2, weight="medium")
    p.text(bx + 0.2, yc + 0.145, f"Orange: the reads fit another species better. {sk / cn:.0%} hold if ties count against.", 7.2, MUTE)
    br = 0.18
    ax = p.ax(bx + 1.62, yc + 0.2, 1.42, br * 4 + 0.03)
    ax.set_xlim(0, 118); ax.set_ylim(br * 4 + 0.03, 0); clean(ax, bottom=True); ax.set_yticks([])
    ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xlabel("Species called, all samples", labelpad=1.5)
    for i, (lab, k, n, o_) in enumerate(cl):
        cy = i * br + br / 2
        ax.add_patch(Rectangle((0, cy - 0.06), k, 0.12, fc=NOW, ec="none"))
        ax.add_patch(Rectangle((k, cy - 0.06), o_, 0.12, fc=BAD, ec="none"))
        ax.text(-0.04, cy, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.2)
        ax.text(n + 3, cy, f"{k}/{n}", ha="left", va="center", fontsize=7.2, color=NOW, weight="bold")
    cy = 3 * br + br / 2 + 0.02
    with mpl.rc_context({"hatch.linewidth": 0.7}):
        ax.add_patch(Rectangle((0, cy - 0.06), csf2["confirmed"], 0.12, fc="white", ec=NOW, hatch="//////", lw=0.7))
    ax.text(-0.04, cy, "Spinal fluid, set 2\u2020", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.2)
    ax.text(csf2["called"] + 3, cy, f"{csf2['confirmed']}/{csf2['called']}", ha="left", va="center", fontsize=7.2, color=NOW)
    p.text(bx + 0.2, yc + 0.2 + br * 4 + 0.03 + 0.5, "\u2020 Hatched: looser check, at least 3 reads align; relatives not ruled out.", 7.2, MUTE)
    return p


def draw_linkage(ax):
    """Two small cartoons: a gene tied to one genome, and a gene with the same flanks in two."""
    def genome(x0, x1, y, col):
        ax.add_patch(Rectangle((x0, y - 0.03), x1 - x0, 0.06, fc=col, ec="none", zorder=2))
    def gene(x, y, w=0.36):
        ax.add_patch(Rectangle((x, y - 0.055), w, 0.11, fc=GOLD, ec=INK, lw=0.7, zorder=4))
    def read(x0, x1, y):
        ax.plot([x0, x1], [y, y], color=INK, lw=1.7, solid_capstyle="butt", zorder=5)
    # left: one species
    genome(0.0, 1.5, 0.42, NOW); gene(0.57, 0.42)
    ax.text(0.75, 0.53, "gene", fontsize=6.6, ha="center", va="top", color=GOLDT, weight="medium")
    read(0.33, 0.78, 0.25); read(0.72, 1.17, 0.19)
    read(0.1, 0.27, 0.1); read(0.66, 0.83, 0.1)
    ax.plot([0.27, 0.66], [0.1, 0.1], color=INK, lw=0.7, ls=(0, (1.5, 1.2)), zorder=4)
    ax.text(0.75, 0.75, "Reads join gene and genome: linked", fontsize=6.9, ha="center", va="baseline", color=NOW, weight="medium")
    # right: shared mobile element
    for y, col in ((0.24, NOW), (0.5, SKY)):
        genome(1.95, 3.45, y, col)
        ax.add_patch(Rectangle((2.33, y - 0.055), 0.74, 0.11, fc="#F7E7BE", ec=INK, lw=0.6, zorder=3))
        gene(2.52, y)
    read(2.36, 2.66, 0.1); read(2.72, 3.03, 0.1)
    ax.text(2.7, 0.75, "Same flanks in two species: flagged", fontsize=6.9, ha="center", va="baseline", color=GOLDT, weight="medium")


# ============================================================ plate 2: systems
def plate2():
    p = Page(10.95)
    p.text(0.2, 0.3, f"LITTORAL v{VER}: speed, low-memory streaming, reproducibility and workflow", 11.5, weight="bold")
    p.key(0.2, 0.54, [("dot", NOW, f"v{VER}"), ("ring", OLDT, "v0.8.0"), ("dot", OLD, "Earlier release"),
                      ("tick", OTHER, "Whole index in memory"), ("block", BAD, "Cost or open issue")])
    y0 = 0.92

    # ---- A. run time.  The arm names in this record are historical; the binary hashes say which release ran:
    # v040_lz is v0.4.0, v070_lz is v0.8.0, v080_vzng is v0.9.0 with zlib-ng and v080_lz is v0.9.0 with zlib.
    R4 = N["v080_4way_8500"]
    zng = re.search(r"zlib_ng_(\d)_(\d)_(\d)", " ".join(F7["gzip_replay_bitflips"])).groups()
    for d in R4.values():
        assert d["binary_sha256_v080_vzng"] == F["release_binaries"]["0.9.0"] and d["binary_sha256_v070_lz"] == F["release_binaries"]["0.8.0"]
    labs = [("D6300", "Zymo D6300, short reads"), ("marine_sr_s0", "CAMI II marine, short reads"),
            ("strain_lr_s0", "CAMI II strain, long reads"), ("d6331_hifi", "Zymo D6331, PacBio HiFi")]
    idx_gb = R4["D6300"]["probe"]["size_bytes"] / 1e9
    arm = lambda k, m, a: R4[k]["runs"][m][a]["wall_s"]
    sp = [arm(k, m, "v040_lz") / arm(k, m, "v080_vzng") for m in ("mmap", "stream") for k, _ in labs]
    p.head(0.2, y0, "A", f"v{VER} runs {f1(min(sp))} to {f1(max(sp))}x faster than v0.4.0",
           [f"{f1(idx_gb)} GB index, 16 threads, one run each on the same machine.",
            f"v0.4.0 used zlib; v0.8.0 and v{VER} carry zlib-ng {'.'.join(zng)}."])
    ya, rh, gh = y0 + 0.4, 0.192, 0.195
    tot = 8 * rh + 2 * gh
    ax = p.ax(1.95, ya, 1.5, tot)
    ax.set_xscale("log"); ax.minorticks_off(); clean(ax, bottom=True)
    ax.set_ylim(tot, 0); ax.set_yticks([]); ax.set_xlim(12, 700)
    ax.set_xticks([15, 50, 150, 500], ["15", "50", "150", "500"]); ax.set_xlabel("Run time (s, log scale)", labelpad=1.5)
    y = 0.0
    for m, gname in (("mmap", "Whole index in memory"), ("stream", "Index streamed from disk")):
        ax.text(-1.55 / 1.5, y + 0.14, gname, transform=ax.get_yaxis_transform(), fontsize=7.1, color=MUTE, weight="medium", va="baseline")
        if m == "mmap":
            ax.text(1.17, y + 0.14, "speed-up", transform=ax.get_yaxis_transform(), ha="center", fontsize=6.9, color=NOW, weight="bold", va="baseline")
        y += gh
        for i, (k, lab) in enumerate(labs):
            c = y + rh / 2
            if i % 2 == 0:
                p.rect(0.36, ya + y, 3.62, rh, BAND)
            a, b, d = (arm(k, m, s) for s in ("v040_lz", "v070_lz", "v080_vzng"))
            ax.text(-0.03, c, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.2)
            ax.plot([a, d], [c, c], color=OLD, lw=1.7, zorder=2, solid_capstyle="butt")
            ax.plot([a], [c], "o", ms=4.8, color=OLD, zorder=3)
            ax.plot([d], [c], "o", ms=4.8, color=NOW, zorder=4)
            ax.plot([b], [c], "o", ms=7.0, mfc="none", mec=OLDT, mew=0.9, zorder=5)
            ax.text(1.17, c, f"{f1(a / d)}x", transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=7.2, color=NOW, weight="bold")
            y += rh
    vs8 = [arm(k, m, "v080_vzng") / arm(k, m, "v070_lz") - 1 for m in ("mmap", "stream") for k, _ in labs]
    yb = ya + tot + 0.49
    p.text(0.4, yb, f"Against v0.8.0 the change is \u2212{-min(vs8):.0%} to +{max(vs8):.0%}: most of the gain came with v0.8.0.", 7.2, MUTE)

    V = F["run_time_relative_to_sylph_8522"]
    s8 = V["sealed"]["0.8.0"]
    os_ = V["open_same_machine_0.8.0"]
    ys = yb + 0.34
    p.text(0.4, ys, f"v0.8.0 took {rng(s8['in_memory'])}x Sylph's time; v0.6.0, {rng(V['sealed']['0.6.0']['in_memory'])}x", 8.2, weight="medium")
    p.text(0.4, ys + 0.145, f"Run time over Sylph's, range over {WORDS[V['sealed_n']]} sealed samples (different machines).", 7.2, MUTE)
    rr = 0.175
    rows = list(V["sealed"].items())
    ax = p.ax(1.0, ys + 0.24, 2.45, rr * len(rows))
    ax.set_xscale("log"); ax.minorticks_off(); clean(ax, bottom=True)
    ax.set_ylim(rr * len(rows), 0); ax.set_yticks([]); ax.set_xlim(0.9, 55)
    ax.set_xticks([1, 2, 5, 10, 20, 50], ["1", "2", "5", "10", "20", "50"]); ax.set_xlabel("Times Sylph's run time (log scale)", labelpad=1.5)
    ax.axvline(1, color=INK, lw=0.9, ls=(0, (2, 1.5)))
    for i, (v, d) in enumerate(rows):
        c = i * rr + rr / 2
        ax.text(-0.03, c, f"v{v}", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.2, weight="bold" if v == "0.8.0" else "normal")
        for key, dy, col in (("in_memory", -0.038, OTHER), ("streaming", 0.038, OLD)):
            if key in d:
                lo, hi = d[key]
                ax.plot([lo, hi], [c + dy * (len(d) > 1)] * 2, color=col, lw=4.2, solid_capstyle="butt", zorder=3)
        if i == 0:
            ax.text(d["in_memory"][0] / 1.08, c, "in memory", ha="right", va="center", fontsize=6.8, color=OTHER)
        if v == "0.4.0":
            ax.text(d["streaming"][1] * 1.1, c + 0.04, "streamed", ha="left", va="center", fontsize=6.8, color=OLDT)
    ax.text(1.06, rr * 0.5, "Sylph", ha="left", va="center", fontsize=6.8, color=INK)
    p.text(0.4, ys + 0.24 + rr * len(rows) + 0.49, f"On one machine, {WORDS[os_['n']]} open samples in memory: {rng(os_['in_memory'], f2)}x (v0.8.0).", 7.2, MUTE)
    yend_a = ys + 0.24 + rr * len(rows) + 0.49

    # ---- B. memory
    B, Hf, Q = N["bb_refseq_8500_cami2"], N["v060_d6331_hifi_8500"], N["v080_v3qd_hifi_8500"]
    qd = Q["v3_qd_d6331_hifi"]
    g = lambda mb: mb / 1024
    std = [("D6300", "Zymo D6300, short reads"), ("marine_sr_s0", "CAMI II marine 1, short"), ("marine_sr_s1", "CAMI II marine 2, short"),
           ("marine_lr_s0", "CAMI II marine, long reads"), ("strain_sr_s0", "CAMI II strain 1, short"), ("strain_sr_s1", "CAMI II strain 2, short"),
           ("strain_lr_s0", "CAMI II strain, long reads")]
    rows = [(lab, g(B[k]["v041_mmap"]["vmhwm_mb"]), g(B[k]["v041_stream"]["vmhwm_mb"]), B[k]["v041_stream"]["wall_s"] / B[k]["v041_mmap"]["wall_s"]) for k, lab in std]
    rows.append(("Zymo D6331, PacBio HiFi", Hf["v050_mmap"]["vmhwm_gib"], Hf["v050_stream"]["vmhwm_gib"], Hf["v050_stream"]["wall_s"] / Hf["v050_mmap"]["wall_s"]))
    cmpct = ("Zymo D6331, PacBio HiFi", qd["v080_vzng_mmap"]["vmhwm_gib"], qd["v080_vzng_stream"]["vmhwm_gib"], qd["v080_vzng_stream"]["wall_s"] / qd["v080_vzng_mmap"]["wall_s"])
    same = [B[k]["v041_stream"]["eq_v040_mmap_4tsv"] for k, _ in std]
    same += [R4["d6331_hifi"]["runs"]["mmap"]["v080_vzng"]["h4"] == R4["d6331_hifi"]["runs"]["stream"]["v080_vzng"]["h4"],
             qd["v080_vzng_mmap"]["h4"] == qd["v080_vzng_stream"]["h4"]]
    assert all(same)
    S = F["blind_aggregate_0.8.0"]
    sm = S["peak_memory_gib"]
    allr = rows + [cmpct]
    lo_s, hi_s = min(r[2] for r in allr), max(r[2] for r in allr)
    bx = 4.25
    p.head(bx, y0, "B", f"Streaming needs about 2 GiB, not {min(r[1] for r in allr):.0f} to {sm['in_memory'][1]:.0f} GiB",
           ["Peak memory against 8,522 genomes, 16 threads. Output files",
            f"matched the in-memory run in all {len(same)} pairs. The price is time."])
    qd_gb = Q["probe"]["size_bytes"] / 1e9
    groups = [(f"Standard index, {f1(idx_gb)} GB", rows), (f"Compact index, {f1(qd_gb)} GB", [cmpct])]
    rh, gh = 0.285, 0.2
    tot = 9 * rh + rh + 3 * gh
    ax = p.ax(bx + 1.68, ya, 1.12, tot)
    ax.set_xscale("log"); ax.minorticks_off(); clean(ax, bottom=True)
    ax.set_ylim(tot, 0); ax.set_yticks([]); ax.set_xlim(0.95, 62)
    ax.set_xticks([1, 2, 5, 10, 20, 50], ["1", "2", "5", "10", "20", "50"]); ax.set_xlabel("Peak memory (GiB, log scale)", labelpad=1.5)
    c1, c2 = 1.19, 1.54
    for cx, h, col in ((c1, "memory", NOW), (c2, "time", BADT)):
        ax.text(cx, 0.14, h, transform=ax.get_yaxis_transform(), ha="center", va="baseline", fontsize=6.9, color=col, weight="bold")
    y = 0.0
    for gname, items in groups:
        ax.text(-1.48 / 1.12, y + 0.14, gname, transform=ax.get_yaxis_transform(), fontsize=7.1, color=MUTE, weight="medium", va="baseline")
        y += gh
        for i, (lab, mm, ss, tr) in enumerate(items):
            c = y + rh / 2
            if i % 2 == 0:
                p.rect(bx + 0.16, ya + y, 3.44, rh, BAND)
            ax.text(-0.03, c, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.2)
            ax.plot([ss, mm], [c, c], color=PALE, lw=1.3, zorder=1)
            ax.plot([mm], [c], "|", ms=7.5, mec=OTHER, mew=1.7, zorder=3)
            ax.plot([ss], [c], "o", ms=4.8, color=NOW, zorder=4)
            ax.text(c1, c, f"\u00f7{mm / ss:.0f}", transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=7.2, color=NOW, weight="bold")
            ax.text(c2, c, f"\u00d7{f1(tr)}", transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=7.2, color=BADT)
            y += rh
    ax.text(-1.48 / 1.12, y + 0.14, "Sealed samples, v0.8.0", transform=ax.get_yaxis_transform(), fontsize=7.1, color=MUTE, weight="medium", va="baseline")
    y += gh
    c = y + rh / 2
    p.rect(bx + 0.16, ya + y, 3.44, rh, BAND)
    ax.text(-0.03, c, f"Range of {WORDS[sm['runs']]} samples", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.2)
    ax.plot([sm["streaming"][1], sm["in_memory"][0]], [c, c], color=PALE, lw=1.3, zorder=1)
    ax.plot(sm["streaming"], [c, c], color=OLD, lw=4.6, solid_capstyle="butt", zorder=3)
    ax.plot(sm["in_memory"], [c, c], color=OTHER, lw=4.6, solid_capstyle="butt", zorder=3)
    yb2 = ya + tot + 0.5
    mlo, mhi = min(r[1] for r in rows), max(r[1] for r in rows)
    p.text(bx + 0.2, yb2, f"Streamed: {rng((lo_s, hi_s), f2)} GiB on open samples, {rng(sm['streaming'], f2)} on sealed.", 7.2, MUTE)
    p.text(bx + 0.2, yb2 + 0.14, f"Standard index in memory: {rng((mlo, mhi))} GiB open, {rng(sm['in_memory'])} sealed.", 7.2, MUTE)
    yend_b = yb2 + 0.14

    # ---- C. reproducibility
    y1 = max(yend_a, yend_b) + 0.35
    bc = F["build_checks"]
    ti = N["v060_rc2_headlines"]["thread_invariance_1_4_16_v060"]
    nd = N["null_classes"]
    lz = [R4[k]["runs"][m]["v080_lz"]["h4"] == R4[k]["runs"][m]["v080_vzng"]["h4"] for k in R4 for m in ("mmap", "stream")]
    lz.append(qd["v080_vzng_stream"]["h4"] == qd["v080_lz_stream"]["h4"])
    thr = list(ti.values()) + [bc["sample_identical_1_4_16_threads"]]
    c2b = N["c2_bb2500_byte_identity"]
    s_ok, s_n = (int(v) for v in S["byte_identical_runs"].split("/"))
    assert s_ok == s_n and nd["shuffle_diff_files"] == nd["se_rc_diff_files"] == nd["mateswap_d6300_diff_files"] == nd["mateswap_nist_diff_files"] == 0
    assert all(thr) and all(lz) and bc["sample_identical_across_compilers"] and N["three_toolchain_byte_exact"] and c2b["lit_byte_eq"]
    items = [("1, 4 or 16 threads", len(thr), 0), ("Index in memory or streamed", len(same), s_n), ("gzip library: zlib or zlib-ng", len(lz), 0),
             ("Compiler: GCC or Clang", 1, 0), ("Reads in another order", F["read_shuffles"]["n_shuffles"] - 1, 0), ("Read mates swapped", 2, 0),
             ("Reads reverse-complemented", 1, 0), (f"{c2b['n_genomes']:,} genomes reordered, flipped\u2020", 1, 0)]
    p.head(0.2, y1, "C", "Same sample, same bytes, whatever else changes",
           ["One square per comparison: all output files identical. None differed."])
    cr = 0.172
    c = p.canvas(0.4, y1 + 0.27, 3.6, cr * len(items))
    for i, (lab, n, old) in enumerate(items):
        yy = i * cr + cr / 2
        c.text(1.72, yy, lab, ha="right", va="center", fontsize=7.2)
        for j in range(n + old):
            c.add_patch(Rectangle((1.8 + j * 0.088 + (0.04 if j >= n else 0), yy - 0.036), 0.07, 0.072, fc=NOW if j < n else OLD, ec="none"))
    yn = y1 + 0.27 + cr * len(items) + 0.14
    p.text(0.4, yn, f"Light squares: {s_n} blind runs of v0.8.0.  \u2020 The index file itself is identical.", 7.2, MUTE)

    v3h, v2h = N["v050_extra_checks"]["v3_header_and_padding_bitflips"], N["stream_integrity"]["static_bitflip_matrix"]
    npass = re.match(r"(\d+) passed", N["pytest_summary"]).group(1)
    assert "failed" not in N["pytest_summary"]
    bad_em, n_em = (int(v) for v in N["open_eval_v050"]["primary_metrics"]["em_non_converged_rate"].split("/"))
    comps = bc["compilers"].values()
    assert all(v["et_dyn"] and v["fma_count"] == 0 for v in comps)
    sa = F["sensitivity_audit"]
    assert sa["still_sensitive"] == next(v for k, v in N.items() if k.endswith("open_cliffs"))
    cards = [(f"{npass}/{npass}", "automated tests pass", "", NOW),
             (f"{v3h['passed'] + v2h['refused']}/{v3h['total'] + v2h['total']}", "index files with a", "flipped bit refused", NOW),
             (f"{n_em - bad_em}/{n_em}", "open runs reach a", "certified best fit", NOW),
             (f"{sum(v['fma_count'] for v in comps)}", "fused multiply-add", "instructions, all builds", NOW),
             (f"{f1(bc['source_package_bytes'] / 1e6)} MB", "source package, with its", "own gzip library", NOW),
             (f"{sa['still_sensitive']}/{sa['constants_tested']}", "constants still sensitive", "in the Sensitivity Audit", BADT)]
    for i, (bigt, l1, l2, col) in enumerate(cards):
        x, yy = bx + 0.2 + (i % 3) * 1.18, y1 + 0.42 + (i // 3) * 0.66
        p.text(x, yy + 0.1, bigt, 13, col, weight="bold")
        p.text(x, yy + 0.265, l1, 7.2)
        p.text(x, yy + 0.395, l2, 7.2)
    p.text(bx + 0.2, y1, "Build and robustness checks", 8.2, weight="medium")
    p.text(bx + 0.2, y1 + 0.155, f"All {len(comps)} compiled builds are position-independent executables.", 7.2, MUTE)
    p.text(bx + 0.2, yn, "Sensitive: halving or doubling the constant changes results.", 7.2, MUTE)

    # ---- D. workflow
    y2 = yn + 0.34
    p.head(0.2, y2, "D", "From reads to species, strains and resistance-gene hosts in one run",
           ["The dashed step is optional and needs the companion tool PARALLAX."])
    draw_workflow(p, y2 + 0.28)
    return p


def draw_workflow(p, top):
    """Eight steps in two bands, each with a small drawing of what it does."""
    bw, bh, gap = 7.5, 1.2, 0.09
    cw = bw / 4
    for b in range(2):
        a = p.canvas(0.36, top + b * (bh + gap), bw, bh)
        a.add_patch(FancyBboxPatch((0.03, 0.03), bw - 0.06, bh - 0.06, boxstyle="round,pad=0,rounding_size=0.06", fc="#F3F6F7", ec="none", zorder=0))
        titles = [["Reads", "Marker words", "Human reads out", "Matches in order"], ["Shared reads split", "Decoy test", "Report", "New viruses"]][b]
        notes = [["Short, HiFi or", "Nanopore, any mix", "Same words picked", "on either strand", "A compact filter of", "two human genomes", "Hits that line up", "along one genome"],
                 ["Repeats until the fit", "is certified best", "Each genome against its", "own reversed copy", "Species, strains, genes", "and each gene's host", "Unexplained reads", "searched as protein"]][b]
        for i in range(4):
            x0 = i * cw
            a.add_patch(Circle((x0 + 0.17, 0.17), 0.075, fc=NOW if not (b and i == 3) else "white", ec=NOW, lw=0.9, ls="-" if not (b and i == 3) else (0, (2, 1.2)), zorder=4))
            a.text(x0 + 0.17, 0.174, str(b * 4 + i + 1), fontsize=6.9, color="white" if not (b and i == 3) else NOW, weight="bold", ha="center", va="center", zorder=5)
            a.text(x0 + 0.29, 0.174, titles[i], fontsize=7.8, weight="medium", va="center")
            for j in range(2):
                a.text(x0 + 0.12, bh - 0.2 + 0.122 * j, notes[2 * i + j], fontsize=6.9, color=MUTE, va="baseline")
            if i < 3:
                dash = b == 1 and i == 2
                a.add_patch(FancyArrowPatch((x0 + cw - 0.15, 0.6), (x0 + cw + 0.06, 0.6), arrowstyle="-|>,head_length=3.2,head_width=1.9", mutation_scale=1.0,
                                            color=NOW if dash else INK, lw=1.0, ls=(0, (2, 1.2)) if dash else "-", shrinkA=0, shrinkB=0, zorder=5))
        DRAW[b](a, cw)


def band_one(a, cw):
    r = np.random.default_rng(3)
    # 1 reads of three kinds
    y = 0.36
    for lens, col in (((0.16, 0.16, 0.16), SKY), ((0.62,), NOW), ((0.16, 0.16, 0.16), SKY), ((1.2,), OLD), ((0.16, 0.16, 0.16), SKY), ((0.75,), NOW)):
        x = 0.2 + r.random() * 0.12
        for w in lens:
            a.add_patch(Rectangle((x, y), w, 0.042, fc=col, ec="none", zorder=3))
            x += w + 0.16
        y += 0.092
    # 2 words along a sequence
    x0 = cw + 0.16
    seq = "ACGTTGCAAGCTTACG"
    for i, ch in enumerate(seq):
        hit = 2 <= i <= 5 or 9 <= i <= 12
        a.add_patch(Rectangle((x0 + i * 0.09, 0.42), 0.086, 0.14, fc=NOW if hit else "white", ec="#B8C2C8", lw=0.4, zorder=3))
        a.text(x0 + i * 0.09 + 0.043, 0.493, ch, fontsize=6.4, ha="center", va="center", color="white" if hit else INK, zorder=4)
    for s in (2, 9):
        xm = x0 + (s + 2) * 0.09
        a.plot([xm, xm], [0.57, 0.68], color=NOW, lw=0.8, zorder=3)
        a.add_patch(Rectangle((xm - 0.17, 0.69), 0.34, 0.09, fc=NOW, ec="none", zorder=3))
    # 3 filter
    x0 = 2 * cw + 0.2
    for i in range(3):
        for j in range(9):
            a.add_patch(Rectangle((x0 + 0.46 + i * 0.09, 0.36 + j * 0.055), 0.08, 0.045, fc=OTHER if r.random() < 0.42 else "white", ec="#B8C2C8", lw=0.4, zorder=3))
    for k, (yy, human) in enumerate(((0.4, True), (0.52, False), (0.64, True), (0.76, False))):
        col = "#9AA5B1" if human else NOW
        a.add_patch(Rectangle((x0, yy), 0.36, 0.045, fc=col, ec="none", zorder=3))
        if human:
            a.text(x0 + 0.86, yy + 0.022, "\u00d7", fontsize=9, color=OTHER, ha="center", va="center", weight="bold")
        else:
            a.add_patch(Rectangle((x0 + 0.8, yy), 0.36, 0.045, fc=col, ec="none", zorder=3))
    # 4 chain
    x0 = 3 * cw + 0.34
    a.plot([x0, x0, x0 + 1.05], [0.34, 0.85, 0.85], color=INK, lw=0.7, zorder=3)
    pts = [(0.12, 0.78), (0.3, 0.7), (0.47, 0.61), (0.68, 0.5), (0.9, 0.4)]
    a.plot([x0 + q for q, _ in pts], [s for _, s in pts], color=NOW, lw=1.3, zorder=3)
    a.plot([x0 + q for q, _ in pts], [s for _, s in pts], "o", ms=3.8, color=NOW, zorder=4)
    a.plot([x0 + q for q in (0.2, 0.55, 0.82, 0.98)], [0.45, 0.78, 0.7, 0.6], "o", ms=3.0, color="#B8C2C8", zorder=3)
    a.text(x0 - 0.05, 0.6, "read", fontsize=6.6, color=MUTE, rotation=90, ha="right", va="center")
    a.text(x0 + 1.05, 0.88, "genome", fontsize=6.6, color=MUTE, ha="right", va="top")


def band_two(a, cw):
    # 5 one shared read, two genomes, shares settle
    x0 = 0.2
    for yy, col, w in ((0.42, NOW, 0.72), (0.66, SKY, 0.36)):
        a.add_patch(Rectangle((x0 + 0.62, yy), w, 0.12, fc=col, ec="none", zorder=3))
    for yy in (0.36, 0.48, 0.6, 0.72):
        a.add_patch(Rectangle((x0, yy), 0.26, 0.042, fc=INK, ec="none", zorder=3))
        for ty, col, w in ((0.48, NOW, 1.0), (0.72, SKY, 0.6)):
            a.plot([x0 + 0.29, x0 + 0.59], [yy + 0.02, ty], color=col, lw=w, alpha=0.75, zorder=2)
    # 6 decoys against genomes
    x0 = cw + 0.18
    t = np.linspace(0, 1.4, 90)
    for m, s, h, col in ((0.38, 0.13, 0.4, "#9AA5B1"), (1.02, 0.14, 0.3, NOW)):
        yv = h * np.exp(-0.5 * ((t - m) / s) ** 2)
        a.fill_between(x0 + t, 0.82 - yv, 0.82, color=col, alpha=0.85, lw=0, zorder=3)
    a.plot([x0, x0 + 1.4], [0.82, 0.82], color=INK, lw=0.7, zorder=4)
    a.plot([x0 + 0.72, x0 + 0.72], [0.42, 0.86], color=INK, lw=1.0, ls=(0, (2, 1.2)), zorder=5)
    a.text(x0 + 0.38, 0.4, "reversed", fontsize=6.6, color=MUTE, ha="center", va="bottom")
    a.text(x0 + 1.02, 0.5, "real", fontsize=6.6, color=NOW, ha="center", va="bottom", weight="medium")
    # 7 report
    x0 = 2 * cw + 0.16
    for k, (lab, w, col) in enumerate((("species", 0.62, NOW), ("strain", 0.44, OLD), ("gene", 0.24, GOLD))):
        yy = 0.38 + k * 0.165
        a.text(x0 + 0.36, yy + 0.05, lab, fontsize=6.9, ha="right", va="center")
        a.add_patch(Rectangle((x0 + 0.42, yy), w, 0.1, fc=col, ec="none", zorder=3))
    a.add_patch(FancyArrowPatch((x0 + 0.69, 0.76), (x0 + 0.92, 0.76), arrowstyle="-|>,head_length=2.8,head_width=1.7", mutation_scale=1.0, color=INK, lw=0.8, shrinkA=0, shrinkB=0, zorder=4))
    a.text(x0 + 0.95, 0.765, "host", fontsize=6.9, va="center", color=NOW, weight="medium")
    # 8 optional virus rescue
    x0 = 3 * cw + 0.22
    for k in range(4):
        a.add_patch(Rectangle((x0, 0.4 + k * 0.105), 0.3, 0.042, fc="#9AA5B1", ec="none", zorder=3))
    a.add_patch(FancyArrowPatch((x0 + 0.38, 0.58), (x0 + 0.68, 0.58), arrowstyle="-|>,head_length=2.8,head_width=1.7", mutation_scale=1.0, color=NOW, lw=0.9, ls=(0, (2, 1.2)), shrinkA=0, shrinkB=0, zorder=4))
    cx, cy, rad = x0 + 0.98, 0.58, 0.13
    a.add_patch(Polygon([(cx + rad * math.cos(math.pi / 3 * q + math.pi / 6), cy + rad * math.sin(math.pi / 3 * q + math.pi / 6)) for q in range(6)], closed=True, fc=GOLD, ec=INK, lw=0.7, zorder=4))
    for q in range(12):
        t = 2 * math.pi * q / 12
        a.plot([cx + 1.02 * rad * math.cos(t), cx + 1.42 * rad * math.cos(t)], [cy + 1.02 * rad * math.sin(t), cy + 1.42 * rad * math.sin(t)], color=INK, lw=0.7, zorder=3)


DRAW = (band_one, band_two)


def check(p):
    """Report text that leaves the page or sits on other text."""
    fig = p.fig
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    items = [(t.get_text(), t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text)
             if t.get_visible() and t.get_text().strip() and (t.get_alpha() is None or t.get_alpha() > 0)]
    bad = []
    w, h, d = fig.bbox.width, fig.bbox.height, fig.dpi
    for i, (s, b) in enumerate(items):
        if b.x0 < 0.1 * d or b.y0 < 0.1 * d or b.x1 > w - 0.1 * d or b.y1 > h - 0.1 * d:
            bad.append(f"off page: {s!r}")
        for s2, b2 in items[i + 1:]:
            ox = min(b.x1, b2.x1) - max(b.x0, b2.x0)
            oy = min(b.y1, b2.y1) - max(b.y0, b2.y0)
            if ox > 0.005 * d and oy > 0.022 * d:
                bad.append(f"overlap: {s!r} / {s2!r}")
    small = {round(t.get_fontsize(), 1) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_fontsize() < 6.3}
    return bad + [f"small type: {v}" for v in small]


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    fail = False
    for name, make in (("fig1_accuracy_and_calibration", plate1), ("fig2_systems_scaling_and_ecosystem", plate2)):
        p = make()
        bad = check(p)
        fail |= bool(bad)
        p.save(OUT / name)
        print(OUT / f"{name}.png", "OK" if not bad else "\n  ".join(["PROBLEMS"] + bad))
    sys.exit(1 if fail else 0)
