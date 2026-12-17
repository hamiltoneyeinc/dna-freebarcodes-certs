#!/usr/bin/env python3
"""Generate Figures 1 and 2 of paper/main.tex as vector PDFs.

Run from the repository root (needs NumPy and Matplotlib):

    python3 paper/make_figures.py          # writes paper/figures/*.pdf
    python3 paper/make_figures.py --png    # also writes 300-DPI PNG previews

Before it draws, the script recomputes every number that the paper prints about the ten libraries
in candidates/: size, biochemical filters, number of valid words, smallest FREE divergence and
Levenshtein distance over all pairs, and the union and overlaps of the decode spheres. It builds
the spheres with a prefix automaton, a different method from the edit recursion in verify_all.py.
It also compares the seven Lean libraries with the text files and checks the Lean line numbers,
the axiom report and the worked examples. It stops on any disagreement with the paper.
Figures are drawn at their placed width (6.50 in), so font sizes print at true size.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.ticker import NullFormatter, NullLocator  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "paper" / "figures"
CANDIDATES = ROOT / "candidates"
LEAN = ROOT / "lean"

WIDTH = 6.50  # inches: US Letter with 1 in side margins
LENGTHS = (6, 7, 8, 9, 10)

BLACK = "#000000"
GRID = "#5a6772"
# Okabe-Ito colors, one per error radius
COLOR = {2: "#0072B2", 1: "#E69F00"}

# Numbers printed in the paper: (n, e) -> (published size, our size, words in the sphere union)
PAPER = {
    (6, 2): (2, 3, 1_510),
    (7, 2): (4, 5, 3_895),
    (8, 2): (7, 9, 10_457),
    (9, 2): (12, 16, 25_911),
    (10, 2): (31, 35, 77_399),
    (6, 1): (27, 33, 1_509),
    (7, 1): (67, 78, 4_302),
    (8, 1): (213, 236, 15_245),
    (9, 1): (554, 596, 43_651),
    (10, 1): (1_903, 1_968, 165_431),
}
PAPER_GC_MAX = {6: 4, 7: 4, 8: 5, 9: 5, 10: 6}
PAPER_VALID_WORDS = {6: 2_586, 7: 6_964, 8: 31_248, 9: 80_462, 10: 360_994}
PAPER_SMALL_LIBRARIES = {
    (6, 2): "CAACCA GGAGGT TTCTTG",
    (7, 2): "AATCCGC CCAAGAA CCTTCTT GAGGTGT TTGGACA",
    (8, 2): "AACGCTCC ACCGGAAG CAATAACC CCATTGTG GAGAATGG GTTATTCC TGCCACAC TGGTCGGT TTAAGAGG",
}
PAPER_SHARED_WORDS = {"GTGCAG", "TAGCAG", "TGGCAG", "TTACAG", "TTGACA"}
PAPER_LEAN_LINES = {
    "Defs.lean": {"isValidBarcodeLibrary_of_check": 180, "edit_spheres_disjoint": 235},
    "Libraries.lean": {
        "barcodes_6_2_certified": 21, "barcodes_7_2_certified": 35, "barcodes_8_2_certified": 53,
        "barcodes_9_2_certified": 78, "barcodes_10_2_certified": 122, "barcodes_6_1_certified": 164,
        "barcodes_7_1_certified": 252,
    },
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Liberation Sans",
    "mathtext.it": "Liberation Sans:italic",
    "mathtext.bf": "Liberation Sans:bold",
    "mathtext.cal": "Liberation Sans",
    "mathtext.sf": "Liberation Sans",
    "mathtext.tt": "DejaVu Sans",
    "mathtext.fallback": None,
    "font.size": 8.5,
    "axes.titlesize": 9,
    "axes.titlepad": 5,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.5,
    "text.color": BLACK,
    "axes.edgecolor": BLACK,
    "axes.labelcolor": BLACK,
    "xtick.color": BLACK,
    "ytick.color": BLACK,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def require(condition: bool, message: str) -> None:
    if not condition:
        raise SystemExit(f"Data check failed: {message}")


# ---------------------------------------------------------------- words, filters, distances, spheres

def encode(word: str) -> list[int]:
    return ["ACGT".index(letter) for letter in word]


def pack(word: str) -> int:
    value = 0
    for digit in encode(word):
        value = 4 * value + digit
    return value


def unpack(value: int, n: int) -> str:
    return "".join("ACGT"[(value >> 2 * (n - 1 - i)) & 3] for i in range(n))


def gc_max(n: int) -> int:
    """Integer in 0..n-1 whose ratio to n is closest to 0.6, in exact arithmetic."""
    return min(range(n), key=lambda x: abs(5 * x - 3 * n))


def valid_words(n: int) -> np.ndarray:
    """One Boolean per word of length n: passes all four biochemical filters."""
    words = np.arange(4 ** n)
    digits = [(words >> 2 * (n - 1 - i)) & 3 for i in range(n)]
    gc = sum(((d == 1) | (d == 2)).astype(np.int64) for d in digits)
    valid = (gc <= gc_max(n)) & (n - gc <= gc_max(n))
    triplets = [16 * digits[i] + 4 * digits[i + 1] + digits[i + 2] for i in range(n - 2)]
    for triplet in triplets:
        for banned in ("AAA", "CCC", "GGG", "TTT", "GGC"):
            valid &= triplet != pack(banned)
    for i in range(n - 2):
        reverse_complement = 16 * (3 - digits[i + 2]) + 4 * (3 - digits[i + 1]) + (3 - digits[i])
        for j in range(i + 3, n - 2):
            valid &= reverse_complement != triplets[j]
    return valid


def distances_to(word: list[int], others: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """FREE divergence and Levenshtein distance from one word to every row of an array."""
    n, count = len(word), len(others)
    previous = [np.full(count, j, dtype=np.int16) for j in range(n + 1)]
    last_column = previous[n]
    for i in range(1, n + 1):
        current = [np.full(count, i, dtype=np.int16)]
        for j in range(1, n + 1):
            step = np.minimum(previous[j], current[j - 1]) + 1
            current.append(np.minimum(step, previous[j - 1] + (others[:, j - 1] != word[i - 1])))
        previous = current
        last_column = np.minimum(last_column, previous[n])
    return np.minimum(last_column, np.min(previous, axis=0)), previous[n]


def smallest_distances(codes: np.ndarray) -> tuple[int, int]:
    free = levenshtein = codes.shape[1]
    for a in range(len(codes) - 1):
        d_free, d_lev = distances_to(codes[a].tolist(), codes[a + 1:])
        free, levenshtein = min(free, int(d_free.min())), min(levenshtein, int(d_lev.min()))
    return free, levenshtein


def decode_sphere(word: str, radius: int) -> set[int]:
    """All words w of equal length with d_FREE(word, w) <= radius.

    Walks the tree of prefixes w[:j] with row[i] = D(i, j) and best = min over j' <= j of D(n, j').
    Once best <= radius every completion is inside. Row minima never decrease, so a branch with
    best > radius and min(row) > radius is dead.
    """
    code, n = encode(word), len(word)
    sphere: set[int] = set()
    stack = [(0, 0, list(range(n + 1)), n)]
    while stack:
        prefix, j, row, best = stack.pop()
        if best <= radius:
            shift = 2 * (n - j)
            sphere.update(range(prefix << shift, (prefix + 1) << shift))
            continue
        if min(row) > radius:
            continue
        if j == n:
            sphere.add(prefix)
            continue
        for letter in range(4):
            new = [j + 1]
            for i in range(n):
                new.append(min(row[i] + (code[i] != letter), row[i + 1] + 1, new[i] + 1))
            stack.append((4 * prefix + letter, j + 1, new, min(best, new[n])))
    return sphere


# ---------------------------------------------------------------- repository data

def published_sizes() -> dict[tuple[int, int], int]:
    """Baseline sizes cited by verify_all.py, read without running it."""
    tree = ast.parse((ROOT / "verify_all.py").read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.AnnAssign) and getattr(node.target, "id", "") == "PUBLISHED_HAWKINS_COUNTS":
            return ast.literal_eval(node.value)
    raise SystemExit("Data check failed: PUBLISHED_HAWKINS_COUNTS not found in verify_all.py")


def load_library(n: int, e: int, checksums: dict[str, str]) -> list[str]:
    path = CANDIDATES / f"r1_barcodes{n}-{e}.txt"
    raw = path.read_bytes()
    require(checksums.get(f"candidates/{path.name}") == hashlib.sha256(raw).hexdigest(), f"{path.name}: SHA-256")
    words = raw.decode("ascii").split("\n")
    require(words.pop() == "", f"{path.name}: final newline")
    require(all(re.fullmatch(f"[ACGT]{{{n}}}", word) for word in words), f"{path.name}: alphabet and length")
    require(len(set(words)) == len(words), f"{path.name}: no duplicates")
    return words


def check_lean(libraries: dict[tuple[int, int], list[str]]) -> None:
    sources = LEAN / "DnaFreeBarcodesCerts"
    text = (sources / "Libraries.lean").read_text(encoding="utf-8")
    found = {}
    for n, e, body in re.findall(r"^def lib_(\d+)_(\d+) : List \(List Nat\) := \[\n(.*?)\n\]", text, re.M | re.S):
        rows = re.findall(r"\[([0-9, ]+)\]", body)
        found[int(n), int(e)] = ["".join("ACGT"[int(d)] for d in row.split(",")) for row in rows]
    expected = [(n, 2) for n in LENGTHS] + [(6, 1), (7, 1)]
    require(sorted(found) == sorted(expected), "Lean holds seven libraries")
    for key, words in found.items():
        require(words == libraries[key], f"{key}: Lean library equals the text file")

    for name, theorems in PAPER_LEAN_LINES.items():
        lines = (sources / name).read_text(encoding="utf-8").splitlines()
        for theorem, number in theorems.items():
            require(re.match(rf"theorem {theorem}\b", lines[number - 1]) is not None, f"{name}:{number} is {theorem}")

    report = (LEAN / "AXIOM_AUDIT.txt").read_text(encoding="utf-8")
    axioms = {name.split(".")[-1]: set(used.split(", "))
              for name, used in re.findall(r"^'([^']+)' depends on axioms: \[(.*)\]$", report, re.M)}
    names = {theorem for theorems in PAPER_LEAN_LINES.values() for theorem in theorems}
    require(set(axioms) == names, "nine audited theorems")
    for theorem, used in axioms.items():
        extra = {"Classical.choice"} if theorem == "edit_spheres_disjoint" else set()
        require(used == {"propext", "Quot.sound"} | extra, f"{theorem}: axioms")


def check_examples(libraries: dict[tuple[int, int], list[str]], valid: dict[int, np.ndarray]) -> None:
    first, second = "TTGCGT", "GACAGG"
    require(bool(valid[6][pack(first)] and valid[6][pack(second)]), "both example words pass the filters")
    d_free, d_lev = distances_to(encode(first), np.array([encode(second)]))
    require((int(d_free[0]), int(d_lev[0])) == (5, 5), "distance of the example pair")
    shared = {unpack(w, 6) for w in decode_sphere(first, 2) & decode_sphere(second, 2)}
    require(shared == PAPER_SHARED_WORDS, f"shared words of the example pair: {sorted(shared)}")

    extra, library = "ACGACTCTA", libraries[9, 1]
    require(bool(valid[9][pack(extra)]) and extra not in library, "ninth-length example passes the filters")
    d_free, _ = distances_to(encode(extra), np.array([encode(word) for word in library]))
    require(int(d_free.min()) >= 3, "ninth-length example lies at distance 3 or more")
    sphere = decode_sphere(extra, 1)
    require(any(sphere & decode_sphere(word, 1) for word in library), "ninth-length example causes an overlap")

    left, right = "ACGAATTACC", "ACGAATTGTG"
    require(left in libraries[10, 1] and right in libraries[10, 1], "distance witness is in the (10,1) library")
    d_free, d_lev = distances_to(encode(left), np.array([encode(right)]))
    require((int(d_free[0]), int(d_lev[0])) == (3, 3), "distance witness of the (10,1) library")

    for word, rule in (("GCGCGCGCG", "GC"), ("AAACGTCGT", "run"), ("AACGGC", "GGC"), ("AACGTT", "hairpin")):
        require(not valid[len(word)][pack(word)], f"{word} fails the {rule} filter")


def load_and_check() -> dict[tuple[int, int], dict]:
    published = published_sizes()
    checksums = {name: digest for digest, name in
                 (line.split(maxsplit=1) for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines())}
    valid = {n: valid_words(n) for n in LENGTHS}
    for n in LENGTHS:
        require(gc_max(n) == PAPER_GC_MAX[n], f"n={n}: GC limit")
        require(int(valid[n].sum()) == PAPER_VALID_WORDS[n], f"n={n}: {int(valid[n].sum())} valid words")

    libraries, rows = {}, {}
    for (n, e), (baseline, size, union) in PAPER.items():
        words = load_library(n, e, checksums)
        libraries[n, e] = words
        require(published[n, e] == baseline and len(words) == size > baseline, f"({n},{e}): sizes")
        require(all(valid[n][pack(word)] for word in words), f"({n},{e}): filters")
        distances = smallest_distances(np.array([encode(word) for word in words]))
        require(distances == (2 * e + 1, 2 * e + 1), f"({n},{e}): smallest distances {distances}")
        covered: set[int] = set()
        total = 0
        for word in words:
            sphere = decode_sphere(word, e)
            total += len(sphere)
            covered |= sphere
        require(total == len(covered), f"({n},{e}): {total - len(covered)} sphere overlaps")
        require(len(covered) == union, f"({n},{e}): sphere union {len(covered)}")
        rows[n, e] = {"baseline": baseline, "ours": size, "gain": 100 * (size - baseline) / baseline,
                      "share": 100 * union / 4 ** n, "mean": union / size}
        print(f"({n},{e}): {size} barcodes (published {baseline}), smallest distances {distances}, "
              f"0 overlaps, {union:,} of {4 ** n:,} words covered")
    for key, text in PAPER_SMALL_LIBRARIES.items():
        require(libraries[key] == text.split(), f"{key}: library printed in the paper")
    check_lean(libraries)
    check_examples(libraries, valid)
    print("Lean libraries, line numbers, axioms and worked examples agree with the paper")
    return rows


# ---------------------------------------------------------------- figures

def add_axes_inches(fig, left: float, bottom: float, width: float, height: float):
    total_width, total_height = fig.get_size_inches()
    return fig.add_axes([left / total_width, bottom / total_height, width / total_width, height / total_height])


def finish_axis(ax, title: str) -> None:
    ax.set_xlim(5.45, 10.55)
    ax.set_xticks(LENGTHS, [str(n) for n in LENGTHS])
    ax.set_xlabel("Barcode length n")
    ax.set_title(title, loc="left")
    ax.grid(True, axis="y", color=GRID, alpha=0.25, linewidth=0.5, linestyle=(0, (3, 3)))


def set_log_ticks(ax, limits: tuple[float, float], ticks: list[int]) -> None:
    ax.set_yscale("log")
    ax.set_ylim(*limits)
    ax.set_yticks(ticks, [f"{tick:,}" for tick in ticks])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_formatter(NullFormatter())


def label(ax, x: float, y: float, text: str, offset: float = 3) -> None:
    ax.annotate(text, (x, y), xytext=(0, offset), textcoords="offset points", ha="center", va="bottom")


def draw_bars(ax, rows: dict, key: str) -> None:
    for e, shift in ((2, -0.23), (1, 0.23)):
        for n in LENGTHS:
            value = rows[n, e][key]
            ax.bar(n + shift, value, width=0.34, color=COLOR[e], linewidth=0,
                   label=f"e = {e}" if n == LENGTHS[0] else None)
            label(ax, n + shift, value, f"{value:.1f}", 2)


def draw_sizes(rows: dict):
    fig = plt.figure(figsize=(WIDTH, 3.05))
    left = add_axes_inches(fig, 0.58, 0.48, 3.32, 2.00)
    for e in (2, 1):
        for key, name, shift, marker, face in (("baseline", "Hawkins et al.", -0.10, "o", "white"),
                                               ("ours", "this paper", 0.10, "D", COLOR[e])):
            left.plot([n + shift for n in LENGTHS], [rows[n, e][key] for n in LENGTHS], linestyle="none",
                      marker=marker, markersize=5, markerfacecolor=face, markeredgecolor=COLOR[e],
                      markeredgewidth=1.1, label=f"e = {e}, {name}")
        for n in LENGTHS:
            label(left, n, rows[n, e]["ours"], f"{rows[n, e]['baseline']:,}\u2192{rows[n, e]['ours']:,}", 5)
    set_log_ticks(left, (1, 8_000), [1, 10, 100, 1_000])
    finish_axis(left, "(a) Barcodes per library")

    right = add_axes_inches(fig, 4.36, 0.48, 2.08, 2.00)
    draw_bars(right, rows, "gain")
    right.set_ylim(0, 60)
    right.set_yticks([0, 20, 40, 60], ["0", "20", "40", "60"])
    finish_axis(right, "(b) Size gain in percent")

    handles, names = left.get_legend_handles_labels()
    fig.legend(handles, names, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=4, frameon=False,
               handletextpad=0.2, columnspacing=1.2)
    return fig


def draw_occupancy(rows: dict):
    fig = plt.figure(figsize=(WIDTH, 2.85))
    left = add_axes_inches(fig, 0.50, 0.48, 3.40, 2.00)
    draw_bars(left, rows, "share")
    left.set_ylim(0, 45)
    left.set_yticks([0, 10, 20, 30, 40], ["0", "10", "20", "30", "40"])
    finish_axis(left, "(a) Percent of all $4^n$ words inside a sphere")
    left.legend(loc="upper right", frameon=False, handlelength=1.0, handletextpad=0.5, borderaxespad=0.1)

    right = add_axes_inches(fig, 4.40, 0.48, 2.04, 2.00)
    for e, marker in ((2, "s"), (1, "o")):
        values = [rows[n, e]["mean"] for n in LENGTHS]
        right.plot(LENGTHS, values, color=COLOR[e], linewidth=1.2, marker=marker, markersize=4.5)
        for n, value in zip(LENGTHS, values):
            label(right, n, value, f"{value:,.0f}" if value >= 100 else f"{value:.1f}", 5)
    set_log_ticks(right, (20, 6_000), [30, 100, 300, 1_000, 3_000])
    finish_axis(right, "(b) Mean words per sphere")
    return fig


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--png", action="store_true", help="also write 300-DPI PNG previews")
    args = parser.parse_args()

    for family in ("Liberation Sans", "DejaVu Sans"):
        font_manager.findfont(family, fallback_to_default=False)  # raises if the font is missing

    rows = load_and_check()
    OUT.mkdir(parents=True, exist_ok=True)
    for name, fig in (("fig1_library_sizes", draw_sizes(rows)), ("fig2_sphere_occupancy", draw_occupancy(rows))):
        path = OUT / f"{name}.pdf"
        fig.savefig(path, metadata={"CreationDate": None})
        print(f"wrote {path.relative_to(ROOT)}")
        if args.png:
            fig.savefig(path.with_suffix(".png"), dpi=300)
        plt.close(fig)


if __name__ == "__main__":
    main()
