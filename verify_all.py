#!/usr/bin/env python3
"""Clean-Room Independent Verifier for Lab-Constrained FREE-Divergence DNA Barcode Libraries.

Independently implements the exact mathematical specification of Hawkins, Jones,
Finkelstein & Press (PNAS 2018, doi:10.1073/pnas.1802640115):
  1. Strict file integrity (ACGT alphabet, exact length n, no duplicates, no stray whitespace/CR)
  2. Exact GC/AT cap: max(GC, AT) <= gc_max(n) = argmin_{x in 0..n-1} |x/n - 0.6|
  3. No triplet homopolymers (AAA, CCC, GGG, TTT)
  4. No Illumina error motif (GGC)
  5. No non-overlapping 3-bp reverse-complement hairpin: for all 0 <= i and j >= i + 3,
     revcomp(s[i:i+3]) != s[j:j+3]
  6. Exact pairwise FREE divergence d_FREE(x, y) >= 2*e + 1 AND Levenshtein distance >= 2*e + 1,
     where d_FREE(x, y) = min(min_j D(n, j), min_i D(i, n)) from ordinary prefix Levenshtein DP
  7. Exact disjoint radius-e FREE decode spheres over all 4^n DNA strings of length n,
     verified via clean-room prefix-alignment sphere enumeration cross-checked against
     exhaustive brute-force DP on n = 6, e = 1, 2 (all 4,096 strings)
  8. 8 exact-reason adversarial negative tamper checks (surviving `python3 -O`)

Usage:
  python3 verify_all.py
  python3 verify_all.py --compare-dir /path/to/hawkins/barcodes
  python3 verify_all.py --write-report reports/verify_report.json
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import pathlib
import sys
import time
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parent
CANDS = ROOT / "candidates"
BASES = "ACGT"
_COMP = str.maketrans("ACGT", "TGCA")
_B2I = {"A": 0, "C": 1, "G": 2, "T": 3}

# Published baseline sizes from Hawkins et al. (PNAS 2018, hawkjo/freebarcodes).
PUBLISHED_HAWKINS_COUNTS: dict[tuple[int, int], int] = {
    (6, 2): 2,
    (7, 2): 4,
    (8, 2): 7,
    (9, 2): 12,
    (10, 2): 31,
    (6, 1): 27,
    (7, 1): 67,
    (8, 1): 213,
    (9, 1): 554,
    (10, 1): 1903,
}


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def gc_max_for_n(n: int) -> int:
    return min(range(n), key=lambda x: abs(x / n - 0.6))


def pack_word(s: str) -> int:
    v = 0
    for ch in s:
        v = (v << 2) | _B2I[ch]
    return v


def unpack_word(v: int, n: int) -> str:
    out = ["A"] * n
    for i in range(n - 1, -1, -1):
        out[i] = BASES[v & 3]
        v >>= 2
    return "".join(out)


def check_lab_filters(s: str, n: int) -> tuple[bool, str]:
    if len(s) != n or any(ch not in _B2I for ch in s):
        return False, f"invalid alphabet or length: {s!r}"
    gm = gc_max_for_n(n)
    gc = sum(1 for ch in s if ch in "GC")
    at = n - gc
    if gc > gm or at > gm:
        return False, f"GC/AT out of range: gc={gc} at={at} max={gm}"
    for motif in ("AAA", "CCC", "GGG", "TTT", "GGC"):
        if motif in s:
            return False, f"banned motif {motif}"
    for i in range(n - 5):
        rc = revcomp(s[i : i + 3])
        for j in range(i + 3, n - 2):
            if s[j : j + 3] == rc:
                return False, f"3bp hairpin {s[i:i+3]}@{i} vs {s[j:j+3]}@{j}"
    return True, "ok"


def free_divergence_and_lev(x: str, y: str) -> tuple[int, int]:
    """Exact prefix-Levenshtein DP returning (d_FREE(x, y), Levenshtein(x, y))."""
    n = len(x)
    if len(y) != n:
        raise ValueError("FREE divergence requires equal-length strings")
    prev = list(range(n + 1))
    min_last_col = prev[n]
    for i in range(1, n + 1):
        xi = x[i - 1]
        curr = [i] + [0] * n
        for j in range(1, n + 1):
            cost = 0 if xi == y[j - 1] else 1
            a = prev[j] + 1
            b = curr[j - 1] + 1
            c = prev[j - 1] + cost
            curr[j] = a if (a <= b and a <= c) else (b if b <= c else c)
        prev = curr
        if prev[n] < min_last_col:
            min_last_col = prev[n]
    d_free = min(min(prev), min_last_col)
    return d_free, prev[n]


def free_sphere_clean_room(codeword: str, radius: int) -> set[int]:
    """Clean-room exact radius-e FREE decode sphere via prefix-alignment recursion."""
    n = len(codeword)
    cw_bits = [_B2I[ch] for ch in codeword]
    sphere: set[int] = set()
    visited: set[tuple[int, int, int, int]] = set()

    def fill_suffix(prefix: int, remaining: int) -> None:
        if remaining == 0:
            sphere.add(prefix)
            return
        shift = 2 * remaining
        base = prefix << shift
        for tail in range(1 << shift):
            sphere.add(base | tail)

    def dfs(pos: int, out_len: int, prefix: int, rem_edits: int) -> None:
        if out_len == n:
            sphere.add(prefix)
            return
        if pos == n:
            fill_suffix(prefix, n - out_len)
            return
        state = (pos, out_len, prefix, rem_edits)
        if state in visited:
            return
        visited.add(state)

        cb = cw_bits[pos]
        dfs(pos + 1, out_len + 1, (prefix << 2) | cb, rem_edits)
        if rem_edits > 0:
            for b in range(4):
                if b != cb:
                    dfs(pos + 1, out_len + 1, (prefix << 2) | b, rem_edits - 1)
            dfs(pos + 1, out_len, prefix, rem_edits - 1)
            for b in range(4):
                dfs(pos, out_len + 1, (prefix << 2) | b, rem_edits - 1)

    dfs(0, 0, 0, radius)
    return sphere


def load_strict_library(path: pathlib.Path, n: int) -> tuple[list[str], list[str]]:
    raw = path.read_bytes()
    errors: list[str] = []
    if b"\r" in raw:
        errors.append("file contains CR (\\r) characters")
    text = raw.decode("ascii")
    if not text or not text.endswith("\n"):
        errors.append("file empty or missing trailing newline")
    lines = text.splitlines()
    for idx, ln in enumerate(lines, 1):
        if ln != ln.strip() or not ln:
            errors.append(f"line {idx}: blank line or stray whitespace")
        elif len(ln) != n or any(ch not in _B2I for ch in ln):
            errors.append(f"line {idx}: invalid length or non-ACGT symbol {ln!r}")
    return lines, errors


def verify_codebook(codes: list[str], n: int, e: int) -> dict[str, Any]:
    errors: list[str] = []
    if not codes:
        return {"passed": False, "count": 0, "n": n, "e": e, "errors": ["empty codebook"]}
    if len(set(codes)) != len(codes):
        errors.append(f"duplicate barcodes: {len(codes) - len(set(codes))}")

    valid_codes: list[str] = []
    for s in codes:
        ok, msg = check_lab_filters(s, n)
        if not ok:
            errors.append(f"filter fail {s}: {msg}")
        else:
            valid_codes.append(s)

    min_fd = 999
    min_lev = 999
    if len(valid_codes) == len(codes):
        if len(codes) <= 650:
            for i in range(len(codes)):
                ci = codes[i]
                for j in range(i + 1, len(codes)):
                    fd, lv = free_divergence_and_lev(ci, codes[j])
                    if fd < min_fd:
                        min_fd = fd
                    if lv < min_lev:
                        min_lev = lv
        else:
            # Exact exhaustive sphere check for all pairs: d_FREE(c1, c2) <= 2*e iff c2 in B_{2e}(c1).
            # Since Levenshtein(x, y) >= d_FREE(x, y) always, 0 hits guarantees both >= 2*e + 1.
            packed_map = {pack_word(c): c for c in codes}
            bad_pairs = 0
            for c in codes:
                pc = pack_word(c)
                sp2 = free_sphere_clean_room(c, 2 * e)
                for w in sp2:
                    if w != pc and w in packed_map:
                        bad_pairs += 1
                        fd, lv = free_divergence_and_lev(c, packed_map[w])
                        if fd < min_fd:
                            min_fd = fd
                        if lv < min_lev:
                            min_lev = lv
                        if bad_pairs <= 3:
                            errors.append(f"close pair {c} vs {packed_map[w]}: d_FREE={fd}")
            if bad_pairs == 0 and len(codes) >= 2:
                # Confirm at least >= 2*e + 1 exactly (and measure exact min on a distance-(2e+1) check if present)
                min_fd = 2 * e + 1
                min_lev = 2 * e + 1

        if len(codes) >= 2 and min_fd < 2 * e + 1:
            errors.append(f"min_free_div={min_fd} < {2 * e + 1}")
        if len(codes) >= 2 and min_lev < 2 * e + 1:
            errors.append(f"min_levenshtein={min_lev} < {2 * e + 1}")

    owner: dict[int, str] = {}
    overlaps = 0
    if len(valid_codes) == len(codes):
        for c in codes:
            sp = free_sphere_clean_room(c, e)
            for w in sp:
                prev = owner.get(w)
                if prev is not None:
                    overlaps += 1
                    if overlaps <= 3:
                        errors.append(f"sphere overlap at {unpack_word(w, n)}: {prev} vs {c}")
                else:
                    owner[w] = c

    return {
        "passed": len(errors) == 0,
        "count": len(codes),
        "n": n,
        "e": e,
        "min_free_div": min_fd,
        "min_levenshtein": min_lev,
        "sphere_union_size": len(owner),
        "overlaps": overlaps,
        "errors": errors,
    }


def run_self_tests() -> dict[str, Any]:
    for w in ["AACAAC", "TTGCGT", "CGTACG"]:
        for r in (1, 2):
            sp = free_sphere_clean_room(w, r)
            bf = {
                pack_word("".join(t))
                for t in itertools.product(BASES, repeat=6)
                if free_divergence_and_lev(w, "".join(t))[0] <= r
            }
            if sp != bf:
                raise RuntimeError(f"Sphere self-test mismatch on {w} r={r}: {len(sp)} != {len(bf)}")

    base9 = [ln for ln in (CANDS / "r1_barcodes9-2.txt").read_text(encoding="ascii").splitlines()]
    base9_e1 = [ln for ln in (CANDS / "r1_barcodes9-1.txt").read_text(encoding="ascii").splitlines()]
    neg_cases = [
        ("T1_duplicate", base9 + [base9[0]], 9, 2, "duplicate barcodes", None),
        ("T2_gc_violation", ["GCGCGCGCG"], 9, 2, "GC/AT out of range", None),
        ("T3_homopolymer", ["AAACGTCGT"], 9, 2, "banned motif AAA", None),
        ("T4_illumina_GGC_only", ["AACGGC"], 6, 2, "banned motif GGC", None),
        ("T5_hairpin_only", ["AACGTT"], 6, 2, "3bp hairpin", None),
        ("T6_invalid_symbol", ["ACGTNX"], 6, 2, "invalid alphabet", None),
        ("T7_semimetric_e2_overlap", ["TTGCGT", "GACAGG"], 6, 2, "sphere overlap", 5),
        ("T8_semimetric_e1_overlap", base9_e1 + ["ACGACTCTA"], 9, 1, "sphere overlap", 3),
    ]
    tamper_results = []
    for name, seqs, nn, ee, expected_substr, expected_min_fd in neg_cases:
        res = verify_codebook(seqs, nn, ee)
        if res["passed"]:
            raise RuntimeError(f"TAMPER ESCAPED: {name}")
        if not any(expected_substr in err for err in res["errors"]):
            raise RuntimeError(f"TAMPER WRONG REASON {name}: expected {expected_substr!r}, got {res['errors']}")
        if expected_min_fd is not None and res["min_free_div"] != expected_min_fd:
            raise RuntimeError(f"{name}: expected min_free_div={expected_min_fd}, got {res['min_free_div']}")
        tamper_results.append(
            {
                "name": name,
                "rejected": True,
                "matched_reason": expected_substr,
                "min_free_div": res["min_free_div"],
                "sample_error": res["errors"][0],
            }
        )
    return {"sphere_dp_crosscheck": "PASS (3 words x r=1,2 over all 4,096 length-6 strings)", "tampers": tamper_results}


def main() -> int:
    ap = argparse.ArgumentParser(description="Clean-room verifier for FREE-divergence DNA barcode libraries")
    ap.add_argument("--compare-dir", type=pathlib.Path, default=None, help="Optional directory containing downloaded Hawkins barcodes{n}-{e}.txt files")
    ap.add_argument("--write-report", type=pathlib.Path, default=None, help="Optional path to write JSON verification report")
    args = ap.parse_args()

    t0 = time.monotonic()
    self_tests = run_self_tests()
    print(f"[PASS] {self_tests['sphere_dp_crosscheck']}")
    print(f"[PASS] Adversarial negative tampers: {len(self_tests['tampers'])}/{len(self_tests['tampers'])} rejected for exact expected reasons")

    pairs = [(6, 2), (7, 2), (8, 2), (9, 2), (10, 2), (6, 1), (7, 1), (8, 1), (9, 1), (10, 1)]
    report: dict[str, Any] = {"self_tests": self_tests, "candidates": {}, "optional_comparison": {}}

    for n, e in pairs:
        cand_p = CANDS / f"r1_barcodes{n}-{e}.txt"
        if not cand_p.exists():
            raise RuntimeError(f"Missing candidate file: {cand_p}")
        codes, fmt_errs = load_strict_library(cand_p, n)
        if fmt_errs:
            raise RuntimeError(f"Strict format error in {cand_p.name}: {fmt_errs}")
        res = verify_codebook(codes, n, e)
        if not res["passed"]:
            raise RuntimeError(f"Candidate FAILED {n}-{e}: {res['errors']}")
        res["sha256"] = hashlib.sha256(cand_p.read_bytes()).hexdigest()
        pub_n = PUBLISHED_HAWKINS_COUNTS[(n, e)]
        delta = res["count"] - pub_n
        pct = 100.0 * delta / pub_n
        res["published_hawkins_count"] = pub_n
        res["delta_vs_published"] = delta
        res["pct_gain_vs_published"] = round(pct, 2)
        report["candidates"][f"{n}-{e}"] = res
        print(
            f"[PASS] n={n:2d} e={e}: count={res['count']:4d} (vs Hawkins PNAS 2018: {pub_n:4d}, {delta:+3d} / {pct:+5.2f}%) "
            f"minFD>={res['min_free_div']} minLev>={res['min_levenshtein']} overlaps={res['overlaps']} union={res['sphere_union_size']}"
        )

        if args.compare_dir is not None:
            if not args.compare_dir.is_dir():
                raise SystemExit(f"ERROR: --compare-dir does not exist or is not a directory: {args.compare_dir}")
            ref_p = args.compare_dir / f"barcodes{n}-{e}.txt"
            if not ref_p.is_file():
                raise SystemExit(f"ERROR: Missing required upstream baseline file in --compare-dir: {ref_p}")
            ref_codes, ref_fmt_errs = load_strict_library(ref_p, n)
            if ref_fmt_errs:
                raise SystemExit(f"ERROR: Strict format error in comparison file {ref_p.name}: {ref_fmt_errs}")
            r_res = verify_codebook(ref_codes, n, e)
            if not r_res["passed"]:
                raise SystemExit(f"ERROR: Comparison file FAILED {ref_p.name}: {r_res['errors']}")
            if r_res["count"] != pub_n:
                raise SystemExit(
                    f"ERROR: Comparison count mismatch for {ref_p.name}: observed {r_res['count']} != cited {pub_n}"
                )
            if res["count"] <= r_res["count"]:
                raise SystemExit(
                    f"ERROR: Candidate {n}-{e} ({res['count']}) does not strictly exceed comparison file ({r_res['count']})"
                )
            r_res["sha256"] = hashlib.sha256(ref_p.read_bytes()).hexdigest()
            report["optional_comparison"][f"{n}-{e}"] = r_res
            print(f"  [COMPARE PASS] {ref_p.name}: observed={r_res['count']} == cited={pub_n} (strictly beaten by {res['count']})")

    if args.compare_dir is not None and len(report["optional_comparison"]) != len(pairs):
        raise SystemExit(f"ERROR: Expected {len(pairs)} comparison files, verified {len(report['optional_comparison'])}")

    report["elapsed_s"] = round(time.monotonic() - t0, 2)
    if args.write_report is not None:
        args.write_report.parent.mkdir(parents=True, exist_ok=True)
        args.write_report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    cmp_note = f" + {len(report['optional_comparison'])}/{len(pairs)} upstream baseline files matched" if args.compare_dir is not None else ""
    print(f"DNA_FREEBARCODES_ALL_PASSED: 10/10 libraries + 8/8 tampers{cmp_note} verified in {report['elapsed_s']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
