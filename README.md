# Lab-Constrained FREE-Divergence DNA Barcode Libraries (`dna-freebarcodes-certs`)

[![Zenodo DOI](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.24596441-blue.svg)](https://doi.org/10.5281/zenodo.24596441)

Ten independently verified DNA barcode libraries matching **100% of the biochemical filters and exact disjoint radius-$`e`$ FREE decode-sphere specification** of Hawkins, Jones, Finkelstein & Press (*PNAS* 2018, [`doi:10.1073/pnas.1802640115`](https://doi.org/10.1073/pnas.1802640115); PubMed fallback: [`PMID:29925596`](https://pubmed.ncbi.nlm.nih.gov/29925596/)), shipped alongside a zero-dependency, clean-room standalone Python verifier.

## Verified Results Across All Ten $(n, e)$ Parameter Pairs (`10 of 10` Strict Gains)

Every candidate library below obeys all four Hawkins et al. biochemical filters (`GC/AT <= gc_max(n)`, no `AAA`/`CCC`/`GGG`/`TTT` homopolymers, no `GGC` Illumina error motif, no non-overlapping 3-bp reverse-complement hairpins), satisfies pairwise `min d_FREE >= 2e + 1` and `min Levenshtein >= 2e + 1`, and has **0 decode-sphere overlaps across all $4^n$ length-$`n`$ DNA strings** (up to all $4^{10} = 1{,}048{,}576$ strings at $n=10$).

| Length $n$ | Errors $e$ | `gc_max` | Valid Universe | Hawkins et al. (*PNAS* 2018) | **This Release** | Gain | Min $d_{\text{FREE}}$ | Sphere Union | Overlaps | File |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 6 | 2 | 4 | 2,586 | 2 | **3** | **+1 (+50.0%)** | 5 | 1,510 | 0 | `candidates/r1_barcodes6-2.txt` |
| 7 | 2 | 4 | 6,964 | 4 | **5** | **+1 (+25.0%)** | 5 | 3,895 | 0 | `candidates/r1_barcodes7-2.txt` |
| 8 | 2 | 5 | 31,248 | 7 | **9** | **+2 (+28.6%)** | 5 | 10,457 | 0 | `candidates/r1_barcodes8-2.txt` |
| 9 | 2 | 5 | 80,462 | 12 | **16** | **+4 (+33.3%)** | 5 | 25,911 | 0 | `candidates/r1_barcodes9-2.txt` |
| 10 | 2 | 6 | 360,994 | 31 | **35** | **+4 (+12.9%)** | 5 | 77,399 | 0 | `candidates/r1_barcodes10-2.txt` |
| 6 | 1 | 4 | 2,586 | 27 | **33** | **+6 (+22.2%)** | 3 | 1,509 | 0 | `candidates/r1_barcodes6-1.txt` |
| 7 | 1 | 4 | 6,964 | 67 | **78** | **+11 (+16.4%)** | 3 | 4,302 | 0 | `candidates/r1_barcodes7-1.txt` |
| 8 | 1 | 5 | 31,248 | 213 | **236** | **+23 (+10.8%)** | 3 | 15,245 | 0 | `candidates/r1_barcodes8-1.txt` |
| 9 | 1 | 5 | 80,462 | 554 | **596** | **+42 (+7.6%)** | 3 | 43,651 | 0 | `candidates/r1_barcodes9-1.txt` |
| 10 | 1 | 6 | 360,994 | 1,903 | **1,968** | **+65 (+3.4%)** | 3 | 165,431 | 0 | `candidates/r1_barcodes10-1.txt` |

No claim of global optimality is made; each library is a constructive valid codebook under the matched Hawkins et al. (*PNAS* 2018) specification.

## Lean 4 Kernel Verification (`v1.1.0`, Zero Mathlib)

The standalone pure Lean 4 (`v4.33.1`, `Init` only — zero Mathlib, zero `sorry`, zero `native_decide`, standard axioms only) package in [`lean/`](lean/) formally proves:
- `edit_spheres_disjoint`: universal radius-`e` standard Levenshtein edit-sphere disjointness whenever pairwise Levenshtein distance is at least `2e + 1`;
- `isValidBarcodeLibrary_of_check`: exact soundness of the four Hawkins et al. (*PNAS* 2018) biochemical filters plus exact prefix-Levenshtein `d_FREE >= 2e + 1` and `levDist >= 2e + 1` DP checks;
- Kernel-certified validity (all four biochemical filters + pairwise `d_FREE >= 2e + 1` and `levDist >= 2e + 1`) and cardinality gains over Hawkins et al. for 7 libraries: all five `e = 2` libraries `(6,2)` (`3 > 2`), `(7,2)` (`5 > 4`), `(8,2)` (`9 > 7`), `(9,2)` (`16 > 12`), `(10,2)` (`35 > 31`), plus `(6,1)` (`33 > 27`) and `(7,1)` (`78 > 67`).
- **Scope boundary:** Because FREE divergence is a semimetric, pairwise `d_FREE >= 2e + 1` does not by itself imply FREE decode-sphere disjointness (see tamper test T7 `TTGCGT`/`GACAGG` in `verify_all.py`). Exhaustive FREE decode-sphere disjointness across all `4^n` DNA strings — and verification of the larger `(8,1)`, `(9,1)`, and `(10,1)` libraries — are certified by `verify_all.py`.

```bash
cd lean
lake build
lake env lean AxiomAudit.lean
```

Full axiom output across all 9 audited theorems is recorded in [`lean/AXIOM_AUDIT.txt`](lean/AXIOM_AUDIT.txt).

## Quick Standalone Verification (Python `3.10+`, ~6 seconds, zero dependencies)

```bash
# On macOS use: shasum -a 256 -c SHA256SUMS
sha256sum -c SHA256SUMS
python3 verify_all.py
```

`verify_all.py` is authored cleanly from the published mathematical definition of FREE divergence ($d_{\mathrm{FREE}}(x,y) = \min(\min_j D(n,j), \min_i D(i,n))$) and prefix-alignment radius-$`e`$ sphere enumeration, cross-checked against brute-force DP over all $4^6 = 4{,}096$ length-6 words plus 8 exact-reason adversarial tamper tests (including semimetric sphere-overlap pairs at both $e=1$ and $e=2$ where $d_{\mathrm{FREE}} = 2e+1$ yet decode spheres still collide).

To compare directly against all 10 locally downloaded `hawkjo/freebarcodes` baseline files (`barcodes6-1.txt` .. `barcodes10-2.txt`, not redistributed here out of respect for the upstream repository's custom `LICENSE.pdf`; `--compare-dir` fails closed unless all 10 files exist, pass verification, and match the cited counts):

```bash
python3 verify_all.py --compare-dir /path/to/freebarcodes/barcodes
```

## Paper, Archive & Methodology Disclosure
- Technical report: `paper/main.pdf`.
- Permanent Zenodo archive: [`10.5281/zenodo.24596441`](https://doi.org/10.5281/zenodo.24596441).
- Methodology: Candidate search heuristics and verifiers were developed in a verifier-gated multi-model research workflow (not peer-reviewed); every library is exhaustively checked over all $4^n$ strings by the shipped clean-room `verify_all.py` and was cross-checked internally against a separate exhaustive reference implementation.

## Licenses & Contact
- Code (`verify_all.py`): **MIT License** (`LICENSE`).
- Barcode libraries (`candidates/*.txt`) and report (`paper/main.pdf`): **CC-BY-4.0** (`LICENSE-DATA`).
- Contact: Christopher Hamilton (`christopherhamiltonresearch@gmail.com`).
