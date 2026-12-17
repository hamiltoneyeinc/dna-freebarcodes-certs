# Larger Lab-Constrained FREE-Divergence DNA Barcode Libraries via Disjoint-Sphere Local Search and Exhaustive Independent Verification

**Author:** Christopher Hamilton (Independent Researcher, ORCID [0009-0007-5367-8615](https://orcid.org/0009-0007-5367-8615))  
**Contact:** `christopherhamiltonresearch@gmail.com`  
**Zenodo DOI (`v1.2.0`):** [`10.5281/zenodo.25334771`](https://doi.org/10.5281/zenodo.25334771) (Concept DOI: [`10.5281/zenodo.24596441`](https://doi.org/10.5281/zenodo.24596441); previous `v1.1.0`: [`10.5281/zenodo.24755039`](https://doi.org/10.5281/zenodo.24755039))  
**Preprint PDF (10 pages, v1.2.0):** [`paper/main.pdf`](paper/main.pdf) (SHA-256 `16e1e0ed2b46de96e15d4eb7200cf6dcf7ec4079db65dba8ecfa53c42dc4f2a5`; [LaTeX source](paper/main.tex), [bibliography](paper/references.bib), [figure script](paper/make_figures.py))

## Abstract

DNA barcodes that label samples in a sequencing run must survive substitutions, insertions and deletions, and they must avoid sequences that are hard to synthesize or read. Hawkins et al. (2018) addressed both needs with FREE divergence, four biochemical filters and barcode libraries built by a greedy scan in alphabetical order. This paper gives larger libraries under the same specification. For every barcode length from 6 to 10 and for correction of one or two errors, local search finds more barcodes than the published library contains. The gain is 12.9% to 50.0% for two errors, with 35 instead of 31 barcodes at length 10. It is 3.4% to 22.2% for one error, with 1,968 instead of 1,903 barcodes at length 10. FREE divergence violates the triangle inequality, so a large pairwise distance does not guarantee unique decoding. Each library is therefore checked by enumeration of every decode sphere: no word lies in two spheres, and no barcode breaks a filter. The verifier is one Python program without dependencies. A Lean 4 package also proves the filters and the pairwise distances for seven of the ten libraries, but not the disjointness of FREE spheres. The library sizes are lower bounds on the maximum. No optimality is claimed, and no sequencing experiment was run.

## Verified Results Across All Ten $(n, e)$ Parameter Pairs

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

Total barcodes: **2,979** vs. **2,820** published (`+159`). No claim of global optimality is made; no sequencing experiment was run.

## Lean 4 Kernel Verification (Zero Mathlib)

The standalone pure Lean 4 (`v4.33.1`, `Init` only, zero Mathlib, zero `sorry`, zero `native_decide`, standard axioms only; **9 audited theorems** recorded in [`lean/AXIOM_AUDIT.txt`](lean/AXIOM_AUDIT.txt)) package in [`lean/`](lean/) proves:
- `isValidBarcodeLibrary_of_check` (`propext`, `Quot.sound`): exact soundness of the four biochemical filters and pairwise `d_FREE >= 2e + 1` and `d_Lev >= 2e + 1` checks;
- `edit_spheres_disjoint` (`propext`, `Classical.choice`, `Quot.sound`): general edit-sphere disjointness for an inductive edit relation (not linked to the executable distance check);
- `barcodes_6_2_certified` .. `barcodes_10_2_certified`, `barcodes_6_1_certified`, `barcodes_7_1_certified` (`propext`, `Quot.sound`): kernel validity of the four filters and pairwise distances plus cardinality gains over Hawkins et al. for 7 of 10 libraries.
- **Scope boundary:** FREE decode-sphere disjointness across all $4^n$ strings (and verification of `(8,1)`, `(9,1)`, `(10,1)`) rests on `verify_all.py` (cross-checked independently by `paper/make_figures.py`).

```bash
cd lean
lake build
lake env lean AxiomAudit.lean
```

## Quick Standalone Verification & Paper Rebuild

```bash
sha256sum -c --strict SHA256SUMS
python3 verify_all.py
python3 paper/make_figures.py
(cd paper && export SOURCE_DATE_EPOCH=1797465600 && pdflatex main && bibtex main && pdflatex main && pdflatex main)
```

To compare against locally downloaded `hawkjo/freebarcodes` baseline files (not redistributed here), note that the upstream files lack a trailing newline required by `verify_all.py`; append a trailing newline to a working copy first:

```bash
mkdir baseline && cp /path/to/freebarcodes/barcodes/*.txt baseline/
for f in baseline/*.txt; do [ -z "$(tail -c1 "$f")" ] || echo >> "$f"; done
python3 verify_all.py --compare-dir baseline
```

## Release History

- **v1.2.0** (2026-12-17, `10.5281/zenodo.25334771`): Upgrades `paper/main.pdf` to Rule 18 house style (10 pages, two pure vector figures via `paper/make_figures.py`), documents all 9 audited Lean 4 theorems, and records all 10 forensic disclosures in Table 7 while preserving all v1.1.0 barcode libraries, verifier, and Lean files byte-for-byte.
- **v1.1.0** (2026-11-30, `10.5281/zenodo.24755039`): Added standalone zero-Mathlib Lean 4 package (`lean/DnaFreeBarcodesCerts`).
- **v1.0.1** (2026-11-27, `10.5281/zenodo.24598974`): Maintenance release.
- **v1.0.0** (2026-11-27, `10.5281/zenodo.24596442`): Initial release of 10 barcode libraries and verifier.

## Licenses & Contact

- **Verifier, Lean 4 package, and figure script (`verify_all.py`, `lean/`, `paper/make_figures.py`):** MIT License ([LICENSE](LICENSE)).
- **Barcode libraries, tables, and manuscript (`candidates/`, `paper/main.pdf`):** CC-BY-4.0 ([LICENSE-DATA](LICENSE-DATA)).
- **Contact:** Christopher Hamilton (`christopherhamiltonresearch@gmail.com`).

## Citation (BibTeX)

```bibtex
@software{hamilton2026freebarcodes,
  author  = {Hamilton, Christopher},
  title   = {Larger Lab-Constrained FREE-Divergence DNA Barcode Libraries via Disjoint-Sphere Local Search and Exhaustive Independent Verification},
  year    = {2026},
  version = {1.2.0},
  doi     = {10.5281/zenodo.25334771},
  url     = {https://github.com/hamiltoneyeinc/dna-freebarcodes-certs}
}
```
