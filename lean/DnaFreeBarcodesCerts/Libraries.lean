import DnaFreeBarcodesCerts.Defs

/-!
# Kernel-Certified DNA FREE-Barcode Libraries Beating Hawkins et al. (PNAS 2018)

Generated verbatim from `candidates/r1_barcodes*-*.txt`.
Kernel-certifies all 5 two-error (`e = 2`, `n = 6..10`) and `n = 6, 7` one-error (`e = 1`)
libraries strictly exceeding Hawkins et al. (PNAS 2018) with zero `sorry` and zero `native_decide`.
-/

namespace DnaFreeBarcodesCerts.Libraries

/-- Exact barcode library from `candidates/r1_barcodes6-2.txt` (`3` barcodes vs. Hawkins et al. `2`). -/
def lib_6_2 : List (List Nat) := [
  [1, 0, 0, 1, 1, 0],
  [2, 2, 0, 2, 2, 3],
  [3, 3, 1, 3, 3, 2]
]

/-- Kernel-certified validity + strict improvement over Hawkins et al. (PNAS 2018) for `(n=6, e=2)`. -/
theorem barcodes_6_2_certified :
    IsValidBarcodeLibrary 6 2 lib_6_2 ∧ lib_6_2.length = 3 ∧ lib_6_2.length > 2 := by
  refine ⟨isValidBarcodeLibrary_of_check 6 2 lib_6_2 (by decide), by decide, by decide⟩

/-- Exact barcode library from `candidates/r1_barcodes7-2.txt` (`5` barcodes vs. Hawkins et al. `4`). -/
def lib_7_2 : List (List Nat) := [
  [0, 0, 3, 1, 1, 2, 1],
  [1, 1, 0, 0, 2, 0, 0],
  [1, 1, 3, 3, 1, 3, 3],
  [2, 0, 2, 2, 3, 2, 3],
  [3, 3, 2, 2, 0, 1, 0]
]

/-- Kernel-certified validity + strict improvement over Hawkins et al. (PNAS 2018) for `(n=7, e=2)`. -/
theorem barcodes_7_2_certified :
    IsValidBarcodeLibrary 7 2 lib_7_2 ∧ lib_7_2.length = 5 ∧ lib_7_2.length > 4 := by
  refine ⟨isValidBarcodeLibrary_of_check 7 2 lib_7_2 (by decide), by decide, by decide⟩

/-- Exact barcode library from `candidates/r1_barcodes8-2.txt` (`9` barcodes vs. Hawkins et al. `7`). -/
def lib_8_2 : List (List Nat) := [
  [0, 0, 1, 2, 1, 3, 1, 1],
  [0, 1, 1, 2, 2, 0, 0, 2],
  [1, 0, 0, 3, 0, 0, 1, 1],
  [1, 1, 0, 3, 3, 2, 3, 2],
  [2, 0, 2, 0, 0, 3, 2, 2],
  [2, 3, 3, 0, 3, 3, 1, 1],
  [3, 2, 1, 1, 0, 1, 0, 1],
  [3, 2, 2, 3, 1, 2, 2, 3],
  [3, 3, 0, 0, 2, 0, 2, 2]
]

/-- Kernel-certified validity + strict improvement over Hawkins et al. (PNAS 2018) for `(n=8, e=2)`. -/
theorem barcodes_8_2_certified :
    IsValidBarcodeLibrary 8 2 lib_8_2 ∧ lib_8_2.length = 9 ∧ lib_8_2.length > 7 := by
  refine ⟨isValidBarcodeLibrary_of_check 8 2 lib_8_2 (by decide), by decide, by decide⟩

/-- Exact barcode library from `candidates/r1_barcodes9-2.txt` (`16` barcodes vs. Hawkins et al. `12`). -/
def lib_9_2 : List (List Nat) := [
  [0, 2, 2, 3, 1, 1, 0, 1, 3],
  [0, 3, 0, 3, 3, 1, 1, 2, 2],
  [0, 3, 2, 1, 0, 2, 0, 2, 0],
  [1, 0, 1, 0, 1, 2, 2, 0, 0],
  [1, 0, 3, 1, 2, 1, 1, 3, 3],
  [1, 1, 3, 1, 0, 3, 1, 0, 0],
  [1, 1, 3, 3, 2, 3, 2, 3, 2],
  [1, 2, 2, 0, 2, 2, 3, 3, 0],
  [2, 1, 1, 0, 0, 1, 1, 3, 3],
  [2, 1, 2, 1, 2, 3, 0, 3, 3],
  [2, 2, 0, 0, 1, 0, 0, 2, 0],
  [2, 2, 3, 3, 2, 2, 0, 0, 3],
  [2, 3, 3, 1, 3, 3, 0, 2, 1],
  [3, 2, 0, 1, 1, 3, 2, 3, 3],
  [3, 3, 0, 0, 1, 1, 0, 1, 1],
  [3, 3, 0, 0, 2, 2, 3, 2, 2]
]

/-- Kernel-certified validity + strict improvement over Hawkins et al. (PNAS 2018) for `(n=9, e=2)`. -/
theorem barcodes_9_2_certified :
    IsValidBarcodeLibrary 9 2 lib_9_2 ∧ lib_9_2.length = 16 ∧ lib_9_2.length > 12 := by
  refine ⟨isValidBarcodeLibrary_of_check 9 2 lib_9_2 (by decide), by decide, by decide⟩

/-- Exact barcode library from `candidates/r1_barcodes10-2.txt` (`35` barcodes vs. Hawkins et al. `31`). -/
def lib_10_2 : List (List Nat) := [
  [0, 0, 1, 3, 3, 2, 0, 0, 1, 1],
  [0, 0, 2, 1, 0, 0, 2, 1, 2, 2],
  [0, 0, 3, 0, 2, 3, 3, 2, 1, 2],
  [0, 1, 1, 0, 0, 3, 1, 3, 1, 1],
  [0, 1, 1, 2, 1, 1, 0, 2, 3, 0],
  [0, 1, 2, 3, 2, 2, 3, 1, 0, 0],
  [0, 2, 0, 3, 0, 1, 1, 0, 0, 1],
  [0, 3, 2, 1, 2, 2, 0, 1, 1, 3],
  [0, 3, 3, 1, 1, 3, 0, 2, 0, 2],
  [1, 0, 1, 0, 1, 1, 2, 1, 0, 3],
  [1, 1, 0, 0, 3, 0, 0, 2, 0, 2],
  [1, 1, 2, 2, 0, 0, 1, 0, 1, 3],
  [1, 1, 3, 1, 3, 3, 0, 3, 3, 1],
  [1, 2, 1, 2, 3, 3, 0, 2, 1, 3],
  [1, 3, 0, 1, 2, 0, 0, 2, 3, 3],
  [1, 3, 0, 3, 2, 1, 1, 3, 1, 3],
  [2, 0, 0, 2, 2, 3, 1, 3, 1, 0],
  [2, 0, 2, 0, 2, 2, 0, 2, 0, 0],
  [2, 1, 1, 0, 3, 2, 3, 2, 3, 3],
  [2, 1, 1, 3, 1, 0, 1, 0, 0, 1],
  [2, 2, 0, 0, 3, 3, 0, 3, 2, 2],
  [2, 2, 3, 1, 2, 3, 1, 1, 3, 3],
  [2, 2, 3, 3, 2, 0, 1, 0, 2, 2],
  [2, 3, 3, 0, 0, 3, 0, 1, 1, 2],
  [3, 1, 0, 0, 2, 0, 1, 0, 3, 1],
  [3, 1, 0, 2, 2, 3, 2, 2, 0, 0],
  [3, 2, 0, 2, 3, 0, 3, 3, 1, 2],
  [3, 2, 1, 3, 1, 1, 2, 2, 3, 3],
  [3, 2, 3, 0, 0, 1, 3, 2, 0, 2],
  [3, 3, 1, 0, 1, 3, 3, 1, 3, 2],
  [3, 3, 1, 3, 2, 1, 0, 0, 3, 2],
  [3, 3, 2, 0, 2, 1, 2, 1, 2, 3],
  [3, 3, 2, 2, 0, 3, 0, 0, 2, 2],
  [3, 3, 2, 3, 3, 1, 1, 0, 1, 1],
  [3, 3, 2, 3, 3, 2, 3, 3, 2, 2]
]

/-- Kernel-certified validity + strict improvement over Hawkins et al. (PNAS 2018) for `(n=10, e=2)`. -/
theorem barcodes_10_2_certified :
    IsValidBarcodeLibrary 10 2 lib_10_2 ∧ lib_10_2.length = 35 ∧ lib_10_2.length > 31 := by
  refine ⟨isValidBarcodeLibrary_of_check 10 2 lib_10_2 (by decide), by decide, by decide⟩

/-- Exact barcode library from `candidates/r1_barcodes6-1.txt` (`33` barcodes vs. Hawkins et al. `27`). -/
def lib_6_1 : List (List Nat) := [
  [0, 0, 2, 0, 2, 0],
  [0, 0, 3, 3, 2, 1],
  [0, 1, 2, 3, 2, 2],
  [0, 1, 3, 0, 3, 1],
  [0, 2, 0, 1, 1, 0],
  [0, 2, 2, 3, 0, 0],
  [0, 3, 1, 0, 2, 2],
  [0, 3, 1, 1, 3, 3],
  [1, 0, 0, 3, 0, 1],
  [1, 0, 3, 2, 3, 3],
  [1, 1, 0, 1, 3, 3],
  [1, 1, 0, 2, 0, 0],
  [1, 1, 3, 1, 1, 0],
  [1, 2, 2, 0, 1, 0],
  [1, 2, 3, 1, 3, 2],
  [1, 3, 2, 1, 2, 3],
  [1, 3, 3, 0, 0, 1],
  [2, 0, 0, 1, 2, 2],
  [2, 0, 2, 1, 3, 3],
  [2, 0, 3, 2, 0, 0],
  [2, 1, 1, 2, 3, 3],
  [2, 1, 2, 1, 0, 0],
  [2, 1, 3, 0, 2, 2],
  [2, 2, 3, 2, 3, 1],
  [2, 3, 0, 3, 3, 1],
  [2, 3, 1, 0, 1, 1],
  [3, 0, 0, 2, 3, 1],
  [3, 0, 1, 0, 0, 1],
  [3, 1, 2, 0, 3, 3],
  [3, 2, 2, 0, 2, 2],
  [3, 3, 0, 3, 2, 2],
  [3, 3, 1, 1, 2, 1],
  [3, 3, 2, 3, 0, 1]
]

/-- Kernel-certified validity + strict improvement over Hawkins et al. (PNAS 2018) for `(n=6, e=1)`. -/
theorem barcodes_6_1_certified :
    IsValidBarcodeLibrary 6 1 lib_6_1 ∧ lib_6_1.length = 33 ∧ lib_6_1.length > 27 := by
  refine ⟨isValidBarcodeLibrary_of_check 6 1 lib_6_1 (by decide), by decide, by decide⟩

/-- Exact barcode library from `candidates/r1_barcodes7-1.txt` (`78` barcodes vs. Hawkins et al. `67`). -/
def lib_7_1 : List (List Nat) := [
  [0, 0, 1, 1, 2, 0, 0],
  [0, 0, 1, 1, 3, 3, 1],
  [0, 0, 2, 0, 2, 0, 2],
  [0, 0, 2, 1, 0, 1, 1],
  [0, 0, 2, 3, 2, 1, 3],
  [0, 0, 3, 0, 1, 2, 1],
  [0, 1, 0, 0, 3, 2, 2],
  [0, 1, 0, 2, 1, 2, 3],
  [0, 1, 1, 0, 1, 3, 0],
  [0, 1, 2, 2, 0, 1, 0],
  [0, 1, 3, 0, 3, 1, 1],
  [0, 1, 3, 1, 0, 2, 2],
  [0, 1, 3, 3, 2, 3, 2],
  [0, 2, 0, 0, 1, 3, 1],
  [0, 2, 1, 0, 2, 3, 3],
  [0, 2, 1, 2, 1, 0, 3],
  [0, 2, 2, 3, 0, 0, 2],
  [0, 2, 3, 3, 1, 2, 0],
  [0, 3, 1, 1, 3, 2, 2],
  [0, 3, 1, 2, 3, 1, 1],
  [0, 3, 2, 0, 2, 1, 1],
  [0, 3, 2, 2, 3, 3, 2],
  [1, 0, 0, 3, 1, 3, 2],
  [1, 0, 1, 1, 3, 0, 2],
  [1, 0, 2, 2, 0, 3, 2],
  [1, 0, 2, 3, 1, 1, 0],
  [1, 0, 3, 0, 0, 1, 1],
  [1, 1, 0, 0, 1, 2, 0],
  [1, 1, 0, 3, 2, 3, 3],
  [1, 1, 2, 0, 3, 1, 0],
  [1, 1, 3, 1, 1, 3, 3],
  [1, 1, 3, 3, 2, 1, 0],
  [1, 2, 0, 0, 2, 3, 0],
  [1, 2, 1, 3, 0, 3, 3],
  [1, 2, 2, 3, 3, 1, 3],
  [1, 2, 3, 3, 2, 2, 3],
  [1, 3, 1, 0, 1, 0, 0],
  [1, 3, 2, 2, 0, 0, 1],
  [1, 3, 3, 0, 1, 3, 1],
  [2, 0, 0, 1, 0, 0, 1],
  [2, 0, 1, 2, 0, 3, 3],
  [2, 0, 2, 0, 1, 2, 3],
  [2, 0, 3, 2, 3, 2, 2],
  [2, 0, 3, 3, 1, 0, 1],
  [2, 1, 0, 1, 0, 2, 3],
  [2, 1, 1, 3, 3, 0, 3],
  [2, 1, 2, 3, 2, 0, 0],
  [2, 2, 0, 0, 3, 3, 2],
  [2, 2, 0, 2, 2, 0, 0],
  [2, 2, 0, 3, 0, 1, 1],
  [2, 2, 3, 1, 0, 3, 2],
  [2, 2, 3, 2, 3, 3, 0],
  [2, 3, 0, 0, 3, 1, 1],
  [2, 3, 0, 2, 1, 3, 3],
  [2, 3, 0, 3, 0, 2, 2],
  [2, 3, 1, 3, 1, 3, 1],
  [2, 3, 2, 1, 1, 0, 0],
  [2, 3, 2, 2, 0, 2, 3],
  [3, 0, 0, 1, 0, 2, 2],
  [3, 0, 1, 1, 2, 3, 2],
  [3, 0, 2, 2, 3, 1, 3],
  [3, 0, 3, 3, 2, 1, 1],
  [3, 1, 0, 0, 2, 1, 1],
  [3, 1, 0, 1, 3, 3, 1],
  [3, 1, 1, 2, 1, 0, 0],
  [3, 1, 2, 2, 3, 0, 2],
  [3, 1, 3, 0, 1, 2, 2],
  [3, 2, 0, 3, 1, 2, 2],
  [3, 2, 1, 0, 2, 0, 0],
  [3, 2, 1, 3, 2, 3, 1],
  [3, 2, 3, 1, 0, 1, 1],
  [3, 3, 0, 2, 0, 1, 1],
  [3, 3, 0, 2, 3, 2, 2],
  [3, 3, 1, 1, 0, 3, 1],
  [3, 3, 1, 3, 2, 0, 2],
  [3, 3, 2, 0, 0, 2, 2],
  [3, 3, 2, 1, 2, 1, 3],
  [3, 3, 2, 3, 3, 1, 1]
]

set_option maxHeartbeats 4000000 in
/-- Kernel-certified validity + strict improvement over Hawkins et al. (PNAS 2018) for `(n=7, e=1)`. -/
theorem barcodes_7_1_certified :
    IsValidBarcodeLibrary 7 1 lib_7_1 ∧ lib_7_1.length = 78 ∧ lib_7_1.length > 67 := by
  refine ⟨isValidBarcodeLibrary_of_check 7 1 lib_7_1 (by decide), by decide, by decide⟩

end DnaFreeBarcodesCerts.Libraries
