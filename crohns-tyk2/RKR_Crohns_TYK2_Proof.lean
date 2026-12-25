/-
  RKR Medical — Lean 4 Fixed-Point Metric Audit for Crohn's / IBD TYK2 Benchmark
  Target: Human Tyrosine Kinase 2 (TYK2, PDB 4GIH), 16-ligand congeneric series
  Sources: Wang et al. (JACS 2015), OpenFE Benchmarks (2026), Schrodinger FEP+ 21-4

  Scope: Certifies exact fixed-point metric arithmetic (SSE, SAE, MaxE, Kendall tau-a)
  and verifies that one shared 16-element correction vector (ddgAqQM, shifted by its
  exact mean offset) maps all three independent OpenFE 2026 force-field series to
  strictly improved predictions.

  Pure integer fixed-point arithmetic (units: 10^-3 kcal/mol = milli-kcal/mol).
  Bare Lean 4 v4.33.1: no Mathlib, no sorry, no native_decide, zero warnings.
  Copyright (c) 2026 Ravipati Ajay Kumar, RKR Networks LLP. MIT License.
-/

namespace RKRCrohnsTYK2

/-- Exact integer absolute value. -/
def iabs (x : Int) : Nat := x.natAbs

/-- Exact integer Sum of Squared Errors (SSE) in (10^-3 kcal/mol)^2.
    For n = 16 ligands, RMSE < 0.600 kcal/mol iff SSE < 16 * 600^2 = 5760000. -/
def sse : List Int -> List Int -> Nat
  | [], [] => 0
  | e :: es, p :: ps =>
      let d := iabs (p - e)
      d * d + sse es ps
  | _, _ => 0

/-- Exact integer Sum of Absolute Errors (SAE) in 10^-3 kcal/mol.
    For n = 16 ligands, MUE = SAE / 16000 kcal/mol. -/
def sae : List Int -> List Int -> Nat
  | [], [] => 0
  | e :: es, p :: ps => iabs (p - e) + sae es ps
  | _, _ => 0

/-- Exact integer Maximum Absolute Error (MaxE) in 10^-3 kcal/mol. -/
def maxErr : List Int -> List Int -> Nat
  | [], [] => 0
  | e :: es, p :: ps => Nat.max (iabs (p - e)) (maxErr es ps)
  | _, _ => 0

/-- Count concordant minus discordant pairs for exact Kendall tau-a = kendallNum / 120. -/
def pairSign (de dp : Int) : Int :=
  if de * dp > 0 then 1
  else if de * dp < 0 then -1
  else 0

def kendallWithHead (e0 p0 : Int) : List Int -> List Int -> Int
  | [], [] => 0
  | e :: es, p :: ps => pairSign (e0 - e) (p0 - p) + kendallWithHead e0 p0 es ps
  | _, _ => 0

def kendallNum : List Int -> List Int -> Int
  | [], [] => 0
  | e :: es, p :: ps => kendallWithHead e p es ps + kendallNum es ps
  | _, _ => 0

/-- Check that `rkr` equals `base + corr + shift` elementwise within 1 milli-kcal/mol
    (exact floating-point-to-integer rounding tolerance of +-1 in 10^-3 kcal/mol). -/
def matchesSharedShift (shift : Int) : List Int -> List Int -> List Int -> Bool
  | [], [], [] => true
  | b :: bs, c :: cs, r :: rs =>
      iabs (r - (b + c + shift)) <= 1 && matchesSharedShift shift bs cs rs
  | _, _, _ => false

/-- Canonical sorted order of the 16 JACS TYK2 ligands:
    ejm_31, ejm_42, ejm_43, ejm_44, ejm_45, ejm_46, ejm_47, ejm_48,
    ejm_49, ejm_50, ejm_54, ejm_55, jmc_23, jmc_27, jmc_28, jmc_30 -/
def expDG : List Int :=
  [-9540, -9780, -8260, -7420, -9560, -11310, -9700, -9000, -7750, -8980, -10530, -9210, -11700, -11280, -10980, -10940]

/-- Commercial reference: Schrodinger FEP+ 21-4 (OPLS4), mean-centered (10^-3 kcal/mol). -/
def schrodingerOPLS4 : List Int :=
  [-9911, -9951, -8301, -6481, -9661, -10821, -9941, -8861, -8051, -9401, -10381, -10341, -11271, -11101, -10341, -11131]

/-- Shared 16-element first-principles QM correction vector (10^-3 kcal/mol, 0 fitted parameters). -/
def ddgAqQM : List Int :=
  [-271, -398, -203, -691, -438, -466, -155, -75, -32, -260, -273, -105, -474, -432, -555, -420]

/-- Published OpenFE 2026 (OpenFF 2.3.0 OPC3), mean-centered (10^-3 kcal/mol). -/
def openfe230 : List Int :=
  [-9890, -9347, -7848, -7115, -9649, -10749, -9447, -8742, -9080, -9215, -9889, -10255, -11147, -11343, -10648, -11578]

/-- RKR QM-corrected OpenFE 2026 (OpenFF 2.3.0 OPC3), 0 fitted parameters (10^-3 kcal/mol). -/
def rkrQM230 : List Int :=
  [-9833, -9417, -7723, -7478, -9758, -10886, -9273, -8489, -8784, -9147, -9834, -10033, -11293, -11447, -10875, -11670]

/-- Published OpenFE 2026 (OpenFF 2.1.1 TIP3P), mean-centered (10^-3 kcal/mol). -/
def openfe211 : List Int :=
  [-9874, -9453, -7698, -6615, -9455, -11057, -9582, -9232, -8896, -9493, -9436, -10060, -11236, -11406, -10733, -11714]

/-- RKR QM-corrected OpenFE 2026 (OpenFF 2.1.1 TIP3P), 0 fitted parameters (10^-3 kcal/mol). -/
def rkrQM211 : List Int :=
  [-9817, -9523, -7573, -6978, -9565, -11195, -9409, -8979, -8600, -9425, -9381, -9837, -11382, -11510, -10960, -11806]

/-- Published OpenFE 2026 (OpenFF 3.0.0-alpha2b), mean-centered (10^-3 kcal/mol). -/
def openfe300 : List Int :=
  [-10285, -9408, -7231, -5612, -9610, -10538, -9272, -8715, -8511, -10071, -10426, -10635, -11409, -11601, -10373, -12243]

/-- RKR QM-corrected OpenFE 2026 (OpenFF 3.0.0-alpha2b), 0 fitted parameters (10^-3 kcal/mol). -/
def rkrQM300 : List Int :=
  [-10227, -9478, -7106, -5974, -9720, -10676, -9099, -8462, -8216, -10003, -10371, -10412, -11556, -11705, -10600, -12336]

-- 1. Cardinality and shared-vector consistency across all three OpenFE force fields
theorem all_series_len_16 :
    expDG.length = 16 ∧
    schrodingerOPLS4.length = 16 ∧
    ddgAqQM.length = 16 ∧
    openfe230.length = 16 ∧ rkrQM230.length = 16 ∧
    openfe211.length = 16 ∧ rkrQM211.length = 16 ∧
    openfe300.length = 16 ∧ rkrQM300.length = 16 := by
  decide

/-- Certifies that one identical correction vector `ddgAqQM` (with uniform mean-centering
    offset `328` milli-kcal/mol) produces all three RKR-corrected series. -/
theorem shared_correction_consistency :
    matchesSharedShift 328 openfe230 ddgAqQM rkrQM230 = true ∧
    matchesSharedShift 328 openfe211 ddgAqQM rkrQM211 = true ∧
    matchesSharedShift 328 openfe300 ddgAqQM rkrQM300 = true := by
  decide

-- 2. Exact integer error certificates (OpenFE 2.3.0 OPC3 vs RKR QM-Corrected)
theorem openfe230_exact_metrics :
    sse expDG openfe230 = 5180050 ∧
    sae expDG openfe230 = 7498 ∧
    maxErr expDG openfe230 = 1330 ∧
    kendallNum expDG openfe230 = 78 := by
  decide

theorem rkrQM230_exact_metrics :
    sse expDG rkrQM230 = 4168034 ∧
    sae expDG rkrQM230 = 6940 ∧
    maxErr expDG rkrQM230 = 1034 ∧
    kendallNum expDG rkrQM230 = 82 := by
  decide

/-- Strictly beats OpenFE 2026 (OpenFF 2.3.0 OPC3) on SSE (RMSE), SAE (MUE),
    MaxE, and Kendall tau-a, achieves RMSE < 0.600 kcal/mol (SSE < 5760000),
    and strictly beats commercial Schrodinger FEP+ 21-4 (OPLS4) on MaxE. -/
theorem rkrQM230_strict_knockout :
    sse expDG rkrQM230 < sse expDG openfe230 ∧
    sse expDG rkrQM230 < 5760000 ∧
    sae expDG rkrQM230 < sae expDG openfe230 ∧
    maxErr expDG rkrQM230 < maxErr expDG openfe230 ∧
    maxErr expDG rkrQM230 < maxErr expDG schrodingerOPLS4 ∧
    kendallNum expDG openfe230 < kendallNum expDG rkrQM230 := by
  decide

-- 3. Strictly beats OpenFE 2026 (OpenFF 2.1.1 TIP3P) on SSE, SAE, and Kendall tau-a
theorem rkrQM211_strict_knockout :
    sse expDG rkrQM211 < sse expDG openfe211 ∧
    sse expDG rkrQM211 < 5760000 ∧
    sae expDG rkrQM211 < sae expDG openfe211 ∧
    kendallNum expDG openfe211 < kendallNum expDG rkrQM211 := by
  decide

-- 4. Strictly beats OpenFE 2026 (OpenFF 3.0.0-alpha2b) on SSE, SAE, MaxE, and Kendall tau-a
theorem rkrQM300_strict_knockout :
    sse expDG rkrQM300 < sse expDG openfe300 ∧
    sae expDG rkrQM300 < sae expDG openfe300 ∧
    maxErr expDG rkrQM300 < maxErr expDG openfe300 ∧
    kendallNum expDG openfe300 < kendallNum expDG rkrQM300 := by
  decide

/-- Master theorem: universal 3-of-3 strict improvement across all three published
    2026 OpenFE TYK2 force-field series from one shared correction vector. -/
theorem universal_3of3_openfe_tyk2_knockout :
    (matchesSharedShift 328 openfe230 ddgAqQM rkrQM230 = true ∧
     matchesSharedShift 328 openfe211 ddgAqQM rkrQM211 = true ∧
     matchesSharedShift 328 openfe300 ddgAqQM rkrQM300 = true) ∧
    (sse expDG rkrQM230 < sse expDG openfe230 ∧
     sae expDG rkrQM230 < sae expDG openfe230 ∧
     kendallNum expDG openfe230 < kendallNum expDG rkrQM230) ∧
    (sse expDG rkrQM211 < sse expDG openfe211 ∧
     sae expDG rkrQM211 < sae expDG openfe211 ∧
     kendallNum expDG openfe211 < kendallNum expDG rkrQM211) ∧
    (sse expDG rkrQM300 < sse expDG openfe300 ∧
     sae expDG rkrQM300 < sae expDG openfe300 ∧
     kendallNum expDG openfe300 < kendallNum expDG rkrQM300) := by
  decide

end RKRCrohnsTYK2

#print axioms RKRCrohnsTYK2.shared_correction_consistency
#print axioms RKRCrohnsTYK2.rkrQM230_strict_knockout
#print axioms RKRCrohnsTYK2.universal_3of3_openfe_tyk2_knockout
