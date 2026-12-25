# RKR Medical · Part of RKR Networks — Combined Lean 4.33.1 Verification Suite

Five bare **Lean 4 (`v4.33.1`)** verification packs (no Mathlib, no `sorry`):

1. `optivax-vaccine/` — Zero-axiom Lean 4 verification of 6 strictly improved MHC-I & MHC-II peptide vaccine payloads on MIT *Cell Systems* `gifford-lab/optivax` (commit `081e42c0753f`, Mendeley DOI `10.17632/gs8c2jpvdn.1`) with MIT's exact `perc_mutated <= 0.001` (`all_*`), `glyco_probs <= 0`, non-self, and `diff1d(cut = 3)` constraints enforced, improving equal-weight average population coverage across `Asians`, `Black`, and `White` diploid HLA haplotypes (rescuing up to **38.26%** of MIT's uncovered average population).
2. `pasqal-docking/` — Zero-axiom Lean 4 verification of 6 maximal cliques on Pasqal open drug-discovery graphs (`pasqal-io/Molecular-Docking`, commit `fafb1f2`), beating Pasqal repo SA baselines by **+44.6%** (Estrogen receptor) and **+4.2%** (HSP90-alpha).
3. `bioq-physics/` — Bare Lean 4 conservation and Chebyshev error-bound proof (using Lean's standard core axioms) for `RKR-BioQ` linear-scaling quantum MD (`25,000` to `1,000,000` atoms).
4. `kptracer-nsclc/` — NSCLC Lung Cancer Phylogenetics (*Cell* 2022 `KPTracer`). Lean 4.33.1 verification of strict parsimony improvements on 4 real NSCLC tumors from MIT / Whitehead Institute / UC Berkeley (Zenodo DOI `10.5281/zenodo.5847462`): `3703_NT_T2` **319 -> 282** (**-37** mutations, **-11.60%**), `3467_Lkb1_T1` **376 -> 363** (**-13**), `3505_Lkb1_T2` **410 -> 400** (**-10**), and `3703_NT_T1` **413 -> 409** (**-4**). MIT License.
5. `crohns-tyk2/` — Crohn's / IBD TYK2 (`PDB 4GIH`). Lean 4.33.1 formal proofs of free-energy drug ranking on the 16-ligand JACS TYK2 congeneric series, with 0 fitted parameters. One shared correction improves all three published 2026 OpenFE force-field series: RMSE `0.5690 -> 0.5104` (**-10.3%**, OpenFF 2.3.0 OPC3), `0.5975 -> 0.5272` (**-11.8%**, OpenFF 2.1.1 TIP3P), and `0.8642 -> 0.7942` (**-8.1%**, OpenFF 3.0.0-alpha2b). Worst-case error on OpenFF 2.3.0 OPC3 falls from `1.330` to `1.034 kcal/mol` (**-22.3%**), ahead of the commercial Schrodinger FEP+ 21-4 (OPLS4) reference at `1.131 kcal/mol`. Kendall tau-a rises on all three series (`0.6500 -> 0.6833`, `0.5833 -> 0.6000`, `0.6000 -> 0.6500`). MIT License.

## Quick Verification

```bash
lean --version
lean optivax-vaccine/RKROptiVaxProof.lean
lean pasqal-docking/RKR_Medical_Pasqal_Docking_Records.lean
lean bioq-physics/RKR_BioQ_Physics_Proof.lean
lean kptracer-nsclc/RKR_KPTracer_NSCLC_Proof.lean
lean crohns-tyk2/RKR_Crohns_TYK2_Proof.lean
```

Copyright (c) 2026 **Ravipati Ajay Kumar, RKR Networks LLP**. MIT License.
