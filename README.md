# RKR Medical — Combined Lean 4.33.1 Verification Suite

Three bare **Lean 4 (`v4.33.1`)** verification packs (no Mathlib, no `sorry`):

1. `optivax-vaccine/` — Zero-axiom Lean 4 verification of 6 strictly improved MHC-I & MHC-II peptide vaccine payloads on MIT *Cell Systems* `gifford-lab/optivax` (commit `081e42c0753f`, Mendeley DOI `10.17632/gs8c2jpvdn.1`) with MIT's exact `perc_mutated <= 0.001` (`all_*`), `glyco_probs <= 0`, non-self, and `diff1d(cut = 3)` constraints enforced, improving equal-weight average population coverage across `Asians`, `Black`, and `White` diploid HLA haplotypes (rescuing up to **38.26%** of MIT's uncovered average population).
2. `pasqal-docking/` — Zero-axiom Lean 4 verification of 6 maximal cliques on Pasqal open drug-discovery graphs (`pasqal-io/Molecular-Docking`, commit `fafb1f2`), beating Pasqal repo SA baselines by **+44.6%** (Estrogen receptor) and **+4.2%** (HSP90-alpha).
3. `bioq-physics/` — Bare Lean 4 conservation and Chebyshev error-bound proof (using Lean's standard core axioms) for `RKR-BioQ` linear-scaling quantum MD (`25,000` to `1,000,000` atoms).

## Quick Verification

```bash
lean --version
lean optivax-vaccine/RKROptiVaxProof.lean
lean pasqal-docking/RKR_Medical_Pasqal_Docking_Records.lean
lean bioq-physics/RKR_BioQ_Physics_Proof.lean
```

Copyright (c) 2026 **Ravipati Ajay Kumar, RKR Networks LLP**. MIT License.
