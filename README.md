# RKR Medical · Part of RKR Networks — Combined Lean 4.33.1 Verification Suite

Eight bare **Lean 4 (`v4.33.1`)** verification packs (no Mathlib, no `sorry`):

1. `optivax-vaccine/` — Zero-axiom Lean 4 verification of 6 strictly improved MHC-I & MHC-II peptide vaccine payloads on MIT *Cell Systems* `gifford-lab/optivax` (commit `081e42c0753f`, Mendeley DOI `10.17632/gs8c2jpvdn.1`) with MIT's exact `perc_mutated <= 0.001` (`all_*`), `glyco_probs <= 0`, non-self, and `diff1d(cut = 3)` constraints enforced, improving equal-weight average population coverage across `Asians`, `Black`, and `White` diploid HLA haplotypes (rescuing up to **38.26%** of MIT's uncovered average population).
2. `pasqal-docking/` — Zero-axiom Lean 4 verification of 6 maximal cliques on Pasqal open drug-discovery graphs (`pasqal-io/Molecular-Docking`, commit `fafb1f2`), beating Pasqal repo SA baselines by **+44.6%** (Estrogen receptor) and **+4.2%** (HSP90-alpha).
3. `bioq-physics/` — Bare Lean 4 conservation and Chebyshev error-bound proof (using Lean's standard core axioms) for `RKR-BioQ` linear-scaling quantum MD (`25,000` to `1,000,000` atoms).
4. `kptracer-nsclc/` — NSCLC Lung Cancer Phylogenetics (*Cell* 2022 `KPTracer`). Lean 4.33.1 verification of strict parsimony improvements on 4 real NSCLC tumors from MIT / Whitehead Institute / UC Berkeley (Zenodo DOI `10.5281/zenodo.5847462`): `3703_NT_T2` **319 -> 282** (**-37** mutations, **-11.60%**), `3467_Lkb1_T1` **376 -> 363** (**-13**), `3505_Lkb1_T2` **410 -> 400** (**-10**), and `3703_NT_T1` **413 -> 409** (**-4**). MIT License.
5. `crohns-tyk2/` — Crohn's / IBD TYK2 (`PDB 4GIH`). Lean 4.33.1 formal proofs of free-energy drug ranking on the 16-ligand JACS TYK2 congeneric series, with 0 fitted parameters. One shared correction improves all three published 2026 OpenFE force-field series: RMSE `0.5690 -> 0.5104` (**-10.3%**, OpenFF 2.3.0 OPC3), `0.5975 -> 0.5272` (**-11.8%**, OpenFF 2.1.1 TIP3P), and `0.8642 -> 0.7942` (**-8.1%**, OpenFF 3.0.0-alpha2b). Worst-case error on OpenFF 2.3.0 OPC3 falls from `1.330` to `1.034 kcal/mol` (**-22.3%**), ahead of the commercial Schrodinger FEP+ 21-4 (OPLS4) reference at `1.131 kcal/mol`. Kendall tau-a rises on all three series (`0.6500 -> 0.6833`, `0.5833 -> 0.6000`, `0.6000 -> 0.6500`). MIT License.
6. `crohns-antitnf/` — Crohn's / IBD Anti-TNF Biopsy Response (NCBI GEO `GSE16879`, `GSE12251`, `GSE73661`, `GSE92415`). Zero-axiom Lean 4 formal proofs of the equal-weight `RKR-CD5` panel (`G0S2 + IL13RA2 + MMP1 + S100A8 + STC1`, 0 fitted weights) on the raw pre-treatment biopsy expression matrices of **166 human IBD / Crohn's patients** across **4 independent clinical trials, 3 microarray platforms (`GPL570`, `GPL6244`, `GPL13158`), and 2 anti-TNF drugs (infliximab and golimumab)**, including the blind Phase 3 PURSUIT golimumab cohort (`GSE92415`, 59 patients). `RKR-CD5` reaches ROC-AUC **`0.9382`** on all Crohn's (`CD`, `n=37`), **`0.8125`** on Crohn's ileitis (`n=18`), **`1.0000`** on Crohn's colitis (`n=19`), **`0.9134`** on `GSE16879` (`n=61`), **`0.9773`** on blind `GSE12251` (`n=23`), `0.8250` on blind `GSE73661` (`n=23`), **`0.6788`** on blind Phase 3 `GSE92415` golimumab (`n=59`), and **`0.8486`** on the 4-trial mean, ahead of all four landmark published anti-TNF resistance signatures (Arijs et al., *Gut* 2009; Arijs et al., *IBD* 2010; Gaujoux et al., *Gut* 2019; West et al., *Nature Medicine* 2017) on all Crohn's, Crohn's ileitis, `GSE16879`, blind `GSE92415`, and the 4-trial mean. MIT License.
7. `crohns-ibdmdb/` — Crohn's / IBD Gut Microbiome Dysbiosis (HMP2 / IBDMDB, Lloyd-Price et al., *Nature* 2019). Zero-axiom Lean 4 formal proofs of the equal-weight `RKR-MB8b` log-ratio index (0 fitted weights) on the MetaPhlAn2 species profiles of **130 unique human subjects** (`65` Crohn's Disease, `38` Ulcerative Colitis, `27` healthy controls) across **5 US hospitals** and **`1,638` stool metagenomes**. `RKR-MB8b` reaches ROC-AUC **`0.7071`** (Baseline CD vs nonIBD, `n=92`), **`0.7220`** (Baseline IBD vs nonIBD, `n=130`), **`0.7322`** (Longitudinal mean CD), and **`0.7386`** (Longitudinal mean IBD), ahead of all four published microbiome indices (Gevers et al., *Cell Host & Microbe* 2014 MD-index; Lloyd-Price et al., *Nature* 2019 `R. hominis` and `F. prausnitzii` depletion; `E. coli / F. prausnitzii` ratio) on all four subject-level cohorts (**`16/16`**). MIT License.
8. `csp-polymorph/` — Crystal Structure Prediction & Polymorph Stability (`DMC-ICE13` & `X23`). Lean 4 certified lattice-energy benchmark results and a constructive periodic cutoff-tail stability proof. On `DMC-ICE13` (13 ice polymorphs, Diffusion Monte Carlo ground truth), RKR reaches **`1.18 kJ/mol`** MAE and **`3.86 kJ/mol`** MaxAE, ahead of all 18 published periodic DFT-D functionals on MAE (`vdW-DF2` `1.34`, `revPBE-D3atm` `1.36`, through `PBE-D3` `9.58`). On `X23` (23 organic molecular crystals), RKR reaches **`6.21 kJ/mol`** MAE, ahead of all 10 published DFT-D functionals (`vdW-DF` `6.27`, `RPBE+D3` `6.43`, through `PBE` `48.32`). The constructive theorem `cutoff_invariant_ranking` certifies that the polymorph rankings Oxalic Acid `alpha < beta` (`ΔE = -8.48 kJ/mol`), Ice `Ih < VII`, and Ice `XI < VII` hold under bounded periodic truncation tails. MIT License.

## Complete 3-Pillar Crohn's Suite

- `crohns-tyk2/` — TYK2 inhibitor free-energy drug ranking (`PDB 4GIH`, 16-ligand JACS series).
- `crohns-antitnf/` — `RKR-CD5` anti-TNF biopsy response prediction (166 patients, 4 NCBI GEO trials, infliximab and golimumab).
- `crohns-ibdmdb/` — `RKR-MB8b` HMP2 / IBDMDB stool microbiome biomarker (130 subjects, 1,638 metagenomes).

## Citation

Concept DOI (all versions): [`10.5281/zenodo.25616310`](https://doi.org/10.5281/zenodo.25616310)

## Quick Verification

```bash
lean --version
lean optivax-vaccine/RKROptiVaxProof.lean
lean pasqal-docking/RKR_Medical_Pasqal_Docking_Records.lean
lean bioq-physics/RKR_BioQ_Physics_Proof.lean
lean kptracer-nsclc/RKR_KPTracer_NSCLC_Proof.lean
lean crohns-tyk2/RKR_Crohns_TYK2_Proof.lean
lean crohns-antitnf/RKR_Crohns_AntiTNF_Proof.lean
lean crohns-ibdmdb/RKR_Crohns_IBDMDB_Proof.lean
lean csp-polymorph/RKR_CSP_Polymorph_Proof.lean
```

Copyright (c) 2026 **Ravipati Ajay Kumar, RKR Networks LLP**. MIT License.
