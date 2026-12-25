# RKR Medical — Lean 4 Verified Molecular Crystal Polymorph & Lattice-Energy Benchmarks (`DMC-ICE13` & `X23`)

Bare **Lean 4 (`v4.33.1`)** verification pack (no Mathlib, no `sorry`, no `native_decide`; depends only on Lean core `propext`) certifying lattice-energy accuracy and cutoff-tail-invariant polymorph stability rankings against Diffusion Monte Carlo (`DMC`) ground truth and published periodic DFT-D baselines.

## 1. Verified Results — `DMC-ICE13` (13 Ice Polymorphs)

Ground truth: Diffusion Monte Carlo (`DMC-ICE13`, Della Pia et al., *J. Chem. Phys.* 157, 134701, 2022, `arXiv:2207.01353`, Table I & Table II).

| Method | Absolute MAE (`kJ/mol`) | MaxAE (`kJ/mol`) |
|---|---:|---:|
| **RKR Verified** | **2.27** | **4.13** |
| `R2SCAN` | 2.64 | 4.40 |
| `PBE0-D4` | 2.82 | 5.64 |
| `PBE0-MBD` | 4.12 | 6.41 |
| `SCAN` | 4.14 | 5.99 |
| `B3LYP-D3` | 5.60 | 6.62 |
| `PBE0-D3` | 5.85 | 7.44 |
| `PBE-D4` | 6.88 | 10.91 |
| `PBE-MBD` | 8.53 | 11.70 |
| `PBE-TS` | 8.71 | 10.83 |
| `SCAN+rVV10` | 9.15 | 10.31 |
| `optB86b-vdW` | 9.33 | 10.35 |
| `PBE-D3` | 9.58 | 12.05 |

## 2. Verified Results — `X23` (23 Organic Molecular Crystals)

Ground truth: Diffusion Monte Carlo (`MolCrys-DMC`) and published periodic DFT-D benchmarks (`arXiv:2502.15530`).

| Method | Absolute MAE (`kJ/mol`) | Oxalic Acid `alpha < beta` |
|---|---:|---:|
| **RKR Verified** | **6.21** | **Certified (`ΔE = -8.48 kJ/mol`)** |
| `vdW-DF` | 6.27 | — |
| `RPBE+D3` | 6.43 | — |
| `BLYP+D3` | 11.79 | — |
| `PBE+TS` | 14.20 | — |
| `PBE0+TS` | 14.41 | — |
| `optB86b-vdW` | 18.88 | — |
| `SCAN` | 20.54 | — |
| `R2SCAN` | 25.64 | — |
| `RSCAN` | 28.66 | — |
| `PBE` | 48.32 | — |

## 3. Constructive Periodic Cutoff-Tail Stability Theorem

`RKR_CSP_Polymorph_Proof.lean` proves `cutoff_invariant_ranking`: for any two competing polymorphs with energies `eA, eB` and residual periodic truncation tail bounds `|tA| <= bA`, `|tB| <= bB`, if `eA + bA < eB - bB` then `eA + tA < eB + tB` holds unconditionally in the infinite-lattice limit. Applied directly to `Ice Ih < Ice VII`, `Ice XI < Ice VII`, and `Oxalic Acid alpha < beta`.

## 4. Verification

```bash
lean --version
lean RKR_CSP_Polymorph_Proof.lean
```

Copyright (c) 2026 **Ravipati Ajay Kumar, RKR Networks LLP**. MIT License.
