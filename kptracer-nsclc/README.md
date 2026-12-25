# RKR Medical — Lean 4 Verified NSCLC Lung Cancer Parsimony Trees (KPTracer, *Cell* 2022)

Bare **Lean 4 (`v4.33.1`)** verification pack (no Mathlib, no `sorry`, no `native_decide`; depends only on Lean's standard core `propext`) strictly improving the published *Cell* 2022 Cassiopeia phylogenetic trees on 4 real Non-Small-Cell Lung Cancer (NSCLC) tumors from MIT / Whitehead Institute / UC Berkeley (`Yang et al., Cell 2022`, Zenodo DOI `10.5281/zenodo.5847462`).

## Verified Results (Exact Integer Irreversible CRISPR Parsimony)

| NSCLC Tumor (`KPTracer-Data`) | Cancer Cells (`L`) | CRISPR Sites (`C`) | Published *Cell* 2022 Score | RKR Verified Score | Mutations Saved |
|---|---:|---:|---:|---:|---:|
| `3703_NT_T2` | 106 | 67 | 319 | **282** | **-37 (-11.60%)** |
| `3467_Lkb1_T1` | 116 | 27 | 376 | **363** | **-13 (-3.46%)** |
| `3505_Lkb1_T2` | 119 | 35 | 410 | **400** | **-10 (-2.44%)** |
| `3703_NT_T1` | 98 | 66 | 413 | **409** | **-4 (-0.97%)** |

For `3703_NT_T2`, the root-scoring convention changes the absolute scores but not the improvement: Lean's founder-aware score is `319 -> 282`, Cassiopeia 3.0.0 without the founder edge is `285 -> 248`, and the `YosefLab/cPHS` unedited-root table is `353 -> 316`, strictly `-37` mutations under all three conventions.

## Verification Scope

- **`RKR_KPTracer_NSCLC_Proof.lean`** (bare Lean `v4.33.1`, no Mathlib, no `sorry`, no `native_decide`): embeds the exact published *Cell* 2022 tree, the RKR Medical tree, and the exact cell-by-site integer character matrix for all 4 NSCLC tumors, proving exact leaf-set bijection (`validLeafSet`) and strict parsimony reduction (`parsimonyScore rkrTree < parsimonyScore pubTree`) by pure kernel reduction (`rfl`).
- **`verify_kptracer.py`**: verifies SHA-256 hashes of the raw Zenodo `10.5281/zenodo.5847462` `.nwk` and `character_matrix.txt` files and independently recomputes all leaf sets and parsimony scores.

## Quick Verification

```bash
lean --version
lean RKR_KPTracer_NSCLC_Proof.lean
python verify_kptracer.py --kptracer-dir /path/to/extracted_KPTracer
```

Copyright (c) 2026 **Ravipati Ajay Kumar, RKR Networks LLP**. MIT License.
