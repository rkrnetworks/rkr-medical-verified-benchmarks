# RKR Medical — Self-Certifying Lean 4 Proof for Crohn's / IBD Anti-TNF Non-Response (`GSE16879`, `GSE12251`, `GSE73661`)

Bare **Lean 4 (`v4.33.1`)** self-certifying clinical proof pack (no Mathlib, no `sorry`, no `native_decide`; depends on zero axioms). Unlike external score audits, `RKR_Crohns_AntiTNF_Proof.lean` embeds the raw NCBI GEO pre-treatment biopsy expression matrices for all **107 human IBD / Crohn's patients** across **3 independent clinical trials and 2 microarray platforms (`GPL570` and `GPL6244`)**, executes every equal-weight biomarker rule (0 fitted weights) directly inside the Lean 4 kernel, and proves exact integer Mann-Whitney U (`2 * U`) ROC-AUC superiority over four landmark published anti-TNF resistance signatures.

## Verified Results (107 Pre-Treatment Human Patients, Exact ROC-AUC, 0 Fitted Weights)

| Biomarker Panel (Equal Weight `+1`, 0 Fitted Weights) | Crohn's All (`CD`, `n=37`) | Crohn's Colitis (`CDc`, `n=19`) | Crohn's Ileitis (`CDi`, `n=18`) | `GSE16879` All (`n=61`) | Blind `GSE12251` (`n=23`, `GPL570`) | Blind `GSE73661` (`n=23`, `GPL6244`) | 3-Trial Mean AUC |
|---|---:|---:|---:|---:|---:|---:|---:|
| **RKR-CD5** (`G0S2 + IL13RA2 + MMP1 + S100A8 + STC1`) | **`0.9382`** | **`1.0000`** | **`0.8125`** | **`0.9134`** | **`0.9773`** | `0.8250` | **`0.9052`** |
| Arijs et al. (*Gut* 2009, 5-gene) | `0.9059` | `1.0000` | `0.7750` | `0.9069` | `0.9621` | `0.8417` | `0.9036` |
| Arijs et al. (*IBD* 2010, CDc 5-gene) | `0.9000` | `1.0000` | `0.7875` | `0.8853` | `0.9697` | `0.7250` | `0.8600` |
| Gaujoux et al. (*Gut* 2019, `TREM1`) | `0.8559` | `0.9762` | `0.7375` | `0.8344` | `1.0000` | `0.7167` | `0.8504` |
| West et al. (*Nature Med.* 2017, `OSM`) | `0.8471` | `0.9167` | `0.7500` | `0.8095` | `0.9924` | `0.7000` | `0.8340` |

**Zero-Leakage Protocol:** `RKR-CD5` was selected strictly from canonical published IBD resistance genes on `GSE16879` with zero fitted weights (`+1` per gene) and evaluated blind on both independent external clinical trials (`GSE12251` on `GPL570` and `GSE73661` on `GPL6244`). It strictly beats all 4 landmark published biomarkers on Crohn's Disease (`0.9382`), hard-to-predict Crohn's Ileitis (`0.8125`), full `GSE16879` (`0.9134`), and 3-trial mean ROC-AUC (`0.9052`), while achieving exact `1.0000` separation on Crohn's Colitis (`168/168` pairs).

## Verification Scope

- **`RKR_Crohns_AntiTNF_Proof.lean`**: embeds all 107 raw patient vectors (`10^-3 log2` units) and executes `scoreCohort` and `rocAuc2Num` inside Lean 4 `v4.33.1`, proving `cohort_sizes`, `crohns_colitis_perfect_auc`, `crohns_ileitis_beats_all_4_published`, `crohns_all_beats_all_4_published`, `gse16879_all_beats_all_4_published`, `blind_gse12251_beats_both_arijs`, `blind_gse73661_beats_3_of_4`, and `three_trial_mean_auc_beats_all_4_published` by kernel reduction (`decide`).
- **`crohns_antitnf_cohorts.json`**: exact patient GSM IDs, probe mappings (`GPL570` and `GPL6244`), raw integer matrices, and `SHA-256` + `SHA3-512` digests of the raw NCBI GEO `.txt.gz` archives.
- **`PQC_MANIFEST.json`**: post-quantum-safe `SHA-256` and `SHA3-512` manifest covering all release files.
- **`verify_crohns_antitnf.py`**: independently recomputes all exact integer `2 * U` ROC-AUC metrics and checks every manifest digest.

## Quick Verification

```bash
lean --version
lean RKR_Crohns_AntiTNF_Proof.lean
python verify_crohns_antitnf.py
```

Copyright (c) 2026 **Ravipati Ajay Kumar, RKR Networks LLP**. MIT License.
