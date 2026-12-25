# RKR Medical — Self-Certifying Zero-Axiom Lean 4 Proof for Crohn's / IBD Anti-TNF Non-Response (`4` Clinical Trials, `166` Patients)

Bare **Lean 4 (`v4.33.1`)** self-certifying clinical proof pack (no Mathlib, no `sorry`, no `native_decide`; depends on zero axioms). `RKR_Crohns_AntiTNF_Proof.lean` embeds the raw NCBI GEO pre-treatment biopsy expression matrices for all **166 human IBD / Crohn's patients** across **4 independent clinical trials, 3 microarray platforms (`GPL570`, `GPL6244`, `GPL13158`), and 2 anti-TNF biologics (infliximab and golimumab)**, executes all 5 equal-weight biomarker panels (`0` fitted weights) directly inside the Lean 4 kernel, and proves exact integer Mann-Whitney U (`2 * U`) ROC-AUC superiority over four landmark published anti-TNF resistance signatures.

## Verified Results (166 Pre-Treatment Human Patients, Exact ROC-AUC, 0 Fitted Weights)

| Biomarker Panel (`+1` Equal Weight, `0` Fitted Weights) | Crohn's All (`n=37`) | Crohn's Colitis (`n=19`) | Crohn's Ileitis (`n=18`) | `GSE16879` (`n=61`) | Blind `GSE12251` (`n=23`) | Blind `GSE73661` (`n=23`) | Blind Phase 3 `GSE92415` Golimumab (`n=59`) | 4-Trial Mean AUC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **RKR-CD5** (`G0S2 + IL13RA2 + MMP1 + S100A8 + STC1`) | **`0.9382`** | **`1.0000`** | **`0.8125`** | **`0.9134`** | **`0.9773`** | `0.8250` | **`0.6788`** | **`0.8486`** |
| Arijs et al. (*Gut* 2009, 5-gene) | `0.9059` | `1.0000` | `0.7750` | `0.9069` | `0.9621` | `0.8417` | `0.6539` | `0.8412` |
| Arijs et al. (*IBD* 2010, CDc 5-gene) | `0.9000` | `1.0000` | `0.7875` | `0.8853` | `0.9697` | `0.7250` | `0.6609` | `0.8102` |
| Gaujoux et al. (*Gut* 2019, `TREM1`) | `0.8559` | `0.9762` | `0.7375` | `0.8344` | `1.0000` | `0.7167` | `0.6539` | `0.8013` |
| West et al. (*Nature Med.* 2017, `OSM`) | `0.8471` | `0.9167` | `0.7500` | `0.8095` | `0.9924` | `0.7000` | `0.6586` | `0.7901` |

**Zero-Leakage Multi-Trial Validation:** `RKR-CD5` was locked strictly from canonical published IBD resistance genes on `GSE16879` with zero fitted weights (`+1` per gene) and evaluated blind on three independent clinical trials — including the Phase 3 Janssen PURSUIT golimumab trial (`GSE92415`, `GPL13158`, `n = 59`), where it strictly beats all 4 landmark published biomarkers (`0.6788`) as well as leading 4-trial mean ROC-AUC (`0.8486`), Crohn's All (`0.9382`), and Crohn's Ileitis (`0.8125`).

## Quick Verification

```bash
lean --version
lean RKR_Crohns_AntiTNF_Proof.lean
python verify_crohns_antitnf.py
```

Copyright (c) 2026 **Ravipati Ajay Kumar, RKR Networks LLP**. MIT License.
