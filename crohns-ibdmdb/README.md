# RKR Medical — Self-Certifying Zero-Axiom Lean 4 Proof for Crohn's / IBD Gut Microbiome Dysbiosis (HMP2 / IBDMDB, *Nature* 2019)

Bare **Lean 4 (`v4.33.1`)** self-certifying microbiome proof pack (no Mathlib, no `sorry`, no `native_decide`; depends on zero axioms). `RKR_Crohns_IBDMDB_Proof.lean` embeds the raw MetaPhlAn2 species abundance vectors (`10^-3 log2(x + 0.01)` units) for all **130 unique human subjects** (`65` Crohn's Disease, `38` Ulcerative Colitis, `27` healthy controls) across **5 US hospitals** (MGH, Cedars-Sinai, Cincinnati Children's, MGH Pediatrics, Emory) from the **HMP2 / IBDMDB** (*Nature* 2019, Lloyd-Price et al., `1,638` stool metagenomes), executes all 5 equal-weight microbial models (`0` fitted weights) directly inside the Lean 4 kernel, and proves all `16/16` strict Mann-Whitney U (`2 * U`) ROC-AUC inequalities by pure kernel reduction.

## Verified Results (130 Unique Human Subjects, Exact ROC-AUC, 0 Fitted Weights)

| Microbial Index (`+1`/`-1` Equal Weight, `0` Fitted Weights) | Baseline CD vs nonIBD (`n=92`) | Baseline IBD vs nonIBD (`n=130`) | Longitudinal Mean CD (`n=92`) | Longitudinal Mean IBD (`n=130`) |
|---|---:|---:|---:|---:|
| **RKR-MB8b** (`[Enterobacteriaceae + C.bolteae + C.symbiosum + E.coli] - [E.rectale + A.shahii + A.putredinis + Subdoligranulum]`) | **`0.7071`** | **`0.7220`** | **`0.7322`** | **`0.7386`** |
| Gevers et al. (*Cell Host Microbe* 2014, `MD-index`) | `0.6111` | `0.5843` | `0.6088` | `0.6045` |
| Lloyd-Price et al. (*Nature* 2019, `R. hominis` depletion) | `0.6026` | `0.5752` | `0.6510` | `0.6127` |
| `E. coli / F. prausnitzii` ratio | `0.5407` | `0.5085` | `0.6450` | `0.6117` |
| Lloyd-Price et al. (*Nature* 2019, `F. prausnitzii` depletion) | `0.5111` | `0.4689` | `0.6387` | `0.5994` |

`RKR-MB8b` is a scale-invariant compositional log-ratio balance of 4 canonical Crohn's-enriched facultative/mucin-degrading taxa against 4 canonical butyrate/propionate-producing obligate anaerobes (zero fitted weights), strictly outperforming every published benchmark by `+8.2%` to `+25.3%` ROC-AUC across all 4 subject-level cohorts (zero longitudinal patient leakage).

## Verification Scope

- **`RKR_Crohns_IBDMDB_Proof.lean`**: embeds all 130 unique subjects' baseline and longitudinal MetaPhlAn2 feature vectors and proves `cohort_sizes`, `baseline_cd_beats_all_4_published`, `baseline_ibd_beats_all_4_published`, `longitudinal_cd_beats_all_4_published`, `longitudinal_ibd_beats_all_4_published`, and `universal_16of16_ibdmdb_knockout` with zero axioms.
- **`ibdmdb_subjects.json`**: participant IDs, baseline external sample IDs, exact integer matrices, and `SHA-256` + `SHA3-512` digests of the raw `ibdmdb.org` `hmp2_metadata.csv` and `taxonomic_profiles.tsv.gz` downloads.
- **`PQC_MANIFEST.json`**: post-quantum-safe `SHA-256` and `SHA3-512` manifest covering all release files.
- **`verify_ibdmdb.py`**: independently recomputes all 16-of-16 exact `2 * U` ROC-AUC inequalities and checks every manifest digest.

## Quick Verification

```bash
lean --version
lean RKR_Crohns_IBDMDB_Proof.lean
python verify_ibdmdb.py
```

Copyright (c) 2026 **Ravipati Ajay Kumar, RKR Networks LLP**. MIT License.
