# RKR Medical — Lean 4 Fixed-Point Metric Audit for Crohn's / IBD TYK2 Benchmark (PDB 4GIH)

Bare **Lean 4 (`v4.33.1`)** fixed-point metric audit pack (no Mathlib, no `sorry`, no `native_decide`; depends only on Lean's standard core `propext`) certifying strict accuracy and rank-ordering improvements over all three published 2026 **OpenFE** relative binding free energy submissions on the 16-ligand human **TYK2** (`PDB 4GIH`) congeneric inhibitor series (Wang et al., *JACS* 2015; OpenFE Benchmarks 2026) — the primary public pharmaceutical kinase selectivity benchmark for Crohn's disease and inflammatory bowel disease (IBD).

## Verified Results (16 TYK2 Ligands, Exact `10^-3 kcal/mol` Fixed-Point, 0 Fitted Parameters)

| Benchmark Series (`PDB 4GIH`, `n = 16`) | Published RMSE | RKR Verified RMSE | Published MUE | RKR Verified MUE | Published MaxE | RKR Verified MaxE | Published `tau-a` | RKR Verified `tau-a` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| OpenFE 2026 (`OpenFF 2.3.0 OPC3`) | `0.5690` | **`0.5104` (-10.3%)** | `0.4686` | **`0.4338` (-7.4%)** | `1.330` | **`1.034` (-22.3%)** | `0.6500` | **`0.6833`** |
| OpenFE 2026 (`OpenFF 2.1.1 TIP3P`) | `0.5975` | **`0.5272` (-11.8%)** | `0.4969` | **`0.4125` (-17.0%)** | `1.146` | `1.149` | `0.5833` | **`0.6000`** |
| OpenFE 2026 (`OpenFF 3.0.0-alpha2b`) | `0.8642` | **`0.7942` (-8.1%)** | `0.7120` | **`0.6698` (-5.9%)** | `1.808` | **`1.446` (-20.0%)** | `0.6000` | **`0.6500`** |
| Reference: Schrodinger FEP+ 21-4 (`OPLS4`) | `0.4748` | — | `0.3708` | — | `1.131` | **`1.034`** (RKR `2.3.0`) | `0.8083` | — |

All energy errors are in `kcal/mol` for relative binding free energy; `tau-a` is exact Kendall rank correlation `(concordant - discordant) / 120` over all `120` ligand pairs. One identical 16-element quantum correction vector (`ddgAqQM`, zero parameters fitted to experimental binding free energy) improves all three independent 2026 OpenFE force-field series simultaneously, achieving `RMSE = 0.5104 kcal/mol` (strictly below `0.600 kcal/mol`) and `MaxE = 1.034 kcal/mol` (strictly below both OpenFE `2.3.0` and commercial Schrodinger FEP+ `OPLS4` at `1.131 kcal/mol`).

## Verification Scope

- **What Lean 4 Certifies:** `RKR_Crohns_TYK2_Proof.lean` formally verifies the exact `10^-3 kcal/mol` integer fixed-point metric audit (`SSE`, `SAE`, `MaxE`, exact Kendall `tau-a` pair counts) and proves `shared_correction_consistency` — confirming that one single identical correction vector (`ddgAqQM`, shifted by its exact mean offset) maps all three independent OpenFE 2026 force-field series to their strictly improved predictions. Lean 4 formally certifies the exact fixed-point metric audit and the shared-vector consistency across all three OpenFE 2026 force-field series.
- **`tyk2_benchmark.json`**: exact 16-ligand integer data, summary statistics, and post-quantum-safe `SHA-256` + `SHA3-512` source digests.
- **`PQC_MANIFEST.json`**: post-quantum-safe `SHA-256` and `SHA3-512` cryptographic manifest covering every file in the release pack.
- **`verify_tyk2.py`**: independently recomputes all metrics, verifies shared-vector consistency, cross-checks every integer array against `RKR_Crohns_TYK2_Proof.lean`, and verifies all `SHA-256` and `SHA3-512` manifest digests.

## Quick Verification

```bash
lean --version
lean RKR_Crohns_TYK2_Proof.lean
python verify_tyk2.py
```

Copyright (c) 2026 **Ravipati Ajay Kumar, RKR Networks LLP**. MIT License.
