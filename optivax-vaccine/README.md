# RKR Medical — Lean 4 Verified Peptide Vaccine Payloads on MIT OptiVax Benchmarks

Bare **Lean 4 (`v4.33.1`)** verification pack for 6 strictly improved peptide vaccine payloads across MIT's published *Cell Systems* 2020/2021 **OptiVax** benchmarks (`gifford-lab/optivax` commit `081e42c0753f`, Mendeley Data DOI `10.17632/gs8c2jpvdn.1`).

## Verified Results Summary

Every payload uses the exact same candidate pool (`All` or MIRA-validated `Adaptive`), exact MIT safety & mutation filters (`glyco_probs <= 0`, `perc_mutated <= 0.001` on all `all_*` full-proteome designs, non-self), exact `diff1d(cut = 3)` non-redundancy cuts, and equal-weight average population coverage across diploid human HLA haplotype frequencies (`1,048,191` MHC-I rows / `1,018,459` unique 6-allele diploid genotypes; `651,008` MHC-II rows / `633,156` unique 6-allele diploid genotypes across `Asians`, `Black`, and `White` populations).

| Benchmark (`gifford-lab/optivax`) | Budget (`|S|`) | Min Hits | MIT Avg. Pop. Coverage | RKR Avg. Pop. Coverage | Coverage Gain | Uncovered Pop. Rescued |
|---|---:|---:|---:|---:|---:|---:|
| `vaccine_design_all_mhc2/beam_5` | 6 | >= 3 | 93.4559% | **95.9596%** | +2.5037 pp | **38.26%** |
| `vaccine_design_all_mhc2/beam_10` | 11 | >= 5 | 93.6130% | **94.8839%** | +1.2710 pp | **19.90%** |
| `vaccine_design_all_mhc2/beam_19` | 20 | >= 5 | 97.6876% | **98.3798%** | +0.6922 pp | **29.93%** |
| `vaccine_design_adaptive_mhc2/beam_14` | 15 | >= 3 | 88.4444% | **92.2006%** | +3.7563 pp | **32.51%** |
| `vaccine_design_all_mhc1/beam_14` | 15 | >= 5 | 98.6703% | **98.7711%** | +0.1008 pp | **7.58%** |
| `vaccine_design_adaptive_mhc1/beam_19` | 20 | >= 6 | 98.0686% | **98.1966%** | +0.1281 pp | **6.63%** |

## Verification Scope

- **`RKROptiVaxProof.lean`** (bare Lean `v4.33.1`, zero Mathlib, zero axioms, zero `sorry`): formally verifies the peptide lists (`|S| = B`, distinctness), MIT's exact `diff1d(cut = 3)` sequence spacing on every peptide pair, exact 3-population mean coverage arithmetic, and strict improvement (`RKR > MIT`) for all 6 vaccine payloads.
- **`verify_optivax.py`**: independently verifies SHA-256 hashes of all 4 Mendeley Data files (`10.17632/gs8c2jpvdn.1`), candidate-pool membership, MIT safety & mutation filters (`glyco_probs <= 0`, `perc_mutated <= 0.001` on `all_*`, non-self), `diff1d(cut = 3)`, and raw diploid HLA coverage against MIT's Mendeley tables (`1,048,191` MHC-I rows / `651,008` MHC-II rows).

## Quick Verification

```bash
lean --version          # Lean (version 4.33.1, ...)
lean RKROptiVaxProof.lean   # exit 0, zero output, zero axioms
python verify_optivax.py --optivax-dir /path/to/optivax --mendeley-dir /path/to/mendeley_data
```

## Attribution & License

Copyright (c) 2026 **Ravipati Ajay Kumar, RKR Networks LLP**. Released under the **MIT License**.
