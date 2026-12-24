# RKR Medical — Formal Lean 4 Molecular Docking Reference Solutions (Pasqal Open Graphs)

Lean 4 (`v4.33.1`) kernel-verified proofs (plus a `.graphml` cross-verifier pinned to commit `fafb1f2`) for 6 drug-discovery molecular docking benchmark graphs from Pasqal's public repository (`github.com/pasqal-io/Molecular-Docking`, associated with `arXiv:2508.18147`, Maximum Weight Clique in `G` / MWIS in `complement(G)`).

| Target | Therapeutic Area | Nodes | Pasqal Repo SA Baseline | **RKR Verified Maximal Clique** | Status |
|---|---|---:|---:|---:|---|
| **Estrogen receptor** | `ER+` breast cancer | 544 | `8.4954` | **`12.2836`** (`20`-clique) | **Beats Pasqal SA by `+44.6%`** (verified maximal clique) |
| **HSP90-alpha** | Oncology chaperone | 340 | `5.5728` | **`5.8045`** (`13`-clique) | **Beats Pasqal SA by `+4.2%`** (verified maximal clique) |
| **CDK2** | Breast, ovarian, lung cancer | 935 | *(none in repo)* | **`18.4199`** (`34`-clique) | Lean-verified reference solution (verified maximal clique) |
| **Thymidylate synthase** | Chemotherapy (`5-FU`) | 903 | *(none in repo)* | **`19.1923`** (`33`-clique) | Lean-verified reference solution (verified maximal clique) |
| **Glycogen phosphorylase** | Metabolic / diabetes | 828 | *(none in repo)* | **`13.2989`** (`24`-clique) | Lean-verified reference solution (verified maximal clique) |
| **Progesterone receptor** | Hormone / reproductive & breast cancer | 1,188 | *(none in repo)* | **`16.7688`** (`28`-clique) | Verified maximal clique / lower bound |

## Verification

1. **Kernel-checked Lean 4 proof** (`exit 0`, zero Mathlib, zero `sorry`, zero `native_decide`, zero axioms — verifies distinct witness IDs, every `(u, v)` witness pair in the embedded `(String x String)` edge lists, exact integer totals, and strict beats over Pasqal SA baselines):
```bash
lean RKR_Medical_Pasqal_Docking_Records.lean
```

2. **Raw `.graphml` cross-check** (pinned to commit `fafb1f2` — verifies SHA-256 of each `.graphml`, every node ID & raw 4-decimal weight, every embedded Lean edge against the `.graphml`, and clique maximality):
```bash
python3 verify_graphml.py
```

## Attribution

Ravipati Ajay Kumar, RKR Networks LLP. MIT License.
