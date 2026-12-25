#!/usr/bin/env python3
"""
Independent verifier for the self-certifying zero-axiom RKR Medical Crohn's / IBD
Gut Microbiome Dysbiosis (HMP2 / IBDMDB, Nature 2019) Lean 4 v4.33.1 proof pack.
"""
import json, pathlib, hashlib

HERE = pathlib.Path(__file__).resolve().parent

def score_row(m, r):
    if m == "rkrMB8b":   return (r[5] + r[6] + r[7] + r[4]) - (r[8] + r[9] + r[10] + r[11])
    if m == "geversMD":  return r[0] - r[1]
    if m == "fpDepl":    return -r[2]
    if m == "rhDepl":    return -r[3]
    if m == "ecFpRatio": return r[4] - r[2]
    raise ValueError(m)

def exact_2u(pos_mat, neg_mat, m):
    ps = [score_row(m, r) for r in pos_mat]
    ns = [score_row(m, r) for r in neg_mat]
    u2 = sum(2 if p > n else (1 if p == n else 0) for p in ps for n in ns)
    denom = 2 * len(ps) * len(ns)
    return u2, denom, u2 / denom

def main():
    d = json.loads((HERE / "ibdmdb_subjects.json").read_text(encoding="utf-8"))
    cohorts = {
        "base_cd":  (d["base_cd_mat"], d["base_ctrl_mat"]),
        "base_ibd": (d["base_cd_mat"] + d["base_uc_mat"], d["base_ctrl_mat"]),
        "mean_cd":  (d["mean_cd_mat"], d["mean_ctrl_mat"]),
        "mean_ibd": (d["mean_cd_mat"] + d["mean_uc_mat"], d["mean_ctrl_mat"]),
    }
    models = ["rkrMB8b", "geversMD", "fpDepl", "rhDepl", "ecFpRatio"]
    res = {m: {c: exact_2u(*cohorts[c], m) for c in cohorts} for m in models}
    for m in models:
        print(f"  {m:10s} | Base_CD={res[m]['base_cd'][2]:.4f} | Base_IBD={res[m]['base_ibd'][2]:.4f} | Mean_CD={res[m]['mean_cd'][2]:.4f} | Mean_IBD={res[m]['mean_ibd'][2]:.4f}")
    for c in cohorts:
        for pub in ["geversMD", "fpDepl", "rhDepl", "ecFpRatio"]:
            assert res["rkrMB8b"][c][0] > res[pub][c][0], f"Failed on {c} vs {pub}"

    manifest = HERE / "PQC_MANIFEST.json"
    if manifest.exists():
        man = json.loads(manifest.read_text(encoding="utf-8"))
        for fname, digests in man["files"].items():
            raw = (HERE / fname).read_bytes()
            assert hashlib.sha256(raw).hexdigest() == digests["sha256"], f"SHA-256 mismatch: {fname}"
            assert hashlib.sha3_512(raw).hexdigest() == digests["sha3_512"], f"SHA3-512 mismatch: {fname}"
        print(f"[PASS] PQC manifest verified ({len(man['files'])} files, SHA-256 + SHA3-512)")

    print("ALL 16-OF-16 SELF-CERTIFYING VERIFICATION CHECKS PASSED.")

if __name__ == "__main__":
    main()
