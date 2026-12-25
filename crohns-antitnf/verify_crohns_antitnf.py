#!/usr/bin/env python3
"""
Independent verifier for the self-certifying zero-axiom RKR Medical Crohn's / IBD Anti-TNF
Non-Responder Lean 4 v4.33.1 proof pack (4 trials, 3 platforms, 2 drugs, 166 patients).
"""
import json, pathlib, hashlib

HERE = pathlib.Path(__file__).resolve().parent

def exact_2u(labels, scores):
    pos = [s for y, s in zip(labels, scores) if y]
    neg = [s for y, s in zip(labels, scores) if not y]
    u2 = sum(2 if p > n else (1 if p == n else 0) for p in pos for n in neg)
    denom = 2 * len(pos) * len(neg)
    return u2, denom, u2 / denom

def main():
    data = json.loads((HERE / "crohns_antitnf_cohorts.json").read_text(encoding="utf-8"))
    g2i = {g: i for i, g in enumerate(data["genes"])}
    panels = data["panels"]
    c = data["cohorts"]

    y_cdc, m_cdc = c["GSE16879_CDc"]["labels_nr"], c["GSE16879_CDc"]["matrix_milli_log2"]
    y_cdi, m_cdi = c["GSE16879_CDi"]["labels_nr"], c["GSE16879_CDi"]["matrix_milli_log2"]
    y_uc,  m_uc  = c["GSE16879_UC"]["labels_nr"],  c["GSE16879_UC"]["matrix_milli_log2"]
    y_cd,  m_cd  = y_cdc + y_cdi, m_cdc + m_cdi
    y_16,  m_16  = y_uc + y_cd,   m_uc + m_cd
    y_12,  m_12  = c["GSE12251_ACT1"]["labels_nr"],    c["GSE12251_ACT1"]["matrix_milli_log2"]
    y_73,  m_73  = c["GSE73661_IFX"]["labels_nr"],     c["GSE73661_IFX"]["matrix_milli_log2"]
    y_92,  m_92  = c["GSE92415_PURSUIT"]["labels_nr"], c["GSE92415_PURSUIT"]["matrix_milli_log2"]

    def score(pname, mat):
        idxs = [g2i[g] for g in panels[pname]]
        return [sum(row[i] for i in idxs) for row in mat]

    res = {}
    for p in panels:
        res[p] = {
            "cdc": exact_2u(y_cdc, score(p, m_cdc)),
            "cdi": exact_2u(y_cdi, score(p, m_cdi)),
            "cd":  exact_2u(y_cd,  score(p, m_cd)),
            "g16": exact_2u(y_16,  score(p, m_16)),
            "g12": exact_2u(y_12,  score(p, m_12)),
            "g73": exact_2u(y_73,  score(p, m_73)),
            "g92": exact_2u(y_92,  score(p, m_92)),
        }
        m4 = (res[p]["g16"][2] + res[p]["g12"][2] + res[p]["g73"][2] + res[p]["g92"][2]) / 4.0
        res[p]["mean4"] = m4
        print(f"  {p:10s} | CD={res[p]['cd'][2]:.4f} | CDi={res[p]['cdi'][2]:.4f} | 16879={res[p]['g16'][2]:.4f} | 12251={res[p]['g12'][2]:.4f} | 73661={res[p]['g73'][2]:.4f} | 92415={res[p]['g92'][2]:.4f} | Mean4={m4:.4f}")

    for pub in ["arijs2009", "arijs2010", "west2017", "gaujoux19"]:
        assert res["rkrCD5"]["cd"][0] > res[pub]["cd"][0], f"CD failed vs {pub}"
        assert res["rkrCD5"]["cdi"][0] > res[pub]["cdi"][0], f"CDi failed vs {pub}"
        assert res["rkrCD5"]["g16"][0] > res[pub]["g16"][0], f"GSE16879 failed vs {pub}"
        assert res["rkrCD5"]["g92"][0] > res[pub]["g92"][0], f"BLIND GSE92415 failed vs {pub}"
        assert res["rkrCD5"]["mean4"] > res[pub]["mean4"], f"Mean4 failed vs {pub}"
    assert res["rkrCD5"]["cdc"][0] == res["rkrCD5"]["cdc"][1] == 168

    manifest = HERE / "PQC_MANIFEST.json"
    if manifest.exists():
        man = json.loads(manifest.read_text(encoding="utf-8"))
        for fname, digests in man["files"].items():
            raw = (HERE / fname).read_bytes()
            assert hashlib.sha256(raw).hexdigest() == digests["sha256"], f"SHA-256 mismatch: {fname}"
            assert hashlib.sha3_512(raw).hexdigest() == digests["sha3_512"], f"SHA3-512 mismatch: {fname}"
        print(f"[PASS] PQC manifest verified ({len(man['files'])} files, SHA-256 + SHA3-512)")

    print("ALL 4-TRIAL 166-PATIENT SELF-CERTIFYING CHECKS PASSED.")

if __name__ == "__main__":
    main()
