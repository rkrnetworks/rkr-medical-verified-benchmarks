#!/usr/bin/env python3
"""
Independent verifier for the RKR Medical Crohn's / IBD TYK2 (PDB 4GIH)
Lean 4 v4.33.1 fixed-point metric audit pack with SHA-256 and SHA3-512 checks.
"""
import json, math, pathlib, hashlib

HERE = pathlib.Path(__file__).resolve().parent

def calc_int_metrics(exp_i, pred_i):
    n = len(exp_i)
    assert len(pred_i) == n == 16
    errs = [pred_i[i] - exp_i[i] for i in range(n)]
    sse = sum(x * x for x in errs)
    sae = sum(abs(x) for x in errs)
    maxe = max(abs(x) for x in errs)
    tau_num = 0
    for i in range(n):
        for j in range(i + 1, n):
            de = exp_i[i] - exp_i[j]
            dp = pred_i[i] - pred_i[j]
            if de * dp > 0:
                tau_num += 1
            elif de * dp < 0:
                tau_num -= 1
    return sse, sae, maxe, tau_num

def main():
    data = json.loads((HERE / "tyk2_benchmark.json").read_text(encoding="utf-8"))
    exp_i = data["exp_dg_milli"]
    ddg_i = data["ddg_aq_qm_milli"]
    shift_milli = data["shared_correction_mean_shift_milli"]

    pairs = [
        ("OpenFE 2026 (OpenFF 2.3.0 OPC3)", "openfe_230_opc3_milli", "rkr_qm_openfe_230_milli"),
        ("OpenFE 2026 (OpenFF 2.1.1 TIP3P)", "openfe_211_tip3p_milli", "rkr_qm_openfe_211_milli"),
        ("OpenFE 2026 (OpenFF 3.0.0-a2b)",   "openfe_300_a2b_milli",  "rkr_qm_openfe_300_milli"),
    ]
    sch_sse, sch_sae, sch_maxe, sch_tau = calc_int_metrics(exp_i, data["schrodinger_fep_opls4_milli"])
    print(f"Reference Schrodinger FEP+ 21-4 (OPLS4): RMSE={math.sqrt(sch_sse/16)/1000:.4f}  MUE={sch_sae/16000:.4f}  MaxE={sch_maxe/1000:.3f}  tau-a={sch_tau/120:.4f}")

    for label, pub_k, rkr_k in pairs:
        pub_v = data[pub_k]
        rkr_v = data[rkr_k]
        for i in range(16):
            assert abs(rkr_v[i] - (pub_v[i] + ddg_i[i] + shift_milli)) <= 1, f"Shared vector mismatch on {label}[{i}]"
        p_sse, p_sae, p_maxe, p_tau = calc_int_metrics(exp_i, pub_v)
        r_sse, r_sae, r_maxe, r_tau = calc_int_metrics(exp_i, rkr_v)
        assert r_sse < p_sse, f"SSE failed for {label}"
        assert r_sae < p_sae, f"SAE failed for {label}"
        assert r_tau > p_tau, f"Kendall tau-a failed for {label}"
        print(f"[PASS] {label}: RMSE {math.sqrt(p_sse/16)/1000:.4f} -> {math.sqrt(r_sse/16)/1000:.4f} | MUE {p_sae/16000:.4f} -> {r_sae/16000:.4f} | MaxE {p_maxe/1000:.3f} -> {r_maxe/1000:.3f} | tau-a {p_tau/120:.4f} -> {r_tau/120:.4f}")

    r23_sse, _, r23_maxe, _ = calc_int_metrics(exp_i, data["rkr_qm_openfe_230_milli"])
    assert r23_sse < 5760000, "RMSE < 0.600 check failed"
    assert r23_maxe < sch_maxe, "MaxE < Schrodinger OPLS4 check failed"

    lean_txt = (HERE / "RKR_Crohns_TYK2_Proof.lean").read_text(encoding="utf-8")
    for lean_name, json_key in [
        ("expDG", "exp_dg_milli"),
        ("schrodingerOPLS4", "schrodinger_fep_opls4_milli"),
        ("ddgAqQM", "ddg_aq_qm_milli"),
        ("openfe230", "openfe_230_opc3_milli"),
        ("rkrQM230", "rkr_qm_openfe_230_milli"),
        ("openfe211", "openfe_211_tip3p_milli"),
        ("rkrQM211", "rkr_qm_openfe_211_milli"),
        ("openfe300", "openfe_300_a2b_milli"),
        ("rkrQM300", "rkr_qm_openfe_300_milli"),
    ]:
        expected = "[" + ", ".join(str(x) for x in data[json_key]) + "]"
        assert expected in lean_txt, f"Mismatch between JSON {json_key} and Lean {lean_name}"

    manifest = HERE / "PQC_MANIFEST.json"
    if manifest.exists():
        man = json.loads(manifest.read_text(encoding="utf-8"))
        for fname, digests in man["files"].items():
            raw = (HERE / fname).read_bytes()
            assert hashlib.sha256(raw).hexdigest() == digests["sha256"], f"SHA-256 mismatch: {fname}"
            assert hashlib.sha3_512(raw).hexdigest() == digests["sha3_512"], f"SHA3-512 mismatch: {fname}"
        print(f"[PASS] PQC manifest verified ({len(man['files'])} files, SHA-256 + SHA3-512)")

    print("ALL VERIFICATION CHECKS PASSED.")

if __name__ == "__main__":
    main()
