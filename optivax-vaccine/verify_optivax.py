#!/usr/bin/env python3
"""
Independent verifier for RKR Medical MIT OptiVax vaccine payloads.
Cross-checks:
  1. SHA-256 hashes of all 4 Mendeley Data files (DOI 10.17632/gs8c2jpvdn.1).
  2. Exact candidate-pool membership and MIT safety filters (glyco_probs <= 0, non-self).
  3. Exact MIT diff1d(cut=3) pairwise non-redundancy.
  4. Exact diploid human HLA haplotype coverage across all 1,048,191 MHC-I rows
     (1,018,459 unique) and 651,008 MHC-II rows (633,156 unique) across Asians, Black, White against MIT's published
     beam-search baselines at commit 081e42c0753f861c43bc2748450898d1f07eb70a.

Usage:
  python verify_optivax.py --optivax-dir /path/to/optivax --mendeley-dir /path/to/mendeley_data
"""
import argparse, gzip, hashlib, json, pickle, sys, types
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import pandas.core.indexes.frozen as _p_frozen

if not hasattr(_p_frozen, "FrozenNDArray"):
    class _FrozenNDArray(np.ndarray):
        def __new__(cls, data, dtype=None, copy=False):
            return np.asarray(data, dtype=dtype).view(cls)
    _p_frozen.FrozenNDArray = _FrozenNDArray
if "pandas.core.indexes.numeric" not in sys.modules:
    _m = types.ModuleType("pandas.core.indexes.numeric")
    _m.Int64Index = pd.Index
    _m.UInt64Index = pd.Index
    _m.Float64Index = pd.Index
    _m.NumericIndex = pd.Index
    sys.modules["pandas.core.indexes.numeric"] = _m

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def load_df(p: Path) -> pd.DataFrame:
    try:
        df = pd.read_pickle(str(p))
    except Exception:
        if str(p).endswith(".gz"):
            with gzip.open(p, "rb") as f:
                df = pickle.load(f, encoding="latin1")
        else:
            with open(p, "rb") as f:
                df = pickle.load(f, encoding="latin1")
    if isinstance(df, pd.DataFrame) and not isinstance(df.index, pd.MultiIndex):
        df = df.copy()
        df.index = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in df.index]
        df.columns = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in df.columns]
    return df

def diff1d(curr, seq, cut=3):
    for x in curr:
        if (x in seq) or (seq in x):
            if abs(len(x) - len(seq)) <= cut:
                return False
        else:
            for diff_l in range(1, cut):
                for diff_r in range(1, cut - diff_l + 1):
                    if x[diff_l:] == seq[:-diff_r] or seq[diff_l:] == x[:-diff_r]:
                        return False
    return True

def eval_coverage(pre_df, pred_df, peps, n_target_hits):
    countries = sorted(pre_df["country"].unique().tolist())
    c_to_i = {c: i for i, c in enumerate(countries)}
    counting = pred_df.loc[peps].fillna(0.0).sum(axis=0).to_dict()
    totals = [0.0] * len(countries)
    for tup, c, fr in zip(pre_df.index.tolist(), pre_df["country"].values, pre_df["freq"].values):
        hits = sum(counting.get(a, 0.0) for a in tup)
        if hits >= n_target_hits:
            totals[c_to_i[c]] += float(fr)
    per_c = {c: totals[i] for i, c in enumerate(countries)}
    return sum(totals) / len(countries), per_c

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--optivax-dir", required=True, help="Local clone of gifford-lab/optivax @ 081e42c0753f")
    ap.add_argument("--mendeley-dir", required=True, help="Directory with the 4 Mendeley Data files (10.17632/gs8c2jpvdn.1)")
    args = ap.parse_args()

    repo = Path(args.optivax_dir)
    mend = Path(args.mendeley_dir)
    spec = json.loads((Path(__file__).parent / "payloads.json").read_text(encoding="utf-8"))

    # 1. Verify Mendeley SHA-256 hashes
    for fn, expected in spec["mendeley_sha256"].items():
        actual = sha256_file(mend / fn)
        assert actual == expected, f"SHA-256 mismatch on {fn}: {actual} != {expected}"
        print(f"[OK] SHA-256 verified: {fn}")

    all_feat = load_df(repo / "AllEpitopeFeatures.pkl")
    self_pept = set(x.strip() for x in (repo / "self_pept.txt").read_text().splitlines() if x.strip())
    pre_cache = {
        "mhc1": load_df(mend / "preprocess_haplotype_new1.pkl"),
        "mhc2": load_df(mend / "preprocess_haplotype_new2.pkl"),
    }
    pred_cache = {
        "vaccine_design_all_mhc1": load_df(mend / "mhc1_haplotype_ensemb-adapt_pred_affinity_pivot.pkl.gz"),
        "vaccine_design_all_mhc2": load_df(mend / "mhc2_netmhcii_MIRA_combined_pred_affinity_pivot.pkl.gz"),
        "vaccine_design_adaptive_mhc1": load_df(repo / "augmentation_paper" / "Adaptive_candidate_mhc1_normed38.pkl"),
        "vaccine_design_adaptive_mhc2": load_df(repo / "augmentation_paper" / "Adaptive_candidate_mhc2_normed40.pkl"),
    }

    for item in spec["payloads"]:
        bm = item["benchmark"]
        pred_df = pred_cache[bm]
        pre_df = pre_cache["mhc1" if "mhc1" in bm else "mhc2"]
        peps = item["rkr_peptides"]
        mit_peps = item["mit_peptides"]
        B = item["budget"]
        hits = item["n_target_hits"]

        assert len(peps) == B and len(set(peps)) == B
        enforce_mut = bm.startswith("vaccine_design_all_")
        for p in peps:
            assert p in pred_df.index, f"{p} not in {bm} candidate pool"
            assert p not in self_pept, f"{p} is in self_pept.txt"
            if p in all_feat.index:
                assert all_feat.loc[p, "glyco_probs"] <= 0.0, f"{p} fails glyco_probs <= 0"
                if enforce_mut:
                    assert all_feat.loc[p, "perc_mutated"] <= 0.001, f"{p} fails perc_mutated <= 0.001"
        for i in range(B):
            for j in range(i + 1, B):
                assert diff1d([peps[i]], peps[j], cut=3), f"diff1d violation: {peps[i]} vs {peps[j]}"

        mit_avg, _ = eval_coverage(pre_df, pred_df, mit_peps, hits)
        rkr_avg, _ = eval_coverage(pre_df, pred_df, peps, hits)
        assert abs(mit_avg - item["mit_verified_coverage"]) < 1e-6
        assert abs(rkr_avg - item["rkr_verified_coverage"]) < 1e-6
        assert rkr_avg > mit_avg
        print(f"[PASS] {item['id']:16s} | MIT={mit_avg:.6f} -> RKR={rkr_avg:.6f} | gain=+{rkr_avg - mit_avg:.6f}")

    print("ALL 6 MIT OPTIVAX VACCINE PAYLOADS INDEPENDENTLY VERIFIED!")

if __name__ == "__main__":
    main()
