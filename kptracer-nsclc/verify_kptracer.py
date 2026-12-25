#!/usr/bin/env python3
"""
Independent verifier for RKR Medical KPTracer (Cell 2022, Zenodo 10.5281/zenodo.5847462)
NSCLC Lung Cancer Parsimony Tree Proofs.

Cross-checks SHA-256 of the Zenodo .nwk and character_matrix.txt files, verifies exact
leaf-set bijection, and recomputes exact irreversible CRISPR parsimony scores for both
published Cell 2022 trees and RKR Medical trees.

Usage:
  python verify_kptracer.py --kptracer-dir /path/to/extracted_KPTracer
"""
import argparse, hashlib, json, re
from pathlib import Path

def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

class Node:
    def __init__(self, name=""):
        self.name = name
        self.children = []

def parse_newick(s: str) -> Node:
    s = s.strip().rstrip(";").strip()
    stack = [Node("ROOT")]
    toks = re.findall(r"\(|\)|,|[^(),:;]+|:[^(),;]+", s)
    cur = stack[0]
    for tok in toks:
        if tok == "(":
            ch = Node(""); cur.children.append(ch); stack.append(ch); cur = ch
        elif tok == ",":
            stack.pop(); ch = Node(""); stack[-1].children.append(ch); stack.append(ch); cur = ch
        elif tok == ")":
            stack.pop(); cur = stack[-1]
        elif tok.startswith(":"):
            pass
        else:
            cur.name = tok.strip().strip("'\"")
    root = stack[0]
    while len(root.children) == 1 and not root.name:
        root = root.children[0]
    return root

def load_cm(p: Path):
    lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
    sep = "\t" if "\t" in lines[0] else ","
    out = {}
    for line in lines[1:]:
        parts = line.strip().split(sep)
        if len(parts) < 2: continue
        out[parts[0].strip()] = [-1 if v.strip() in ("", "-", "NA", "nan", "-1") else int(float(v.strip())) for v in parts[1:]]
    return out

def leaves(nd):
    if not nd.children: return [nd.name]
    out = []
    for ch in nd.children: out.extend(leaves(ch))
    return out

def score_tree(nd, cm):
    C = len(next(iter(cm.values())))
    def rec(u):
        if not u.children:
            return cm[u.name], 0
        csts, tot = [], 0
        for ch in u.children:
            st, sc = rec(ch)
            csts.append(st); tot += sc
        par = [-1] * C
        for c in range(C):
            vals = [st[c] for st in csts if st[c] != -1]
            if not vals:
                par[c] = -1
            elif all(v == vals[0] for v in vals):
                par[c] = vals[0]
            else:
                par[c] = 0
            for v in vals:
                if v > 0 and v != par[c]:
                    tot += 1
        return par, tot
    rvec, cost = rec(nd)
    cost += sum(1 for v in rvec if v > 0)
    return cost

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kptracer-dir", required=True, help="Directory containing KPTracer-Data/trees/...")
    args = ap.parse_args()
    root_dir = Path(args.kptracer_dir)
    spec = json.loads((Path(__file__).parent / "tumors.json").read_text(encoding="utf-8"))

    for t in spec["tumors"]:
        nwp = root_dir / t["nwk_file"]
        cmp = root_dir / t["cmat_file"]
        assert sha256_file(nwp) == t["nwk_sha256"], f"SHA-256 mismatch on {nwp}"
        assert sha256_file(cmp) == t["cmat_sha256"], f"SHA-256 mismatch on {cmp}"
        cm = load_cm(cmp)
        pub_t = parse_newick(nwp.read_text(encoding="utf-8", errors="replace"))
        rkr_t = parse_newick(t["rkr_newick"])
        pub_l, rkr_l = leaves(pub_t), leaves(rkr_t)
        assert len(pub_l) == len(set(pub_l)) == t["n_leaves"]
        assert set(pub_l) == set(rkr_l) and len(rkr_l) == t["n_leaves"]
        ps = score_tree(pub_t, cm)
        rs = score_tree(rkr_t, cm)
        assert ps == t["published_parsimony"] and rs == t["rkr_parsimony"] and rs < ps
        print(f"[PASS] {t['tumor']:14s} (L={t['n_leaves']:3d}, C={t['n_characters']:2d}) | Cell2022={ps} -> RKR={rs} (-{ps-rs} mutations, -{t['improvement_pct']:.2f}%)")
    print("ALL 4 NSCLC LUNG CANCER PARSIMONY TREES INDEPENDENTLY VERIFIED!")

if __name__ == "__main__":
    main()
