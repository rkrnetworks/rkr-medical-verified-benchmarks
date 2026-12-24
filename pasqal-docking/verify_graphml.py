#!/usr/bin/env python3
"""
Verifier for RKR_Medical_Pasqal_Docking_Records.lean against Pasqal's official .graphml files
pinned to commit fafb1f2 (https://github.com/pasqal-io/Molecular-Docking/tree/fafb1f2/data/instances).
Verifies: (1) .graphml SHA-256, (2) every node ID & 4-decimal weight, (3) every embedded Lean edge exists
in the .graphml, and (4) clique maximality (no outside vertex connects to all selected vertices).
"""
import hashlib, re, sys, urllib.parse, urllib.request, xml.etree.ElementTree as ET
from pathlib import Path

COMMIT = "fafb1f2"
EXPECTED = {
    ("erNodes",   "erEdges"):   ("Estrogen receptor.graphml",      "32fdd420a99e43c4718b3b24fb10e51a93a8cd35d6d4f15eda5f552dedc722b8", 122836),
    ("hspNodes",  "hspEdges"):  ("HSP90-alpha.graphml",            "ec8301055a9d3558420e88fcba05e48bdeaf98475b0ff080cf913169964a2db3", 58045),
    ("cdk2Nodes", "cdk2Edges"): ("CDK2.graphml",                   "d6afe61cdd8529f88fd159dbffc8dee4640370454e4580025b779082c1b88dc6", 184199),
    ("tsNodes",   "tsEdges"):   ("Thymidylate synthase.graphml",   "cd96e32da927e1db8b866ab2008512d5bc306b5c3bb1a97b0258b7407c2c1f6c", 191923),
    ("gpNodes",   "gpEdges"):   ("Glycogen phosphorylase.graphml", "73fd07bf22e42599c1321af2c7557d3e47c064aa343b65cf6c7715d690f4e86e", 132989),
    ("progNodes", "progEdges"): ("Progesterone receptor.graphml",  "d0f714af7d33999826e14e2734b7daf561018306718b1ee5ef71ece7a322f278", 167688),
}

lean_txt = Path(__file__).with_name("RKR_Medical_Pasqal_Docking_Records.lean").read_text(encoding="utf-8")
local_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else None

for (n_var, e_var), (fn, exp_sha, exp_tot) in EXPECTED.items():
    mn = re.search(rf"def {n_var}.*? := \[(.*?)\]", lean_txt, re.S)
    me = re.search(rf"def {e_var}.*? := \[(.*?)\]", lean_txt, re.S)
    assert mn and me, f"Missing {n_var} or {e_var}"
    pairs = [(u, int(w)) for u, w in re.findall(r'\("([^"]+)",\s*(\d+)\)', mn.group(1))]
    lean_edges = [(u, v) for u, v in re.findall(r'\("([^"]+)",\s*"([^"]+)"\)', me.group(1))]
    if local_dir is not None:
        raw = (local_dir / fn).read_bytes()
    else:
        url = f"https://raw.githubusercontent.com/pasqal-io/Molecular-Docking/{COMMIT}/data/instances/{urllib.parse.quote(fn)}"
        raw = urllib.request.urlopen(url, timeout=20).read()
    got_sha = hashlib.sha256(raw).hexdigest()
    assert got_sha == exp_sha, f"SHA-256 mismatch for {fn}: {got_sha} != {exp_sha}"
    ns = {"g": "http://graphml.graphdrawing.org/xmlns"}
    g = ET.fromstring(raw.decode("utf-8", "ignore")).find("g:graph", ns)
    w_map = {nd.attrib["id"]: int(round(float(nd.find("g:data", ns).text.strip()) * 10000.0)) for nd in g.findall("g:node", ns)}
    adj_full = {u: set() for u in w_map}
    for ed in g.findall("g:edge", ns):
        u, v = ed.attrib["source"], ed.attrib["target"]
        if u != v and u in adj_full and v in adj_full:
            adj_full[u].add(v); adj_full[v].add(u)
    sel = [u for u, _ in pairs]
    sel_set = set(sel)
    assert len(sel_set) == len(sel)
    for u, w in pairs:
        assert u in w_map and w_map[u] == w, f"Weight mismatch on {u} in {fn}"
    for u, v in lean_edges:
        assert u in adj_full and v in adj_full[u], f"Embedded Lean edge ({u}, {v}) not in {fn}"
    need = len(sel) * (len(sel) - 1) // 2
    assert len(lean_edges) == need, f"Edge count mismatch in {fn}: {len(lean_edges)}/{need}"
    ext = [u for u in w_map if u not in sel_set and sel_set.issubset(adj_full[u])]
    assert len(ext) == 0, f"Not maximal in {fn}: extendable by {ext}"
    tot = sum(w for _, w in pairs)
    assert tot == exp_tot
    print(f"PASS: {fn:30s} | SHA256 OK | |S|={len(sel):2d} | {len(lean_edges):3d}/{need:3d} edges | maximal=True | weight={tot/10000.0:.4f}")
print("ALL_6_GRAPHML_AND_MAXIMALITY_CHECKS_PASSED")
