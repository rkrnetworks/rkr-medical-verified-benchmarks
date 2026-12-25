/-!
# RKR Medical — Verified NSCLC Lung Cancer Parsimony Trees (KPTracer, Cell 2022)

Bare **Lean 4 (`v4.33.1`)**, no Mathlib, no `sorry`, no `native_decide` (only Lean's standard core `propext`).

For 4 real Non-Small-Cell Lung Cancer (NSCLC) tumors from MIT / Whitehead / UC Berkeley
(Yang et al., *Cell* 2022, Zenodo DOI `10.5281/zenodo.5847462`), this file embeds:
- The exact published *Cell* 2022 Cassiopeia phylogenetic tree (`pubTree`),
- The RKR Medical improved phylogenetic tree (`rkrTree`), and
- The exact cell-by-site integer CRISPR character matrix (`charMat`),
and proves by pure kernel reduction (`rfl`, standard propext only):
1. Exact leaf-set bijection (`checkLeaves`: both trees contain the exact same `N` cancer cells).
2. Exact irreversible CRISPR parsimony score of the published *Cell* 2022 tree.
3. Exact irreversible CRISPR parsimony score of the RKR Medical tree and strict improvement
   (`parsimony(rkrTree) < parsimony(pubTree)`).

Character encoding: `0` = missing (`-1`), `1` = unedited (`0`), `s + 1` (`>= 2`) = indel state `s > 0`.

Copyright (c) 2026 Ravipati Ajay Kumar, RKR Networks LLP. MIT License.
-/

namespace RKRKPTracerNSCLC

set_option maxRecDepth 8192
set_option maxHeartbeats 2000000

/-- Rooted phylogenetic tree (supports arbitrary multifurcations as in published Newick trees). -/
inductive Tree where
  | leaf (cell : Nat)
  | node (children : List Tree)

/-- Pure structural equality on `Nat` (standard propext only). -/
def natEq : Nat -> Nat -> Bool
  | 0, 0 => true
  | a + 1, b + 1 => natEq a b
  | _, _ => false

/-- Pure structural `a <= b` on `Nat` (standard propext only). -/
def natLe : Nat -> Nat -> Bool
  | 0, _ => true
  | _ + 1, 0 => false
  | a + 1, b + 1 => natLe a b

/-- Pure structural `a < b` on `Nat` (standard propext only). -/
def natLt (a b : Nat) : Bool := natLe (a + 1) b

/-- Irreversible CRISPR state combination for two child states (`0`=missing, `1`=unedited, `>=2`=indel). -/
def comb2 (a b : Nat) : Nat :=
  match a, b with
  | 0, y => y
  | x, 0 => x
  | x, y => if natEq x y then x else 1

/-- Combine a list of child state vectors element-wise. -/
def combVec2 : List Nat -> List Nat -> List Nat
  | [], ys => ys
  | xs, [] => xs
  | x :: xs, y :: ys => comb2 x y :: combVec2 xs ys

def combVecList : List (List Nat) -> List Nat
  | [] => []
  | [v] => v
  | v :: vs => combVec2 v (combVecList vs)

/-- Count mutations on edge `(par -> ch)`: +1 iff `ch >= 2` (indel) and `ch != par`. -/
def edgeCost : List Nat -> List Nat -> Nat
  | [], _ => 0
  | _, [] => 0
  | p :: ps, c :: cs =>
      let inc := match c with
        | 0 => 0
        | 1 => 0
        | _ => if natEq p c then 0 else 1
      inc + edgeCost ps cs

/-- Count mutations from unedited root (`1`) to top node `v`: +1 iff `c >= 2`. -/
def rootCost : List Nat -> Nat
  | [] => 0
  | c :: cs => (match c with | 0 => 0 | 1 => 0 | _ => 1) + rootCost cs

/-- Pure structural list indexing (standard propext only). -/
def getIdx : List (List Nat) -> Nat -> List Nat
  | [], _ => []
  | x :: _, 0 => x
  | _ :: xs, n + 1 => getIdx xs n

-- Bottom-up irreversible CRISPR parsimony evaluation returning `(stateVec, subtreeCost)`.
mutual
  def evalTree (mat : List (List Nat)) : Tree -> List Nat × Nat
    | Tree.leaf i => (getIdx mat i, 0)
    | Tree.node cs =>
        let res := evalList mat cs
        let vecs := res.map Prod.fst
        let subCost := res.foldl (fun acc p => acc + p.snd) 0
        let par := combVecList vecs
        let eCost := vecs.foldl (fun acc v => acc + edgeCost par v) 0
        (par, subCost + eCost)
  def evalList (mat : List (List Nat)) : List Tree -> List (List Nat × Nat)
    | [] => []
    | t :: ts => evalTree mat t :: evalList mat ts
end

/-- Total exact integer parsimony score of `t` on character matrix `mat`. -/
def parsimonyScore (mat : List (List Nat)) (t : Tree) : Nat :=
  let (rVec, subCost) := evalTree mat t
  subCost + rootCost rVec

-- Collect all leaf cell IDs of a tree.
mutual
  def leavesOf : Tree -> List Nat
    | Tree.leaf i => [i]
    | Tree.node cs => leavesOfList cs
  def leavesOfList : List Tree -> List Nat
    | [] => []
    | t :: ts => leavesOf t ++ leavesOfList ts
end

def memNat (x : Nat) : List Nat -> Bool
  | [] => false
  | y :: ys => natEq x y || memNat x ys

def allRangePresent (xs : List Nat) : Nat -> Bool
  | 0 => true
  | n + 1 => memNat n xs && allRangePresent xs n

/-- Verify `t` has exact leaf-set bijection with `{0, 1, ..., n-1}`. -/
def validLeafSet (n : Nat) (t : Tree) : Bool :=
  let ls := leavesOf t
  natEq ls.length n && allRangePresent ls n

/-- NSCLC Tumor `3703_NT_T2` (`L = 106` cells, `C = 67` CRISPR sites): Cell 2022 `319` -> RKR `282` (`-37`). -/
def t3703NT2Mat : List (List Nat) := [
  [4,4,10,3,3,3,3,3,3,3,3,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,5,7,3,3,1,3,3,8,3,3,3,3,3,4,0,0,0,3,3,3],
  [0,0,0,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,4,3,1,0,0,0,3,3,3,5,3,3,0,0,0,3,3,4,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0],
  [3,3,4,3,3,3,3,3,4,0,0,0,0,0,0,3,3,4,0,0,0,0,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,4,3,4,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,3,3,4,0,0,0,0,0,0,0,0,0,0,0,0,4,3,3],
  [3,3,8,3,3,3,5,3,6,0,0,0,0,0,0,3,3,0,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,5,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,9,0,0,0,0,0,0],
  [3,3,8,3,3,3,4,3,6,0,0,0,0,0,0,3,3,3,6,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,3,3,1,0,0,0,0,0,0],
  [3,3,8,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,3,3,7,0,0,0,4,4,4],
  [3,3,8,0,0,0,0,0,0,3,3,3,0,0,0,0,0,3,6,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,4,3,3,3,7,0,0,0,4,4,4],
  [3,3,5,3,3,3,3,3,3,3,3,3,4,5,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,4,3,3,0,0,0,0,0,0,3,3,4,3,4,3,3,3,5,0,0,0,3,3,3],
  [3,3,9,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,6,3,3,6,3,3,7,3,4,3,0,0,0,0,0,0,3,3,3],
  [3,3,5,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,5,5,6,3,3,3,3,3,3,3,3,3,0,0,0,3,3,5,3,3,4,3,3,3,3,3,5,0,0,0,3,3,3],
  [3,3,11,3,3,3,3,3,3,3,3,3,3,5,3,3,3,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,5,5,11,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,4,0,0,0,3,3,5,0,0,0,3,3,3],
  [3,3,4,3,3,3,3,3,5,0,0,0,0,0,0,3,3,3,5,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,3,4,3,3,3,3,0,0,0,0,0,0],
  [3,3,8,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,3,3,7,3,3,9,3,3,3,3,3,8,0,0,0,6,3,3],
  [3,3,13,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,8,1,3,3,3,3,3,3,3,3,3,3,3,8,3,3,8,3,3,12,3,3,3,0,0,0,6,5,4,7,3,3],
  [3,3,14,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,9,3,3,1,3,3,1,3,3,3,3,3,11,0,0,0,0,0,0],
  [3,3,6,3,3,3,3,3,3,3,3,3,3,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,5,3,3,1,3,3,6,3,3,3,3,3,6,3,1,4,0,0,0],
  [3,3,12,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,11,3,3,3,3,3,10,0,0,0,3,3,3],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,6,3,3,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0],
  [3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,0,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,5,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,5,4,4,3,3,3],
  [3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,4,4,4,3,3,3],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,4,4,4,3,3,3],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,3,3,3,4,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,3,4,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,3,3,5,3,3,3,3,3,3,3,3,3,4,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,3,10,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,0,0,0,4,3,3],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [0,0,0,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,4,0,0,0,0,0,0,3,3,3,5,4,3,3,3,3,4,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3,4,3,8,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,3,3,3,4,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,4,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,3,9,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,3,3,3,4,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,4,4,4,3,3,4,3,3,5,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,0,0,0,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0],
  [0,0,0,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,4,5,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,7,12,0,0,0,3,3,3,3,3,3,0,0,0,3,3,4,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,4,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,5,0,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,3,4,3,0,0,3,4,0,0,0,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,5,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,5,3,0,0,0,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,4,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,4,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,1,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,4,3,3,3,3,0,0,0,0,0,0],
  [3,3,7,3,3,3,0,0,0,3,3,3,0,0,0,4,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,4,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,1,3,3,3,3,3,3,3,3,3,0,0,0,3,3,4,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,0,0,0,4,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,4,4,4,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,4,3,3],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,7,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,5,0,0,0,0,0,0,3,3,3,4,0,0,0,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,0,0,3,4,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,4,4,4,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,3,3,3],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,4,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,3,3,4,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,4,3,3,3,0,0,0],
  [3,3,4,3,3,3,3,3,5,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,5,0,0,0,3,3,4,0,0,0,0,0,0],
  [3,3,4,0,0,0,0,0,0,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,3,10,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,4,3,3,3,0,0,0],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,3,3,5,3,3,3,3,3,4,3,3,3,4,3,3],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,0,4,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,4,3,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,3,3,4,0,0,0,0,0,0],
  [3,3,4,0,0,0,0,0,0,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,3,3,4,0,0,0,0,0,0,3,3,4,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,0,0,0,3,3,4,0,0,0,3,3,3,3,3,4,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,6,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,4,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,6,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,4,3,3,3,3,3,3],
  [3,3,4,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,4,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,3,3,4,0,0,0,0,0,0],
  [3,3,4,0,0,0,3,3,4,3,3,3,0,0,0,0,0,3,4,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,4,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,4,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,4,0,0,0,3,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,4,3,3,3,5,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,0,0,0,0,0,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,4,4,4,3,3,4,0,0,0,3,3,3,3,3,4,0,0,0,5,3,3],
  [3,3,4,3,3,3,3,3,4,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,1,3,3,3,3,3,3,3,3,3,0,0,0,3,3,4,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,0,0,0,3,3,4,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,1,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,3,3,4,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,3,3,4,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,3,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,3,6,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,0,0,0,1,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,3,6,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,3,3,3,5,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,0,0,0,3,3,3,4,0,0,0,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,3,3,3,0,0,0,4,4,4,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,5,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,3,9,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,3,3,5,3,3,3,3,3,3,3,3,3,5,3,3],
  [3,3,4,3,3,3,3,3,4,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,3,9,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,3,4,3,3,3,3,4,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,4,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,4,3,6,3,3,3,3,4,3,5,3,3,0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0],
  [3,3,4,0,0,0,0,0,0,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,5,3,0,0,0,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,6,6,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,3,3,10,3,3,3,3,3,3,3,3,3,4,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,4,6,6,3,3,3,3,3,3,3,3,3,4,4,4,0,0,0,0,0,0,3,3,3,3,3,3,3,3,3,4,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,6,6,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,3,3,3,4,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,6,6,3,3,3,3,3,3,3,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,3,3,3,4,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,5,3,3,4,4,4,3,3,4,0,0,0,0,0,0,0,0,0,0,0,0,4,3,3],
  [3,3,4,0,0,0,0,0,0,3,3,3,3,4,3,3,3,3,4,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,4,6,6,3,3,3,3,3,3,5,3,3,4,4,4,3,3,4,0,0,0,3,3,3,3,3,3,3,3,3,4,3,3],
  [3,3,4,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,5,3,3,0,0,0,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0],
  [0,0,0,3,3,3,3,3,4,3,3,3,0,0,0,3,3,0,4,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]
]
def t3703NT2PubTree : Tree := Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 0]], Tree.node [Tree.node [Tree.leaf 1]]]], Tree.node [Tree.node [Tree.leaf 2], Tree.node [Tree.node [Tree.leaf 3], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 4]]], Tree.node [Tree.node [Tree.node [Tree.leaf 5]], Tree.node [Tree.leaf 6]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 7]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 8]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 9]]], Tree.node [Tree.node [Tree.node [Tree.leaf 10]], Tree.node [Tree.node [Tree.leaf 11]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 12]]]]]]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 13]], Tree.node [Tree.node [Tree.node [Tree.leaf 14]], Tree.node [Tree.node [Tree.node [Tree.leaf 15]], Tree.node [Tree.leaf 16]], Tree.node [Tree.node [Tree.node [Tree.leaf 17]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 18]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 19], Tree.node [Tree.leaf 20]]], Tree.node [Tree.node [Tree.node [Tree.leaf 21]], Tree.node [Tree.leaf 22], Tree.node [Tree.leaf 23], Tree.node [Tree.node [Tree.leaf 24], Tree.node [Tree.leaf 25], Tree.node [Tree.node [Tree.leaf 26], Tree.leaf 27]]]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 28]], Tree.node [Tree.leaf 29]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 30]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 31], Tree.node [Tree.leaf 32]], Tree.node [Tree.node [Tree.leaf 33]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 34], Tree.leaf 35], Tree.leaf 36, Tree.leaf 37, Tree.leaf 38], Tree.node [Tree.node [Tree.node [Tree.leaf 39]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 40]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 41]]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 42]]]], Tree.node [Tree.node [Tree.node [Tree.leaf 43]]], Tree.node [Tree.node [Tree.leaf 44]], Tree.node [Tree.node [Tree.node [Tree.leaf 45]], Tree.leaf 46], Tree.node [Tree.node [Tree.node [Tree.leaf 47]], Tree.node [Tree.leaf 48], Tree.node [Tree.node [Tree.leaf 49]]]]], Tree.node [Tree.node [Tree.node [Tree.leaf 50]]]]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 51]]], Tree.node [Tree.node [Tree.leaf 52]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 53]]], Tree.node [Tree.node [Tree.leaf 54]]], Tree.node [Tree.node [Tree.node [Tree.leaf 55]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 56]]], Tree.node [Tree.node [Tree.leaf 57], Tree.node [Tree.node [Tree.leaf 58], Tree.node [Tree.node [Tree.leaf 59], Tree.node [Tree.leaf 60]]], Tree.node [Tree.node [Tree.leaf 61]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 62]], Tree.leaf 63]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 64]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 65]], Tree.node [Tree.leaf 66]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 67]]]]], Tree.node [Tree.node [Tree.leaf 68]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 69]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 70]]], Tree.node [Tree.node [Tree.leaf 71]], Tree.node [Tree.leaf 72]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 73]], Tree.leaf 74]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 75], Tree.node [Tree.leaf 76]], Tree.leaf 77]], Tree.leaf 78]]]], Tree.node [Tree.node [Tree.node [Tree.leaf 79]], Tree.node [Tree.node [Tree.node [Tree.leaf 80]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 81], Tree.node [Tree.node [Tree.leaf 82]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 83]], Tree.node [Tree.node [Tree.leaf 84]], Tree.node [Tree.node [Tree.leaf 85]], Tree.node [Tree.node [Tree.node [Tree.leaf 86], Tree.leaf 87]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 88]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 89]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 90]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 91], Tree.leaf 92]]], Tree.node [Tree.node [Tree.leaf 93]]], Tree.node [Tree.node [Tree.leaf 94]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 95]]]]]]]]]]]]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 96]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 97]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 98]]], Tree.node [Tree.node [Tree.node [Tree.leaf 99], Tree.leaf 100, Tree.leaf 101]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 102], Tree.leaf 103], Tree.node [Tree.node [Tree.leaf 104]], Tree.node [Tree.node [Tree.leaf 105]]]]]]]]]]]]]]]]]
def t3703NT2RkrTree : Tree := Tree.node [Tree.node [Tree.node [Tree.leaf 12, Tree.node [Tree.node [Tree.leaf 4, Tree.node [Tree.leaf 5, Tree.leaf 6]], Tree.leaf 7]], Tree.node [Tree.node [Tree.leaf 0, Tree.node [Tree.leaf 8, Tree.leaf 9]], Tree.node [Tree.node [Tree.leaf 13, Tree.node [Tree.node [Tree.leaf 14, Tree.node [Tree.leaf 15, Tree.leaf 16]], Tree.node [Tree.node [Tree.leaf 10, Tree.leaf 11], Tree.leaf 17]]], Tree.node [Tree.leaf 18, Tree.node [Tree.node [Tree.leaf 19, Tree.leaf 20], Tree.node [Tree.node [Tree.node [Tree.leaf 21, Tree.leaf 22], Tree.leaf 23], Tree.node [Tree.node [Tree.leaf 24, Tree.leaf 25], Tree.node [Tree.leaf 26, Tree.leaf 27]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 51, Tree.leaf 52], Tree.node [Tree.node [Tree.leaf 53, Tree.leaf 54], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 47, Tree.leaf 28], Tree.leaf 29], Tree.leaf 30], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 31, Tree.leaf 32], Tree.leaf 33], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 34, Tree.leaf 35], Tree.leaf 36], Tree.leaf 37], Tree.leaf 38], Tree.leaf 39]], Tree.leaf 40], Tree.leaf 41]], Tree.leaf 55]]], Tree.node [Tree.node [Tree.node [Tree.leaf 50, Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 56, Tree.node [Tree.node [Tree.leaf 57, Tree.node [Tree.leaf 58, Tree.node [Tree.leaf 59, Tree.leaf 60]]], Tree.leaf 61]], Tree.node [Tree.leaf 62, Tree.leaf 63]], Tree.leaf 64], Tree.node [Tree.node [Tree.node [Tree.leaf 65, Tree.leaf 66], Tree.leaf 67], Tree.leaf 68]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 69, Tree.node [Tree.node [Tree.leaf 70, Tree.leaf 71], Tree.leaf 72]], Tree.node [Tree.node [Tree.leaf 73, Tree.leaf 74], Tree.node [Tree.node [Tree.node [Tree.leaf 75, Tree.leaf 76], Tree.leaf 77], Tree.leaf 78]]], Tree.node [Tree.leaf 79, Tree.leaf 80]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 81, Tree.leaf 82], Tree.node [Tree.node [Tree.node [Tree.leaf 83, Tree.leaf 84], Tree.leaf 85], Tree.node [Tree.leaf 86, Tree.leaf 87]]], Tree.leaf 88], Tree.node [Tree.leaf 89, Tree.leaf 90]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 91, Tree.leaf 92], Tree.leaf 93], Tree.leaf 94], Tree.leaf 95]]]], Tree.leaf 1]], Tree.node [Tree.node [Tree.node [Tree.leaf 96, Tree.node [Tree.node [Tree.leaf 97, Tree.node [Tree.leaf 98, Tree.node [Tree.node [Tree.leaf 99, Tree.leaf 100], Tree.leaf 101]]], Tree.node [Tree.node [Tree.node [Tree.leaf 102, Tree.leaf 103], Tree.leaf 104], Tree.leaf 105]]], Tree.leaf 2], Tree.node [Tree.leaf 3, Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 42, Tree.leaf 43], Tree.leaf 44], Tree.node [Tree.leaf 45, Tree.leaf 46]], Tree.node [Tree.leaf 48, Tree.leaf 49]]]]]]

theorem t3703NT2_pub_leaves : validLeafSet 106 t3703NT2PubTree = true := rfl
theorem t3703NT2_rkr_leaves : validLeafSet 106 t3703NT2RkrTree = true := rfl
theorem t3703NT2_pub_score : parsimonyScore t3703NT2Mat t3703NT2PubTree = 319 := rfl
theorem t3703NT2_rkr_score : parsimonyScore t3703NT2Mat t3703NT2RkrTree = 282 := rfl
theorem t3703NT2_beats_cell2022 : natLt (parsimonyScore t3703NT2Mat t3703NT2RkrTree) (parsimonyScore t3703NT2Mat t3703NT2PubTree) = true := rfl

/-- NSCLC Tumor `3467_Lkb1_T1` (`L = 116` cells, `C = 27` CRISPR sites): Cell 2022 `376` -> RKR `363` (`-13`). -/
def t3467Lkb1Mat : List (List Nat) := [
  [5,13,12,3,3,3,8,8,9,13,17,6,11,11,9,13,10,13,10,13,9,13,12,13,0,0,0],
  [0,0,0,0,0,0,8,8,9,4,10,10,0,0,0,8,7,9,0,0,0,10,10,10,8,8,7],
  [7,4,1,0,0,0,7,7,8,0,0,0,5,6,6,6,6,1,0,0,0,9,9,17,6,6,5],
  [7,4,1,0,0,0,7,7,8,0,0,0,5,6,6,6,6,3,3,6,1,9,9,1,6,6,5],
  [9,10,10,0,0,0,0,0,0,9,11,6,0,0,0,9,6,10,0,0,0,11,4,4,0,0,0],
  [8,9,8,0,0,0,0,0,0,6,9,9,6,7,1,7,6,6,4,7,6,0,0,0,7,7,6],
  [8,9,8,0,0,0,0,0,0,6,9,9,6,7,3,7,6,15,4,1,8,0,0,0,7,7,6],
  [3,3,3,3,3,3,3,3,3,3,3,1,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0],
  [3,3,3,0,0,0,3,3,12,12,16,14,8,8,11,12,9,12,9,12,11,0,0,0,6,9,12],
  [3,3,3,7,9,1,3,3,4,12,16,14,8,8,1,12,9,12,9,12,11,12,11,5,6,9,3],
  [0,0,0,0,0,0,0,0,0,12,16,14,0,0,0,12,9,12,9,12,1,12,11,5,6,9,10],
  [3,14,13,0,0,0,0,0,0,10,12,7,0,0,0,0,0,0,0,0,0,14,13,14,6,9,8],
  [0,0,0,5,7,8,0,0,0,10,12,7,8,8,8,0,0,0,0,0,0,0,0,0,6,9,8],
  [6,8,6,0,0,0,6,6,6,5,7,7,0,0,0,0,0,0,4,4,4,7,7,8,5,5,4],
  [6,8,6,0,0,0,6,6,6,5,7,7,0,0,0,0,0,0,4,4,4,7,7,11,5,5,11],
  [3,15,1,0,0,0,0,0,0,14,18,15,0,0,0,4,7,9,12,4,4,0,0,0,0,0,0],
  [3,15,1,0,0,0,10,9,11,14,18,15,11,13,10,16,7,9,12,4,4,0,0,0,0,0,0],
  [8,15,1,0,0,0,10,9,10,14,18,15,1,13,3,15,7,9,12,4,4,0,0,0,0,0,0],
  [5,7,5,0,0,0,5,5,5,5,6,7,0,0,0,3,3,5,6,8,7,6,6,8,4,4,3],
  [5,7,5,3,5,10,5,5,5,5,6,7,7,5,4,3,3,5,6,8,7,6,6,12,4,4,3],
  [5,7,5,0,0,0,5,5,5,5,6,8,0,0,0,3,3,5,0,0,0,10,6,11,4,4,3],
  [5,7,5,3,5,1,5,5,5,5,6,8,7,5,4,3,3,5,0,0,0,10,6,11,4,4,3],
  [5,7,5,0,0,0,5,5,5,5,6,7,0,0,0,0,0,0,0,0,0,0,0,0,4,4,3],
  [5,7,5,0,0,0,5,5,5,5,6,7,4,5,4,3,3,5,0,0,0,0,0,0,4,4,3],
  [5,7,5,0,0,0,5,5,5,0,0,0,4,5,4,3,3,5,0,0,0,6,6,9,4,4,3],
  [5,7,5,0,0,0,5,5,5,5,6,7,4,5,4,3,3,5,0,0,0,6,6,7,4,4,3],
  [5,7,5,0,0,0,5,5,5,5,6,7,4,5,4,3,3,5,6,8,7,6,6,5,4,4,3],
  [5,7,5,0,0,0,5,5,5,5,6,7,4,5,4,3,3,5,6,8,7,6,6,16,4,4,3],
  [5,7,5,0,0,0,5,5,5,5,6,7,4,5,4,3,3,5,6,8,7,6,6,18,4,4,3],
  [5,7,5,3,5,1,5,5,5,5,6,7,4,5,4,3,3,5,0,0,0,0,0,0,4,4,3],
  [5,7,5,3,5,1,5,5,5,5,6,7,4,5,4,3,3,5,0,0,0,0,0,0,4,4,3],
  [3,5,4,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4,4,4,3,3,3],
  [3,5,4,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4,4,4,3,3,3],
  [3,5,4,3,6,5,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4,4,4,3,3,3],
  [3,5,4,3,6,5,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4,4,4,3,3,3],
  [3,5,4,3,6,5,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4,4,4,3,3,3],
  [4,4,5,0,0,0,4,4,7,0,0,0,0,0,0,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,13,12,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,0,0,0,8,8,3,0,0,0],
  [4,4,5,0,0,0,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,5,4,4,6,4,4,7,4,8,3,1,4,5,4,4,7,5,5,5,8,8,3,0,0,0],
  [4,4,7,4,4,7,4,4,7,4,8,3,1,4,7,4,4,3,5,5,5,8,8,3,0,0,0],
  [4,4,7,0,0,0,4,4,7,4,8,3,1,4,7,4,4,8,5,5,5,8,8,3,0,0,0],
  [4,4,7,4,4,7,4,4,7,4,8,3,1,4,7,4,4,8,5,5,5,8,8,3,0,0,0],
  [4,4,5,0,0,0,4,4,4,4,4,3,1,4,3,4,4,3,3,3,3,3,3,3,0,0,0],
  [4,4,9,4,4,4,4,4,4,4,4,3,1,4,3,4,4,3,3,3,3,3,3,3,0,0,0],
  [4,4,1,4,4,4,4,4,4,4,4,3,1,4,3,4,4,3,3,3,3,3,3,3,0,0,0],
  [4,4,1,4,4,4,4,4,4,4,4,3,1,4,3,4,4,3,3,3,3,3,3,3,0,0,0],
  [4,4,1,4,4,4,4,4,4,4,4,3,1,4,3,4,4,3,3,3,3,3,3,3,0,0,0],
  [4,4,1,4,4,4,4,4,4,4,4,3,1,4,3,4,4,3,3,3,3,3,3,3,0,0,0],
  [4,4,1,4,4,4,4,4,4,4,4,3,1,4,3,4,4,3,3,3,3,3,3,3,0,0,0],
  [4,4,1,4,4,4,4,4,4,4,4,3,1,4,3,4,4,3,3,3,3,3,3,3,0,0,0],
  [0,0,0,4,4,4,4,4,4,4,13,12,1,4,3,0,0,0,0,0,0,3,3,3,0,0,0],
  [0,0,0,0,0,0,4,4,4,4,13,12,1,4,3,4,4,3,3,3,3,3,3,3,0,0,0],
  [12,15,14,0,0,0,0,0,0,0,0,0,11,12,3,14,11,14,11,15,10,0,0,0,3,3,1],
  [10,11,5,6,8,9,8,9,10,11,14,1,9,9,3,10,7,9,7,10,6,0,0,0,0,0,0],
  [11,12,11,0,0,0,9,10,1,5,15,1,10,10,1,11,8,3,8,11,1,0,0,0,6,10,9],
  [5,6,5,0,0,0,1,1,1,5,5,4,1,1,1,1,1,1,1,1,1,5,5,5,1,1,1],
  [5,6,15,0,0,0,0,0,0,5,5,7,0,0,0,5,5,16,0,0,0,5,5,1,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,13,0,0,0,5,5,11,6,9,8,5,5,6,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,5,0,0,0,5,5,3,0,0,0,5,5,6,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,5,0,0,0,5,5,3,0,0,0,5,5,6,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,5,0,0,0,5,5,3,0,0,0,5,5,6,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,5,0,0,0,5,5,3,0,0,0,5,5,6,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,5,0,0,0,5,5,3,0,0,0,5,5,6,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,5,0,0,0,5,5,3,0,0,0,5,5,6,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,7,0,0,0,5,5,6,0,0,0,5,5,6,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,8,0,0,0,5,5,6,0,0,0,5,5,6,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,0,0,0,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,3,6,5,0,0,0,5,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,7,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,7,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,7,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,7,5,4,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,7,5,4,0,0,0,5,5,4,0,0,0,5,5,5,4,4,3],
  [5,6,5,0,0,0,0,0,0,5,5,13,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,6,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,6,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,6,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,6,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,6,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,6,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,1,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,11,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,11,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,11,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,11,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,11,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,11,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,11,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,11,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,5,5,11,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0],
  [5,6,5,0,0,0,0,0,0,8,5,11,0,0,0,5,5,4,0,0,0,5,5,5,0,0,0]
]
def t3467Lkb1PubTree : Tree := Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 0]], Tree.node [Tree.node [Tree.leaf 1]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 2]], Tree.node [Tree.leaf 3]], Tree.node [Tree.node [Tree.leaf 4]]]], Tree.node [Tree.node [Tree.leaf 5], Tree.node [Tree.leaf 6]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 7]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 8]], Tree.node [Tree.leaf 9]], Tree.node [Tree.node [Tree.node [Tree.leaf 10]]]]]], Tree.node [Tree.node [Tree.node [Tree.leaf 11]], Tree.node [Tree.node [Tree.leaf 12]]]], Tree.node [Tree.node [Tree.leaf 13], Tree.node [Tree.leaf 14]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 15]], Tree.node [Tree.leaf 16]], Tree.node [Tree.leaf 17]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 18]], Tree.node [Tree.leaf 19]], Tree.node [Tree.node [Tree.node [Tree.leaf 20], Tree.leaf 21]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 22], Tree.node [Tree.leaf 23], Tree.node [Tree.node [Tree.node [Tree.leaf 24]], Tree.node [Tree.leaf 25]], Tree.node [Tree.leaf 26], Tree.node [Tree.leaf 27], Tree.node [Tree.leaf 28]], Tree.node [Tree.node [Tree.leaf 29, Tree.leaf 30]]]]]], Tree.node [Tree.node [Tree.node [Tree.leaf 31, Tree.leaf 32], Tree.node [Tree.leaf 33, Tree.leaf 34, Tree.leaf 35]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 36], Tree.leaf 37], Tree.node [Tree.node [Tree.leaf 38], Tree.node [Tree.leaf 39], Tree.leaf 40, Tree.leaf 41, Tree.leaf 42, Tree.leaf 43, Tree.leaf 44, Tree.leaf 45, Tree.leaf 46, Tree.leaf 47, Tree.leaf 48, Tree.leaf 49, Tree.leaf 50, Tree.leaf 51, Tree.leaf 52, Tree.leaf 53]]], Tree.node [Tree.node [Tree.node [Tree.leaf 54], Tree.node [Tree.node [Tree.leaf 55], Tree.leaf 56]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 57], Tree.node [Tree.leaf 58], Tree.leaf 59, Tree.leaf 60, Tree.leaf 61, Tree.leaf 62, Tree.leaf 63, Tree.leaf 64], Tree.node [Tree.node [Tree.leaf 65], Tree.node [Tree.leaf 66]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 67]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 68]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 69]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 70]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 71]], Tree.node [Tree.node [Tree.node [Tree.leaf 72]], Tree.node [Tree.node [Tree.leaf 73, Tree.leaf 74, Tree.leaf 75, Tree.leaf 76, Tree.leaf 77, Tree.leaf 78]], Tree.node [Tree.node [Tree.node [Tree.leaf 79], Tree.node [Tree.leaf 80]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 81], Tree.leaf 82, Tree.leaf 83, Tree.leaf 84, Tree.leaf 85, Tree.leaf 86, Tree.leaf 87, Tree.leaf 88, Tree.leaf 89, Tree.leaf 90, Tree.leaf 91], Tree.node [Tree.leaf 92]]], Tree.node [Tree.node [Tree.node [Tree.leaf 93, Tree.leaf 94, Tree.leaf 95, Tree.leaf 96], Tree.node [Tree.leaf 97]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 98], Tree.node [Tree.leaf 99, Tree.leaf 100, Tree.leaf 101, Tree.leaf 102, Tree.leaf 103, Tree.leaf 104], Tree.leaf 105]]], Tree.node [Tree.node [Tree.node [Tree.leaf 106, Tree.leaf 107, Tree.leaf 108, Tree.leaf 109, Tree.leaf 110, Tree.leaf 111, Tree.leaf 112, Tree.leaf 113, Tree.leaf 114], Tree.node [Tree.leaf 115]]]]]]]]]
def t3467Lkb1RkrTree : Tree := Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 2, Tree.leaf 3], Tree.node [Tree.leaf 5, Tree.leaf 6]], Tree.node [Tree.node [Tree.leaf 7, Tree.node [Tree.node [Tree.leaf 8, Tree.leaf 9], Tree.leaf 10]], Tree.node [Tree.leaf 11, Tree.leaf 12]]], Tree.node [Tree.leaf 68, Tree.node [Tree.node [Tree.leaf 15, Tree.leaf 16], Tree.leaf 17]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 36, Tree.leaf 37], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 38, Tree.leaf 39], Tree.leaf 40], Tree.leaf 41], Tree.leaf 42], Tree.leaf 43], Tree.leaf 44], Tree.leaf 45], Tree.leaf 46], Tree.leaf 47], Tree.leaf 48], Tree.leaf 49], Tree.leaf 50], Tree.leaf 51], Tree.leaf 52], Tree.leaf 53]], Tree.node [Tree.leaf 54, Tree.node [Tree.leaf 55, Tree.leaf 56]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 57, Tree.leaf 58], Tree.leaf 59], Tree.leaf 60], Tree.leaf 61], Tree.leaf 62], Tree.leaf 63], Tree.leaf 64], Tree.node [Tree.leaf 65, Tree.leaf 66]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 22, Tree.leaf 23], Tree.node [Tree.leaf 24, Tree.leaf 25]], Tree.leaf 26], Tree.leaf 27], Tree.leaf 28], Tree.node [Tree.leaf 29, Tree.leaf 30]], Tree.leaf 18], Tree.leaf 19], Tree.node [Tree.leaf 20, Tree.leaf 21]], Tree.node [Tree.node [Tree.leaf 13, Tree.leaf 14], Tree.leaf 69]], Tree.node [Tree.node [Tree.leaf 0, Tree.leaf 1], Tree.node [Tree.node [Tree.node [Tree.leaf 4, Tree.leaf 67], Tree.node [Tree.node [Tree.leaf 31, Tree.leaf 32], Tree.node [Tree.node [Tree.leaf 33, Tree.leaf 34], Tree.leaf 35]]], Tree.node [Tree.leaf 70, Tree.node [Tree.node [Tree.leaf 71, Tree.node [Tree.node [Tree.leaf 72, Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 73, Tree.leaf 74], Tree.leaf 75], Tree.leaf 76], Tree.leaf 77], Tree.leaf 78]], Tree.node [Tree.leaf 79, Tree.leaf 80]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 81, Tree.leaf 82], Tree.leaf 83], Tree.leaf 84], Tree.leaf 85], Tree.leaf 86], Tree.leaf 87], Tree.leaf 88], Tree.leaf 89], Tree.leaf 90], Tree.leaf 91], Tree.leaf 92], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 93, Tree.leaf 94], Tree.leaf 95], Tree.leaf 96], Tree.leaf 97]], Tree.node [Tree.node [Tree.leaf 98, Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 99, Tree.leaf 100], Tree.leaf 101], Tree.leaf 102], Tree.leaf 103], Tree.leaf 104]], Tree.leaf 105]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 106, Tree.leaf 107], Tree.leaf 108], Tree.leaf 109], Tree.leaf 110], Tree.leaf 111], Tree.leaf 112], Tree.leaf 113], Tree.leaf 114], Tree.leaf 115]]]]]]]]

theorem t3467Lkb1_pub_leaves : validLeafSet 116 t3467Lkb1PubTree = true := rfl
theorem t3467Lkb1_rkr_leaves : validLeafSet 116 t3467Lkb1RkrTree = true := rfl
theorem t3467Lkb1_pub_score : parsimonyScore t3467Lkb1Mat t3467Lkb1PubTree = 376 := rfl
theorem t3467Lkb1_rkr_score : parsimonyScore t3467Lkb1Mat t3467Lkb1RkrTree = 363 := rfl
theorem t3467Lkb1_beats_cell2022 : natLt (parsimonyScore t3467Lkb1Mat t3467Lkb1RkrTree) (parsimonyScore t3467Lkb1Mat t3467Lkb1PubTree) = true := rfl

/-- NSCLC Tumor `3505_Lkb1_T2` (`L = 119` cells, `C = 35` CRISPR sites): Cell 2022 `410` -> RKR `400` (`-10`). -/
def t3505Lkb1Mat : List (List Nat) := [
  [9,8,5,10,1,1,6,9,1,0,0,0,8,9,1,7,6,6,5,3,3,5,6,10,7,4,1,9,1,4,4,5,0,0,0],
  [10,9,8,4,13,14,9,10,8,0,0,0,9,10,9,8,9,9,0,0,0,0,0,0,9,7,3,10,5,7,8,5,3,8,1],
  [0,0,0,0,0,0,6,10,9,11,9,8,9,10,9,6,9,9,0,0,0,0,0,0,9,10,0,0,0,8,8,5,6,12,8],
  [7,5,6,7,9,8,6,7,1,3,6,1,4,6,8,0,0,0,0,0,0,6,4,6,6,5,0,0,0,0,0,0,0,0,0],
  [8,7,1,7,12,10,6,6,7,3,7,6,7,8,11,0,0,0,0,0,0,3,4,9,6,4,1,8,5,7,7,8,3,9,5],
  [6,5,5,7,7,1,0,0,0,3,5,1,6,4,7,0,0,0,0,0,0,6,4,5,6,3,1,6,5,5,5,10,6,8,1],
  [6,6,7,4,10,1,0,0,0,0,0,0,3,7,9,6,7,7,6,6,5,7,5,1,8,6,0,0,0,0,0,0,0,0,0],
  [5,6,1,0,0,0,7,5,6,0,0,0,3,7,10,6,8,8,6,7,5,8,5,9,7,8,6,7,1,6,6,11,6,9,5],
  [5,6,1,0,0,0,7,5,6,10,8,1,3,7,10,6,8,8,6,7,7,8,5,8,7,9,1,7,1,6,6,11,6,4,1],
  [5,6,6,0,0,0,7,5,6,0,0,0,3,7,10,6,8,8,6,7,1,8,5,7,7,1,0,0,0,6,6,11,1,1,1],
  [0,0,0,6,8,7,6,6,5,0,0,0,5,5,5,0,0,0,3,5,6,0,0,0,7,4,0,0,0,0,0,0,0,0,0],
  [5,4,4,6,6,1,5,3,4,0,0,0,5,3,6,5,6,6,5,4,5,0,0,0,5,3,0,0,0,4,4,9,0,0,0],
  [5,4,4,0,0,0,0,0,0,0,0,0,5,3,14,9,6,6,5,4,1,11,3,11,5,3,5,11,1,4,4,14,0,0,0],
  [6,4,4,11,15,1,0,0,0,3,4,7,4,3,5,5,6,6,0,0,0,12,3,8,5,3,6,12,7,4,4,8,0,0,0],
  [4,4,4,3,3,1,4,5,1,3,4,5,5,3,4,5,5,5,5,4,4,5,3,4,5,3,3,6,5,4,4,5,0,0,0],
  [4,4,4,8,11,9,8,8,5,7,4,1,5,3,5,0,0,0,5,4,4,9,3,8,5,3,0,0,0,4,4,5,0,0,0],
  [3,3,3,0,0,0,3,4,3,5,3,4,4,3,3,0,0,0,4,3,3,4,3,3,4,3,1,7,6,3,3,12,6,5,3],
  [3,3,3,3,3,1,3,4,3,5,3,4,4,3,5,4,4,4,4,3,3,4,3,3,4,3,1,7,1,3,3,7,1,4,3],
  [3,3,3,0,0,0,3,4,3,5,3,4,4,3,5,4,4,4,4,3,3,4,3,3,4,3,6,7,1,3,3,1,1,11,3],
  [3,3,3,6,14,6,3,4,3,1,3,4,4,3,13,4,4,4,4,3,3,4,3,3,4,3,1,7,1,3,3,13,3,10,3],
  [3,3,3,0,0,0,3,4,3,6,3,4,4,3,1,4,4,4,4,3,3,4,3,3,4,3,3,7,1,3,3,13,1,4,3],
  [3,3,3,4,4,1,3,4,3,3,3,4,4,3,1,4,4,4,4,3,3,4,3,3,4,3,1,7,1,3,3,1,3,1,3],
  [3,3,3,4,4,1,3,4,3,1,3,4,4,3,1,4,4,4,4,3,3,4,3,3,4,3,1,7,1,3,3,1,3,1,3],
  [3,3,3,1,4,1,0,0,0,3,3,4,0,0,0,4,4,4,4,3,3,4,3,3,4,3,1,7,1,3,3,6,3,1,3],
  [3,3,3,0,0,0,0,0,0,3,3,4,0,0,0,4,4,4,4,3,3,4,3,3,4,3,1,7,1,3,3,1,0,0,0],
  [3,3,3,6,4,6,3,4,3,3,3,4,4,3,1,4,4,4,4,3,3,4,3,3,4,3,1,7,1,3,3,1,0,0,0],
  [3,3,3,1,4,11,3,4,3,3,3,4,4,3,9,4,4,4,4,3,3,4,3,3,4,3,0,0,0,3,3,1,0,0,0],
  [3,3,3,4,4,4,3,4,3,3,3,4,4,3,1,4,4,4,4,3,3,4,3,3,4,3,3,4,4,3,3,1,3,5,3],
  [3,3,3,4,4,1,3,4,3,3,3,4,0,0,0,4,4,4,4,3,3,4,3,3,4,3,1,4,4,3,3,15,0,0,0],
  [3,3,3,12,4,1,3,4,3,3,3,4,4,3,5,4,4,4,4,3,3,4,3,3,4,3,1,4,4,0,0,0,0,0,0],
  [3,3,3,5,5,5,0,0,0,3,3,4,4,11,15,4,4,4,4,3,3,4,3,3,4,3,1,1,4,3,3,1,1,6,3],
  [3,3,3,0,0,0,0,0,0,9,3,4,4,3,1,4,4,4,4,3,3,4,3,3,4,3,4,5,4,3,3,1,1,6,3],
  [3,3,3,5,5,5,0,0,0,3,3,4,4,3,1,4,4,4,4,3,3,4,3,3,4,3,1,5,4,3,3,9,6,6,3],
  [3,3,3,5,5,5,0,0,0,4,3,4,4,3,1,4,4,4,4,3,3,4,3,3,4,3,1,5,4,3,3,4,1,6,3],
  [3,3,3,5,5,5,0,0,0,9,3,4,4,3,1,4,4,4,4,3,3,4,3,3,4,3,1,7,1,3,3,1,1,6,3],
  [3,3,3,0,0,0,0,0,0,6,3,4,4,3,1,4,4,4,4,3,3,4,3,3,4,3,0,0,0,3,3,8,0,0,0],
  [3,3,3,0,0,0,3,4,3,6,3,4,4,3,12,4,4,4,4,3,3,4,3,3,4,3,1,7,1,3,3,1,0,0,0],
  [3,3,3,0,0,0,3,4,3,3,3,4,0,0,0,4,4,4,4,3,3,4,3,3,4,3,4,4,4,3,3,1,0,0,0],
  [3,3,3,4,7,1,3,4,3,3,3,4,0,0,0,4,4,4,4,3,3,4,3,3,4,3,1,4,4,3,3,1,0,0,0],
  [3,3,3,0,0,0,3,4,3,3,3,4,4,3,5,4,4,4,4,3,3,4,3,3,4,3,0,0,0,3,3,5,5,7,1],
  [3,3,3,9,4,6,3,3,3,3,3,3,3,3,3,6,3,3,3,3,3,3,3,3,3,3,1,7,1,3,3,3,3,4,1],
  [3,3,3,9,4,11,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,3,3,3,0,0,0],
  [3,3,3,9,4,11,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,11,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,11,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,12,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,15,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,16,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,6,3,3,3,8,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,6,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,3,3,3,0,0,0],
  [3,3,3,9,4,14,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,3,9,4,13,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,9,4,13,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,4,1],
  [0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,0,0,3,3,3,0,0,0,3,4,1],
  [0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,4,1],
  [0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,4],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,6],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,7],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,10,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,10,3,3,3,3,3,3,3,3,3,3,3,4,1],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,1]
]
def t3505Lkb1PubTree : Tree := Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 0], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 1]], Tree.node [Tree.node [Tree.leaf 2]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 3]], Tree.node [Tree.leaf 4]]], Tree.node [Tree.leaf 5]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 6]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 7]], Tree.node [Tree.leaf 8]], Tree.node [Tree.node [Tree.leaf 9]]]]], Tree.node [Tree.node [Tree.leaf 10], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 11]], Tree.node [Tree.node [Tree.leaf 12]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 13]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 14]], Tree.node [Tree.node [Tree.leaf 15]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 16]]], Tree.node [Tree.node [Tree.node [Tree.leaf 17]], Tree.node [Tree.node [Tree.leaf 18]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 19]], Tree.node [Tree.leaf 20]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 21], Tree.leaf 22], Tree.node [Tree.node [Tree.node [Tree.leaf 23]], Tree.node [Tree.node [Tree.leaf 24], Tree.node [Tree.leaf 25]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 26]]], Tree.node [Tree.node [Tree.node [Tree.leaf 27]], Tree.node [Tree.node [Tree.leaf 28]]], Tree.node [Tree.node [Tree.node [Tree.leaf 29]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 30]], Tree.node [Tree.node [Tree.node [Tree.leaf 31]], Tree.node [Tree.node [Tree.node [Tree.leaf 32]]], Tree.node [Tree.leaf 33]]], Tree.node [Tree.node [Tree.node [Tree.leaf 34], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 35]], Tree.node [Tree.leaf 36]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 37], Tree.node [Tree.leaf 38]], Tree.node [Tree.node [Tree.node [Tree.leaf 39]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 40]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 41]], Tree.leaf 42, Tree.leaf 43, Tree.leaf 44], Tree.node [Tree.leaf 45], Tree.node [Tree.leaf 46], Tree.node [Tree.leaf 47], Tree.leaf 48, Tree.leaf 49, Tree.leaf 50, Tree.leaf 51, Tree.leaf 52, Tree.leaf 53], Tree.node [Tree.node [Tree.node [Tree.leaf 54]], Tree.node [Tree.leaf 55]], Tree.node [Tree.node [Tree.node [Tree.leaf 56], Tree.node [Tree.leaf 57]]]], Tree.node [Tree.node [Tree.node [Tree.leaf 58], Tree.node [Tree.leaf 59]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 60], Tree.node [Tree.leaf 61, Tree.leaf 62], Tree.leaf 63, Tree.leaf 64], Tree.node [Tree.leaf 65, Tree.leaf 66]], Tree.node [Tree.node [Tree.leaf 67, Tree.leaf 68], Tree.node [Tree.node [Tree.leaf 69], Tree.node [Tree.leaf 70], Tree.node [Tree.node [Tree.node [Tree.leaf 71], Tree.leaf 72], Tree.leaf 73, Tree.leaf 74], Tree.node [Tree.leaf 75], Tree.node [Tree.leaf 76], Tree.node [Tree.leaf 77], Tree.leaf 78, Tree.leaf 79, Tree.leaf 80, Tree.leaf 81, Tree.leaf 82, Tree.leaf 83, Tree.leaf 84, Tree.leaf 85, Tree.leaf 86, Tree.leaf 87, Tree.leaf 88, Tree.leaf 89, Tree.leaf 90, Tree.leaf 91, Tree.leaf 92, Tree.leaf 93, Tree.leaf 94, Tree.leaf 95, Tree.leaf 96, Tree.leaf 97, Tree.leaf 98, Tree.leaf 99, Tree.leaf 100, Tree.leaf 101, Tree.leaf 102, Tree.leaf 103, Tree.leaf 104, Tree.leaf 105, Tree.leaf 106, Tree.leaf 107, Tree.leaf 108, Tree.leaf 109, Tree.leaf 110, Tree.leaf 111, Tree.leaf 112, Tree.leaf 113, Tree.leaf 114, Tree.leaf 115], Tree.node [Tree.leaf 116, Tree.leaf 117]]], Tree.node [Tree.node [Tree.node [Tree.leaf 118]]]]]]]]]]
def t3505Lkb1RkrTree : Tree := Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 1, Tree.leaf 2], Tree.node [Tree.leaf 4, Tree.node [Tree.leaf 3, Tree.leaf 5]]], Tree.node [Tree.leaf 6, Tree.node [Tree.node [Tree.leaf 7, Tree.leaf 8], Tree.leaf 9]]], Tree.node [Tree.node [Tree.leaf 0, Tree.leaf 10], Tree.node [Tree.node [Tree.node [Tree.leaf 11, Tree.leaf 12], Tree.leaf 13], Tree.node [Tree.leaf 14, Tree.leaf 15]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 16, Tree.node [Tree.leaf 17, Tree.leaf 18]], Tree.node [Tree.leaf 19, Tree.leaf 20]], Tree.node [Tree.node [Tree.node [Tree.leaf 21, Tree.leaf 22], Tree.node [Tree.leaf 23, Tree.node [Tree.leaf 24, Tree.leaf 25]]], Tree.node [Tree.node [Tree.leaf 37, Tree.leaf 38], Tree.node [Tree.node [Tree.leaf 26, Tree.node [Tree.leaf 27, Tree.leaf 28]], Tree.leaf 29]]]], Tree.node [Tree.node [Tree.leaf 30, Tree.node [Tree.node [Tree.leaf 31, Tree.leaf 32], Tree.leaf 33]], Tree.node [Tree.leaf 34, Tree.node [Tree.leaf 35, Tree.leaf 36]]]], Tree.leaf 39], Tree.node [Tree.node [Tree.leaf 40, Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 41, Tree.leaf 42], Tree.leaf 43], Tree.leaf 44], Tree.leaf 45], Tree.leaf 46], Tree.leaf 47], Tree.leaf 48], Tree.leaf 49], Tree.leaf 50], Tree.leaf 51], Tree.leaf 52], Tree.leaf 53], Tree.node [Tree.leaf 54, Tree.leaf 55]], Tree.node [Tree.leaf 56, Tree.leaf 57]], Tree.node [Tree.leaf 58, Tree.leaf 59]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 60, Tree.node [Tree.leaf 61, Tree.leaf 62]], Tree.leaf 63], Tree.leaf 64], Tree.node [Tree.leaf 65, Tree.leaf 66]], Tree.node [Tree.node [Tree.node [Tree.leaf 67, Tree.leaf 68], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 69, Tree.leaf 70], Tree.node [Tree.node [Tree.node [Tree.leaf 71, Tree.leaf 72], Tree.leaf 73], Tree.leaf 74]], Tree.leaf 75], Tree.leaf 76], Tree.leaf 77], Tree.leaf 78], Tree.leaf 79], Tree.leaf 80], Tree.leaf 81], Tree.leaf 82], Tree.leaf 83], Tree.leaf 84], Tree.leaf 85], Tree.leaf 86], Tree.leaf 87], Tree.leaf 88], Tree.leaf 89], Tree.leaf 90], Tree.leaf 91], Tree.leaf 92], Tree.leaf 93], Tree.leaf 94], Tree.leaf 95], Tree.leaf 96], Tree.leaf 97], Tree.leaf 98], Tree.leaf 99], Tree.leaf 100], Tree.leaf 101], Tree.leaf 102], Tree.leaf 103], Tree.leaf 104], Tree.leaf 105], Tree.leaf 106], Tree.leaf 107], Tree.leaf 108], Tree.leaf 109], Tree.leaf 110], Tree.leaf 111], Tree.leaf 112], Tree.leaf 113], Tree.leaf 114], Tree.leaf 115]], Tree.node [Tree.leaf 116, Tree.leaf 117]]], Tree.leaf 118]]]]

theorem t3505Lkb1_pub_leaves : validLeafSet 119 t3505Lkb1PubTree = true := rfl
theorem t3505Lkb1_rkr_leaves : validLeafSet 119 t3505Lkb1RkrTree = true := rfl
theorem t3505Lkb1_pub_score : parsimonyScore t3505Lkb1Mat t3505Lkb1PubTree = 410 := rfl
theorem t3505Lkb1_rkr_score : parsimonyScore t3505Lkb1Mat t3505Lkb1RkrTree = 400 := rfl
theorem t3505Lkb1_beats_cell2022 : natLt (parsimonyScore t3505Lkb1Mat t3505Lkb1RkrTree) (parsimonyScore t3505Lkb1Mat t3505Lkb1PubTree) = true := rfl

/-- NSCLC Tumor `3703_NT_T1` (`L = 98` cells, `C = 66` CRISPR sites): Cell 2022 `413` -> RKR `409` (`-4`). -/
def t3703NT1Mat : List (List Nat) := [
  [4,4,4,5,4,4,4,4,1,3,4,4,3,3,3,4,4,3,0,0,4,4,5,4,4,4,4,4,4,4,4,4,4,4,4,4,4,0,0,0,4,4,4,4,4,1,4,4,1,0,0,0,5,4,4,0,0,4,4,4,0,0,0,3,4,4],
  [6,5,1,4,5,6,0,0,0,6,6,7,3,3,6,5,5,3,5,5,4,4,9,6,6,3,4,4,6,6,1,7,6,6,7,6,7,4,4,3,6,5,5,4,6,9,6,7,3,0,0,0,3,6,6,3,4,6,6,6,3,4,5,5,4,5],
  [5,5,1,0,0,0,5,5,1,7,5,6,4,4,1,0,0,0,4,1,5,5,1,5,5,5,4,4,5,5,1,6,5,5,6,5,6,0,0,0,5,3,3,7,5,7,5,6,4,4,4,1,8,5,5,0,0,5,5,5,3,3,6,4,3,7],
  [0,0,0,7,6,7,5,5,1,7,5,6,4,4,1,6,5,4,4,3,6,5,1,5,5,5,4,4,5,5,1,6,5,5,6,7,3,5,5,5,5,3,3,7,5,7,5,6,4,4,4,6,8,5,5,0,0,5,5,5,3,7,6,4,3,7],
  [0,0,0,4,3,5,0,0,0,6,3,5,3,3,1,3,3,1,3,4,3,3,8,3,3,3,3,3,3,3,3,5,3,3,5,3,5,3,3,4,3,3,3,0,0,0,3,5,3,0,0,0,3,3,3,0,0,3,3,3,0,0,0,1,3,5],
  [0,0,0,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0,0,0,3,3,3,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,0,0,0,1,7,7,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,6,5,3,3,3,3,3,3,3,3,3,3,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,8,6,3,3,3,3,3,6,3,3,3,0,0,3,3,3,0,0,0,1,3,5],
  [3,3,3,4,3,3,3,3,10,5,3,3,0,0,0,3,3,3,0,0,3,3,10,3,3,3,3,3,3,3,3,8,3,3,3,3,3,3,3,3,3,3,3,3,7,7,3,3,3,3,3,6,3,3,3,0,0,3,3,3,4,5,5,1,3,5],
  [3,3,3,4,3,3,3,3,1,5,3,3,0,0,0,3,3,3,3,3,3,3,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,10,3,3,3,3,3,6,3,3,3,10,3,3,3,3,3,3,8,1,3,5],
  [3,3,3,4,3,3,3,3,7,5,3,3,3,3,1,0,0,0,3,3,3,3,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,6,3,3,3,3,3,3,3,3,4,3,1,1,3,5],
  [3,3,3,4,3,3,3,3,1,5,3,3,0,0,0,3,3,3,3,3,3,3,7,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,6,3,3,3,6,3,3,3,3,4,3,5,1,3,5],
  [3,3,3,0,0,0,3,3,6,5,3,3,3,3,3,0,0,0,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,5,3,3,3,3,3,6,6,3,3,4,3,3,3,3,3,3,5,1,3,5],
  [3,3,3,4,3,3,3,3,6,5,3,3,0,0,0,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,1,3,3,3,3,3,6,0,0,0,8,3,3,3,3,3,3,5,1,3,5],
  [3,3,3,4,3,3,3,3,6,0,0,0,3,3,7,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,6,3,3,3,9,3,3,3,3,3,3,5,1,3,5],
  [3,3,3,4,3,3,3,3,6,5,3,3,0,0,0,3,3,3,3,3,3,3,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,8,3,3,3,3,3,6,3,3,3,1,3,3,3,3,0,0,0,1,3,5],
  [3,3,3,4,3,3,3,3,6,5,3,3,3,3,3,3,3,3,0,0,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,6,3,3,3,3,3,6,3,3,3,5,3,0,0,0,3,3,5,1,3,5],
  [3,3,3,4,3,3,3,3,6,5,3,3,3,3,3,3,3,3,0,0,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,6,3,3,3,3,3,6,3,3,3,5,3,3,3,3,3,3,5,1,3,5],
  [3,3,3,4,3,3,3,3,6,5,3,3,3,3,3,3,3,3,0,0,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,6,3,3,3,3,3,6,3,3,3,5,3,3,3,3,3,3,5,1,3,5],
  [3,3,3,4,3,3,3,3,6,5,3,3,3,3,3,3,3,3,0,0,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,6,3,3,3,3,3,6,3,3,3,5,3,3,3,3,3,3,5,1,3,5],
  [3,3,3,4,3,3,3,3,6,5,3,3,3,3,3,3,3,3,0,0,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,6,3,3,3,3,3,6,3,3,3,5,3,3,3,3,3,3,5,1,3,5],
  [3,3,3,4,3,3,3,3,1,5,3,3,0,0,0,3,3,3,0,0,3,3,7,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,6,3,3,3,6,3,3,3,3,3,3,7,1,3,5],
  [3,3,3,4,3,3,3,6,9,5,3,3,0,0,0,3,3,3,3,3,3,3,7,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,6,3,3,3,6,3,3,3,3,3,3,7,1,3,5],
  [3,3,3,4,3,3,3,3,1,0,0,0,3,3,10,3,3,3,3,3,3,3,11,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,1,5,3,3,3,6,3,1,1,3,5],
  [3,3,3,4,3,3,3,3,8,4,3,3,3,3,5,3,3,3,3,3,3,3,1,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,0,0,3,3,3,3,3,1,1,3,6],
  [3,3,3,4,3,3,3,3,1,4,3,3,3,3,9,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,6,3,3,3,3,3,3,3,3,3,3,9,1,3,5],
  [3,3,3,4,3,3,3,3,4,4,3,3,0,0,0,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,1,3,3],
  [3,3,3,4,3,3,3,3,5,4,3,3,3,3,1,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,4,3,3,3,3,3,6,3,3,3,0,0,3,3,3,3,3,3,1,3,5],
  [3,3,3,4,3,3,3,3,5,4,3,3,0,0,0,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,5,3,3,3,0,0,3,3,3,3,3,3,0,0,0],
  [3,3,3,4,3,3,3,3,6,4,3,3,3,3,4,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,1,3,5],
  [3,3,3,4,3,3,0,0,0,4,3,3,3,3,3,3,3,3,0,0,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,7,3,3,3,3,3,3,3,3,3,3,3,1,3,5],
  [3,3,3,4,3,3,3,3,6,4,3,3,3,3,8,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,5,3,3,3,3,3,3,3,3,3,3,3,1,3,5],
  [3,3,3,4,3,3,3,3,1,4,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,0,0,0,3,3,3,10,3,3,3,3,3,3,3,1,3,8],
  [3,3,3,8,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,8,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,6,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,5,6,4,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,6,3,4,0,0,0],
  [3,3,3,8,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,9,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,9,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,0,0],
  [3,3,3,4,7,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [0,0,0,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,11,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,9,3,3,3,3,3,3,4,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,6,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,5,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,8,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,3,3,4,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,8,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,8,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,6,3,3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,0,0,0],
  [3,3,3,4,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,5,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,7,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,9,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,5,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,3,3,3,3,3,3,5,3,3,3,3,8,3,3,3,3,3,3,3,3,3,3,3,9,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,9,3,3,3,3,10,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,4,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,0,0,0,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,3,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,7,3,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,0,0,3,3,3,3,3,4,0,0,0],
  [0,0,0,0,0,0,3,3,3,3,3,3,3,3,3,0,0,0,3,3,0,0,0,3,3,3,3,3,0,0,0,0,0,0,3,3,3,3,3,3,0,0,0,0,0,0,0,0,0,3,3,3,4,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,0,0,0,3,3,3,3,3,3,3,3,3,4,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,0,0,3,3,3,0,0,0,0,0,0],
  [3,3,3,4,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,4,3,3,0,0,3,3,3,0,0,0,0,0,0]
]
def t3703NT1PubTree : Tree := Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 0], Tree.node [Tree.leaf 1]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 2]], Tree.node [Tree.node [Tree.leaf 3]]]]], Tree.node [Tree.node [Tree.leaf 4], Tree.node [Tree.node [Tree.leaf 5], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 6]], Tree.node [Tree.node [Tree.leaf 7]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 8]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 9]], Tree.node [Tree.leaf 10]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 11]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 12]], Tree.node [Tree.node [Tree.leaf 13]]], Tree.node [Tree.node [Tree.node [Tree.leaf 14]], Tree.node [Tree.node [Tree.leaf 15], Tree.leaf 16, Tree.leaf 17, Tree.leaf 18, Tree.leaf 19]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 20], Tree.node [Tree.leaf 21]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 22]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 23]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 24]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 25]], Tree.node [Tree.node [Tree.node [Tree.leaf 26], Tree.node [Tree.leaf 27]], Tree.node [Tree.node [Tree.node [Tree.leaf 28]], Tree.node [Tree.node [Tree.leaf 29]], Tree.node [Tree.node [Tree.leaf 30]]]]], Tree.node [Tree.node [Tree.node [Tree.leaf 31]]]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 32], Tree.leaf 33], Tree.node [Tree.leaf 34], Tree.node [Tree.leaf 35, Tree.leaf 36]], Tree.node [Tree.node [Tree.node [Tree.leaf 37, Tree.leaf 38], Tree.node [Tree.leaf 39]], Tree.node [Tree.node [Tree.node [Tree.leaf 40], Tree.node [Tree.leaf 41], Tree.leaf 42, Tree.leaf 43, Tree.leaf 44, Tree.leaf 45, Tree.leaf 46, Tree.leaf 47, Tree.leaf 48], Tree.node [Tree.node [Tree.leaf 49]], Tree.leaf 50, Tree.leaf 51, Tree.leaf 52, Tree.leaf 53, Tree.leaf 54, Tree.leaf 55, Tree.leaf 56, Tree.leaf 57], Tree.node [Tree.node [Tree.leaf 58]]]], Tree.node [Tree.node [Tree.leaf 59], Tree.node [Tree.leaf 60]]], Tree.node [Tree.node [Tree.node [Tree.leaf 61], Tree.node [Tree.leaf 62]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 63]], Tree.node [Tree.leaf 64]], Tree.node [Tree.node [Tree.leaf 65], Tree.node [Tree.node [Tree.node [Tree.leaf 66]], Tree.node [Tree.leaf 67]]]], Tree.node [Tree.node [Tree.node [Tree.leaf 68], Tree.node [Tree.node [Tree.leaf 69], Tree.leaf 70]], Tree.node [Tree.node [Tree.node [Tree.leaf 71]]]]]], Tree.node [Tree.node [Tree.node [Tree.leaf 72]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 73], Tree.leaf 74], Tree.leaf 75], Tree.node [Tree.leaf 76]], Tree.node [Tree.node [Tree.node [Tree.leaf 77], Tree.node [Tree.leaf 78]]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 79], Tree.node [Tree.node [Tree.leaf 80]]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 81]]]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 82], Tree.node [Tree.node [Tree.node [Tree.leaf 83], Tree.node [Tree.leaf 84], Tree.leaf 85], Tree.leaf 86, Tree.leaf 87, Tree.leaf 88, Tree.leaf 89, Tree.leaf 90], Tree.node [Tree.leaf 91]], Tree.node [Tree.leaf 92], Tree.node [Tree.node [Tree.node [Tree.leaf 93], Tree.leaf 94], Tree.leaf 95, Tree.leaf 96, Tree.leaf 97]]]]]]]]]]]]]]
def t3703NT1RkrTree : Tree := Tree.node [Tree.node [Tree.node [Tree.leaf 0, Tree.leaf 1], Tree.node [Tree.leaf 2, Tree.leaf 3]], Tree.node [Tree.leaf 4, Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 32, Tree.leaf 33], Tree.leaf 34], Tree.node [Tree.leaf 35, Tree.leaf 36]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 37, Tree.leaf 38], Tree.leaf 39], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 40, Tree.leaf 41], Tree.leaf 42], Tree.leaf 43], Tree.leaf 44], Tree.leaf 45], Tree.leaf 46], Tree.leaf 47], Tree.leaf 48], Tree.leaf 49], Tree.leaf 50], Tree.leaf 51], Tree.leaf 52], Tree.leaf 53], Tree.leaf 54], Tree.leaf 55], Tree.leaf 56], Tree.leaf 57]], Tree.leaf 58]], Tree.node [Tree.leaf 59, Tree.leaf 60]], Tree.node [Tree.leaf 61, Tree.leaf 62]], Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 63, Tree.leaf 64], Tree.node [Tree.leaf 65, Tree.node [Tree.leaf 66, Tree.leaf 67]]], Tree.node [Tree.node [Tree.leaf 68, Tree.node [Tree.leaf 69, Tree.leaf 70]], Tree.leaf 71]], Tree.node [Tree.leaf 72, Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 73, Tree.leaf 74], Tree.leaf 75], Tree.leaf 76], Tree.node [Tree.leaf 77, Tree.leaf 78]]]], Tree.node [Tree.node [Tree.leaf 79, Tree.leaf 80], Tree.node [Tree.leaf 81, Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 82, Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 83, Tree.leaf 84], Tree.leaf 85], Tree.leaf 86], Tree.leaf 87], Tree.leaf 88], Tree.leaf 89], Tree.leaf 90]], Tree.leaf 91], Tree.leaf 92], Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 93, Tree.leaf 94], Tree.leaf 95], Tree.leaf 96], Tree.leaf 97]]]]]], Tree.leaf 5], Tree.node [Tree.node [Tree.leaf 6, Tree.leaf 7], Tree.node [Tree.node [Tree.node [Tree.leaf 8, Tree.node [Tree.leaf 11, Tree.node [Tree.node [Tree.leaf 12, Tree.leaf 13], Tree.node [Tree.leaf 14, Tree.node [Tree.node [Tree.node [Tree.node [Tree.leaf 15, Tree.leaf 16], Tree.leaf 17], Tree.leaf 18], Tree.leaf 19]]]]], Tree.node [Tree.node [Tree.leaf 9, Tree.leaf 10], Tree.node [Tree.leaf 20, Tree.leaf 21]]], Tree.node [Tree.leaf 22, Tree.node [Tree.leaf 23, Tree.node [Tree.leaf 24, Tree.node [Tree.node [Tree.leaf 25, Tree.node [Tree.node [Tree.leaf 26, Tree.leaf 27], Tree.node [Tree.node [Tree.leaf 28, Tree.leaf 29], Tree.leaf 30]]], Tree.leaf 31]]]]]]]]]

theorem t3703NT1_pub_leaves : validLeafSet 98 t3703NT1PubTree = true := rfl
theorem t3703NT1_rkr_leaves : validLeafSet 98 t3703NT1RkrTree = true := rfl
theorem t3703NT1_pub_score : parsimonyScore t3703NT1Mat t3703NT1PubTree = 413 := rfl
theorem t3703NT1_rkr_score : parsimonyScore t3703NT1Mat t3703NT1RkrTree = 409 := rfl
theorem t3703NT1_beats_cell2022 : natLt (parsimonyScore t3703NT1Mat t3703NT1RkrTree) (parsimonyScore t3703NT1Mat t3703NT1PubTree) = true := rfl

theorem all_four_nsclc_tumors_beat_cell2022 :
    validLeafSet 106 t3703NT2RkrTree = true ∧
    natLt (parsimonyScore t3703NT2Mat t3703NT2RkrTree) (parsimonyScore t3703NT2Mat t3703NT2PubTree) = true ∧
    validLeafSet 116 t3467Lkb1RkrTree = true ∧
    natLt (parsimonyScore t3467Lkb1Mat t3467Lkb1RkrTree) (parsimonyScore t3467Lkb1Mat t3467Lkb1PubTree) = true ∧
    validLeafSet 119 t3505Lkb1RkrTree = true ∧
    natLt (parsimonyScore t3505Lkb1Mat t3505Lkb1RkrTree) (parsimonyScore t3505Lkb1Mat t3505Lkb1PubTree) = true ∧
    validLeafSet 98 t3703NT1RkrTree = true ∧
    natLt (parsimonyScore t3703NT1Mat t3703NT1RkrTree) (parsimonyScore t3703NT1Mat t3703NT1PubTree) = true :=
  ⟨t3703NT2_rkr_leaves, t3703NT2_beats_cell2022,
   t3467Lkb1_rkr_leaves, t3467Lkb1_beats_cell2022,
   t3505Lkb1_rkr_leaves, t3505Lkb1_beats_cell2022,
   t3703NT1_rkr_leaves, t3703NT1_beats_cell2022⟩

end RKRKPTracerNSCLC
