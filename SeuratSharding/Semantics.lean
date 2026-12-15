import SeuratSharding.Partition

namespace Seurat
variable {G α β A B : Type} {n : Nat} {xs : List G} {P Q : List (List G)}

/-- A column can itself be a function of the anchor index. -/
def assemble (P : List (List G)) (col : G → α) :=
  (P.map (fun s => s.map col)).flatten

theorem reassemble (h : Valid xs P) (col : G → α) :
    assemble P col = xs.map col := by
  unfold assemble
  rw [← List.map_flatten, h]

/-- Anchor indices are positions; projections may repeat independently. -/
abbrev Pairs (n : Nat) (A B : Type) := Fin n → A × B

def select (rows : Fin n → A) (m : A → G → α) : G → Fin n → α :=
  fun g i => m (rows i) g

/-- Evaluate both sides independently on each slice, then zip in query-first order. -/
def sharded {δ : Type} (P : List (List G)) (op : δ → α → β) (pairs : Pairs n A B)
    (a : A → G → α) (b : B → G → δ) :=
  (P.map fun s =>
    List.zipWith (fun u v i => op (u i) (v i))
      (s.map (select (fun i => (pairs i).2) b))
      (s.map (select (fun i => (pairs i).1) a))).flatten

private theorem zipSelf (f : G → G → α) (s : List G) :
    List.zipWith f s s = s.map (fun x => f x x) := by
  induction s <;> simp_all

theorem pointwise {δ : Type} (h : Valid xs P) (op : δ → α → β) (pairs : Pairs n A B)
    (a : A → G → α) (b : B → G → δ) :
    sharded P op pairs a b =
      xs.map (fun g i => op (b (pairs i).2 g) (a (pairs i).1 g)) := by
  simp only [sharded, List.zipWith_map, zipSelf, select]
  exact reassemble h _

theorem subtraction [Sub α] (h : Valid xs P) (pairs : Pairs n A B)
    (a : A → G → α) (b : B → G → α) :
    sharded P (· - ·) pairs a b =
      xs.map (fun g i => b (pairs i).2 g - a (pairs i).1 g) :=
  pointwise h _ pairs a b

theorem provenance [Sub α] (h : Valid xs P) (pairs : Pairs n A B)
    (a : A → G → α) (b : B → G → α) (i : Fin n) (j : Nat) (hj : j < xs.length) :
    (sharded P (· - ·) pairs a b)[j]?.map (fun c => c i) =
      some (b (pairs i).2 xs[j] - a (pairs i).1 xs[j]) := by
  simp [subtraction h, List.getElem?_eq_getElem hj]

theorem partitionInvariant [Sub α] (h : Valid xs P) (q : Valid xs Q)
    (pairs : Pairs n A B) (a : A → G → α) (b : B → G → α) :
    sharded P (· - ·) pairs a b = sharded Q (· - ·) pairs a b := by
  rw [subtraction h, subtraction q]

end Seurat
