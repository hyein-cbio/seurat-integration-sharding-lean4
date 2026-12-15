import SeuratSharding.Partition

namespace Seurat
variable {G : Type} {n L M k : Nat} {xs : List G} {P : List (List G)}

def intMax : Nat := 2^31 - 1

/-- M is a target per operand in slots, not a byte budget. -/
def width (n L M : Nat) := min (L / (2*n)) (max 1 (M / n))

theorem positive (hn : 0 < n) (ok : 2*n ≤ L) : 0 < width n L M := by
  have h : 1 ≤ L / (2*n) := (Nat.le_div_iff_mul_le (by omega)).mpr (by simpa)
  unfold width; omega

theorem bounded (hn : 0 < n) (hk : k ≤ width n L M) : 2*n*k ≤ L := by
  rw [Nat.mul_comm]
  apply (Nat.le_div_iff_mul_le (by omega)).mp
  exact Nat.le_trans hk (Nat.min_le_left _ _)

theorem infeasible (h : L < 2*n) (hk : 0 < k) : L < 2*n*k :=
  Nat.lt_of_lt_of_le h (Nat.le_mul_of_pos_right _ hk)

/-- Actual stored counts (including explicit zero); no assumption of density. -/
theorem triplets {a b : Nat} (ha : a ≤ n*k) (hb : b ≤ n*k) (safe : 2*n*k ≤ L) :
    a+b ≤ L := by
  rw [Nat.mul_assoc, Nat.two_mul] at safe
  omega

theorem outputBound {d : Nat} (hd : d ≤ n*k) (safe : 2*n*k ≤ L) : d ≤ L := by
  rw [Nat.mul_assoc, Nat.two_mul] at safe
  omega

theorem adaptive (hn : 0 < n) (ok : 2*n ≤ L) (M : Nat) (xs : List G) :
    let P := splitCols (width n L M) (positive hn ok) xs
    Valid xs P ∧ ∀ s ∈ P, 0 < s.length ∧ 2*n*s.length ≤ L := by
  obtain ⟨hv, hb, _⟩ := layout (width n L M) (positive hn ok) xs
  exact ⟨hv, fun s hs => ⟨(hb s hs).1, bounded hn (hb s hs).2⟩⟩

/-- Distinct from intermediate safety: each canonical result has at most
one stored entry per coordinate. Summing over disjoint columns is exact. -/
theorem storedBound (P : List (List G)) (stored : List G → Nat)
    (hd : ∀ s ∈ P, stored s ≤ n*s.length) :
    (P.map stored).sum ≤ n*P.flatten.length := by
  induction P with
  | nil => simp
  | cons s tail ih =>
    simp only [List.map_cons, List.sum_cons, List.flatten_cons, List.length_append, Nat.mul_add]
    exact Nat.add_le_add (hd s (by simp)) (ih (fun t ht => hd t (by simp [ht])))

theorem finalFits (h : Valid xs P) (stored : List G → Nat)
    (hd : ∀ s ∈ P, stored s ≤ n*s.length) (room : n*xs.length ≤ L) :
    (P.map stored).sum ≤ L := by
  have hb := storedBound P stored hd
  rw [h] at hb
  exact Nat.le_trans hb room

/-- The running total never exceeds the final count. This also applies when
the dense bound is too conservative but actual sparse counts fit. -/
theorem prefixFits (stored : List G → Nat) (a b : List (List G))
    (room : ((a ++ b).map stored).sum ≤ L) : (a.map stored).sum ≤ L := by
  suffices h : (a.map stored).sum ≤ ((a ++ b).map stored).sum from Nat.le_trans h room
  clear room
  induction a with
  | nil => simp
  | cons s tail ih =>
    simp only [List.cons_append, List.map_cons, List.sum_cons]
    exact Nat.add_le_add_left ih _

end Seurat
