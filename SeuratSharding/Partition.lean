namespace Seurat
variable {G : Type}

/-- Ordered coverage of feature *positions*, not necessarily distinct gene names. -/
def Valid (xs : List G) (P : List (List G)) : Prop := P.flatten = xs

theorem coverage {xs : List G} {P} (h : Valid xs P) (g : G) :
    (∃ s ∈ P, g ∈ s) ↔ g ∈ xs := by
  rw [← List.mem_flatten, h]

theorem disjoint {xs : List G} {P} (h : Valid xs P) (hx : xs.Nodup) :
    (∀ s ∈ P, s.Nodup) ∧
    P.Pairwise (fun a b => ∀ x ∈ a, ∀ y ∈ b, x ≠ y) := by
  apply List.pairwise_flatten.mp
  rw [h]
  exact hx

/-- Chunk by taking the next k columns. Zero is excluded by construction. -/
def splitCols (k : Nat) (hk : 0 < k) (xs : List G) : List (List G) :=
  if xs.length ≤ k then (if xs.length = 0 then [] else [xs])
  else xs.take k :: splitCols k hk (xs.drop k)
termination_by xs.length
decreasing_by simp; omega

/-- Nonempty shards, full except possibly the last; count brackets the input
length even when it is zero or an exact multiple of the width. -/
theorem layout (k : Nat) (hk : 0 < k) (xs : List G) :
    let P := splitCols k hk xs
    Valid xs P ∧ (∀ s ∈ P, 0 < s.length ∧ s.length ≤ k) ∧
    (∀ s ∈ P.dropLast, s.length = k) ∧
    xs.length ≤ P.length * k ∧ P.length * k < xs.length + k := by
  dsimp only [Valid]
  rw [splitCols]
  split
  · split
    · simp_all
    · rename_i h hx
      have hp : 0 < xs.length := by omega
      simp [hp, h] <;> omega
  · rename_i h
    obtain ⟨he, hb, hf, hlo, hhi⟩ := layout k hk (xs.drop k)
    unfold Valid at he
    have hn : splitCols k hk (xs.drop k) ≠ [] := by
      intro e
      simp [e] at hlo
      omega
    have ht : (xs.take k).length = k := by simp; omega
    simp only [List.flatten_cons, he, List.take_append_drop, List.length_cons,
      Nat.succ_mul, List.dropLast_cons_of_ne_nil hn, List.forall_mem_cons, ht]
    simp only [List.length_drop] at hlo hhi
    exact ⟨trivial, ⟨⟨hk, Nat.le_refl _⟩, hb⟩, ⟨trivial, hf⟩, by omega, by omega⟩
termination_by xs.length
decreasing_by simp; omega

theorem shardCount (k : Nat) (hk : 0 < k) (xs : List G) :
    (splitCols k hk xs).length = (xs.length + k - 1) / k := by
  obtain ⟨_, _, _, lo, hi⟩ := layout k hk xs
  symm
  apply Nat.div_eq_of_lt_le
  · omega
  · rw [Nat.succ_mul]; omega

/-- Zero-based counterpart of R's starts[i] = 1 + (i-1)*k. -/
theorem offset (k : Nat) (hk : 0 < k) (xs : List G) (i : Nat)
    (hi : i < (splitCols k hk xs).length) :
    (splitCols k hk xs)[i]? = some ((xs.drop (i*k)).take k) := by
  induction i generalizing xs with
  | zero =>
    rw [splitCols] at hi ⊢
    split
    · rename_i hx
      split
      · simp_all
      · simp [List.take_of_length_le hx]
    · simp
  | succ i ih =>
    rw [splitCols] at hi ⊢
    split
    · split <;> simp_all
    · rename_i hx
      simp only [if_neg hx, List.length_cons, Nat.succ_lt_succ_iff] at hi
      rw [List.getElem?_cons_succ, ih _ hi, List.drop_drop, Nat.succ_mul, Nat.add_comm k]

end Seurat
