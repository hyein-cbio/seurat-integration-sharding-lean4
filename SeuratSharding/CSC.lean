import SeuratSharding.Safety

namespace Seurat.CSC
variable {α G : Type} {n : Nat}

/-- Stored entries include explicit zeros. Strictly increasing row positions
are the canonical CSC invariant, stronger than a bound on the payload length. -/
abbrev Column (α : Type) := List (Nat × α)

def Canonical (n : Nat) (c : Column α) :=
  (∀ e ∈ c, e.1 < n) ∧ c.Pairwise (fun x y => x.1 < y.1)

theorem capacity (c : Column α) (h : Canonical n c) : c.length ≤ n := by
  suffices aux : ∀ lo : Nat, lo ≤ n → (∀ e ∈ c, lo ≤ e.1) → lo + c.length ≤ n by
    simpa using aux 0 (by omega) (by intros; omega)
  induction c with
  | nil => simp
  | cons e tail ih =>
    obtain ⟨upper, sorted⟩ := h
    obtain ⟨gt, ht⟩ := List.pairwise_cons.mp sorted
    intro lo hlo lower
    have hu := upper e (by simp)
    have hl := lower e (by simp)
    have bound := ih ⟨fun x hx => upper x (by simp [hx]), ht⟩ (e.1+1) hu gt
    simp only [List.length_cons]
    omega

/-- Each feature may have a different sparsity pattern. -/
def slots (col : G → Column α) (s : List G) := (s.map col).flatten.length

theorem slotBound (col : G → Column α) (h : ∀ g, Canonical n (col g)) (s : List G) :
    slots col s ≤ n*s.length := by
  induction s with
  | nil => simp [slots]
  | cons g tail ih =>
    simp only [slots, List.map_cons, List.flatten_cons, List.length_append, List.length_cons,
      Nat.mul_succ, Nat.add_comm (n * tail.length)]
    exact Nat.add_le_add (capacity _ (h g)) ih

/-- Initial pointer followed by cumulative counts, including empty columns. -/
def scan (start : Nat) : List Nat → List Nat
  | [] => [start]
  | k :: ks => start :: scan (start+k) ks

def differences : List Nat → List Nat
  | a :: b :: ps => (b-a) :: differences (b :: ps)
  | _ => []

theorem recoverCounts (ks : List Nat) (start : Nat) :
    differences (scan start ks) = ks := by
  induction ks generalizing start with
  | nil => rfl
  | cons k ks ih =>
    rw [scan]
    have hh := ih (start+k)
    cases ks <;> simp only [scan, differences, Nat.add_sub_cancel_left] at hh ⊢ <;> simp_all

theorem pointerAt (before after : List Nat) (start : Nat) :
    (scan start (before ++ after))[before.length]? = some (start + before.sum) := by
  induction before generalizing start with
  | nil => cases after <;> simp [scan]
  | cons k ks ih => simp [scan, ih, Nat.add_assoc]

theorem pointerOrder (ks : List Nat) (start : Nat) :
    (scan start ks).Pairwise (· ≤ ·) ∧
    ∀ p ∈ scan start ks, start ≤ p ∧ p ≤ start + ks.sum := by
  induction ks generalizing start with
  | nil => simp [scan]
  | cons k ks ih =>
    obtain ⟨sorted, bounds⟩ := ih (start+k)
    simp only [scan, List.pairwise_cons, List.forall_mem_cons, List.sum_cons]
    exact ⟨⟨fun p hp => by have := bounds p hp; omega, sorted⟩,
      ⟨by omega, by omega⟩, fun p hp => by have := bounds p hp; omega⟩

structure Matrix (α : Type) where
  p : List Nat
  i : List Nat
  x : List α

def encode (cols : List (Column α)) : Matrix α :=
  ⟨scan 0 (cols.map List.length), cols.flatten.map Prod.fst, cols.flatten.map Prod.snd⟩

/-- Match the R implementation: diff each pointer vector, cumsum once,
concatenate row indices and values independently, without dropping zeros. -/
def join (parts : List (Matrix α)) : Matrix α :=
  ⟨scan 0 (parts.map (fun m => differences m.p)).flatten,
   (parts.map Matrix.i).flatten, (parts.map Matrix.x).flatten⟩

theorem pointerSafety (cols : List (Column α)) (limit : Nat)
    (fits : cols.flatten.length ≤ limit) :
    (encode cols).p.Pairwise (· ≤ ·) ∧ ∀ p ∈ (encode cols).p, p ≤ limit := by
  obtain ⟨order, bounds⟩ := pointerOrder (cols.map List.length) 0
  refine ⟨order, fun p hp => ?_⟩
  have le := (bounds p hp).2
  rw [List.length_flatten] at fits
  omega

theorem joinCorrect (blocks : List (List (Column α))) :
    join (blocks.map encode) = encode blocks.flatten := by
  simp only [join, encode, List.map_map, Function.comp_def, recoverCounts, List.map_flatten]
  simp [List.flatten_flatten, List.map_map, Function.comp_def]

theorem terminal (cols : List (Column α)) :
    (encode cols).p[0]? = some 0 ∧
    (encode cols).p[cols.length]? = some (encode cols).x.length ∧
    (encode cols).i.length = (encode cols).x.length := by
  have first := pointerAt [] (cols.map List.length) 0
  have last := pointerAt (cols.map List.length) [] 0
  simp only [List.length_map, List.append_nil, Nat.zero_add, ← List.length_flatten] at last
  simp only [encode, List.length_map]
  exact ⟨by simpa using first, last, trivial⟩

/-- At the pointer following any prefix, both payload slices recover the
original column. This includes a zero-length slice at a repeated pointer. -/
theorem recoverColumn (pre post : List (Column α)) (c : Column α) :
    let m := encode (pre ++ c :: post)
    let off := pre.flatten.length
    m.p[pre.length]? = some off ∧ m.p[pre.length + 1]? = some (off+c.length) ∧
    (m.i.drop off).take c.length = c.map Prod.fst ∧
    (m.x.drop off).take c.length = c.map Prod.snd := by
  have left := pointerAt (pre.map List.length) ((c :: post).map List.length) 0
  have right := pointerAt ((pre ++ [c]).map List.length) (post.map List.length) 0
  simp only [List.length_map, Nat.zero_add, ← List.length_flatten] at left right
  simp only [List.map_append, List.map_cons, List.map_nil, List.append_assoc, List.cons_append, List.nil_append,
    List.flatten_append, List.flatten_cons, List.flatten_nil, List.append_nil,
    List.length_append, List.length_singleton] at right
  refine ⟨by simpa only [encode, List.map_append] using left,
    by simpa only [encode, List.map_append, List.map_cons] using right, ?_, ?_⟩ <;>
    simp only [encode, ← List.map_drop, ← List.map_take, List.flatten_append,
      List.flatten_cons, List.drop_left, List.take_left]

end Seurat.CSC
