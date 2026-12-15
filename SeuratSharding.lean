import SeuratSharding.Semantics
import SeuratSharding.CSC

namespace Seurat
variable {G A B α : Type} {n : Nat}

/-- Both valid paths; if the direct test fails even for a single column,
return none, mirroring the explicit rejection before the loop. -/
def plan (n L M : Nat) (xs : List G) : Option (List (List G)) :=
  if 2*n*xs.length ≤ L then some [xs]
  else if h : 0 < n ∧ 2*n ≤ L then
    some (splitCols (width n L M) (positive h.1 h.2) xs)
  else none

theorem planSpec {xs : List G} {L M : Nat} {P : List (List G)}
    (hp : plan n L M xs = some P) :
    Valid xs P ∧ ∀ s ∈ P, 2*n*s.length ≤ L := by
  unfold plan at hp
  split at hp
  · cases hp; simp_all [Valid]
  · split at hp
    · rename_i h
      cases hp
      obtain ⟨v, safe⟩ := adaptive h.1 h.2 M xs
      exact ⟨v, fun s hs => (safe s hs).2⟩
    · contradiction

theorem rejection {xs : List G} {L M : Nat} (hp : plan n L M xs = none) :
    ∀ k : Nat, 0 < k → L < 2*n*k := by
  unfold plan at hp
  split at hp
  · contradiction
  · split at hp
    · contradiction
    · have hn : n ≠ 0 := by intro e; subst n; simp_all
      exact fun _ hk => infeasible (by omega : L < 2*n) hk

open CSC

/-- The backend supplies one canonical stored column per feature. Its numerical
interpretation (lookup with implicit zero) is part of the interface. -/
def Represents [Zero α] (c : Column α) (values : Fin n → α) :=
  Canonical n c ∧ ∀ i : Fin n, ((c.lookup i.val).getD 0) = values i

/-- At every shard boundary the guard accepts iff the final payload fits.
The output cap need not equal the temporary triplet cap. -/
theorem guardExact (P : List (List G)) (out : G → Column α) (limit : Nat) :
    (∀ first rest, P = first ++ rest → (first.map (slots out)).sum ≤ limit) ↔
      (P.map (slots out)).sum ≤ limit := by
  constructor
  · intro h; exact h P [] (by simp)
  · intro h first rest eq
    apply prefixFits (slots out) first rest
    rwa [← eq]

/-- A successful running-total check bounds every pointer actually emitted
by the join, even if the dense n*p estimate exceeds the output limit. -/
theorem checkedJoin (P : List (List G)) (out : G → Column α) (limit : Nat)
    (ok : ∀ first rest, P = first ++ rest → (first.map (slots out)).sum ≤ limit) :
    let m := join (P.map fun s => encode (s.map out))
    m.p.Pairwise (· ≤ ·) ∧ ∀ p ∈ m.p, p ≤ limit := by
  have room := (guardExact P out limit).mp ok
  let blocks := P.map fun s => s.map out
  have eq := joinCorrect blocks
  unfold blocks at eq
  simp only [List.map_map, Function.comp_def] at eq
  dsimp only
  rw [eq]
  apply pointerSafety
  rw [List.flatten_flatten, List.length_flatten]
  simpa only [List.map_map, Function.comp_def, slots] using room

/-- Compose logical subtraction, sparse storage bounds and exact CSC assembly.
The representation hypotheses describe the sparse backend, not the planner. -/
theorem integration [Sub α] [Zero α] {xs : List G} {L M : Nat} {P : List (List G)}
    (hp : plan n L M xs = some P) (pairs : Pairs n A B)
    (a : A → G → α) (b : B → G → α)
    (left right out : G → Column α)
    (ha : ∀ g, Represents (left g) (fun i => a (pairs i).1 g))
    (hb : ∀ g, Represents (right g) (fun i => b (pairs i).2 g))
    (hd : ∀ g, Represents (out g) (fun i => b (pairs i).2 g - a (pairs i).1 g)) :
    sharded P (· - ·) pairs a b =
      xs.map (fun g i => ((out g).lookup i.val).getD 0) ∧
    (∀ s ∈ P, slots left s + slots right s ≤ L ∧ slots out s ≤ L) ∧
    join (P.map (fun s => encode (s.map out))) = encode (xs.map out) ∧
    (∀ limit, n*xs.length ≤ limit → ∀ first rest, P = first ++ rest →
      (first.map (slots out)).sum ≤ limit) := by
  obtain ⟨valid, safe⟩ := planSpec hp
  have bound := slotBound out (fun g => (hd g).1)
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [subtraction valid]
    exact List.map_congr_left fun g _ => funext fun i => ((hd g).2 i).symm
  · intro s hs
    exact ⟨triplets (slotBound left (fun g => (ha g).1) s)
      (slotBound right (fun g => (hb g).1) s) (safe s hs), outputBound (bound s) (safe s hs)⟩
  · have eq := joinCorrect (P.map (fun s => s.map out))
    rw [← List.map_flatten, valid, List.map_map] at eq
    exact eq
  · intro limit room
    exact (guardExact P out limit).mpr (finalFits valid _ (fun s _ => bound s) room)

/-- Pairs are not deduplicated: projecting a feature's row positions back to
pair IDs gives precisely the input sequence, hence every multiplicity. -/
theorem multiplicity [DecidableEq A] [DecidableEq B] {xs : List G} {P}
    (h : Valid xs P) (pairs : Pairs n A B) (g : Nat) (hg : g < xs.length) (p : A × B) :
    ((sharded P (fun y x => (x,y)) pairs (fun x _ => x) (fun y _ => y))[g]?.map
      (fun ids => (List.ofFn ids).count p)) = some ((List.ofFn pairs).count p) := by
  simp [pointwise h, List.getElem?_eq_getElem hg]

/-- An explicit zero and an absent entry can coexist in a canonical column. -/
example : Represents [(0, (0 : Int))] (fun _ : Fin 2 => 0) := by
  constructor
  · simp [Canonical]
  · intro i
    simp only [List.lookup]
    split <;> rfl

/-- Synthetic arithmetic fixture, no large allocation. -/
example : width 771501 intMax 64000000 = 82 ∧
    2*771501*1988 > intMax ∧ 771501*1988 ≤ intMax ∧
    2*771501*82 ≤ intMax := by decide

example : plan 0 intMax 0 ([] : List Nat) = some [[]] := by decide
example : plan 3 6 1 [0] = some [[0]] := by decide
example : plan 3 5 1 [0] = none := by decide
example : plan 2 8 10 [0,1,2,3,4] = some [[0,1],[2,3],[4]] := by
  simp [plan, width, splitCols]

end Seurat
