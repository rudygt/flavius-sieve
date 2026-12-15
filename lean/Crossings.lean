import Std

/-! Crossings of rank quotients. Index i refers to the count after i stages.
An update at i is the deletion at stage i+1, with spacing i+2. -/
namespace Expedition.Crossings

structure Sieve where
  N : Nat
  a : Nat → Nat
  phase : ∀ i, 1 ≤ a i ∧ a i ≤ i+2

namespace Sieve

variable (s : Sieve)

def extra (i x : Nat) := if s.a i ≤ x % (i+2) then 1 else 0
def Y : Nat → Nat
  | 0 => s.N
  | i+1 =>
    let x := Y i
    x - (x/(i+2) + s.extra i x)

def q (i : Nat) := s.Y i / (i+2)
def r (i : Nat) := s.Y i % (i+2)
def e (i : Nat) := s.extra i (s.Y i)

def edits : Nat → Nat
  | 0 => 0
  | i+1 => edits i + s.e i

def Cross (j v : Nat) := ∀ i, j ≤ s.q i ↔ i < v
def residue (j v : Nat) := s.Y v - j*v

theorem decompose (i : Nat) : s.q i * (i+2) + s.r i = s.Y i := by
  rw [q, r, Nat.mul_comm, Nat.div_add_mod]

theorem step (i : Nat) :
    s.Y (i+1) + s.q i + s.e i = s.Y i ∧
    s.q i * (i+1) ≤ s.Y (i+1) := by
  have he : s.e i ≤ s.r i := by
    have := s.phase i
    unfold r e extra
    split <;> omega
  have eq := s.decompose i
  rw [Nat.mul_succ (s.q i) (i+1)] at eq
  have recEq : s.Y (i+1) = s.Y i - (s.q i + s.e i) := by rfl
  omega

/-- Count update as a single arithmetic progression, before batching. -/
theorem strikes (i : Nat) :
    s.Y (i+1) + (s.Y i + (i+2-s.a i))/(i+2) = s.Y i := by
  have ha := s.phase i
  have he := s.decompose i
  have hr : s.r i < i+2 := Nat.mod_lt _ (by omega)
  have hc : (s.Y i + (i+2-s.a i))/(i+2) = s.q i + s.e i := by
    have ee : s.e i = if s.a i ≤ s.r i then 1 else 0 := rfl
    rw [ee]
    split <;> apply Nat.div_eq_of_lt_le <;> simp only [Nat.succ_mul, Nat.add_zero] <;> omega
  rw [hc, ← Nat.add_assoc]
  exact (s.step i).1

theorem nonincreasing {i j : Nat} (h : i ≤ j) : s.Y j ≤ s.Y i := by
  induction j with
  | zero => have : i = 0 := by omega
            subst i; omega
  | succ j ih =>
    by_cases h' : i = j+1
    · subst i; omega
    · have := ih (by omega)
      have := (s.step j).1
      omega

theorem quotients {i j : Nat} (h : i ≤ j) : s.q j ≤ s.q i :=
  Nat.div_le_div (s.nonincreasing h) (by omega : i+2 ≤ j+2) (by omega)

theorem exists_lt (j k : Nat) (h : s.q k < j) : ∃ v, s.Cross j v := by
  induction k with
  | zero =>
    refine ⟨0, fun i => ?_⟩
    have := s.quotients (Nat.zero_le i)
    omega
  | succ k ih =>
    by_cases h' : s.q k < j
    · exact ih h'
    refine ⟨k+1, fun i => ?_⟩
    by_cases hor : i ≤ k
    · have := s.quotients hor
      omega
    · have := s.quotients (by omega : k+1 ≤ i)
      omega

theorem exists_cross (j : Nat) (hj : 0 < j) : ∃ v, s.Cross j v := by
  have hh := s.nonincreasing (Nat.zero_le s.N)
  rw [Y] at hh
  apply s.exists_lt j s.N
  rw [q, Nat.div_eq_of_lt (by omega : s.Y s.N < s.N+2)]
  exact hj

/-- The interpolation fraction is in [0,1), even for v = 0 or a skipped j. -/
theorem crossing {j v : Nat} (h : s.Cross j v) :
    j*v + s.residue j v = s.Y v ∧ s.residue j v < 2*j := by
  have hhi : s.Y v < j*(v+2) := by
    apply Nat.lt_of_not_ge
    intro hf
    have ht := (Nat.le_div_iff_mul_le (by omega : 0 < v+2)).mpr
      (show j*(v+2) ≤ s.Y v by omega)
    exact Nat.lt_irrefl _ ((h v).mp ht)
  have hlo : j*v ≤ s.Y v := by
    cases v with
    | zero => simp
    | succ i =>
      have := (h i).mpr (Nat.lt_succ_self _)
      exact Nat.le_trans (Nat.mul_le_mul_right _ this) (s.step i).2
  rw [Nat.mul_add, Nat.mul_comm j 2] at hhi
  unfold residue
  omega

theorem order {j u v : Nat} (hu : s.Cross j u) (hv : s.Cross (j+1) v) : v ≤ u := by
  have := hu u
  have := hv u
  omega

theorem along {j u v : Nat} (hu : s.Cross j u) (hv : s.Cross (j+1) v)
    {k : Nat} (hv' : v ≤ k) (hu' : k ≤ u) :
    s.Y k + j*k + s.edits k = s.Y v + j*v + s.edits v := by
  induction k with
  | zero => have : v = 0 := by omega
            subst v; rfl
  | succ k ih =>
    by_cases h : v = k+1
    · subst v; rfl
    have := ih (by omega) (by omega)
    have hq : s.q k = j := by
      have := hu k
      have := hv k
      omega
    have he := (s.step k).1
    rw [hq] at he
    rw [edits, Nat.mul_succ]
    omega

/-- Cleared-denominator recurrence for the adjusted crossings, including empty runs. -/
theorem transition {j u v : Nat} (hu : s.Cross j u) (hv : s.Cross (j+1) v) :
    2*j*u + s.residue j u + s.edits u =
    (2*j+1)*v + s.residue (j+1) v + s.edits v := by
  have e := s.along hu hv (s.order hu hv) (Nat.le_refl _)
  have := (s.crossing hu).1
  have a := (s.crossing hv).1
  rw [Nat.succ_mul] at a
  rw [Nat.succ_mul (2*j), Nat.mul_assoc, Nat.mul_assoc]
  omega

/-- With i pre-stage, an extra deletion has the charged length in (7)
or uses a still earlier phase. Addition avoids signed differences. -/
theorem interval {j u v i : Nat} (hu : s.Cross j u) (hv : s.Cross (j+1) v)
    (lo : v ≤ i) (hi : i < u) (hit : s.e i = 1) :
    2*(j+1) + (2*j+1)*(i-v) + (s.edits i - s.edits v)
      ≤ (i+2 - s.a i) + s.residue (j+1) v := by
  have ae : s.a i ≤ s.r i := by
    unfold r
    unfold e extra at hit
    split at hit <;> omega
  have sum := s.along hu hv lo (Nat.le_of_lt hi)
  have a := (s.crossing hv).1
  rw [Nat.succ_mul] at a
  have hz : s.q i = j := by
    have := hu i
    have := hv i
    omega
  have he := s.decompose i
  rw [hz, Nat.mul_add, Nat.mul_comm j 2] at he
  have e_mono : s.edits v ≤ s.edits i := by
    clear hi hit he hz ae sum
    induction i with
    | zero => have : v = 0 := by omega
              subst v; omega
    | succ i ih =>
      by_cases h : v = i+1
      · subst v; omega
      have := ih (by omega)
      rw [edits]
      omega
  rw [Nat.succ_mul (2*j), Nat.mul_assoc, Nat.mul_sub j]
  have := Nat.mul_le_mul_left j lo
  omega

end Sieve
end Expedition.Crossings

#print axioms Expedition.Crossings.Sieve.strikes
#print axioms Expedition.Crossings.Sieve.exists_cross
#print axioms Expedition.Crossings.Sieve.crossing
#print axioms Expedition.Crossings.Sieve.transition
#print axioms Expedition.Crossings.Sieve.interval
