import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

namespace CCGeo.Counting
set_option maxRecDepth 50000
set_option maxHeartbeats 0
open Finset

/-- The stable decomposition of degree two into Schur modules, with the
nonnegative terms placed on opposite sides before cancellation. -/
theorem ccd6_schur (q : ℕ) :
    15*q.choose 4 + q.choose 6 + (q*q.choose 5 - q.choose 6)
       + 35*q.choose 6 + 15*q.choose 8 =
    15*q.choose 4 + q*q.choose 5 + 35*q.choose 6 + 15*q.choose 8 := by
  have hb : q.choose 6 ≤ q*q.choose 5 := by
    have h := Nat.choose_succ_right_eq q 5
    have he : q.choose 5*(q-5) ≤ q*q.choose 5 := by
      rw [Nat.mul_comm q]
      exact Nat.mul_le_mul_left _ (Nat.sub_le _ _)
    change q.choose 6 * 6 = _ at h
    omega
  omega

def ccdIdeal (q : ℕ) :=
  15*q.choose 4 + q*q.choose 5 + 35*q.choose 6 + 15*q.choose 8

theorem noCI6 (q : ℕ) (h : 5 ≤ q) :
    15*q.choose 4 + q.choose 6 < ccdIdeal q := by
  have hp := Nat.mul_pos (by omega : 0 < q) (Nat.choose_pos h)
  unfold ccdIdeal
  omega

theorem linearPrefix6 (q : ℕ) (h : q ≤ 4) :
    ccdIdeal q = 15*q.choose 4 + q.choose 6 := by
  have h1 : q.choose 5 = 0 := Nat.choose_eq_zero_of_lt (by omega)
  have h2 : q.choose 6 = 0 := Nat.choose_eq_zero_of_lt (by omega)
  have h3 : q.choose 8 = 0 := Nat.choose_eq_zero_of_lt (by omega)
  simp [ccdIdeal,h1,h2,h3]

theorem ccd6first : ccdIdeal 5 = 80 ∧ ccdIdeal 6 = 296 ∧
    15 * (6 : ℕ).choose 4 + (6 : ℕ).choose 6 = 226 := by decide +kernel

theorem sum_twos (m : ℕ) : (∑ i ∈ range m, 2^i) + 1 = 2^m := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ, pow_succ]
    omega

/-- Sum of all bidegrees of a quadratic graph with regular leading part.
Adding 1 avoids truncated subtraction in Nat. -/
theorem quad_graph (s h : ℕ) :
    (∑ i ∈ range (s+h+1), 2^(min i s)) + 1 = (h+2)*2^s := by
  induction h with
  | zero =>
    rw [Nat.add_zero, sum_range_succ, min_self]
    have e : (∑ i ∈ range s, 2^(min i s)) = ∑ i ∈ range s, 2^i := by
      apply sum_congr rfl
      intro i hi
      rw [min_eq_left (Nat.le_of_lt (mem_range.mp hi))]
    rw [e]
    have hu := sum_twos s
    omega
  | succ h ih =>
    rw [show s+h.succ+1=(s+h+1)+1 by omega, sum_range_succ, min_eq_right (by omega : s ≤ s+h+1)]
    rw [show h.succ+2=h+2+1 by omega, Nat.add_mul]
    omega

theorem count55 :
    (75+2)*2^25-1=2583691263 ∧ (75+2)*2^15-1=2523135 := by decide +kernel

/-- Grassmann pushforward of the three terms of c₂(S*(2H)), Gr(2,4). -/
def seg (i : ℕ) : ℤ := (Nat.choose (i+2) 2 : ℤ)
def grass47 : ℤ :=
  4*(seg 2*seg 2 - seg 3*seg 1) +
  2*(seg 1*seg 2 + seg 2*seg 1 - seg 2*seg 1 - seg 3*seg 0) +
  (seg 1*seg 1 - seg 2*seg 0)

theorem degree47 : grass47 = 43 := by decide +kernel

theorem ccsd47 : 1 + 3 + 9 + (27-6) + 27*grass47 = 1195 := by decide +kernel

theorem rccdBase (q : ℕ) :
    2*(q*(2*q+1))+2 = q*(q+1)+4*q+3*(q*(q-1))+2 := by
  cases q with
  | zero => decide
  | succ q =>
    rw [Nat.succ_sub_one]
    ring

theorem rccd7 :
    2^31 - 2 * (6 : ℕ).choose 2 * (8 : ℕ).choose 4 = 2147481548 ∧
    (2:ℤ)^32 - (32*2*2100 - 77560) = 4294910456 ∧
    (2:ℤ)^33 - ((33:ℕ).choose 2*4*2100 - 33*2*77560 + 1474260 : ℤ) =
    8589144092 := by decide +kernel

/-- Four of the five incidence strata used in the main dimension estimate
are bounded here along with the rank-one stratum. -/
def incidence (base : ℕ) (ranks orbits : List ℕ) :=
  (ranks.zip orbits).map (fun p => base - p.1 + p.2)

theorem dualBounds :
    incidence 100 [36,54,68,80,100] [8,15,20,23,24] = [72,61,52,43,24] ∧
    incidence 90 [36,60,90] [8,13,14] = [62,43,14] ∧
    incidence 24 [9,14,18,24] [6,11,14,15] = [21,21,20,15] ∧
    incidence 27 [12,18,27] [4,7,8] = [19,16,8] := by decide +kernel

theorem stableGap (q : ℕ) (h : 5 ≤ q) :
    2*(4*q+2)<q*(q+1)+4*q := by
  have : 0 < (q-4)*(q+1) := Nat.mul_pos (by omega) (by omega)
  have eq : (q-4)*(q+1)+4*(q+1) = q*(q+1) := by
    rw [← Nat.add_mul, Nat.sub_add_cancel (by omega)]
  omega

end CCGeo.Counting
