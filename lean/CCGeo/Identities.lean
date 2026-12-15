import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Data.Nat.Choose.Basic

/-! Polynomial identities in the commutative excitation algebra.  All rational
normalizations are replaced by integral identities or by explicit inverses. -/
namespace CCGeo
section
variable {R : Type*} [CommRing R]

/-- Six times the cubic identity in CI coordinates, after clearing the
factorials in the exponential. Here y2 is twice the observed double. -/
theorem ccsdThree (x t : R) :
    6 * x * t + x^3 = 3 * x * (2 * t + x^2) - 2 * x^3 := by ring

/-- The left hand side is 24 times the fourth component of exp(x+t). -/
theorem ccsdFour (x t : R) :
    12 * t^2 + 12 * x^2 * t + x^4 =
      3 * (2 * t + x^2)^2 - 2 * x^4 := by ring

/-- A division-free identity for the two homogenized cubic systems. -/
theorem cubicContraction (u x y z w : R) :
    u * (12*u^2*w - 6*u*y^2 - 3*u*x*z + 3*x^2*y)
    + x * (3*u^2*z - 3*u*x*y + x^3)
      = 12*u^3*w - 6*u^2*y^2 + x^4 := by ring

/-- If z = det-gradient + x*y, its contraction is Euler's formula. -/
theorem eulerThree (x y : R) :
    x * (x^3 + 6*x*y) = x^4 + 6*x^2*y := by ring

/-- Last scalar gradient at a rank-one pivot, using variables for the two
Euler contractions of the determinant and the mixed quadratic. -/
theorem rankOneBoundary (u det q dotM z : R)
    (h : 3 * det + u * dotM + 2 * u * q = u^2 * z) :
    det + u * dotM = -2 * det - 2 * u * q + u^2 * z := by
  linear_combination h

/-- The same calculation in the crossing chart N = diag(1,tK). -/
theorem crossingBoundary (s t detK q1 dotN : R)
    (h : 3 * t * detK + dotN + 2 * s * t * q1 = 0) :
    t * detK + dotN = -2 * t * (detK + s * q1) := by
  linear_combination h

/-- First divided contraction for the level-six CCD graph. -/
theorem ccdChain (x : R) :
    x * (3 * x^2) = 3 * x^3 := by ring

/-- Six-by-six Pfaffian written as a signed sum of 4-by-4 Pfaffians. -/
def pf4 (a b c d e f : R) : R := a*f - b*e + c*d

def pf6 (a b c d e f g h i j k l m n p : R) : R :=
    a * pf4 j k l m n p - b * pf4 g h i m n p
  + c * pf4 f h i k l p - d * pf4 f g i j l n + e * pf4 f g h j k m

theorem pf6_expansion (a b c d e f g h i j k l m n p : R) :
    pf6 a b c d e f g h i j k l m n p =
    a*j*p - a*k*n + a*l*m - b*g*p + b*h*n - b*i*m
      + c*f*p - c*h*l + c*i*k - d*f*n + d*g*l - d*i*j
      + e*f*m - e*g*k + e*h*j := by
  unfold pf6 pf4
  ring

/-- Polarized determinant used in the signed wedge test. -/
theorem spinTwoPlane (a b c d e f : R) :
    (a + d) * (c + f) - (b + e)^2 - (a*c-b^2) - (d*f-e^2) =
    a*f+c*d-2*b*e := by ring

theorem spinMixed (p q r k η : R) (h : η^2 = -3) :
    p*r - (q+η*k)*(q-η*k) = p*r - q^2 - 3*k^2 := by
  linear_combination k^2 * h

/-- The signed maximal minors of a 4-by-3 matrix annihilate its first column. -/
def det3 (a b c d e f g h i : R) : R :=
  a*e*i+b*f*g+c*d*h-c*e*g-b*d*i-a*f*h

theorem syzygy47 (a b c d e f g h i j k l : R) :
    a * det3 d e f g h i j k l - d * det3 a b c g h i j k l
  + g * det3 a b c d e f j k l - j * det3 a b c d e f g h i = 0 := by
  unfold det3
  ring

theorem rankDrop47 (u m v : R) (h : m + u*v = 0) (hm : m = 0) :
    u*v = 0 := by
  rw [hm, zero_add] at h
  exact h

/-- A sorting binomial between the two possible paired standard coordinates. -/
theorem veroneseSort (a b c d : R) :
    (a*b)*(c*d)=(a*c)*(b*d) := by ring

theorem pluckerFour (a b c d e f g h : R) :
    (a*f-b*e)*(c*h-d*g) - (a*g-c*e)*(b*h-d*f)
      + (a*h-d*e)*(b*g-c*f) = 0 := by ring

/-- A non-toric quadratic in the second Veronese of Gr(2,4). -/
theorem liftedPlucker (a b c d e f g h x y : R) :
    ((a*f-b*e)*x)*((c*h-d*g)*y) - ((a*g-c*e)*x)*((b*h-d*f)*y)
      + ((a*h-d*e)*x)*((b*g-c*f)*y) = 0 := by
  linear_combination (x*y) * pluckerFour a b c d e f g h

theorem rankOneQuad (a b c : R) :
    a^2 * (b*c) - (a*b)*(a*c) = 0 := by ring

/-- Separation of highest weights of nested pairings. -/
theorem nestedCross (a b c d : R) :
    (d-a)^2+(c-b)^2-((c-a)^2+(d-b)^2)=2*(b-a)*(d-c) := by ring

theorem nestedSeparate (a b c d : R) :
    (d-a)^2+(c-b)^2-((b-a)^2+(d-c)^2)=2*(c-a)*(d-b) := by ring

end

theorem noCI4SD (q : ℕ) (hq : 3 ≤ q) :
    4 * q.choose 3 + q.choose 4 <
    7 * q.choose 3 + 35 * q.choose 4 + 74 * q.choose 5 +
    86 * q.choose 6 + 59 * q.choose 7 + 23 * q.choose 8 + 4 * q.choose 9 := by
  have hp := Nat.choose_pos hq
  omega

end CCGeo
