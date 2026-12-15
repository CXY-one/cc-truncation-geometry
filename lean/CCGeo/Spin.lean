import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Data.Nat.Choose.Basic

namespace CCGeo.Spin

set_option maxHeartbeats 0
section
variable {R : Type*} [CommRing R]

/-- Coefficient comparison in the dehomogenized RCCD block chart.
t is the parameter in the plane (e₀ + t x, p). -/
theorem slice (x y z h k a b c j d e f g l m t : R) :
  2*((1+t^2*x)*m + z*(g+2*t*d+t^2*f) - 2*t*y*(e+t*l)) -
      (1+t^2*(a-h^2))*(c-k^2) + (k+t*(b-h*k+j))*(-k+t*(b-h*k-j)) =
    (2*m+2*z*g-c) + t*(4*(z*d-y*e)-2*k*j) +
      t^2*(2*(x*m+z*f-2*y*l)-a*c+b^2+h^2*c+k^2*a-2*h*k*b-j^2) := by ring

theorem sliceTrace (x y z a b c g f l m : R)
    (hw : 2*f = a - 2*g*x) (hv : 2*m = c - 2*g*z) (hs : 2*l = b - 2*g*y) :
    2*(x*m+z*f-2*y*l) = x*c+z*a-2*y*b - 4*g*(x*z-y^2) := by
  linear_combination x*hv + z*hw - 2*y*hs

/-- The two generators witnessing missed directions in the local algebra. -/
theorem mixedAlt (x y z a b c : R) :
    a*(y*c-z*b)-b*(x*c-z*a)+c*(x*b-y*a) = 0 := by ring

theorem pfAlt (a b c d e f g h : R) :
    (a*f-b*e)*(c*h-d*g)-(a*g-c*e)*(b*h-d*f)
      +(a*h-d*e)*(b*g-c*f) = 0 := by ring

/-- The projective cone identity detects the common sign in the mixed tensor. -/
theorem uniqueSquare (a b : R) (h : a^2=b^2) : (a-b)*(a+b)=0 := by
  linear_combination h

/-- Discriminants in the rational diagonal for two pairs. -/
theorem discA (z : R) : (1+6*z+z^2)^2-4*(2*(1+z))^2*z=((1-z)^2)^2 := by ring

theorem discB (z : R) : (1+4*z)^2-4*(2:R)^2*z=(1-4*z)^2 := by ring

theorem discC (z : R) : (1+z)^2-4*z=(1-z)^2 := by ring

def A (T z : R) : R := 1+6*z+z^2-2*(1+z)*T
def B (T z : R) : R := 1-2*T+4*z
def C (T z : R) : R := 1-T+z

/-- Clearing every denominator retains a polynomial statement over Z. -/
theorem partialFraction (T z : R) :
    -2*(T^2-4*z)*(B T z+z)*(1-2*z)^2*(1-3*z)^2 =
     -4*(1-z)^2*(1-2*z)^2*(B T z)^2*(C T z)
     + (7-53*z+140*z^2-128*z^3)*(A T z)*(B T z)*(C T z)
     - (1-4*z)^2*(1-2*z)*(1-3*z)*(A T z)*(C T z)
     - 2*(1-3*z)^3*(A T z)*(B T z)^2 := by
  unfold A B C
  ring

/-- Constant terms after taking the diagonal. -/
theorem diagonal (z : R) :
    -4*(1-2*z)^2*(1-4*z)*(1-z)
    + (7-53*z+140*z^2-128*z^3)*(1-z)
    - (1+4*z)*(1-2*z)*(1-3*z)*(1-z)
    - 2*(1-3*z)^3*(1-4*z) =
    16*(1-2*z)^2*(1-3*z)^2*(1-z)
    - 8*(1-2*z)^2*(1-4*z)*(1-z)
    - 16*(1-2*z)*(1-3*z)^2*(1-4*z)*(1-z)
    + 4*(1-3*z)^2*(1-4*z)*(1-z)
    + 4*(1-2*z)^2*(1-3*z)^2*(1-4*z) := by ring

/-- Adjunction of the extra coordinate for the two-pair CCSD lift. -/
theorem auxiliary (x₁ x₂ x₃ x₄ y w l : R)
    (h : l = x₁*x₄-x₂*x₃) (hw : 2*w=y-4*(x₁*x₄-x₂*x₃)^2) :
    2*w - y + 4*l^2 = 0 := by
  rw [h, hw]
  ring

theorem polarizedQuadratic (x y z w a b c : R) :
    (a*(x+y)+b*(z+w))*(x-y)+(b*(x+y)+c*(z+w))*(z-w) =
    (a*x^2+2*b*x*z+c*z^2)-(a*y^2+2*b*y*w+c*w^2) := by ring

end

def physicalTwo (m : ℕ) : ℤ :=
  4^m - 2*(m:ℤ)*3^(m-1) + ((m:ℤ)-4)*2^(m-1) + 1

theorem smallPhysical :
    ([4,5,6,7,8,9,10,11,12] : List ℕ).map physicalTwo =
      [41,231,1245,6371,31057,145327,657989,2902395,12542073] := by
  decide +kernel

theorem pencil620 :
    5*3=15 ∧ 2*6*2^5=6*64 ∧
    4*(6*2^5)-2*64-2-2*(1+4*2)=620 := by decide +kernel

theorem pencil998 :
    2*3+4*4=22 ∧ 64*22-2*(6*2^5)=1024 ∧
    6*2*4-(6*4-2)=26 ∧ 1024-26=998 := by decide +kernel

theorem degreeRCCSD :
    2^6-2=62 ∧ 1+4+8+16+32+10*62=681 := by decide +kernel

end CCGeo.Spin
