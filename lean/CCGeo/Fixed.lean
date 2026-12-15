import Mathlib.Data.Int.Basic
import Mathlib.Data.Nat.Choose.Basic
/-! Exact localization arithmetic for the three ordinary blowups and the two
moving centers in CCSD_48.md. Every point here is generated, not loaded. -/
namespace CCGeo.Fixed
set_option maxRecDepth 40000
set_option maxHeartbeats 0
set_option exponentiation.threshold 10000

structure Pt where
  h : ℤ
  e : ℤ
  a : ℤ
  b : ℤ
  den : ℤ
  sub : List ℤ
  extra : List ℤ

def axis1 : List ℤ := [0,1,2,3]
def axis2 : List ℤ := [0,4,8,12]
def across (r c : List ℤ) : List ℤ := r.flatMap (fun i => c.map fun j => i+j)
def eu (xs : List ℤ) : ℤ := xs.foldl (· * ·) 1

def corners (i j k l : ℤ) : List Pt :=
  let p := i+j
  let d := -19-p
  let f := k+l-p
  let row := axis1.erase i
  let col := axis2.erase j
  let free := eu (row.map (· - i)) * eu (col.map (· - j))
  let normal := (across row col).map (· - p)
  let sub := (across row col).map (30 - ·)
  let ea := free * (d-f) * (2*f-d) * eu ((normal.erase f).map (· - f))
  let row2 := row.erase k
  let col2 := col.erase l
  let free2 := free * f * eu (row2.map (· - k)) * eu (col2.map (· - l))
  let ns := (d-2*f) :: (across row2 col2).map (fun w => w - k - l)
  let extra := col2.map (fun w => 30-i-w) ++ row2.map (fun w => 30-j-w)
  ⟨-p, 2*f-d, d-f, 0, ea, sub, []⟩ ::
  ns.map (fun v =>
    ⟨-p, 0, f, v, free2*v*eu ((ns.erase v).map (· - v)), sub, extra⟩)

def outer (i j : ℤ) : List Pt :=
  let p := i+j
  let row := axis1.erase i
  let col := axis2.erase j
  let d := -19-p
  let normal := (across row col).map (· - p)
  let free := eu (row.map (· - i)) * eu (col.map (· - j))
  ⟨-p,d,0,0,free*d*eu (normal.map (· - d)),[],[]⟩ ::
  row.flatMap (fun k => col.flatMap (fun l => corners i j k l))

def pts : List Pt :=
  ⟨19,0,0,0,eu ((across axis1 axis2).map (· + 19)),[],[]⟩ ::
  axis1.flatMap (fun i => axis2.flatMap (outer i))

def scale : ℤ := 705748647792110072959425576960000
def good (p : Pt) : Bool := p.den != 0 && scale % p.den == 0
def triple (p : Pt) : ℤ := 3*p.h-p.e-2*p.a-p.b
def quartic (p : Pt) : ℤ := 4*p.h-2*p.e-3*p.a-2*p.b

/-- Successive divisions by (1+x*t), truncated at degree six. -/
structure Seg where
  s1 : ℤ
  s2 : ℤ
  s3 : ℤ
  s4 : ℤ
  s5 : ℤ
  s6 : ℤ

def segre (xs : List ℤ) : Seg :=
  xs.foldl (fun s x =>
    let a := s.s1-x
    let b := s.s2-x*a
    let c := s.s3-x*b
    let d := s.s4-x*c
    let e := s.s5-x*d
    let f := s.s6-x*e
    ⟨a,b,c,d,e,f⟩) ⟨0,0,0,0,0,0⟩

def coeff (s : Seg) : List ℤ := [1,s.s1,s.s2,s.s3,s.s4,s.s5,s.s6]

def blow (m r : Nat) (x : ℤ) (ns : List ℤ) : ℤ :=
  if m < r then 0 else
  let co := coeff (segre ns)
  (List.range (m-r+1)).foldl (fun acc j =>
    acc + (m.choose (r+j) : ℤ) * x ^ (m-r-j) * co[j]!) 0

def residual (m : Nat) (p : Pt) : ℤ :=
  let x := triple p
  let n := p.sub.map (x + ·)
  let v := x - p.a
  let w := p.extra.map (v + ·)
  let c := if m < 10 || p.a == 0 then 0 else p.a * eu n * blow m 10 x (p.a :: n)
  let d := if m < 14 || p.b == 0 then 0 else
    p.b * eu n * eu w * blow m 14 v (p.b :: ((p.sub.map (v + ·)) ++ w))
  x^m - c - d

def term (i : Nat) (mixed : Bool) (p : Pt) : ℤ :=
  let val := if mixed then quartic p * residual (i-1) p else residual i p
  scale / p.den * (p.h ^ (16-i)) * val

def total (i : Nat) (mixed : Bool) : ℤ :=
  pts.foldl (fun acc p => acc + term i mixed p) 0

theorem count : pts.length = 881 := by decide +kernel
theorem denominators : pts.all good = true := by decide +kernel

end CCGeo.Fixed
