import Mathlib

/-! Computational certificates for the six-vertex witness in §3 of the
    Ihara note v0.2. Polynomial coefficient lists have increasing powers.
    `detCoeffs` is a recursive Laplace computation; its general equivalence
    to Mathlib's Matrix.det has NOT yet been formalized. -/
namespace AIv1.Ihara

set_option maxHeartbeats 0
set_option maxRecDepth 8192

abbrev PolyCoeffs := List Int

def pAdd (a b : PolyCoeffs) : PolyCoeffs :=
  (List.range (max a.length b.length)).map fun k =>
    a.getD k 0 + b.getD k 0

def pNeg (a : PolyCoeffs) : PolyCoeffs := a.map fun x => -x

def pMul (a b : PolyCoeffs) : PolyCoeffs :=
  (List.range (a.length + b.length - 1)).map fun k =>
    (List.range (k+1)).foldl (fun s i =>
      s + a.getD i 0 * b.getD (k-i) 0) 0

def pPow (a : PolyCoeffs) : Nat → PolyCoeffs
  | 0 => [1]
  | n+1 => pMul a (pPow a n)

def removeColumn (i : Nat) (r : List PolyCoeffs) : List PolyCoeffs :=
  r.take i ++ r.drop (i+1)

def detCoeffs : Nat → List (List PolyCoeffs) → PolyCoeffs
  | 0, _ => [1]
  | _+1, [] => [0]
  | n+1, r::rs =>
    (r.zipIdx).foldl (fun acc pi =>
      let p := if pi.2 % 2 = 0 then pi.1 else pNeg pi.1
      pAdd acc (pMul p (detCoeffs n (rs.map (removeColumn pi.2))))) [0]

def edges : List (Nat × Nat) :=
  [(0,1),(0,2),(0,5),(1,2),(1,3),(1,4),(2,5),(3,4),(3,5),(4,5)]

def signingA : List Int := [1,1,1,-1,1,1,-1,1,-1,-1]
def signingB : List Int := [1,1,1,-1,1,1,1,-1,-1,1]

def edgeSign (s : List Int) (i j : Nat) : Int :=
  (edges.zip s).foldl (fun a es =>
    if es.1 = (i,j) ∨ es.1 = (j,i) then a + es.2 else a) 0

def degree (i : Nat) : Nat :=
  (edges.filter fun e => e.1 == i || e.2 == i).length

def bassMatrix (s : List Int) : List (List PolyCoeffs) :=
  (List.range 6).map fun i => (List.range 6).map fun j =>
    if i = j then [1,0,(Int.ofNat (degree i))-1]
    else [0,-edgeSign s i j,0]

/-- Bass expression for this graph: m-n = 4. -/
def bassCoeffs (s : List Int) : PolyCoeffs :=
  pMul (pPow [1,0,-1] 4) (detCoeffs 6 (bassMatrix s))

def expected : PolyCoeffs :=
  [1,0,0,0,4,0,-8,0,30,0,-56,0,4,0,-120,0,457,0,-456,0,144]

/-- Exact certificate for the implemented polynomial recurrence. -/
theorem bass_A : bassCoeffs signingA = expected := by native_decide

theorem bass_B : bassCoeffs signingB = expected := by native_decide

theorem same_bass_expression : bassCoeffs signingA = bassCoeffs signingB := by
  rw [bass_A, bass_B]

abbrev Triangle := Nat × Nat × Nat

def triangles : List Triangle :=
  (List.range 6).flatMap fun i => (List.range 6).flatMap fun j =>
    (List.range 6).filterMap fun k =>
      if i < j ∧ j < k ∧ edgeSign signingA i j ≠ 0 ∧
          edgeSign signingA i k ≠ 0 ∧ edgeSign signingA j k ≠ 0
      then some (i,j,k) else none

def triEdges (t : Triangle) : List (Nat × Nat) :=
  [(t.1,t.2.1),(t.1,t.2.2),(t.2.1,t.2.2)]

def holonomy (s : List Int) (t : Triangle) : Int :=
  (triEdges t).foldl (fun a e => a * edgeSign s e.1 e.2) 1

def incidence (s : List Int) (e : Nat × Nat) : Int :=
  triangles.foldl (fun a t =>
    if e ∈ triEdges t then a + holonomy s t else a) 0

def energy (s : List Int) : Int :=
  edges.foldl (fun a e => a + (incidence s e)^2) 0

theorem triangle_count : triangles.length = 4 := by native_decide

theorem overlap_A : energy signingA = 16 := by native_decide

theorem overlap_B : energy signingB = 8 := by native_decide

theorem unequal_overlap : energy signingA ≠ energy signingB := by
  rw [overlap_A, overlap_B]
  <;> decide

/-- The finite obstruction (not the analytic entropy theorem). -/
theorem witness : bassCoeffs signingA = bassCoeffs signingB ∧
    energy signingA ≠ energy signingB :=
  ⟨same_bass_expression, unequal_overlap⟩

end AIv1.Ihara
