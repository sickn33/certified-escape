module
public import Apophis.Paper
open Set Filter MeasureTheory
open scoped Topology
namespace Apophis
noncomputable section
@[expose] public section
set_option maxHeartbeats 1000000

/- The powered inequality is only a hypothesis for active formulas on
physical states, at positive squared speed. Redundant entries in the abstract
graph's lists of jets do not have to satisfy any tests. -/
namespace Atlas
variable {F : Graph} (A : Atlas F)

def LocalPower (σ : ℝ) :=
  ∀ i, ∀ y ∈ validStates, y ∈ (A.piece i).cell → (A.piece i).f y = F.eval y →
    0 < F.eval y + 2/y.1 →
    powered y.1 y.2.1 y.2.2 (F.eval y+2/y.1) ((A.piece i).jet y) ≤ -σ

def activeOnly : Graph where
  value := F.value
  incident x z n j := ∃ i, (x,z,n) ∈ validStates ∧ (x,z,n) ∈ (A.piece i).cell ∧
    (A.piece i).f (x,z,n) = F.value x z n ∧ (A.piece i).jet (x,z,n) = j

theorem states_closed : IsClosed validStates :=
  (isClosed_Icc.preimage continuous_fst).inter
    ((isClosed_Icc.preimage continuous_snd.fst).inter (isClosed_Icc.preimage continuous_snd.snd))

def trim (i : Fin A.k) : Chart A.activeOnly where
  cell := validStates ∩ (A.piece i).cell
  closed := states_closed.inter (A.piece i).closed
  f := (A.piece i).f
  jet := (A.piece i).jet
  df := (A.piece i).df
  smooth _ h := (A.piece i).smooth _ h.2
  linear _ h := (A.piece i).linear _ h.2
  upper := fun _ => True
  above _ h := (A.piece i).above _ h.2
  touch y h e _ := ⟨i,h.1,h.2,e,rfl⟩
  other _ _ _ a := (a trivial).elim
  release y h lt := by
    obtain ⟨neg,f⟩ := (A.piece i).release y h.2 lt
    exact ⟨neg,f.mono (fun _ q u => q u.2)⟩

def restricted : Atlas A.activeOnly where
  k := A.k
  piece := A.trim
  cover y hy := by
    obtain ⟨i,h,e,_⟩ := A.cover _ hy
    exact ⟨i,⟨hy,h⟩,e,trivial⟩

theorem restricted_C1 (h : A.C1) : A.restricted.C1 :=
  fun i => (h i).mono inter_subset_right

theorem restricted_power {σ : ℝ} (h : A.LocalPower σ) :
    Powered A.activeOnly σ := by
  rintro x z n j (⟨i,v,u,e,rfl⟩|bad)
  · exact h i _ v u e
  · exact bad.elim

def Higher (i : Fin A.k) (y : Coord) :=
  y ∈ closure {u : Coord | u ∈ validStates ∧ u.2.2 = y.2.2 ∧ u ∈ (A.piece i).cell ∧
    (A.piece i).f u = F.eval u ∧
    ∃ᶠ n in 𝓝[>] y.2.2, liftAt u n ∈ validStates ∧ liftAt u n ∈ (A.piece i).cell ∧
      (A.piece i).f (liftAt u n) = F.eval (liftAt u n)}

theorem above {y : Coord} {i : Fin A.k} (h : (A.trim i).nearEdge y)
    (lt : y.2.2 < initialMass) : A.Higher i y := by
  apply closure_mono _ h
  rintro u ⟨hy,eq,⟨_,hc⟩,he,hf⟩
  refine ⟨hy,eq,hc,he,?_⟩
  exact (hf lt).mono (fun n hn => ⟨hn.1.1,hn.1.2,hn.2.1⟩)

def DryDerivative (a : ℝ) :=
  ∀ i, ∀ x ∈ Icc minRadius 1, ∀ z ∈ Icc (0:ℝ) 1, A.Higher i (x,z,1) →
    (A.piece i).f (x,z,1) = F.value x z 1 →
    (F.value x z (1+a) - F.value x z 1)/a ≤ ((A.piece i).jet (x,z,1)).n

def UpperDerivative (a : ℝ) :=
  ∀ i, ∀ x ∈ Icc minRadius 1, ∀ z ∈ Icc (-1:ℝ) 1, A.Higher i (x,z,1+a) →
    (A.piece i).f (x,z,1+a) = F.value x z (1+a) →
    0 ≤ ((A.piece i).jet (x,z,1+a)).n

theorem restricted_shape {h : ℝ} (positive : 0 < h) (dry : A.DryDerivative (min h 0.23))
    (wet : h < 0.23 → A.UpperDerivative h) :
    OneShape A.restricted.sides h := by
  refine ⟨positive,?_,?_⟩
  · rintro x z hz j ⟨i,hy,cell,eq,rfl⟩
    have hh := dry i x hy.1 z ⟨hz,hy.2.1.2⟩ (A.above cell (by norm_num [initialMass])) eq
    simpa only [sides,restricted,trim,activeOnly,add_sub_cancel_left] using hh
  · rintro low x z j ⟨i,hy,cell,eq,rfl⟩
    exact wet low i x hy.1 z hy.2.1 (A.above cell
      (by change 1+h < initialMass;linarith only [Digits.initial_room,low])) eq

#print axioms restricted_shape
end Atlas

end
end
end Apophis
