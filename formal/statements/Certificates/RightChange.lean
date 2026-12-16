module
public import Apophis.ArcChanges
public import Certificates.Tradeoff
import Certificates.AllStable

open Set Apophis Apophis.Digits.Hinge Apophis.Digits.Hinge.Perturb Replay.Packed
namespace Certificates
public section
variable {F : Graph} {a : ℝ}

/-- The same outgoing arc works for every admissible comparison graph.
Only right derivatives of the actual value occur in the changes. -/
theorem derivative_changes (ha : 0 < a) :
    ∃ S : List Shape, S.length = 1254 ∧ Out.Good S ∧
    ∀ {F : Graph} {ε : ℝ} (A : Atlas F), A.C1 → Covers F → A.LocalPower 0 →
      (a < 0.23 → SampledTail F (1+a)) → ε ∈ Icc (0:ℝ) 0.5 →
      dryTrace F ≤ Out.startingBound a - 1.423*ε →
      Out.Touches S (RiseColumns F (min a 0.23) ε) :=
  Out.necessary_rise stable_data ha

/-- At the competitive threshold, the right slope must increase by
more than 1/2. Its rise per unit mass exceeds 100/23 at a possibly
different point of that same column, including for nonsmooth graphs. -/
theorem competitive_rise (A : Atlas F) (smooth : A.C1) (cover : Covers F)
    (power : A.LocalPower 0) (trace : dryTrace F ≤ 1730.380600) :
    ∃ x ∈ Icc minRadius 1, ∃ z ∈ Ioc (0:ℝ) 1, ∃ d : ℝ,
      HasDerivWithinAt (F.value x z) d (Ioi 1) 1 ∧
      d+1/2 < (F.value x z 1.23-F.value x z 1)/0.23 ∧
      (∃ n ∈ Ioo (1:ℝ) 1.23, ∃ r : ℝ, HasDerivWithinAt (F.value x z) r (Ioi n) n ∧ 1/2 < r-d) ∧
      (∃ m ∈ Ioo (1:ℝ) 1.23, ∃ s : ℝ, HasDerivWithinAt (F.value x z) s (Ioi m) m ∧
        100/23 < (s-d)/(m-1)) := by
  obtain ⟨_,_,_,r⟩ := two_thresholds
  have t := ((r A smooth cover power).2 trace).rise A (by norm_num)
    (by norm_num [initialMass]) (by norm_num)
  obtain ⟨x,hx,z,hz,_,_,proof⟩ := t.change
  refine ⟨x,hx,z,hz,?_⟩
  unfold RequiredChange at proof
  rw [show (1:ℝ)+0.23=1.23 by norm_num,show (2:ℝ)*(1/2)/0.23=100/23 by norm_num] at proof
  exact proof

#print axioms derivative_changes
#print axioms competitive_rise
end
end Certificates
