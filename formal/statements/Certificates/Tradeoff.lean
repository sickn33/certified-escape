module
public import Apophis.ArcConsequences
import Certificates.AllStable

open Set Apophis Apophis.Digits.Hinge Apophis.Digits.Hinge.Perturb Replay.Packed
namespace Certificates
public section
variable {F : Graph} {a : ℝ}

/-- The reference arc may be chosen before the graph and the desired accuracy.
The permitted errors form the entire closed real interval from zero to one half. -/
theorem arc_tradeoff (ha : 0 < a) :
    ∃ S : List Shape, S.length = 1254 ∧ Out.Good S ∧ Out.Quantified a S :=
  Out.quantified stable_data ha

theorem two_thresholds :
    ∃ S : List Shape, S.length = 1254 ∧ Out.Good S ∧
      ∀ {F : Graph} (A : Atlas F), A.C1 → Covers F → A.LocalPower 0 →
        (dryTrace F ≤ 1730.775385 → Out.Touches S (WitnessColumns F 0.23 (63343/284600))) ∧
        (dryTrace F ≤ 1730.380600 → Out.Touches S (WitnessColumns F 0.23 (1/2))) :=
  Out.thresholds stable_data

/-- At the speed threshold in the paper, the short secant and curvature
witnesses can be taken on the very same physical mass line. -/
theorem paper_deficit (A : Atlas F) (smooth : A.C1) (cover : Covers F) (power : A.LocalPower 0)
    (trace : dryTrace F ≤ 1730.775385)
    (d k : ℝ → ℝ → ℝ → ℝ)
    (mass : ∀ x ∈ Icc minRadius 1, ∀ z ∈ Ioc (0:ℝ) 1, ∀ n ∈ Ioo (1:ℝ) 1.23,
      HasDerivAt (F.value x z) (d x z n) n ∧ HasDerivAt (d x z) (k x z n) n) :
    ∃ x ∈ Icc minRadius 1, ∃ z ∈ Ioc (0:ℝ) 1,
      (∃ b ∈ Ioo (1:ℝ) 1.23, ∀ u ∈ Ioo 1 b,
        (F.value x z u-F.value x z 1)/(u-1)+63343/284600 <
        (F.value x z 1.23-F.value x z 1)/0.23) ∧
      ∃ n ∈ Ioo 1 1.23, 63343/32729 < k x z n := by
  obtain ⟨_,_,_,r⟩ := two_thresholds
  have t := ((r A smooth cover power).1 trace).bending d k
    (by simpa only [show (1:ℝ)+0.23=1.23 by norm_num] using mass)
  rw [show (1:ℝ)+0.23=1.23 by norm_num,show (2:ℝ)*(63343/284600)/0.23=63343/32729 by norm_num] at t
  exact t

/-- All trace targets up through 1730.380600 require a gap above one half
on a nontrivial interval. No smoothness at the upper face is needed. -/
theorem competitive_deficit (A : Atlas F) (smooth : A.C1) (cover : Covers F)
    (power : A.LocalPower 0) (trace : dryTrace F ≤ 1730.380600)
    (d k : ℝ → ℝ → ℝ → ℝ)
    (mass : ∀ x ∈ Icc minRadius 1, ∀ z ∈ Ioc (0:ℝ) 1, ∀ n ∈ Ioo (1:ℝ) 1.23,
      HasDerivAt (F.value x z) (d x z n) n ∧ HasDerivAt (d x z) (k x z n) n) :
    ∃ x ∈ Icc minRadius 1, ∃ z ∈ Ioc (0:ℝ) 1,
      (∃ b ∈ Ioo (1:ℝ) 1.23, ∀ u ∈ Ioo 1 b,
        (F.value x z u-F.value x z 1)/(u-1)+1/2 < (F.value x z 1.23-F.value x z 1)/0.23) ∧
      ∃ n ∈ Ioo 1 1.23, 100/23 < k x z n := by
  obtain ⟨_,_,_,r⟩ := two_thresholds
  have t := ((r A smooth cover power).2 trace).bending d k
    (by simpa only [show (1:ℝ)+0.23=1.23 by norm_num] using mass)
  rw [show (1:ℝ)+0.23=1.23 by norm_num,show (2:ℝ)*(1/2)/0.23=100/23 by norm_num] at t
  exact t

#print axioms arc_tradeoff
#print axioms two_thresholds
#print axioms paper_deficit
#print axioms competitive_deficit
end
end Certificates
