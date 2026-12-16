module
public import Apophis.RightSamples
open Set Filter MeasureTheory
open scoped Topology
namespace Apophis
noncomputable section
@[expose] public section
set_option maxHeartbeats 1000000

variable {F : Graph} {n m c : ℝ} {y : Coord} {A : Atlas F}

/-- The sampling condition is exactly the right-face condition when it
is required on the whole spatial domain. -/
theorem Atlas.sampled_iff (A : Atlas F) (smooth : A.C1)
    (low : 1 ≤ n) (lt : n < m) (top : m ≤ initialMass) :
    SampledChord F n m ↔ ∀ x z, SecantAt A.sides x z n m := by
  refine ⟨fun h => h.right smooth lt top,?_⟩
  intro h x hx z hz
  have valid : (x,z,n) ∈ validStates := ⟨hx,hz,low,lt.le.trans top⟩
  obtain ⟨i,hi⟩ := A.edge valid
  apply (SampledSlope.test hi (lt.trans_le top)).mpr
  exact h x z _ ⟨i,valid,subset_closure hi,hi.2.2.2.1,rfl⟩

theorem Atlas.tail_iff (A : Atlas F) (smooth : A.C1) (low : 1 ≤ n) (lt : n < initialMass) :
    SampledTail F n ↔ ∀ x z, TailAt A.sides x z n := by
  refine ⟨fun h => h.right smooth lt,?_⟩
  intro h x hx z hz
  have valid : (x,z,n) ∈ validStates := ⟨hx,hz,low,lt.le⟩
  obtain ⟨i,hi⟩ := A.edge valid
  apply (SampledSlope.test hi lt).mpr
  exact h x z _ ⟨i,valid,subset_closure hi,hi.2.2.2.1,rfl⟩

/-- A fixed column has a uniform positive slope deficit at every mass
in a nonempty right-hand interval, measured against the long secant. -/
def SlopeDeficit (F : Graph) (n m : ℝ) :=
  ∃ x ∈ Icc minRadius 1, ∃ z ∈ Icc (-1:ℝ) 1, ∃ ε : ℝ, 0 < ε ∧
    ∃ b ∈ Ioo n m, ∀ u ∈ Ioo n b,
      (F.value x z u-F.value x z n)/(u-n) + ε < (F.value x z m-F.value x z n)/(m-n)

/-- This equivalence uses no regularity or chart hypothesis. -/
theorem failed_sampling (lt : n < m) : ¬ SampledChord F n m ↔ SlopeDeficit F n m := by
  constructor
  · intro h
    unfold SampledChord at h
    push Not at h
    obtain ⟨x,hx,z,hz,h⟩ := h
    obtain ⟨d,hd⟩ := not_forall.mp h
    obtain ⟨l,r⟩ := not_imp.mp hd
    have low := not_frequently.mp r
    obtain ⟨t,ht,ht'⟩ := mem_nhdsGT_iff_exists_Ioo_subset.mp low
    obtain ⟨b,hb,hb'⟩ := exists_between (lt_min (show n < t from ht) lt)
    let p := (F.value x z m-F.value x z n)/(m-n)
    have hdp : d < p := l
    refine ⟨x,hx,z,hz,(p-d)/2,by linarith,b,⟨hb,(lt_min_iff.mp hb').2⟩,?_⟩
    intro u hu
    have small : (F.value x z u-F.value x z n)/(u-n) ≤ d :=
      le_of_not_gt (ht' ⟨hu.1,hu.2.trans (lt_min_iff.mp hb').1⟩)
    change _ + _ < p
    linarith
  · rintro ⟨x,hx,z,hz,ε,hε,b,hb,hb'⟩ h
    let p := (F.value x z m-F.value x z n)/(m-n)
    obtain ⟨u,hu,hu'⟩ := ((h x hx z hz (p-ε) (sub_lt_self p hε)).and_eventually
      (show ∀ᶠ u in 𝓝[>] n, u ∈ Ioo n b from Ioo_mem_nhdsGT hb.1)).exists
    exact hu.not_ge (le_sub_iff_add_le.mpr (hb' u hu').le)

#print axioms Atlas.sampled_iff
#print axioms Atlas.tail_iff
#print axioms failed_sampling

end
end
end Apophis
