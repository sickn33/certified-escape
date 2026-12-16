module
public import Apophis.SlopeCriterion
public import Apophis.ChordLayers
open Set Filter MeasureTheory
open scoped Topology
namespace Apophis
noncomputable section
@[expose] public section
set_option maxHeartbeats 1000000

variable {F : Graph} {a d e : ℝ} {A : Atlas F} {s : Bool}

/-- Test only the active clipped layers. In each column it suffices to
sample on sets accumulating at the left endpoint. -/
structure TwoSamples (F : Graph) (a d : ℝ) : Prop where
  positive : 0 < a
  order : a < d
  dry : SampledChord F 1 (1+min a 0.10)
  mid : a < 0.10 → SampledChord F (1+a) (1+min d 0.23)
  last : a < 0.10 → d < 0.23 → SampledTail F (1+d)

structure ThreeSamples (F : Graph) (a d e : ℝ) : Prop where
  positive : 0 < a
  order : a < d
  order' : d < e
  dry : SampledChord F 1 (1+min a 0.06)
  mid : a < 0.06 → SampledChord F (1+a) (1+min d 0.10)
  high : a < 0.06 → d < 0.10 → SampledChord F (1+d) (1+min e 0.23)
  last : a < 0.06 → d < 0.10 → e < 0.23 → SampledTail F (1+e)

theorem TwoChords.sampled (h : TwoChords F a d) : TwoSamples F a d :=
  ⟨h.positive,h.order,h.dry.samples (lt_add_of_pos_right _ (lt_min h.positive (by norm_num))),
    fun ha => (h.mid ha).samples (add_lt_add_right (lt_min h.order (by linarith)) _),
    fun ha hd => (h.last ha hd).samples (by linarith only [hd,Digits.initial_room])⟩

theorem ThreeChords.sampled (h : ThreeChords F a d e) : ThreeSamples F a d e :=
  ⟨h.positive,h.order,h.order',h.dry.samples (lt_add_of_pos_right _ (lt_min h.positive (by norm_num))),
    fun ha => (h.mid ha).samples (add_lt_add_right (lt_min h.order (by linarith)) _),
    fun ha hd => (h.high ha hd).samples (add_lt_add_right (lt_min h.order' (by linarith)) _),
    fun ha hd he => (h.last ha hd he).samples (by linarith only [he,Digits.initial_room])⟩

theorem TwoSamples.shape (c : TwoSamples F a d) (cp : A.C1) : TwoShape A.sides a d := by
  refine ⟨c.positive,c.order,fun x z _ => c.dry.right cp ?_ (cap_room (by norm_num)) x z,
    fun h x z _ => (c.mid h).right cp ?_ (cap_room (by norm_num)) x z,
    fun h g => (c.last h g).right cp (by linarith only [g,Digits.initial_room])⟩
  · exact lt_add_of_pos_right _ (lt_min c.positive (by norm_num))
  · exact add_lt_add_right (lt_min c.order (by linarith)) _

theorem ThreeSamples.shape (c : ThreeSamples F a d e) (cp : A.C1) : ThreeShape A.sides a d e := by
  refine ⟨c.positive,c.order,c.order',fun x z => c.dry.right cp ?_ (cap_room (by norm_num)) x z,
    fun h x z => (c.mid h).right cp ?_ (cap_room (by norm_num)) x z,
    fun h g x z => (c.high h g).right cp ?_ (cap_room (by norm_num)) x z,
    fun h g k => (c.last h g k).right cp (by linarith only [k,Digits.initial_room])⟩
  · exact lt_add_of_pos_right _ (lt_min c.positive (by norm_num))
  · exact add_lt_add_right (lt_min c.order (by linarith)) _
  · exact add_lt_add_right (lt_min c.order' (by linarith)) _

theorem TwoSamples.restrict (c : TwoSamples F a d) (B : Atlas F) : TwoSamples B.activeOnly a d :=
  ⟨c.positive,c.order,c.dry,c.mid,c.last⟩

theorem ThreeSamples.restrict (c : ThreeSamples F a d e) (B : Atlas F) :
    ThreeSamples B.activeOnly a d e :=
  ⟨c.positive,c.order,c.order',c.dry,c.mid,c.high,c.last⟩

theorem TwoSamples.bound (c : TwoSamples F a d) (suite : Suite false s)
    (B : Atlas F) (smooth : B.C1) (cover : Covers F) (power : B.LocalPower (margin s)) :
    Digits.sharpFloor false s < dryTrace F := by
  obtain ⟨_,inside,outside,doors⟩ := suite
  have sh := (c.restrict B).shape (B.restricted_C1 smooth)
  have hp := B.restricted.sides_power (B.restricted_power power)
  exact Digits.two_nano (graph:=B.restricted.sides) sh B.restricted.sides_regular hp B.bounded
    inside outside (Tensor.two_starts B.restricted.sides_regular hp (Physical.pad_of_cover cover) sh doors)

theorem ThreeSamples.bound (c : ThreeSamples F a d e) (suite : Suite true s)
    (B : Atlas F) (smooth : B.C1) (cover : Covers F) (power : B.LocalPower (margin s)) :
    Digits.sharpFloor true s < dryTrace F := by
  obtain ⟨_,inside,outside,doors⟩ := suite
  have sh := (c.restrict B).shape (B.restricted_C1 smooth)
  have hp := B.restricted.sides_power (B.restricted_power power)
  exact Digits.three_nano (graph:=B.restricted.sides) sh B.restricted.sides_regular hp B.bounded
    inside outside (Tensor.three_starts B.restricted.sides_regular hp (Physical.pad_of_cover cover) sh doors)
#print axioms TwoSamples.bound
#print axioms ThreeSamples.bound


end
end
end Apophis
