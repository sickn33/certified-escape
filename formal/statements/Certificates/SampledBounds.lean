module
public import Apophis.SampledLayers
import Certificates.CaseThreeWeak
import Certificates.CaseThreeStrict
import Certificates.CaseTwoWeak
import Certificates.CaseTwoStrict

open Set Apophis
namespace Certificates
public section
variable {F : Graph} {a d e : ℝ}

/-- The two-interval floors need only sequences of short right secants. -/
theorem two_samples (A : Atlas F) (smooth : A.C1) (cover : Covers F)
    (cuts : TwoSamples F a d) :
    (A.LocalPower 0 → 1729.972568269 < dryTrace F) ∧
    (A.LocalPower 0.001 → 1730.217597087 < dryTrace F) :=
  ⟨cuts.bound TwoWeak.suite A smooth cover,cuts.bound TwoStrict.suite A smooth cover⟩

theorem three_samples (A : Atlas F) (smooth : A.C1) (cover : Covers F)
    (cuts : ThreeSamples F a d e) :
    (A.LocalPower 0 → 1729.888986776 < dryTrace F) ∧
    (A.LocalPower 0.001 → 1730.122527596 < dryTrace F) :=
  ⟨cuts.bound ThreeWeak.suite A smooth cover,cuts.bound ThreeStrict.suite A smooth cover⟩

/-- Some fixed column has a nonzero deficit throughout a right-hand interval.
The witness includes the width and a common strictly positive gap. -/
theorem needed_two_deficit (A : Atlas F) (smooth : A.C1) (cover : Covers F)
    (ha : 0 < a) (hd : a < d)
    (tail : a < 0.10 → d < 0.23 → SampledTail F (1+d))
    (beats : (A.LocalPower 0 ∧ dryTrace F ≤ 1729.972568269) ∨
      (A.LocalPower 0.001 ∧ dryTrace F ≤ 1730.217597087)) :
    SlopeDeficit F 1 (1+min a 0.10) ∨
    (a < 0.10 ∧ SlopeDeficit F (1+a) (1+min d 0.23)) := by
  by_contra no
  have x : SampledChord F 1 (1+min a 0.10) := by
    by_contra fail
    exact no (.inl ((failed_sampling (lt_add_of_pos_right _ (lt_min ha (by norm_num)))).mp fail))
  have y (t : a < 0.10) : SampledChord F (1+a) (1+min d 0.23) := by
    by_contra fail
    exact no (.inr ⟨t,(failed_sampling (add_lt_add_right (lt_min hd (by linarith)) _)).mp fail⟩)
  have lower := two_samples A smooth cover (a:=a) (d:=d) ⟨ha,hd,x,y,tail⟩
  rcases beats with ⟨p,h⟩ | ⟨p,h⟩
  · exact (lower.1 p).not_ge h
  · exact (lower.2 p).not_ge h

theorem needed_three_deficit (A : Atlas F) (smooth : A.C1) (cover : Covers F)
    (ha : 0 < a) (hd : a < d) (he : d < e)
    (tail : a < 0.06 → d < 0.10 → e < 0.23 → SampledTail F (1+e))
    (beats : (A.LocalPower 0 ∧ dryTrace F ≤ 1729.888986776) ∨
      (A.LocalPower 0.001 ∧ dryTrace F ≤ 1730.122527596)) :
    SlopeDeficit F 1 (1+min a 0.06) ∨
    (a < 0.06 ∧ SlopeDeficit F (1+a) (1+min d 0.10)) ∨
    (a < 0.06 ∧ d < 0.10 ∧ SlopeDeficit F (1+d) (1+min e 0.23)) := by
  by_contra no
  have x : SampledChord F 1 (1+min a 0.06) := by
    by_contra fail
    exact no (.inl ((failed_sampling (lt_add_of_pos_right _ (lt_min ha (by norm_num)))).mp fail))
  have y (t : a < 0.06) : SampledChord F (1+a) (1+min d 0.10) := by
    by_contra fail
    exact no (.inr (.inl ⟨t,(failed_sampling (add_lt_add_right (lt_min hd (by linarith)) _)).mp fail⟩))
  have z (t : a < 0.06) (u : d < 0.10) :
      SampledChord F (1+d) (1+min e 0.23) := by
    by_contra fail
    exact no (.inr (.inr ⟨t,u,(failed_sampling (add_lt_add_right (lt_min he (by linarith)) _)).mp fail⟩))
  have lower := three_samples A smooth cover (a:=a) (d:=d) (e:=e) ⟨ha,hd,he,x,y,z,tail⟩
  rcases beats with ⟨p,h⟩ | ⟨p,h⟩
  · exact (lower.1 p).not_ge h
  · exact (lower.2 p).not_ge h

#print axioms two_samples
#print axioms three_samples
#print axioms needed_two_deficit
#print axioms needed_three_deficit
end
end Certificates
