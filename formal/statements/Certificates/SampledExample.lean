module
public import Certificates.SampledBounds
public import Apophis.DipCuts

open Apophis Apophis.Dip Apophis.Contact
namespace Certificates
public section

/-- A physically admissible comparison graph satisfies both sampled
conditions while violating the first full chord and the terminal minimum. -/
theorem beyond_chords :
    ∃ (F : Graph) (A : Atlas F), A.C1 ∧ Strict A ∧ Covers F ∧ A.LocalPower 0.001 ∧
      TwoSamples F 0.05 0.2 ∧ ThreeSamples F 0.05 0.09 0.2 ∧
      ¬ MassChord F 1 (1+0.05) ∧ ¬ RightMinimum F (1+0.2) ∧
      1730.217597087 < dryTrace F ∧ 1730.122527596 < dryTrace F :=
  ⟨profile,atlas,smooth_charts,strict,covered,powered_at_margin,two,three,not_chord,no_minimum,
    (two_samples atlas smooth_charts covered two).2 powered_at_margin,
    (three_samples atlas smooth_charts covered three).2 powered_at_margin⟩

#print axioms beyond_chords
end
end Certificates
