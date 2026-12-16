module
public import Apophis.Sharp
import Certificates.AllHinges

open Set Apophis Apophis.Digits.Hinge
namespace Certificates
public section

/-- Only active smooth formulas on the physical domain need satisfy the
powered inequality. The mass derivative on each face is taken from above. -/
theorem local_theorem2 {F : Graph} {h : ℝ} (A : Atlas F)
    (cover : Covers F) (power : A.LocalPower 0) (positive : 0 < h)
    (dry : A.DryDerivative (min h 0.23)) (wet : h < 0.23 → A.UpperDerivative h) :
    1731.007322785 < dryTrace F ∧
    (h ∈ Icc 0.1 0.100001 → 1731.086650825 < dryTrace F) ∧
    (0.23 ≤ h → 1731.092100694 < dryTrace F) :=
  local_hinge uniform_data special_data A cover power (A.restricted_shape positive dry wet)

/-- For an affine interval and a constant continuation, only continuity
of the mass derivative within each closed chart is needed in addition. -/
theorem local_affine {F : Graph} {h : ℝ} (A : Atlas F) (smooth : A.C1)
    (cover : Covers F) (power : A.LocalPower 0) (positive : 0 < h)
    (first : Layer F 1 (1+h)) (tail : Frozen F (1+h)) :
    1731.007322785 < dryTrace F ∧
    (h ∈ Icc 0.1 0.100001 → 1731.086650825 < dryTrace F) ∧
    (0.23 ≤ h → 1731.092100694 < dryTrace F) :=
  local_hinge uniform_data special_data A cover power ((A.restricted_C1 smooth).one positive first tail)

#print axioms local_theorem2
#print axioms local_affine
end
end Certificates
