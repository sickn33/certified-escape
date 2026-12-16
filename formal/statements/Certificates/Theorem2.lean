module
public import Apophis.Paper
import Certificates.AllHinges

open Set Apophis
namespace Certificates
public section

/-- Uniform mass-interpolation limit, including the narrower interval.
The hypotheses are those on the graph. Every finite proof is supplied. -/
theorem theorem2 {F : Graph} {h : ℝ} (charts : Atlas F)
    (cover : Covers F) (powered : Powered F 0)
    (positive : 0 < h)
    (dry : ∀ x z, 0 ≤ z → SecantAt F x z 1 (1+min h 0.23))
    (tail : h < 0.23 → ∀ x z, TailAt F x z (1+h)) :
    1731.007322 < dryTrace F ∧
    (h ∈ Icc 0.1 0.100001 → 1731.086650 < dryTrace F) :=
  mass_limit uniform_data special_data charts cover powered ⟨positive,dry,tail⟩

theorem theorem2_affine {F : Graph} {h : ℝ} (charts : Atlas F) (smooth : charts.C1)
    (cover : Covers F) (powered : Powered F 0) (positive : 0 < h)
    (first : Layer F 1 (1+h)) (tail : Frozen F (1+h)) :
    1731.007322 < dryTrace F ∧
    (h ∈ Icc 0.1 0.100001 → 1731.086650 < dryTrace F) :=
  affine_limit uniform_data special_data charts smooth cover powered positive first tail

#print axioms theorem2
#print axioms theorem2_affine
end
end Certificates
