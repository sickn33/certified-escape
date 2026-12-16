module
public import Apophis.Sharp
import Certificates.CaseThreeWeak
import Certificates.CaseThreeStrict
import Certificates.CaseTwoWeak
import Certificates.CaseTwoStrict

open Apophis
namespace Certificates
public section

/-- Two arbitrary positive breakpoint excesses in increasing order. -/
theorem local_theorem5_two {F : Graph} {a d : ℝ} (charts : Atlas F) (smooth : charts.C1)
    (cover : Covers F) (ha : 0 < a) (hd : a < d)
    (one : Layer F 1 (1+a)) (two : Layer F (1+a) (1+d))
    (tail : Frozen F (1+d)) :
    (charts.LocalPower 0 → 1729.972568269 < dryTrace F) ∧
    (charts.LocalPower 0.001 → 1730.217597087 < dryTrace F) :=
  ⟨fun p => two_active TwoWeak.suite charts smooth cover p ha hd one two tail,
    fun p => two_active TwoStrict.suite charts smooth cover p ha hd one two tail⟩

/-- Three arbitrary positive breakpoint excesses in increasing order. -/
theorem local_theorem5_three {F : Graph} {a d e : ℝ} (charts : Atlas F) (smooth : charts.C1)
    (cover : Covers F) (ha : 0 < a) (hd : a < d) (he : d < e)
    (one : Layer F 1 (1+a)) (two : Layer F (1+a) (1+d)) (three : Layer F (1+d) (1+e))
    (tail : Frozen F (1+e)) :
    (charts.LocalPower 0 → 1729.888986776 < dryTrace F) ∧
    (charts.LocalPower 0.001 → 1730.122527596 < dryTrace F) :=
  ⟨fun p => three_active ThreeWeak.suite charts smooth cover p ha hd he one two three tail,
    fun p => three_active ThreeStrict.suite charts smooth cover p ha hd he one two three tail⟩
#print axioms local_theorem5_two
#print axioms local_theorem5_three
end
end Certificates
