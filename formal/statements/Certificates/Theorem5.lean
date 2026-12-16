module
public import Apophis.Coverage
import Certificates.CaseThreeWeak
import Certificates.CaseThreeStrict
import Certificates.CaseTwoWeak
import Certificates.CaseTwoStrict

open Apophis
namespace Certificates
public section

/-- Each row used by the proof belongs to the same sequence of continuous
pieces as its two endpoint connections. Both margins have their own data. -/
theorem force_tests (strict : Bool) :
    Digits.Exhaustive true strict 202880 ∧ Digits.Exhaustive false strict 60192 := by
  cases strict with
  | false => exact ⟨ThreeWeak.all_rows,TwoWeak.all_rows⟩
  | true => exact ⟨ThreeStrict.all_rows,TwoStrict.all_rows⟩

/-- Two arbitrary positive breakpoint excesses in increasing order. -/
theorem theorem5_two {F : Graph} {a d : ℝ} (charts : Atlas F) (smooth : charts.C1)
    (cover : Covers F) (ha : 0 < a) (hd : a < d)
    (one : Layer F 1 (1+a)) (two : Layer F (1+a) (1+d))
    (tail : Frozen F (1+d)) :
    (Powered F 0 → 1729.972568 < dryTrace F) ∧
    (Powered F 0.001 → 1730.217597 < dryTrace F) :=
  ⟨fun p => two_intervals TwoWeak.suite charts smooth cover p ha hd one two tail,
    fun p => two_intervals TwoStrict.suite charts smooth cover p ha hd one two tail⟩

/-- Three arbitrary positive breakpoint excesses in increasing order. -/
theorem theorem5_three {F : Graph} {a d e : ℝ} (charts : Atlas F) (smooth : charts.C1)
    (cover : Covers F) (ha : 0 < a) (hd : a < d) (he : d < e)
    (one : Layer F 1 (1+a)) (two : Layer F (1+a) (1+d)) (three : Layer F (1+d) (1+e))
    (tail : Frozen F (1+e)) :
    (Powered F 0 → 1729.888986 < dryTrace F) ∧
    (Powered F 0.001 → 1730.122527 < dryTrace F) :=
  ⟨fun p => three_intervals ThreeWeak.suite charts smooth cover p ha hd he one two three tail,
    fun p => three_intervals ThreeStrict.suite charts smooth cover p ha hd he one two three tail⟩
#print axioms force_tests
#print axioms theorem5_two
#print axioms theorem5_three
end
end Certificates
