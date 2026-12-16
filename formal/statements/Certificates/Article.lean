module
public import Certificates.Theorem2
public import Certificates.Theorem5
public import Certificates.Margin
public import Certificates.TargetRange
public import Certificates.Numerics
import Certificates.ProvesFlight

open Set Apophis Apophis.Physical Apophis.Interval.Mesh
namespace Certificates.Article
noncomputable section
@[expose] public section
set_option maxHeartbeats 5600000

/-- All statements here have kernel proofs with no external evaluation hypotheses.
The geometric assumptions remain explicit inside each universally quantified field. -/
structure Limits : Prop where
  contact : ∀ {F : Graph} {A : Atlas F}, Contact.Strict A → Contact.Starts F →
    S ≤ dryTrace F
  one : ∀ {F : Graph} {h : ℝ}, Atlas F → Covers F → Powered F 0 → OneShape F h →
    1731.007322 < dryTrace F ∧ (h ∈ Icc 0.1 0.100001 → 1731.086650 < dryTrace F)
  affine : ∀ {F : Graph} {h : ℝ} (A : Atlas F), A.C1 → Covers F → Powered F 0 →
    0 < h → Layer F 1 (1+h) → Frozen F (1+h) →
    1731.007322 < dryTrace F ∧ (h ∈ Icc 0.1 0.100001 → 1731.086650 < dryTrace F)
  cost : ∀ {F : Graph}, Atlas F → Covers F → Powered F 0.001 → 1730.022421 < dryTrace F
  flight : 1729.775385283 < Prescribed.value Prescribed.Full ∧
    Prescribed.value Prescribed.Full ≤ Deadline.S_day (82179727/271872) ∧
    Deadline.S_day (82179727/271872) ≤ S
  rows : ∀ strict : Bool,
    Digits.Exhaustive true strict 202880 ∧ Digits.Exhaustive false strict 60192
  two : ∀ {F : Graph} {a d : ℝ} (A : Atlas F), A.C1 → Covers F → 0 < a → a < d →
    Layer F 1 (1+a) → Layer F (1+a) (1+d) → Frozen F (1+d) →
    (Powered F 0 → 1729.972568 < dryTrace F) ∧
    (Powered F 0.001 → 1730.217597 < dryTrace F)
  three : ∀ {F : Graph} {a d e : ℝ} (A : Atlas F), A.C1 → Covers F → 0 < a → a < d → d < e →
    Layer F 1 (1+a) → Layer F (1+a) (1+d) → Layer F (1+d) (1+e) → Frozen F (1+e) →
    (Powered F 0 → 1729.888986 < dryTrace F) ∧
    (Powered F 0.001 → 1730.122527 < dryTrace F)
  day300 : 1725.376252231 < Deadline.S_day 300
  short : ∀ t ∈ Icc (0.05:ℝ) 0.12,
    Physical.Window.formula t < Prescribed.value (Prescribed.short t) ∧
    Prescribed.value (Prescribed.short t) ≤ Timed.best t ∧ Timed.best t ≤ S

theorem limits : Limits where
  contact := Contact.supremum_cap Plans.provesFlight
  one a b c h := theorem2 a b c h.positive h.dry h.tail
  affine := theorem2_affine
  cost a b c := lt_trans (by norm_num) (uniform_strictness a b c)
  flight := prescribed_time
  rows := force_tests
  two := theorem5_two
  three := theorem5_three
  day300 := lt_trans (by norm_num [retained,max_def]) (deadline_lower 300 (by norm_num)).1
  short _ := prescribed_leg

/-- Additional numerical statements, kept distinct from the unconditional results.
No CPU run or external file is read by this definition. -/
structure Bounds : Prop where
  numbers : Results
  day300 : 1725.376252231 < Deadline.S_day 300 ∧ Deadline.S_day 300 ≤ 1725.747572198
  time : earliest ∈ Icc (302.229663:ℝ) 302.273596 ∧
    (82179727/271872-earliest)*1440 < 63.3 ∧
    ∀ f : Flight, f.Admissible → f.IsExit → 1729.775385 ≤ speed (f.E f.T) →
       2028*(f.n f.T-1) < 0.174408 ∧ 302.229663 < days f.T
  range : ∀ v ∈ Icc (1729.774839755:ℝ) 1729.775385283,
    82179727/271872 ∈ datesAt v ∧
    earliestAt v ∈ Icc cutoff (82179727/271872) ∧
    (82179727/271872-earliestAt v)*1440 < 63.262720

theorem from_results (free : scheduled22 = true) (check : Bands.C22.deadlineTests = true)
    (r : Results) : Bounds :=
  ⟨r,three_hundred free check,printed_target free,time_for_each_speed free⟩

theorem combined (h : Checks) : Limits ∧ Bounds :=
  ⟨limits,from_results h.free h.deadlines (numerical_results h)⟩

#print axioms limits
#print axioms from_results
#print axioms combined
end
end
end Certificates.Article
