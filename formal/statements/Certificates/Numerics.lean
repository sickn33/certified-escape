module
public import Certificates.ClockCases
public import Certificates.Theorem4

open Set Apophis Apophis.Physical Apophis.Physical.Prescribed
open Replay.IA.Four.Computing
open Certificates.ClockBounds

namespace Certificates
noncomputable section
@[expose] public section
set_option maxHeartbeats 2600000

/-- The inputs that must still be evaluated outside the kernel-only theorem.
All formulae and all lists of test domains are fixed Lean terms. -/
structure Checks : Prop where
  free : scheduled22 = true
  deadlines : Bands.C22.deadlineTests = true
  main : parallel .principal = true
  extra : parallel .secondary = true
  windows : parallel .continuum = true

/-- The arithmetic of the table and the physical conclusions are stated
separately. The algorithm-specific node counts belong to the replay records. -/
structure Results : Prop where
  speed : 1729.775385283 < value Full ∧ value Full ≤ Deadline.S_day (82179727/271872) ∧
    Deadline.S_day (82179727/271872) ≤ S ∧ S ≤ 1729.859989341 ∧
    S - value Full < 0.084604058 ∧ S ≤ 1730.107964385
  printed : 1729.775385 < value Full ∧ value Full ≤ Deadline.S_day (82179727/271872) ∧
    Deadline.S_day (82179727/271872) ≤ S ∧ S ≤ 1729.860 ∧ S-value Full < 0.084615
  table1 : ∀ w d, (w,d) ∈ columns →
    S ≤ w ∧ w - 1729.775385 = d ∧ w - value Full < d
  days : ∀ d : ℝ, 300 ≤ d →
    let m := retained d
    1729.774-991*m+650*m^2 < Deadline.S_day d ∧
    Deadline.S_day d ≤ Deadline.S_mass m ∧
    Deadline.S_mass m ≤ 1729.860-924*m ∧
    (1729.860-924*m) - Deadline.S_day d < 0.371339590
  interval_and_tables : PaperWindow
  models : Cases5 ∧ Cases8 ∧ Cases10 ∧ Cases12

theorem floor_column {w d : ℝ} (p : (w,d) ∈ columns) : 1729.860 ≤ w := by
  simp only [columns,List.mem_cons,List.not_mem_nil,or_false] at p
  rcases p with eq|eq|eq|eq|eq|eq|eq <;> obtain ⟨rfl,rfl⟩ := Prod.mk.inj eq <;> norm_num

/-- Any evidence for exactly these five finite decisions suffices.
No evaluation axiom is used in this implication. -/
theorem numerical_results (h : Checks) : Results := by
  have printed := theorem4 h.free
  exact ⟨free_time h.free,printed,
    fun _ _ p => ⟨printed.2.2.2.1.trans (floor_column p),widths p⟩,
    prescribed_days h.free h.deadlines,
    theorem6 h.free h.main h.windows,
    scheduled_cases h.free h.main h.extra⟩

#print axioms floor_column
#print axioms numerical_results
end
end
end Certificates
