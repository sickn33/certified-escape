module
public import Certificates.Numerics
public import Compiled.Free
public import Compiled.Overlay
public import Compiled.Main
public import Compiled.Extra
public import Compiled.Window

open Certificates Apophis Apophis.Physical Apophis.Physical.Prescribed
open Certificates.ClockBounds
namespace Compiled
noncomputable section
@[expose] public section
set_option maxHeartbeats 2600000

/-- Optional result with the compiler in the trusted base.
This file imports all five explicitly named native calculations. -/
theorem finite_checks : Checks :=
  ⟨byCompilerFree, byCompilerOverlay, byCompilerMain, byCompilerExtra, byCompilerWindow⟩

theorem compiler_results : Results :=
  numerical_results finite_checks

theorem speed_bound :
    1729.775385283 < value Full ∧ value Full ≤ Deadline.S_day (82179727/271872) ∧
    Deadline.S_day (82179727/271872) ≤ S ∧ S ≤ 1729.859989341 ∧
    S - value Full < 0.084604058 ∧ S ≤ 1730.107964385 :=
  free_time byCompilerFree

theorem deadline_bound (d : ℝ) (hd : 300 ≤ d) :
    let m := retained d
    1729.774-991*m+650*m^2 < Deadline.S_day d ∧
    Deadline.S_day d ≤ Deadline.S_mass m ∧
    Deadline.S_mass m ≤ 1729.860-924*m ∧
    (1729.860-924*m) - Deadline.S_day d < 0.371339590 :=
  prescribed_days byCompilerFree byCompilerOverlay d hd

theorem continuous_time : PaperWindow :=
  theorem6 byCompilerFree byCompilerMain byCompilerWindow

#print axioms finite_checks
#print axioms compiler_results
#print axioms speed_bound
#print axioms deadline_bound
#print axioms continuous_time
end
end
end Compiled
