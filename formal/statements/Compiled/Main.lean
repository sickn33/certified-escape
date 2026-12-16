module
public meta import Replay.ClockSchedule
public import Replay.ClockSchedule
namespace Compiled
@[expose] public section

/-- This optional calculation explicitly trusts the Lean compiler and runtime.
Its automatically generated evaluation axiom is listed below. -/
theorem byCompilerMain : Replay.IA.Four.Computing.parallel .principal = true := by
  native_decide

#print axioms byCompilerMain
end
end Compiled
