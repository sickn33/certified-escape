module
public meta import Replay.ClockSchedule
public import Replay.ClockSchedule
namespace Compiled
@[expose] public section

/-- This optional calculation explicitly trusts the Lean compiler and runtime.
Its automatically generated evaluation axiom is listed below. -/
theorem byCompilerExtra : Replay.IA.Four.Computing.parallel .secondary = true := by
  native_decide

#print axioms byCompilerExtra
end
end Compiled
