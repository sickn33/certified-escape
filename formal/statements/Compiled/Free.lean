module
public meta import Replay.ScheduleRates
public meta import Replay.NetC22Shift
public meta import Replay.GridData
public import Replay.ScheduleRates
public import Replay.NetC22Shift
public import Replay.GridData
namespace Compiled
@[expose] public section

/-- This optional calculation explicitly trusts the Lean compiler and runtime.
Its automatically generated evaluation axiom is listed below. -/
theorem byCompilerFree : Replay.IA.Affine.Scheduled.parallel Certificates.Neural.C22Shift.model Certificates.Neural.decks 1000 249 = true := by
  native_decide

#print axioms byCompilerFree
end
end Compiled
