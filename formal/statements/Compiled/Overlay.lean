module
public meta import Replay.Knots
public import Replay.Knots
namespace Compiled
@[expose] public section

/-- This optional calculation explicitly trusts the Lean compiler and runtime.
Its automatically generated evaluation axiom is listed below. -/
theorem byCompilerOverlay : Certificates.Bands.C22.deadlineTests = true := by
  native_decide

#print axioms byCompilerOverlay
end
end Compiled
