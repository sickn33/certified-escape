module
public import Certificates.Synthesis
public import Compiled.Free
public import Compiled.Overlay
public import Compiled.Main
public import Compiled.Extra

open Certificates Certificates.ClockBounds
namespace Compiled
noncomputable section
@[expose] public section
set_option maxHeartbeats 2600000

/-- The window tiles are now proved by the kernel on the full real interval.
Four compiler evaluations still enter the numerical bundle. -/
theorem four_checks : FourChecks :=
  ⟨byCompilerFree, byCompilerOverlay, byCompilerMain, byCompilerExtra⟩

theorem compiler_results_reduced : Results :=
  Horizon.all_results four_checks

/-- Only the free-time graph and the principal fixed-time models need the
compiler for this conclusion. All duration-strip proofs come from Horizon. -/
theorem by_tracks : PaperWindow :=
  Horizon.window byCompilerFree byCompilerMain

theorem all_claims_reduced : Article.Limits ∧ Article.Bounds :=
  article_of_four four_checks

#print axioms all_claims_reduced
#print axioms four_checks
#print axioms compiler_results_reduced
#print axioms by_tracks
end
end
end Compiled
