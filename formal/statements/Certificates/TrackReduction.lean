module
public import Certificates.Durations
public import Certificates.Numerics
open Set Apophis Apophis.Physical Apophis.Physical.Prescribed
open Replay.IA.Four.Data Replay.IA.Four.Computing
open Replay.IA.Four (checkFlow)
open Certificates.ClockBounds
namespace Certificates
noncomputable section
@[expose] public section
set_option maxHeartbeats 4200000

/-- After proving the duration strips directly, it suffices to decide
four fixed predicates concerning C22 and the fixed-duration graph families. -/
structure FourChecks : Prop where
  free : scheduled22 = true
  deadlines : Bands.C22.deadlineTests = true
  main : parallel .principal = true
  extra : parallel .secondary = true

theorem reduced_window (free : scheduled22 = true)
    (a : checkFlow jobP05 = true) (b : checkFlow jobP08 = true)
    (c : checkFlow jobP10 = true) (d : checkFlow jobP12 = true)
    (traces : ∀ t ∈ hulls, Traces t) : PaperWindow :=
  window_of_flight (fun _ t => trajectory_window free a b c d traces t)
    (tables_two_three free a b c d)

theorem window_checked (free : scheduled22 = true)
    (main : parallel .principal = true)
    (traces : ∀ t ∈ hulls, Traces t) : PaperWindow := by
  obtain ⟨_,a,b,c,d,_⟩ := get_main main
  exact reduced_window free a b c d traces

theorem numerical_by_tracks (h : FourChecks) (traces : ∀ t ∈ hulls, Traces t) : Results := by
  have printed := theorem4 h.free
  exact ⟨free_time h.free,printed,
    fun _ _ p => ⟨printed.2.2.2.1.trans (floor_column p),widths p⟩,
    prescribed_days h.free h.deadlines,
    window_checked h.free h.main traces,
    scheduled_cases h.free h.main h.extra⟩

#print axioms reduced_window
#print axioms window_checked
#print axioms numerical_by_tracks
end
end
end Certificates
