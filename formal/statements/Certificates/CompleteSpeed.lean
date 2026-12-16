module
public import Apophis.Prescribed
public import Replay.ScheduleRates
public import Certificates.Missions
public import Certificates.Clock
public import Certificates.Window

open Set Apophis Apophis.Physical Apophis.Physical.Prescribed
open Replay.IA.Affine Certificates.Neural
namespace Certificates
@[expose] public section
set_option maxHeartbeats 4200000

/-- The full-power lower bound is independent of every HJB test. -/
theorem prescribed_time :
    1729.775385283 < value Full ∧ value Full ≤ Deadline.S_day (82179727/271872) ∧
      Deadline.S_day (82179727/271872) ≤ S :=
  duration Plans.provesFlight

theorem prescribed_leg {t : ℝ} (h : t ∈ Icc (0.05:ℝ) 0.12) :
    Physical.Window.formula t < value (short t) ∧ value (short t) ≤ Timed.best t ∧
    Timed.best t ≤ S :=
  timed (Window.continuous_clock h).1

theorem exact_horizons :
    Endpoint.nm 816981587089 < value (short (5/100)) ∧
    Endpoint.nm 907578521556 < value (short (8/100)) ∧
    Endpoint.nm 966197060574 < value (short (10/100)) ∧
    Endpoint.nm 1023749548640 < value (short (12/100)) :=
  ⟨(horizon Clock.leg5).1,(horizon Clock.leg8).1,
   (horizon Clock.leg10).1,(horizon Clock.leg12).1⟩

/-- These are exactly the tasks and the predicate passed to the executable
in EvaluationMain. The equality is a theorem. The execution is separate. -/
def scheduled22 := Scheduled.parallel C22Shift.model decks 1000 249

theorem same_check : scheduled22 = all22 := Scheduled.canonical _ _ _ _

theorem free_time (h : scheduled22 = true) :
    1729.775385283 < value Full ∧ value Full ≤ Deadline.S_day (82179727/271872) ∧
    Deadline.S_day (82179727/271872) ≤ S ∧ S ≤ 1729.859989341 ∧
    S - value Full < 0.084604058 ∧ S ≤ 1730.107964385 := by
  rw [same_check] at h
  have raw := upperC22Raw (interior22 h).1
  norm_num [Endpoint.nm] at raw
  have top := (physical22 h).1.2.1
  obtain ⟨a,b,c⟩ := prescribed_time
  exact ⟨a,b,c,top,by linarith only [a,top],by linarith only [raw]⟩

theorem prescribed_days (h : scheduled22 = true) (check : Bands.C22.deadlineTests = true)
    (d : ℝ) (hd : 300 ≤ d) :
    let m := retained d
    1729.774-991*m+650*m^2 < Deadline.S_day d ∧
    Deadline.S_day d ≤ Deadline.S_mass m ∧
    Deadline.S_mass m ≤ 1729.860-924*m ∧
    (1729.860-924*m) - Deadline.S_day d < 0.371339590 :=
  Bands.mission_days (same_check.symm.trans h) check d hd

#print axioms prescribed_time
#print axioms prescribed_leg
#print axioms exact_horizons
#print axioms same_check
#print axioms free_time
#print axioms prescribed_days
end
end Certificates
