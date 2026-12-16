module
public import Certificates.Tables
public import Certificates.DurationTests
public import Replay.ClockGroups
open Set Apophis Apophis.Physical Apophis.Physical.Outbound Apophis.Physical.Prescribed
open Apophis.Physical.Outbound.Transport Apophis.Physical.Outbound.Transport.Shift
open Apophis.Interval.Four Apophis.Interval.Four.Duration History.Planes Certificates.Neural
open Replay.IA.Four.Data
open Replay.IA.Four (checkFlow checkInlets checkExit)
namespace Certificates.ClockBounds
noncomputable section
@[expose] public section
set_option maxHeartbeats 96000000
set_option maxRecDepth 16384

open Apophis.Physical.TwoCorners
open Replay.IA.Four.Computing

/-- All velocity columns at the four published durations. -/
def Selected : Prop :=
    PrintedRow h5 0.05 816.981587 817.024 817.000 0.018413
      833.377 832.313 832.401 816.985883 817.011028 0.012972 ∧
    PrintedRow h8 0.08 907.578521 907.643 907.608 0.029479
      931.350 929.699 929.827 907.583626 907.621889 0.021111 ∧
    PrintedRow h10 0.10 966.197060 966.266 966.224 0.026940
      994.352 992.295 992.468 966.202616 966.249158 0.016842 ∧
    PrintedRow h12 0.12 1023.749548 1023.854 1023.806 0.056452
      1056.353 1053.862 1054.103 1023.755741 1023.810287 0.043713

/-- The quantified interval and the four tighter bounds in Section 12.
The finite evaluations are explicit hypotheses, with no numerical axioms. -/
def PaperWindow : Prop :=
  (∀ T ∈ Icc (0.05:ℝ) 0.12,
    let v := (100*T-5)/7
    let P := 816.960 + 215.815*v - 11.308*v^2 + 2.258*v^3
    P < Timed.best T ∧ Timed.best T ≤ P+0.410) ∧ Selected

theorem window_of_flight
    (arc : ∀ T ∈ Icc (0.05:ℝ) 0.12,
      Physical.Window.formula T < value (short T) ∧ value (short T) ≤ Timed.best T ∧
      Timed.best T ≤ Physical.Window.formula T + 0.410)
    (rows : Selected) : PaperWindow := by
  refine ⟨?_,rows⟩
  intro T ht
  obtain ⟨low,feasible,upper⟩ := arc T ht
  exact ⟨lt_of_lt_of_le low feasible,upper⟩

theorem theorem6 (free : scheduled22 = true)
    (fixed : parallel .principal = true) (families : parallel .continuum = true) :
    PaperWindow := by
  obtain ⟨start,a,b,c,d,_⟩ := get_main fixed
  exact window_of_flight
    (fun _ t => finite_window free start b c d (continuous_equation.symm.trans families) t)
    (tables_two_three free a b c d)

#print axioms theorem6

end
end
end Certificates.ClockBounds
