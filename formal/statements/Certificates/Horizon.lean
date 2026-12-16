module
public import Certificates.TrackReduction
public import Replay.Tracks20
public import Replay.Tracks21
public import Replay.Tracks22
public import Replay.Tracks23
public import Replay.Tracks24
public import Replay.Tracks25
public import Replay.Tracks26
public import Replay.Tracks27
public import Replay.Tracks28
public import Replay.Tracks29
public import Replay.Tracks30
public import Replay.Tracks31
public import Replay.Tracks32
public import Replay.Tracks33
public import Replay.Tracks34
public import Replay.Tracks35
public import Replay.Tracks36
public import Replay.Tracks37
public import Replay.Tracks38
public import Replay.Tracks39
public import Replay.Tracks40
public import Replay.Tracks41
public import Replay.Tracks42
public import Replay.Tracks43
public import Replay.Tracks44
public import Replay.Tracks45
public import Replay.Tracks46
public import Replay.Tracks47
open Replay.IA.Four.Data Replay.IA.Four.Computing
open Replay.IA.Four (checkFlow)
open Certificates.ClockBounds
namespace Certificates.Horizon
noncomputable section
@[expose] public section
set_option maxHeartbeats 12800000
set_option maxRecDepth 8192

theorem full_traces : ∀ t ∈ hulls, Traces t := by
  exact
    (tracesCons tracks20
    (tracesCons tracks21
    (tracesCons tracks22
    (tracesCons tracks23
    (tracesCons tracks24
    (tracesCons tracks25
    (tracesCons tracks26
    (tracesCons tracks27
    (tracesCons tracks28
    (tracesCons tracks29
    (tracesCons tracks30
    (tracesCons tracks31
    (tracesCons tracks32
    (tracesCons tracks33
    (tracesCons tracks34
    (tracesCons tracks35
    (tracesCons tracks36
    (tracesCons tracks37
    (tracesCons tracks38
    (tracesCons tracks39
    (tracesCons tracks40
    (tracesCons tracks41
    (tracesCons tracks42
    (tracesCons tracks43
    (tracesCons tracks44
    (tracesCons tracks45
    (tracesCons tracks46
    (tracesCons tracks47
    tracesNil))))))))))))))))))))))))))))

theorem theorem6_by_tracks (free : scheduled22 = true)
    (a : checkFlow jobP05 = true) (b : checkFlow jobP08 = true)
    (c : checkFlow jobP10 = true) (d : checkFlow jobP12 = true) : PaperWindow :=
  reduced_window free a b c d (full_traces)

theorem window (free : scheduled22 = true) (main : parallel .principal = true) :
    PaperWindow := window_checked free main (full_traces)

theorem all_results (checks : FourChecks) : Results :=
  numerical_by_tracks checks (full_traces)

#print axioms full_traces
#print axioms theorem6_by_tracks
#print axioms window
#print axioms all_results
end
end
end Certificates.Horizon
