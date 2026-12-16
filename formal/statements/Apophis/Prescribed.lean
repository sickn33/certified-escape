module
public import Apophis.BandFeasible
public import Apophis.WindowContinuum
open Set Filter MeasureTheory
open scoped Topology
namespace Apophis.Physical
noncomputable section
@[expose] public section
set_option maxHeartbeats 1000000

namespace Prescribed

/-- Restrictions imposed on a physical trajectory. Full power is quantified
pointwise on the closed interval, as in the trajectory construction. -/
def Full (f : Flight) :=
  f.T = deadline ∧ f.n f.T = 1 ∧ ∀ t ∈ Icc 0 f.T, f.throttle t = 1

def velocities (P : Flight → Prop) : Set ℝ :=
  {u | ∃ f : Flight, f.Admissible ∧ f.IsExit ∧ P f ∧ u = speed (f.E f.T)}

def value (P : Flight → Prop) := sSup (velocities P)

theorem subset (P : Flight → Prop) : velocities P ⊆ exitSpeeds := by
  rintro _ ⟨f,h,e,_,rfl⟩
  exact ⟨f,h,e,rfl⟩

theorem general {P : Flight → Prop} {s : Set ℝ} {a : ℝ}
    (h : ∃ v ∈ velocities P, a < v) (sub : velocities P ⊆ s)
    (wide : s ⊆ exitSpeeds) : a < value P ∧ value P ≤ sSup s ∧ sSup s ≤ S := by
  obtain ⟨v,hv,gt⟩ := h
  exact ⟨gt.trans_le (le_csSup (bounded_speeds.mono (subset P)) hv),
    csSup_le_csSup (bounded_speeds.mono wide) ⟨v,hv⟩ sub,
    csSup_le_csSup bounded_speeds ⟨v,sub hv⟩ wide⟩

theorem duration (h : Replay.Takeoff.Checked trip) :
    1729.775385283 < value Full ∧ value Full ≤ Deadline.S_day (82179727/271872) ∧
      Deadline.S_day (82179727/271872) ≤ S := by
  obtain ⟨f,v,e,d,t,n,cmd,gt,_⟩ := full_actual h
  apply general ⟨_,⟨f,v,e,⟨d,n,cmd⟩,rfl⟩,gt⟩ _ (Deadline.byDay_subset _)
  rintro _ ⟨a,ok,ex,⟨time,_⟩,rfl⟩
  exact ⟨a,ok,ex,by rw [time,← d,t],rfl⟩

def short (u : ℝ) (f : Flight) := Full f ∧ Timed.Outward f u

theorem timed {u : ℝ} (h : Window.Lower u) :
    Window.formula u < value (short u) ∧ value (short u) ≤ Timed.best u ∧ Timed.best u ≤ S := by
  obtain ⟨f,v,e,d,n,cmd,leg,gt⟩ := h
  apply general ⟨_,⟨f,v,e,⟨⟨d,n,cmd⟩,leg⟩,rfl⟩,gt⟩ _ (Timed.subset u)
  rintro _ ⟨a,ok,ex,⟨_,q⟩,rfl⟩
  exact ⟨a,ok,ex,q,rfl⟩

theorem horizon {u : ℝ} {k : ℕ} (h : Timed.Witness u k) :
    Endpoint.nm k < value (short u) ∧ value (short u) ≤ Timed.best u ∧ Timed.best u ≤ S := by
  obtain ⟨f,v,e,d,n,cmd,leg,gt,_⟩ := h
  apply general ⟨_,⟨f,v,e,⟨⟨d,n,cmd⟩,leg⟩,rfl⟩,gt⟩ _ (Timed.subset u)
  rintro _ ⟨a,ok,ex,⟨_,q⟩,rfl⟩
  exact ⟨a,ok,ex,q,rfl⟩

#print axioms duration
#print axioms timed
#print axioms horizon
end Prescribed

end
end
end Apophis.Physical
