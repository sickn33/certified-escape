module
public import Apophis.Spatial
open Set Filter MeasureTheory
open scoped Topology
namespace Apophis
noncomputable section
@[expose] public section
set_option maxHeartbeats 1000000

def validStates : Set Coord :=
  {u | u.1 ∈ Icc minRadius 1 ∧ u.2.1 ∈ Icc (-1:ℝ) 1 ∧ u.2.2 ∈ Icc 1 initialMass}

def Graph.eval (F : Graph) (u : Coord) := F.value u.1 u.2.1 u.2.2

/-- A closed spatial and mass cell, including the incident faces of a released
constraint. At a knot the chart to the left can be needed by a decreasing mass
schedule, while the chart to the right supplies the secant. -/
structure Chart (F : Graph) where
  cell : Set Coord
  closed : IsClosed cell
  f : Coord → ℝ
  jet : Coord → Jet
  df : Coord → Coord →L[ℝ] ℝ
  smooth : ∀ y ∈ cell, HasFDerivAt f (df y) y
  linear : ∀ y ∈ cell, ∀ v, df y v = dot (jet y) v
  upper : ℝ → Prop
  above : ∀ y ∈ cell, F.eval y ≤ f y
  touch : ∀ y ∈ cell, f y = F.eval y → upper y.2.2 →
    F.incident y.1 y.2.1 y.2.2 (jet y)
  other : ∀ y ∈ cell, f y = F.eval y → ¬upper y.2.2 →
    F.crossing y.1 y.2.1 y.2.2 (jet y)
  /-- An upward release is possible only on the inward side of a fixed radius.
  At the switch the entering value remains in force. -/
  release : ∀ y ∈ cell, F.eval y < f y → y.2.1 < 0 ∧
    ∀ᶠ u in 𝓝 y, u ∈ cell → f u = F.eval u → u.1 < y.1

def Chart.active {F : Graph} (a : Chart F) (y : Coord) :=
  y ∈ a.cell ∧ a.f y = F.eval y ∧ a.upper y.2.2

structure Atlas (F : Graph) where
  k : ℕ
  piece : Fin k → Chart F
  cover : ∀ y ∈ validStates, ∃ i, (piece i).active y

variable {F : Graph} {p : Path} {r : Row} {t : ℝ}

theorem TracePoint.valid (h : TracePoint p r t) : state p r t ∈ validStates :=
  ⟨h.radius,h.direction,h.mass⟩

theorem TracePoint.cont (h : TracePoint p r t) : ContinuousAt (state p r) t :=
  h.derivative.continuousAt.prodMk_nhds (h.z_cont.prodMk_nhds h.n_cont)

theorem TracePoint.inward (h : TracePoint p r t) (hz : p.z t < 0) :
    ∀ᶠ u in 𝓝[<] t, p.x t < p.x u := by
  have neg := h.derivative.tendsto_slope.eventually_lt_const
    (mul_neg_of_pos_of_neg h.speed hz)
  have he : 𝓝[<] t ≤ 𝓝[≠] t := nhdsWithin_mono _ (fun u hu => ne_of_lt hu)
  filter_upwards [neg.filter_mono he,self_mem_nhdsWithin] with u hu ht
  rw [slope_def_field] at hu
  have hp := sub_neg.mpr (show u < t from ht)
  exact sub_pos.mp (by simpa only [zero_mul] using (div_lt_iff_of_neg hp).mp hu)

theorem Chart.outside {a : Chart F} {α : Type} {L : Filter α} {x : α → Coord} {y : Coord}
    (h : Tendsto x L (𝓝 y)) (hy : y ∉ a.cell) : ∀ᶠ u in L, ¬ a.active (x u) := by
  filter_upwards [h.eventually (a.closed.isOpen_compl.eventually_mem hy)] with u hu
  exact fun b => hu b.1

theorem Chart.left (a : Chart F) (h : TracePoint p r t) {s : Set ℝ}
    (hs : s ∈ 𝓝 (F.eval (state p r t))) :
    ∀ᶠ u in 𝓝[<] t, a.active (state p r u) → F.eval (state p r u) ∈ s := by
  have localC : Tendsto (state p r) (𝓝[<] t) (𝓝 (state p r t)) := h.cont.continuousWithinAt
  by_cases ha : state p r t ∈ a.cell
  · rcases (a.above _ ha).eq_or_lt with he|hlt
    · have hh := (a.smooth _ ha).continuousAt.tendsto.comp localC
      rw [← he] at hh
      filter_upwards [tendsto_iff_forall_eventually_mem.mp hh s hs] with u hu b
      exact b.2.1 ▸ (show a.f (state p r u) ∈ s from hu)
    · obtain ⟨hz,hr⟩ := a.release _ ha hlt
      filter_upwards [h.inward hz,localC.eventually hr] with u hu hr b
      exact (hu.not_ge (hr b.1 b.2.1).le).elim
  · exact (Chart.outside (a:=a) localC ha).mono (fun _ hu b => (hu b).elim)

end
end
end Apophis
