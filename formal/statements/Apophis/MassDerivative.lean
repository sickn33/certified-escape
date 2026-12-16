module
public import Apophis.VerticalLimit
open Set Filter MeasureTheory
open scoped Topology
namespace Apophis
noncomputable section
@[expose] public section
set_option maxHeartbeats 1000000

variable {F : Graph} {y : Coord} {c : ℝ} {A : Atlas F} {i j : Fin A.k}

/-- Between two different limiting slopes, every intermediate value
would occur on arbitrarily short right secants. -/
theorem Atlas.recurrent_between (hi : y ∈ (A.piece i).edge y.2.2)
    (hj : y ∈ (A.piece j).edge y.2.2) (lt : y.2.2 < initialMass)
    (hc : c ∈ Ioo ((A.piece i).jet y).n ((A.piece j).jet y).n) :
    ∃ᶠ s in 𝓝[>] y.2.2, verticalSlope F y s = c := by
  apply frequently_iff.mpr
  intro U hU
  obtain ⟨b,hb,hsub⟩ := mem_nhdsGT_iff_exists_Ioo_subset.mp hU
  have v : ∀ᶠ u in 𝓝[>] y.2.2, u ∈ Ioo y.2.2 (min b initialMass) :=
    Ioo_mem_nhdsGT (lt_min hb lt)
  obtain ⟨u,hu,hu',hlo⟩ := ((hi.2.2.2.2 lt).and_eventually
    (v.and (Chart.vertical_limit hi (gt_mem_nhds hc.1)))).exists
  obtain ⟨w,hw,hw',hhi⟩ := ((hj.2.2.2.2 lt).and_eventually
    (v.and (Chart.vertical_limit hj (lt_mem_nhds hc.2)))).exists
  have con := (A.verticalSlope_cont hi.1).mono (Ioo_subset_Ioo_right (min_le_right b _))
  have inter := isPreconnected_Ioo.intermediate_value hu' hw' con
  obtain ⟨t,ht,eq⟩ := inter (show c ∈ Icc (verticalSlope F y u) (verticalSlope F y w) from
    ⟨(show verticalSlope F y u < c from hlo hu).le,(show c < verticalSlope F y w from hhi hw).le⟩)
  exact ⟨t,hsub (Ioo_subset_Ioo_right (min_le_left ..) ht),eq⟩

theorem Atlas.equal_right_jets (hi : y ∈ (A.piece i).edge y.2.2)
    (hj : y ∈ (A.piece j).edge y.2.2) (lt : y.2.2 < initialMass) :
    ((A.piece i).jet y).n = ((A.piece j).jet y).n := by
  have le : ∀ {i j : Fin A.k}, y ∈ (A.piece i).edge y.2.2 → y ∈ (A.piece j).edge y.2.2 →
      ((A.piece i).jet y).n ≤ ((A.piece j).jet y).n := by
    intro k l hk hl
    by_contra! h
    obtain ⟨d,hd,missing⟩ := (Ioo_infinite h).exists_notMem_finite
      (finite_range (fun r => ((A.piece r).jet y).n))
    exact missing (A.recurrent_value hk.1 lt (Atlas.recurrent_between hl hk lt hd))
  exact le_antisymm (le hi hj) (le hj hi)

/-- No regularity of the switching sets in mass is required.
Finiteness and continuity force all vertical right secants to have one limit. -/
theorem Atlas.vertical_limit (hi : y ∈ (A.piece i).edge y.2.2) (lt : y.2.2 < initialMass) :
    Tendsto (verticalSlope F y) (𝓝[>] y.2.2) (𝓝 ((A.piece i).jet y).n) := by
  apply tendsto_iff_forall_eventually_mem.mpr
  intro v hv
  have valid (k : Fin A.k) : ∀ᶠ m in 𝓝[>] y.2.2,
      (A.piece k).active (liftAt y m) → verticalSlope F y m ∈ v := by
    by_cases h : ∃ᶠ m in 𝓝[>] y.2.2, (A.piece k).active (liftAt y m)
    · have hface := Chart.at_face h
      have hk : y ∈ (A.piece k).edge y.2.2 := ⟨hi.1,rfl,hface.1,hface.2,fun _ => h⟩
      rw [Atlas.equal_right_jets hi hk lt] at hv
      exact Chart.vertical_limit hk hv
    · exact (not_frequently.mp h).mono (fun _ hm ha => (hm ha).elim)
  filter_upwards [A.live_mass hi.1 lt,eventually_all.mpr valid] with m hm h
  obtain ⟨k,hk⟩ := hm
  exact h k hk

theorem Atlas.has_right_derivative (A : Atlas F) (hy : y ∈ validStates)
    (lt : y.2.2 < initialMass) :
    ∃ d : ℝ, HasDerivWithinAt (F.value y.1 y.2.1) d (Ioi y.2.2) y.2.2 ∧
      ∀ k, y ∈ (A.piece k).edge y.2.2 → ((A.piece k).jet y).n = d := by
  obtain ⟨i,hi⟩ := A.edge hy
  refine ⟨((A.piece i).jet y).n,?_,fun _ hk => Atlas.equal_right_jets hk hi lt⟩
  apply (hasDerivWithinAt_iff_tendsto_slope' (by simp : y.2.2 ∉ Ioi y.2.2)).mpr
  have e : slope (F.value y.1 y.2.1) y.2.2 = verticalSlope F y := by
    funext s
    rw [slope_def_field]
    rfl
  rw [e]
  exact Atlas.vertical_limit hi lt

#print axioms Atlas.equal_right_jets
#print axioms Atlas.vertical_limit
#print axioms Atlas.has_right_derivative

end
end
end Apophis
