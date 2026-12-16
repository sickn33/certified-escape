module
public import Apophis.MassDerivative
open Set Filter MeasureTheory
open scoped Topology
namespace Apophis
noncomputable section
@[expose] public section
set_option maxHeartbeats 1000000

variable {F : Graph} {n m c : ℝ} {y : Coord} {A : Atlas F} {i : Fin A.k}

/-- For each lower test level there are arbitrarily short right secants above it.
The qualifying masses may depend on all three spatial, mass and level choices. -/
def SampledSlope (F : Graph) (y : Coord) (c : ℝ) :=
  ∀ d < c, ∃ᶠ u in 𝓝[>] y.2.2, d < verticalSlope F y u

def SampledChord (F : Graph) (n m : ℝ) :=
  ∀ x ∈ Icc minRadius 1, ∀ z ∈ Icc (-1:ℝ) 1,
    SampledSlope F (x,z,n) ((F.value x z m-F.value x z n)/(m-n))

def SampledTail (F : Graph) (n : ℝ) :=
  ∀ x ∈ Icc minRadius 1, ∀ z ∈ Icc (-1:ℝ) 1, SampledSlope F (x,z,n) 0

theorem SampledSlope.test (hi : y ∈ (A.piece i).edge y.2.2) (lt : y.2.2 < initialMass) :
    SampledSlope F y c ↔ c ≤ ((A.piece i).jet y).n := by
  constructor
  · intro test
    by_contra! h
    obtain ⟨d,hlo,hhi⟩ := exists_between h
    obtain ⟨s,hs,hs'⟩ := ((test d hhi).and_eventually
      ((Atlas.vertical_limit hi lt).eventually_lt_const hlo)).exists
    exact hs.not_ge hs'.le
  · intro h d hd
    exact ((Atlas.vertical_limit hi lt).eventually_const_lt (hd.trans_le h)).frequently

theorem MassChord.samples (h : MassChord F n m) (lt : n < m) : SampledChord F n m := by
  intro x hx z hz d hd
  apply Eventually.frequently
  filter_upwards [Ioo_mem_nhdsGT lt] with s hs
  exact hd.trans_le (h _ hx _ hz s hs)

theorem RightMinimum.samples (h : RightMinimum F n) (lt : n < initialMass) : SampledTail F n := by
  intro x hx z hz d hd
  apply Eventually.frequently
  filter_upwards [Ioo_mem_nhdsGT lt,h x hx z hz] with s hs hv
  exact hd.trans_le (div_nonneg (sub_nonneg.mpr (hv hs.2.le)) (sub_nonneg.mpr hs.1.le))

theorem SampledChord.edge_bound (h : SampledChord F n m) (hy : y ∈ (A.piece i).edge n)
    (lt : n < m) (top : m ≤ initialMass) :
    F.eval (liftAt y m) ≤ (A.piece i).f y + ((A.piece i).jet y).n*(m-n) := by
  obtain ⟨valid,rfl,cell,agree,live⟩ := hy
  rw [agree,← sub_le_iff_le_add',← div_le_iff₀ (sub_pos.mpr lt)]
  exact (SampledSlope.test (A:=A) (i:=i) (y:=y) ⟨valid,rfl,cell,agree,live⟩
    (lt.trans_le top)).mp (h _ valid.1 _ valid.2.1)

theorem SampledChord.bound (h : SampledChord F y.2.2 m) (edge : (A.piece i).nearEdge y)
    (hy : y ∈ validStates) (smooth : A.C1) (lt : y.2.2 < m) (top : m ≤ initialMass) :
    F.eval (liftAt y m) ≤ (A.piece i).f y + ((A.piece i).jet y).n*(m-y.2.2) := by
  let a := A.piece i
  let L := 𝓝[a.edge y.2.2] y
  have : L.NeBot := mem_closure_iff_nhdsWithin_neBot.mp edge
  have hc := Atlas.near_cell edge
  have hsub : a.edge y.2.2 ⊆ a.cell := fun _ hx => hx.2.2.1
  have jt : Tendsto (fun w => (a.jet w).n) L (𝓝 (a.jet y).n) := (smooth i y hc).mono hsub
  have vt : Tendsto (fun w => liftAt w m) L (𝓝 (liftAt y m)) :=
    (show Continuous (fun w => liftAt w m) by unfold liftAt;fun_prop).continuousWithinAt
  have hv : ∀ᶠ w in L, liftAt w m ∈ validStates :=
    (show ∀ᶠ w in L, w ∈ a.edge y.2.2 from self_mem_nhdsWithin).mono
      (fun _ hw => ⟨hw.1.1,hw.1.2.1,hy.2.2.1.trans lt.le,top⟩)
  have f : Tendsto a.f L (𝓝 (a.f y)) := (a.smooth _ hc).continuousAt.continuousWithinAt
  have hi := f.add (jt.mul (tendsto_const_nhds (x:=m-y.2.2)))
  by_contra! hlt
  obtain ⟨d,hd,hd'⟩ := exists_between hlt
  obtain ⟨w,hw,hlo,hhi⟩ := ((show ∀ᶠ w in L, w ∈ a.edge y.2.2 from self_mem_nhdsWithin).and
    ((A.lower vt hv hd').and (hi.eventually_lt_const hd))).exists
  exact hhi.not_ge (hlo.le.trans (h.edge_bound (A:=A) (i:=i) hw lt top))

theorem SampledChord.right (cut : SampledChord F n m) (smooth : A.C1)
    (lt : n < m) (top : m ≤ initialMass) (x z : ℝ) : SecantAt A.sides x z n m := by
  rintro j ⟨k,hy,h,eq,rfl⟩
  have b := cut.bound h hy smooth lt top
  rw [eq] at b
  rw [div_le_iff₀ (sub_pos.mpr lt)]
  exact sub_le_iff_le_add'.mpr b

theorem SampledTail.right (tail : SampledTail F n) (smooth : A.C1)
    (lt : n < initialMass) (x z : ℝ) : TailAt A.sides x z n := by
  rintro j ⟨k,_,h,_,rfl⟩
  let a := A.piece k
  let y : Coord := (x,z,n)
  let L := 𝓝[a.edge n] y
  have : L.NeBot := mem_closure_iff_nhdsWithin_neBot.mp h
  have hsub : a.edge n ⊆ a.cell := fun _ hx => hx.2.2.1
  have jt : Tendsto (fun w => (a.jet w).n) L (𝓝 (a.jet y).n) :=
    (smooth k _ (Atlas.near_cell h)).mono hsub
  apply ge_of_tendsto jt
  filter_upwards [self_mem_nhdsWithin] with w hw
  change w ∈ a.edge n at hw
  obtain ⟨valid,rfl,cell,agree,live⟩ := hw
  exact (SampledSlope.test (A:=A) (i:=k) (y:=w) ⟨valid,rfl,cell,agree,live⟩ lt).mp
    (tail _ valid.1 _ valid.2.1)

#print axioms SampledSlope.test
#print axioms SampledChord.right
#print axioms SampledTail.right

end
end
end Apophis
