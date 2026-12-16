module
public import Apophis.ExampleRates
public import Apophis.SampledLayers
open Set Filter MeasureTheory
open scoped Topology
namespace Apophis
noncomputable section
@[expose] public section
set_option maxHeartbeats 1000000

namespace Dip
open Example (u v first second bump rate)
set_option maxHeartbeats 3200000

/-- This profile has a local maximum at every interface. -/
def dip (n : ℝ) := (1-bump n/2)^2
def delta (n : ℝ) := -(1-bump n/2)*rate n

theorem slope (n : ℝ) : HasDerivAt dip (delta n) n := by
  have h := ((((Example.slope n).div_const 2).const_sub 1).pow 2)
  exact h.congr_deriv (by simp only [delta];ring)

def field (q : Coord) := 1000 + 32*(q.1*q.2.1) + dip q.2.2
def jet (q : Coord) : Jet := ⟨32*q.2.1,32*q.1,delta q.2.2⟩
def profile : Graph where
  value x z n := field (x,z,n)
  incident x z n j := jet (x,z,n) = j

theorem smooth : ContDiff ℝ 1 field := by
  unfold field dip bump u v
  fun_prop

theorem linear (q d : Coord) : fderiv ℝ field q d = dot (jet q) d := by
  have x := hasFDerivAt_fst (𝕜:=ℝ) (p:=q)
  have z := (hasFDerivAt_snd (𝕜:=ℝ) (p:=q)).fst
  have n := (hasFDerivAt_snd (𝕜:=ℝ) (p:=q)).snd
  have a := (hasFDerivAt_const (𝕜:=ℝ) (1000:ℝ) q).add ((x.mul z).const_mul 32)
  have b := (slope q.2.2).comp_hasFDerivAt q n
  have k := (a.add b).fderiv
  unfold field
  refine (congrArg (fun L : Coord →L[ℝ] ℝ => L d) k).trans ?_
  simp [dot,jet]
  ring

def chart : Chart profile where
  cell := validStates
  closed := Atlas.states_closed
  f := field
  jet := jet
  df := fderiv ℝ field
  smooth q _ := (Dip.smooth.differentiable (by simp) q).hasFDerivAt
  linear q _ := linear q
  upper _ := True
  above _ _ := le_rfl
  touch _ _ _ _ := rfl
  other _ _ _ h := (h trivial).elim
  release _ _ h := (h.not_ge le_rfl).elim

def atlas : Atlas profile where
  k := 1
  piece _ := chart
  cover _ h := ⟨0,h,rfl,trivial⟩

theorem smooth_charts : atlas.C1 := by
  intro i
  change ContinuousOn (fun q : Coord => delta q.2.2) validStates
  unfold delta bump rate first second u v
  fun_prop
#print axioms linear
#print axioms smooth_charts
end Dip

end
end
end Apophis
