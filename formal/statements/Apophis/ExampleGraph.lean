module
public import Apophis.OutgoingChord
public import Apophis.TraceBound
open Set Filter MeasureTheory
open scoped Topology
namespace Apophis
noncomputable section
@[expose] public section
set_option maxHeartbeats 1000000

namespace Example
open Contact
set_option maxHeartbeats 3200000

def u (n : ℝ) := (n-1)*(n-1.05)
def v (n : ℝ) := (n-1.09)*(n-1.2)
def first (n : ℝ) := (n-1)+(n-1.05)
def second (n : ℝ) := (n-1.09)+(n-1.2)
def bump (n : ℝ) := (u n*v n)^2
def rate (n : ℝ) := 2*(u n*v n)*(first n*v n+u n*second n)

theorem slope (n : ℝ) : HasDerivAt bump (rate n) n := by
  have a : HasDerivAt u (first n) n := by
    apply (((hasDerivAt_id' n).sub_const 1).mul ((hasDerivAt_id' n).sub_const 1.05)).congr_deriv
    unfold first
    ring
  have b : HasDerivAt v (second n) n := by
    apply (((hasDerivAt_id' n).sub_const 1.09).mul ((hasDerivAt_id' n).sub_const 1.2)).congr_deriv
    unfold second
    ring
  exact ((a.mul b).pow 2).congr_deriv (by norm_num [rate])

def field (q : Coord) := 1000 + 32*(q.1*q.2.1) + bump q.2.2
def jet (q : Coord) : Jet := ⟨32*q.2.1,32*q.1,rate q.2.2⟩
def profile : Graph where
  value x z n := field (x,z,n)
  incident x z n j := jet (x,z,n) = j

theorem smooth : ContDiff ℝ 1 field := by
  unfold field bump u v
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
  smooth q _ := (Example.smooth.differentiable (by simp) q).hasFDerivAt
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
  change ContinuousOn (fun q : Coord => rate q.2.2) validStates
  unfold rate first second u v
  fun_prop
#print axioms linear
#print axioms smooth_charts
end Example

end
end
end Apophis
