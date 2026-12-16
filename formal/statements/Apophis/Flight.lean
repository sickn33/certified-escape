module
public import Apophis.Model
public import Mathlib.MeasureTheory.Function.AbsolutelyContinuous
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

open Set MeasureTheory
namespace Apophis
noncomputable section
@[expose] public section

/-- Cartesian coordinates avoid a polar singularity at zero velocity. -/
structure Flight where
  T : ℝ
  X : ℝ → ℝ
  Y : ℝ → ℝ
  U : ℝ → ℝ
  V : ℝ → ℝ
  n : ℝ → ℝ
  throttle : ℝ → ℝ
  dx : ℝ → ℝ
  dy : ℝ → ℝ

namespace Flight
variable (f : Flight)
def x (t : ℝ) := Real.sqrt ((f.X t)^2+(f.Y t)^2)
def v (t : ℝ) := Real.sqrt ((f.U t)^2+(f.V t)^2)
def p (t : ℝ) := (f.X t*f.U t + f.Y t*f.V t)/f.x t
def z (t : ℝ) := f.p t/f.v t
def E (t : ℝ) := energy (f.x t) (f.v t)

def equations (t : ℝ) : Prop :=
  HasDerivAt f.X (f.U t) t ∧ HasDerivAt f.Y (f.V t) t ∧
  HasDerivAt f.U (-f.X t/(f.x t)^3 + b/f.n t*f.throttle t*f.dx t) t ∧
  HasDerivAt f.V (-f.Y t/(f.x t)^3 + b/f.n t*f.throttle t*f.dy t) t ∧
  HasDerivAt f.n (-b*f.throttle t/c) t

structure Admissible : Prop where
  time : 0 ≤ f.T
  regular : ∀ g ∈ [f.X,f.Y,f.U,f.V,f.n], AbsolutelyContinuousOnInterval g 0 f.T
  controls : Measurable f.throttle ∧ Measurable f.dx ∧ Measurable f.dy
  commands : ∀ t ∈ Icc 0 f.T, f.throttle t ∈ Icc (0:ℝ) 1 ∧ f.dx t ^ 2 + f.dy t ^ 2 = 1
  dynamics : ∀ᵐ t ∂volume.restrict (Ioo 0 f.T), f.equations t
  start : f.x 0 = startRadius ∧ f.p 0 = 0 ∧ f.v 0 ^ 2 = 1/startRadius ∧ f.n 0 = initialMass
  state : ∀ t ∈ Icc 0 f.T, f.x t ∈ Icc minRadius 1 ∧ 1 ≤ f.n t

def IsExit := f.x f.T = 1 ∧ 0 < f.p f.T ∧ 0 ≤ f.E f.T

theorem direction {t : ℝ} (hx : 0 < f.x t) (hv : 0 < f.v t) :
    (f.z t)^2 ≤ 1 := by
  have he : f.x t ^ 2 = f.X t ^ 2 + f.Y t ^ 2 :=
    Real.sq_sqrt (by positivity)
  have he' : f.v t ^ 2 = f.U t ^ 2 + f.V t ^ 2 :=
    Real.sq_sqrt (by positivity)
  unfold z p
  rw [div_pow,div_pow,div_le_iff₀ (by positivity), div_le_iff₀ (by positivity),he,he']
  nlinarith only [sq_nonneg (f.X t*f.V t - f.Y t*f.U t)]

end Flight

def Reachable (x z n e : ℝ) : Prop :=
  ∃ f : Flight, f.Admissible ∧ 0 < f.v f.T ∧
    f.x f.T = x ∧ f.z f.T = z ∧ f.n f.T = n ∧ f.E f.T = e

def Covers (F : Graph) : Prop :=
  ∀ x z n e, Reachable x z n e → e ≤ F.value x z n

def exitSpeeds : Set ℝ :=
  {u | ∃ f : Flight, f.Admissible ∧ f.IsExit ∧ speed (f.E f.T) = u}

def S : ℝ := sSup exitSpeeds

theorem physical_interval {l u : ℝ}
    (flight : ∃ v ∈ exitSpeeds, l < v)
    (bound : ∀ v ∈ exitSpeeds, v ≤ u) : l < S ∧ S ≤ u := by
  obtain ⟨v,hv,hl⟩ := flight
  exact ⟨hl.trans_le (le_csSup ⟨u,fun x hx => bound x hx⟩ hv),
    csSup_le ⟨v,hv⟩ (fun x hx => bound x hx)⟩

end
end
end Apophis
