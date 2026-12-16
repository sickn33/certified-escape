module
public import Certificates.CompleteSpeed
import Certificates.ProvesFlight

open Set Apophis Apophis.Physical Apophis.Physical.Prescribed
open Apophis.Interval Apophis.Interval.Mesh Apophis.Interval.Affine
open Certificates.Neural

namespace Certificates
noncomputable section
@[expose] public section
set_option maxHeartbeats 5600000

/-- All three C22 bounds at the exact exit. The raw and angular
variants keep the full rate margin. The translated variant uses sign. -/
theorem c22_lines (check : scheduled22 = true) :
    (StrongTests decks C22Raw.input 1000 249 ∧ S ≤ 1730.109) ∧
    (StrongTests decks C22Angular.input 1000 249 ∧ S ≤ 1730.108) ∧
    (StrongTests decks C22Shift.input 1000 249 ∧ S ≤ 1729.860) := by
  have good : all22 = true := same_check ▸ check
  obtain ⟨a,b,c⟩ := margins22 good
  obtain ⟨a₀,b₀,c₀⟩ := interior22 good
  have raw := upperC22Raw a₀
  have angular := b₀.upper soundC22Angular Plans.provesFlight port checkedC22Angular
  have moved := (ratesC22 c₀).1
  change S ≤ Endpoint.nm 1730107964385 at angular
  change S ≤ Endpoint.nm 1729859989341 at moved
  exact ⟨⟨a,raw.trans (by norm_num [Endpoint.nm])⟩,
    ⟨b,angular.trans (by norm_num [Endpoint.nm])⟩,c,moved.trans (by norm_num [Endpoint.nm])⟩

/-- Printed free-time interval, also for the stated deadline and
the smaller family at continuous full power. -/
theorem theorem4 (check : scheduled22 = true) :
    1729.775385 < value Full ∧ value Full ≤ Deadline.S_day (82179727/271872) ∧
    Deadline.S_day (82179727/271872) ≤ S ∧ S ≤ 1729.860 ∧ S-value Full < 0.084615 := by
  obtain ⟨l,a,b,r,g,_⟩ := free_time check
  exact ⟨lt_trans (by norm_num) l,a,b,r.trans (by norm_num),g.trans (by norm_num)⟩

/-- Arithmetic of the printed widths. Algorithm-dependent node
counts and original case logs are checked in the publication audit. -/
def columns : List (ℝ × ℝ) :=
  [(1735.461,5.685615),(1733.826,4.050615),(1733.796,4.020615),(1730.717,0.941615),
   (1730.109,0.333615),(1730.108,0.332615),(1729.860,0.084615)]

theorem widths {w d : ℝ} (p : (w,d) ∈ columns) :
    w - 1729.775385 = d ∧ w - value Full < d := by
  have e : w - 1729.775385 = d := by
    simp only [columns,List.mem_cons,List.not_mem_nil,or_false] at p
    rcases p with eq|eq|eq|eq|eq|eq|eq <;> obtain ⟨rfl,rfl⟩ := Prod.mk.inj eq <;> norm_num
  exact ⟨e,by linarith only [e,prescribed_time.1]⟩

#print axioms c22_lines
#print axioms theorem4
#print axioms widths
end
end
end Certificates
