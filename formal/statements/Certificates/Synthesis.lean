module
public import Certificates.Article
public import Certificates.Horizon

namespace Certificates
public section
set_option maxHeartbeats 5600000

/-- All 28 interpolation bands are now covered in the kernel.
The four remaining finite inputs are visible as fields of FourChecks. -/
theorem article_of_four (h : FourChecks) : Article.Limits ∧ Article.Bounds :=
  ⟨Article.limits,Article.from_results h.free h.deadlines (Horizon.all_results h)⟩

#print axioms article_of_four
end
end Certificates
