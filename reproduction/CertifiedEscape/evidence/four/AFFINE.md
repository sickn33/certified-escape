# Two corner tests for the timed problem

## Claim and scope

Keep the time-dependent graph variables, closed outer domain and inlet inequalities of the manuscript. In particular at $r=1,\ y=q=0$ the two values at $u=0,1$ must exceed or equal the last rational inlet plane at those points. Call its values $J$ and $J_1$ respectively. They are bounds used to test a certificate. No spacecraft is assumed to attain either value. The comparison is conditional on imposing this inlet, even when a tighter inlet might hold physically.

Let the graph have the form
\[
  B(r,y,u,q)=P(r)+V(y)+U(u)+H(q)+4T^2q^2 .
\]
It suffices that $P,V$ be convex, $U$ concave, and both endpoint derivatives of $H$ at most $H(1)-H(0)$. Take finite inward one-sided derivatives at the endpoints. Assume $B>0$, $B_q\ge0$ and the powered test $R_1\le0$, including the two indicated corners by continuity from the interior. This includes every affine correction of the fixed quadratic baseline in the paper. These assumptions are weaker than the strict checks used on the trained affine controls.

Then the speed from the full terminal trace $1000\mathcal V\sqrt{\max_{0\le y\le1}B(0,y,0,1)}$ exceeds the floor in the table for each horizon. All speeds are in metres per second.

| $T$ | Floor | Verified affine example | Difference between the two numbers |
|---:|---:|---:|---:|
| 0.05 | 832.313 | 832.401 | 0.088 |
| 0.08 | 929.699 | 929.827 | 0.128 |
| 0.10 | 992.295 | 992.468 | 0.173 |
| 0.12 | 1053.862 | 1054.103 | 0.241 |

These numbers bound the best possible trace in the comparison class from both sides. They give no attainable speed interval for the spacecraft. The graph class in this theorem is larger than the four actual affine baselines. Couplings, alternative inlet bounds, different time functions and different signed curvatures can invalidate these hypotheses.

## Elimination of the unknowns

Write $a=\sqrt{1-2L_t}$, $K=T^2/L_t$, $F=M/T$ and $\lambda=20bT/(c S_m)$. These local symbols do not replace the constants in the definition of the clock. For a proposed upper speed $v_0$ in the table, let $Z=(v_0/(1000\mathcal V))^2$ and $H_0=Z-4T^2$. Introduce
\[
 A=B(1,0,0,0),\quad m=P(1)-P(0),\quad d=\max(0,V(1)-V(0)),\quad g=H(1)-H(0).
\]
Since $B_q(0)\ge0$, $g\ge0$. At the second corner let $X=B(0,0,0,1)=A-m+g+4T^2$. The full trace is $X+d$ in energy units by convexity. Suppose for contradiction $X+d\le Z$. Then $m\ge A-H_0+d$. Also $A\ge J>J_1>0$. At the two corners the comparisons use
\[
 P'(1)\ge m,\quad V'(0)\le d,\quad U'(0)\ge U(1)-U(0)\ge J_1-A.
\]
At either test point $y=0$, so the thrust norm is at least $2T\sqrt{B+2/x}$. The factor multiplying $d_B$ on the left of the powered inequality is $B+1/x>0$. Set
\[
 \begin{split}
 D(A)&=(1-\lambda)A+\lambda J_1,\qquad C(A)=K(A+1/a)-1,\\
 W_0(A)&=2bT\sqrt{A+2/a}+4T^2,\qquad W_1=2bT\sqrt{Z+2}-4T^2 .
 \end{split}
\]

At $(1,0,0,0)$ the graph's time derivative is at most $g$. Here $d_B\le d/F-Km$. The powered contact inequality therefore gives
\[
 Z\ \ge\ X+d\ \ge\ D(A)+W_0(A)+C(A)m+d\left[1-(A+1/a)/F\right]. \tag{1}
\]
At $(0,0,0,1)$ the time derivative is at most $g+8T^2$ and $d_B\le d/F$. It follows that
\[
 X+d\ge D(A)-m+2bT\sqrt{X+2}-4T^2+d[1-(X+1)/F].
\]
The cost of replacing $X$ by $Z$ inside the square root is at most $(Z-X)bT/\sqrt2$. Adding $Z-X-d\ge0$ and using $1-(Z+1)/F>bT/\sqrt2$ gives the second cut
\[
 Z\ge D(A)-m+W_1. \tag{2}
\]
Both derivations remain valid with an upper rational rounding of $\lambda$ because $J_1-A<0$.

## All real coefficients at once

The checker establishes $1<\lambda<K(J+1/a)$, $K>1/F$, $H_0>J$ and $H_0+1/a<F$. Thus $C(A)>0$ for every $A\ge J$.

For $J\le A\le H_0$ discard the nonnegative last term of (1). Add $C(A)$ times (2) to eliminate $m$. The result requires
\[
 (1+C(A))(D(A)-Z)+W_0(A)+C(A) W_1\le0.
\]
The left side is concave in $A$, since its quadratic coefficient is $K(1-\lambda)<0$ and the square root is concave. It is strictly positive at $J$ and $H_0$ by rational checks, a contradiction.

For $A\ge H_0$, use $m\ge A-H_0+d$ in (1). The coefficient of $d$ becomes $(K-1/F)(A+1/a)>0$. The remaining expression $D(A)+W_0(A)+C(A)(A-H_0)$ is increasing since $1-\lambda+C(A)>0$. Even its value at $H_0$ exceeds $Z$. This proves the exclusion for every real choice of coefficients.

## Computation

Run python affine_limit.py and python audit_limit.py. The first uses exact rational interpolation and integer square-root brackets of width $10^{-30}$. Its bisection locates useful thresholds. Only the successful inequalities at the declared threshold are used. A failed trial an additional millimetre per second higher gives no existence claim. The second program evaluates the eliminated inequalities with 192-bit Arb balls, the physical constants and a different algebraic order. It also checks that increasing the proposed floors by a full metre per second fails its tests. Both use the same domain and rational inlet routine as the timed verifier. When run in each isolated horizon directory the second checks that the actual binary64 inlet sent to C++ dominates the rational values at both endpoints.
