# Coupled comparison for the incoming leg

This derivation uses the notation and two polynomial inequalities in ANGULAR.md up to the end of its section on exact angular comparison. Only the amplitude, the mass estimate and the resulting change in angular derivatives are new. No training point appears in the proof. All comparisons use the same physical constants, span and outer radius as the raw interval check.

## Definition

Write $s_0=\min(t,1/2)$, $q_0=\min(Q,1)$, $u=\sqrt{ty}$ and
\[
 a(d)=\min\left(\frac{171}{10000}-\frac d{200},\frac{147(1-d)}{5200}\right),
 \quad \rho=\frac{43}{100},\quad \gamma=\frac{31}{200},
 \quad D=1+\rho s_0+\gamma q_0 .
\]
Use $\delta=a(d)uD$ in $A=b/\min(n,1+h)+\epsilon-\delta$. All other quantities in $H=2r(A+U)$ are unchanged. The two affine functions meet at $d_*=12/25$ with $a_*=147/10000$. Thus $a\ge0$, $a\le a_0=171/10000$ and $D\le1+\rho/2+\gamma$. Exact arithmetic verifies $A>9/5$, $L^2 A<2$ and $-A_n>0$ up to the hinge on the varying mass pieces. In the tail $a=0$ and $A_n=0$. Each incident formula is tested at a join.

## Extra terms

First let $0\le Q\le1$. Use $P=2tFQ/L^2$, $B,g,V$ from ANGULAR.md and $U=V/(L^2y)$. Differentiation in $j$ replaces $B$ in $H_j$ by
\[
 B'=B+L^2y\,a u\gamma,\quad B\le B'\le B+E,\quad E=L^2y\,a_0u\gamma.
\]
At fixed $q=j^2$, $D_t=\rho+2tFQ\gamma$ before the cap and zero beyond it. The derivative $H_x$ therefore acquires $2t a u D_t$ in addition to the earlier expression with the new $\delta$. For all incident pieces,
\[
 H_x-2q/x^3+2/x^2\le -2A+\delta(1-t/y)-Pg+2ta u(\rho+2s_0 FQ\gamma).
\]
Dropping the nonpositive $-Pg$ and using $t\le1$, $u\le1/2$ proves a rate strictly below $-2\epsilon$ at zero throttle. For $Q\ge1$ the angular derivative vanishes, and one may use the same bound without $-Pg$ and with $Q=1$ elsewhere.

Let $T=b/n$. The steering contribution at unit throttle is $2T\sqrt{1+P(B')^2/(A+U)}$. Write $T\le A-\epsilon+\delta$. Apply the polynomial inequality from ANGULAR.md to the term with coefficient $2A$ and the unmodified $B$. The increase of the square root is at most half the increase in its argument. Use $\sqrt{1+s}-1\le s/2$ on the $\delta$ part. After cancelling $Pg$ and using $L^2 A\in[9/5,2]$, the upper bound on the rate before the mass term is $-2\epsilon+a u\,G$, where
\[
\begin{split}
 G={}&D\left(3-t/y+\frac{2tFQ(B+E)^2y}{(9/5)y+V}\right)
   +2t(\rho+2s_0 FQ\gamma)\\
    &+2tFQy(2B+E)\gamma\,\frac{2y}{2y+V}.
\end{split}
\]
Indeed, the cross term is bounded by $PA(2B+E)L^2y a u\gamma/(A+U)$. At $Q>1$, take $Q=1$ in $G$. Then $D$ has the correct clipped value, the absent angular terms are overestimated by positive quantities and the gravity term is nonpositive.

## Finite mass proof

For $0\le d\le1$, set $m=-a_d\in\{1/200,147/5200\}$ on the corresponding piece. At unit throttle the decrease from the mass term is
\[
 -\frac{b H_n}{c\sqrt H}=\frac bc\sqrt{\frac{2Lt}{A+U}}
   \left(\frac{b}{(1+hd)^2}-\frac mh uD\right)
 \ \ge\ uJ\left(b(1-2hd)-\frac mh uD\right),\qquad
 J=\frac bc\sqrt{\frac{2L^3}{2y+1-q_0}} .
\]
This follows from the convex tangent of reciprocal mass squared, $-A_n>0$, $L^2A<2$ and $L^2yU\le 1-q_0$. Thus the remaining sufficient condition is
\[
 b(1-2hd)-\frac mh uD-a G/J>0 .
\]
For each $(t,q_0)$ the left side is affine in $d$ on each mass piece. The four endpoint evaluations at $0,d_*^-,d_*^+,1^-$ suffice. The MPFR program shape.cpp checks them over $[0,255/256]\times[0,1]$ by closed-box subdivision, with $s_0=\min(t,1/2)$ and $F=1/(1-s_0^2)$. This covers all grid radii by guardproof.py. In the tail $a=0$ and no mass decrease is required. Both throttle rates are at most $-2\epsilon$, as are all their convex combinations.

## Normalization and transfer of feasible models

The slope of $Yz^2-H$ on the first piece is $z^2+2rxF(1-z^2)B'/L^2$, and on the second it is $z^2$. The new $B'$ is positive and at most $1+.212y$ because $B\le1+.21ty$ and $L^2a_0\gamma/2<.002$. Hence $t(B')^2\le1$ by $2(.212)+(.212)^2<1$. The argument in ANGULAR.md for the strict normalized margin now applies with $B'$ and the new lower bound on $A$. Use the minimum of the two graphs for $z<0$ and the raw graph for $z\ge0$. At an equality both incident tests are required. DUAL.md gives the test on mixed boxes.

The amplitude $a$ dominates both earlier mass amplitudes pointwise, as can be checked at the union of their affine breakpoints. Also $D\ge1$ and $K\ge.16>.15$. Thus $H$ is no larger than the corresponding kinetic or angular comparison. Any raw contact under this comparison required a raw check under the older comparison. This implication allows strict feasible initialization from those certificates. All newly proposed weights still undergo the entire verification.
