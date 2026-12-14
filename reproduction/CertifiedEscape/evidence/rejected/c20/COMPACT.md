# A second comparison on the inward part of a flight

This comparison is independent of the preceding angular bound. The two can be imposed together because each restricts all admissible histories. The mathematical input consists of the constants of Case 319 and the 112 integers of k3.json. The slope margin applies to the contact numerator divided by the speed as in the main graph test.

## Domain and the new surface

Use $L=1.000003$, the exact grid span $h_g$, $d=\min(1,(n-1)/h_g)$ and $\nu=1+h_gd$. For inward radial speed $p<0$ and $x\ge9L/25$, put
\[
 u=\sqrt{1-x/L},\qquad y=1-u^2=x/L,\qquad q=\min(j^2/L,13/20),\qquad j=xw.
\]
Use the polynomial $A$ in the tensor Bernstein basis of degrees $(6,3,3)$ at $(5u/4,20q/13,d)$. Its control coefficients in lexicographic order, last index varying fastest, are the integers in the file divided by $10^{12}$. Write $\eta=10^{-3}$, $\epsilon=0.0005001$. The proposed necessary condition is
\[
 p^2\le H=2Lu^2 h,\qquad
 h=b/\nu+\epsilon+\frac{(1-q)y-uA}{L^2y^2}.
\]
It holds at each entry with $p=0$, since $x\le1<L$ and $h>0$. While $p<0$, the radius decreases. The inner face therefore needs no incoming data. In an energy comparison the extra restriction can be dropped on crossing to smaller radii. This is a one-sided change to a larger allowed energy, and cannot initiate a violation. At $p=0$ the additional restriction is strictly inactive.

## Contact numerator

The following symbols denote polynomials in the three unit coordinates. Derivatives of $A$ refer to the unscaled $u,q,d$.
\[
\begin{aligned}
 D&=\nu L^2 y^2 h,\qquad P=y+u A_q,\qquad
 N=b h_g L^2y^2+u\nu^2 A_d,\\
 E&=(3+u^2)A+uy A_u-2u q,\qquad
 K_0=(2b+\eta\nu)L^2y^3,\quad K=K_0-\nu u E.
\end{aligned}
\]
The checks give $h>0.08$, $P>0$, $0<N<\nu^2L^2y^2$ and $K>0$. In particular $h_q=-P/(L^2y^2)<0$ and $-1<h_d=-N/(\nu^2L^2y^2)<0$. On a contact with $\psi=p^2-H=0$ the maximum over thrust direction at unit throttle, after division by $|p|$, is
\[
 -2h-u h_u+\frac{2(y-q)}{L^2y^3}
 +\frac{2b}{n}\sqrt{1+2L^2y^2 q u^2 h_q^2/h}
 +\frac{b}{c h_g}\,u\sqrt{2L/h}\,h_d .
\]
This follows from $\dot p=j^2/x^3-1/x^2+a_r$, $\dot j=xa_t$ and $\dot n=-b/c$. Above the mass knot omit the last term and replace $n$ by $\nu$ for an upper bound. On the angular plateau use the clipped $q$, which increases the gravity term, and keep the steering square root as an upper bound even though the true angular derivative is zero. At each seam check both incident formulas. The thrust contribution is positive on the first mass interval since
\[
 2L(16/25)(1+h_g)^2 <4(0.08)h_g^2c^2.
\]
On the plateau it is nonnegative. It therefore suffices to check this powered upper bound.

Set $S=\sqrt{1+2\nu q u^2 P^2/D}$. At fixed $x,z,n$, $p=z\sqrt Y$ and $j^2=x^2(1-z^2)Y$. On either piece the contact derivative $D_*=\partial\psi/\partial Y$ is positive for $z<0$. Before the angular clip,
\[
 D_*/|z|=|z|-\sqrt{1-z^2}\,\sqrt{2}Lyu\sqrt{q/h}\,h_q\le S
\]
by Cauchy--Schwarz. On the clip the quotient is $|z|\le S$. This gives a unique positive graph at $\psi=0$ since $\psi(0)<0$ and it tends to infinity with $Y$ for fixed $z<0$. Its rate at either endpoint is strictly below $-\eta$ if the powered upper bound above is less than $-\eta S$.

## Removing the radicals

The first three terms without thrust reduce to $-2b/\nu-2\epsilon+uE/(L^2y^3)$. Set $\kappa=bL\sqrt{2L}/(ch_g)$ and use $N'=N$ on the finite interval and $N'=0$ on the mass tail. It suffices that
\[
 E+\frac{2K_0 q u P^2}{D(1+S)}
 -\frac{\kappa N' y^2}{\nu\sqrt{\nu D}}\le0 .
\]
Indeed the bound on $\dot\psi/|p|+\eta S$ is the displayed left side multiplied by $u/(L^2y^3)$ plus $\eta-2\epsilon<0$. For $u>0$ the last display is equivalent to
\[
 K_0\sqrt{\nu D+2\nu^2q u^2P^2}\ \le\
 K\sqrt{\nu D}+u\kappa N' y^2 .
\]
Both sides are positive. Square once and divide by $u$, obtaining
\[
 W=\nu^2 D E(K_0+K)+2K_0^2\nu^2 q u P^2-u\kappa^2(N')^2y^4
 \le 2\kappa N' y^2 K\sqrt{\nu D}.
\]
At $u=0$ take the continuous limit. When $N'=0$ check $-W>0$ on $d=1$. Otherwise require either $-W>0$ or $4\kappa^2N^2y^4K^2\nu D-W^2>0$ on every subdivision. Only $\kappa^2$ enters these tests. It is rational.

## Computation

The program guardineq.py forms the equations over rational multivariate polynomials in FLINT, then changes to the tensor Bernstein basis by exact integer matrix products with positive common factors. For each tested polynomial it chooses a positive common scale and floors all scaled ordinates to signed integers of absolute value below $2^{58}$. This preserves lower bounds. Midpoint de Casteljau subdivision uses addition and signed arithmetic shift by one. Every operand remains within the same range, so intermediate sums cannot overflow int64. The disjunction is tested on the same closed children. A node limit or an unclosed box is a failure. The terminal node counts for the first five signs are one each. The tail uses 19 nodes and the two-polynomial test uses 285 nodes.

The C++ code uses centered coordinates $5u/2-1$, $40q/13-1$ and $2d-1$. The denominator $2^{12}10^{12}$ and all centered numerators are exactly representable in binary64. Division and all subsequent computations are outward rounded. In compile_guard.py independent changes of basis must agree with the exact source arrays in check.cpp and dual.cpp, and changing a coefficient must be detected. The restricted-domain engine tests the new condition only if the entire radial interval is in its domain. If the box overlaps the cutoff, the older comparisons remain available. On a mixed box the verifier can also prove $r_i-\lambda\psi<-\eta$ with a nonnegative multiplier by a centered enclosure. This suffices on the possible-contact side $\psi\le0$.

For optional discovery, run optguard.py with arguments 6 3 3 24 0.000024 trial.json. The proposal used for the proof is the last iterate, saved as results/k2.last. Round each weight times $10^{12}$ to the nearest integer to form k3.json. The smaller sampled score criterion alone gave an earlier candidate that failed subdivision. Repeating the floating-point optimization is not required for the proof and need not yield identical data.
