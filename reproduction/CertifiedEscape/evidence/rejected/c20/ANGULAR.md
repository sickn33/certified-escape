# Angular comparison with an exact polynomial check

This is the proof for check.cpp and dual.cpp in this directory. The earlier analytical variants in LINEAR.md, RICCATI.md and KINETIC.md provide background only. The proof uses the nondimensional Case 319 equations, the physical constants $b,c$ and the binary64 grid span $h$. All numerical inequalities and both polynomial tests are checked by angularproof.py.

## Definition and contact rate

Let $p$ be radial speed, $j$ signed angular momentum, $q=j^2$, $n$ mass, $v$ speed and $z=p/v$. Take
\[
 L=\frac{1000003}{1000000},\quad \epsilon=\frac1{1250},\quad
 \alpha=\frac{59}{4000},\quad m=5/3,\quad
 r=L-x,\quad t=r/L,\quad y=x/L,\quad u=\sqrt{ty}.
\]
Thus $r>0$ even at the last radial knot and $0<t<1$. Put
\[
 d=\min(1,(n-1)/h),\quad w=\min(1,m(1-d)),\quad
 \delta=\alpha w u,\quad A=b/\min(n,1+h)+\epsilon-\delta.
\]
Let $F=\min((1-t^2)^{-1},4/3)$ and $Q=Fq/L$. With $\sigma=\min(t,1/2)$ define
\[
 K=\frac{32+Q(14+34\sigma+68\sigma^2+3Q)}{200},\quad
 U=\frac{(1-Q)_+(1-tyKQ)}{Lx},\qquad H=2r(A+U).
\]
On an incoming arc require $p^2\le H$. For every active incident piece of the graph, at $p^2=H$ with $p<0$, differentiation of $\psi=p^2-H$ gives
\[
 \dot\psi/|p|\le H_x-2q/x^3+2/x^2+\lambda
   \left[T\sqrt{4+x^2H_j^2/H}+(b/c)H_n/\sqrt{H}\right],\qquad T=b/n.
\]
Here $\lambda$ is the throttle. Indeed $\dot p=q/x^3-1/x^2+\lambda T d_r$, $\dot j=x\lambda T d_t$, $\dot n=-\lambda b/c$ and the maximizing direction has unit norm. The derivative of $2rA$ in $x$ is $-2A+\delta(1-t/y)$. Also $A>9/5$, $A L^2<2$.

## Shape and derivative bounds

At $Q\ge1$ we have $q\ge L/F\ge x$. The gravity contribution is nonpositive and $H_j=0$. Consider $0\le Q\le1$. Write
\[
 D=2rF/(L^2x),\quad B=1+ty\,C,\quad C=(1-2Q)K+Q(1-Q)K_Q.
\]
Then $H=2r(A+1/(Lx))-Dq[1+ty(1-Q)K]$ and $H_j=-2jDB$.
Write $K=0.16+\nu Q+0.015Q^2$ with $0.07\le\nu\le0.24$. Direct expansion shows
\[
 -.415\le -K\le C\le .16+.16Q-.165Q^2\le .21 .
\]
In particular $B>0$, $t B^2\le1$ and $Q B^2\le1$. For the second claim use $t(1+.21ty)^2\le t+(2\cdot.21+.21^2)y\le1$. For the last, $Q\le3/4$ suffices by the upper bound on $B$, and for $Q\ge3/4$ the inequality $Q K_Q\le2K$ gives $C\le(3-4Q)K\le0$.

For $t\le1/2$ set
\[
 g=1-(1-Q)\left(2K+t(1-t^2)K_t+2t^2Q K_Q\right)+2t^2 Q K .
\]
For $t\ge1/2$ set $g=3-\tfrac32(1-Q)K$. At the join apply both tests. With $P=2tFQ/L^2$, differentiation gives
\[
 H_x-2q/x^3+2/x^2\le -2A+\delta(1-t/y)-Pg .
\]
For clarity, $D_r-2/x^3$ equals $-2rF^2/L^4$ before the cap, by $yF+t y^2 F'+t y^3 F^2=1$. After the cap the magnitude ratio $(1-yF)/(t y^3 F^2)$ is at least three, since $t y^3$ decreases for $t\ge1/2$. For the correction differentiate $2t^2Fq(1-Q)K/L^2$ with respect to $r$, holding $q$ fixed and using $Q_t=2tFQ$ before the cap and zero after it. The resulting terms give $g$ as displayed.

## Exact angular comparison

The two inequalities needed here are $g\ge0$ and
\[
 2A\left(\sqrt{1+PB^2/(A+U)}-1\right)\le Pg .
\]
Before the cap, set $V=(1-Q)(1-tyKQ)$. For $P>0$, squaring the second inequality is legitimate when $g\ge0$. This gives
\[
 A^2 B^2\le g(A+U)(A+Pg/4).
\]
After division by $A^2$, the right side is nonincreasing in $A$. Substituting $A=2/L^2$ is sufficient. Clearing the positive denominators gives
\[
 \Phi=(2y+V)g\left(4(1-t^2)+tQg\right)-8y(1-t^2)B^2\ge0.
\]
When $P=0$ the original inequality is equality. The independent exact calculation in angularproof.py converts $g,\Phi$ to tensor Bernstein coefficients on $[0,1/2]\times[0,1]$. It proves nonnegativity on one rectangle for $g$ and five rectangles for $\Phi$ by midpoint subdivision. The polynomial coefficients and every subdivision are rational or integer. After the cap, $g\ge3-1.5\cdot.415>(1+.21/4)^2\ge B^2$, and the square-root tangent inequality suffices.

## Thrust and mass

At zero throttle the rate is at most $-2A+\alpha/2<-2\epsilon$. At full throttle use $x^2H_j^2/H=4PB^2/(A+U)$ and $T\le A-\epsilon+\delta$. The preceding angular comparison and $\sqrt{1+s}\le1+s/2$ give, before including the mass term,
\[
 \dot\psi/|p|-(b/c)H_n/\sqrt H\le
 -2\epsilon+\delta\left(3-t/y+2tFQB^2/(L^2 A)\right)
 \le -2\epsilon+3.014\delta.
\]
The term in parentheses is at most 3 if $t\ge1/9$ by $Q B^2\le1$, $yF\le1/(1+t)$ and $L^2 A>1.8$. Otherwise its excess over three is at most $(1/8)(1/9)$. The same final bound holds on $Q\ge1$, where the angular term is absent.

The mass term vanishes on the tail where $\delta=0$. Elsewhere, let $n_0=1+h(1-1/m)$ and $J=(b/c)\sqrt{2L^3/3}$. Since $0\le U\le1/(L^2y)$, one has
\[
 -(b/c)H_n/\sqrt H\ge J u\,[b/n^2-\alpha m/(2h)] .
\]
It suffices that $J[b/n^2-\alpha m/(2h)]\ge3.014\alpha w$. The difference of the two sides is nonincreasing to $n_0$ and increasing thereafter by $3.014\alpha m/h>2bJ$. The strict inequality at $n_0$ and the derivative bound are checked by squaring positive rational expressions. Thus both throttle endpoints, all intermediate throttles and all incident pieces have rate at most $-2\epsilon$.

## Normalization and composition

At $z<0$ substitute $q=x^2(1-z^2)Y$. The function $Yz^2-H$ increases strictly with $Y\ge0$, with slope $D_*=z^2+2rxF(1-z^2)B/L^2$ for $Q\le1$ and $z^2$ for $Q\ge1$. It starts negative and tends to positive infinity. Denote the root by $Y_G$. At contact the normalized rate of $e-(Y_G-2/x)$ is at most $-2\epsilon |z|/D_*$. On the first piece, $j^2\le L/F$ and $p^2\ge2rA$ imply
\[
 \frac{D_*}{|z|}\le |z|+\sqrt{2rF/(L^3A)}B\sqrt{1-z^2}
 \le\sqrt{1+8/(3L^2A)} .
\]
The second inequality uses $tB^2\le1$. The ratio on the second piece is $|z|$. Exact arithmetic verifies a strict HJB margin exceeding $1/1000$ in both cases.

For $z<0$ take the minimum of the neural graph and $Y_G-2/x$. For $z\ge0$ use the neural graph. Since $Y_G\ge 2rA/z^2$, the neural member alone is active near $z=0$. The slope bound away from zero and finite smooth pieces imply local Lipschitz continuity. At ties check both active members. Every raw box discarded as analytically dominated satisfies $Y_R z^2-H>0$ strictly, or the appropriate implication in DUAL.md is proved. Initial inclusion and outward terminal evaluation are unchanged. The procedure proves a bound for the composite graph.

## Feasible warm starts

For every physical $q$ we have $F\ge1$, $\delta\ge0$ and
$(1-Q)_+(1-tyKQ)\le(1-q/L)_+$. The present $H$ is therefore no larger than the first inward comparison in LINEAR.md. For the same fixed network, a contact requiring the raw test under the new member also required that test under the former member. A verified old candidate remains feasible at initialization whenever the new comparison passes its own rate bound. The same argument applies to a candidate already certified without any comparison.
