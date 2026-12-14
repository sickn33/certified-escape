# Contact comparison with a delayed angular cap

Use the definitions of $x,n,z,j,q,p,L,r,t,y,F,Q,K,U,V,P,g,B,H$ and the derivative of the contact function $\psi$ in ANGULAR.md. The two polynomial inequalities there are needed only on the high-mass tail. The amplitude $a(d)$ and the breakpoint $d_*=12/25$ are as in COUPLED.md. This file replaces the padding, the factor of the mass-dependent term and the proof of its rate. All tests are independent of the discovered network.

Modify the angular factor before forming the mass correction. Write $w=\min(t,1/2)$, $v=2w$, $t_c=16/25$ and
\[
 \begin{split}
 F&=\min((1-t^2)^{-1},625/369),\quad Q=Fj^2/L,\\
 K&=\{32+Q(14+34w+68w^2+3Q)\}/200\\
 &\quad +Q^7[35vQ+(12v^4+110v^6)(1-Q)]/100,\quad 0\le Q\le1 .
 \end{split}
\]
Here and below, before forming $V$, add the following polynomial to the displayed $K$. With $B_i^d(v)=\binom di v^i(1-v)^{d-i}$, let
\[
  K_+(w,Q)=K(w,Q)+10^{-6}\sum_{(i,j,k,h,\ell)\in{\cal A}}\ell B_i^6(2w) B_j^9(Q).
\]
The eleven entries of $\mathcal A$ are the exact integers in extra.json. Indices obey $i+h=6$ and $j+k=9$. All $\ell$ are positive. All instances of $K$ and $K_Q$ in what follows use $K_+$ and its derivative. The new comparison is pointwise at least as strong as the one without the sum. This ordering makes it possible to start a search from the already feasible parent. It is not a substitute for checking the inequalities of the new comparison.

The optional discovery step in a fresh directory with improved.json uses bernK.py and maximal.py. Create tmp/ and run the function run(9,6) from maximal.py. Its output tmp/max9.json contains the proposal after the first rounding. Multiply each final weight by $960000$, round down to the next integer and discard zeros to obtain a candidate table. Floating point proposals need not repeat exactly. The released table is checked against the exact expansion in angularproof.py. The independent program identity.py parses the arithmetic expressions in shape.cpp and dual.cpp and checks both copies and the two partial derivatives coefficient by coefficient over the rationals. A changed integer coefficient must fail this comparison.


As before, $V=(1-Q)(1-tyKQ)$ and $U=V/(L^2y)$ on this piece. Take $U=0$ at $Q\ge1$. The angular polynomial is never needed beyond the clip. Put $C_K=(1-2Q)K+Q(1-Q)K_Q$, $B=1+ty C_K$.
On $0\le t\le1/2$ the exact tests in angularproof.py certify $K\le.78$, $-.79\le C_K\le.21$, and $g,\Phi\ge0$ for the two polynomials in ANGULAR.md with this new $K$. Here $\Phi=(2y+V)g[4(1-t^2)+tQg]-8y(1-t^2)B^2$. The first two bounds continue to hold for $t\ge1/2$ since $w$ is constant. In particular $B>0$. At the clip, $Q\ge1$ implies $j^2\ge L/F\ge x$.

Write $w=\min(t,1/2)$, $Q_0=\min(Q,1)$, $u=\sqrt{ty}$,
\[
\begin{split}
 D(w,Q_0)&=\big[1008+w(250+w(1900w-560))\\
 &\quad +Q_0(110+w(800-225w)+Q_0(200-150w-120Q_0))\big]/1000,\\
 \epsilon(t)&=\epsilon_0+\kappa t,\quad\epsilon_0=1/2000,\quad\kappa=21/100000,\\
 A&=b/(1+hd)+\epsilon-a(d)u D,\qquad
 H=2r(A+U).
\end{split}
\]
The two affine pieces of $a(d)$ are $171/10000-d/200$ and $147(1-d)/5200$. On $[0,1]$ use their minimum. On the constant-mass grid layer $d=1$ the amplitude vanishes. The shape program bounds $1\le D<1.75$, $0<D_w<1.6$ and $0<D_Q<.52$ by directed interval evaluation on $128^2$ rectangles. The rational checks imply $A_d=-bh/(1+hd)^2+muD<0$ on both affine pieces with $m=-a_d$. Hence $A\ge b/(1+h)+\epsilon_0>1.8$ and $L^2 A<2$.

## Normalized target

Use the stronger radial target
\[
 \dot\psi/|p|\le -2\epsilon_0-4\kappa t.
\]
At $Q\le1$ the coefficient $B$ in the derivative $H_j$ becomes $B'=B+L^2y a u D_Q$. Its lower bound is positive and its upper bound is $1+.21/4+.0045=1.057$. As in ANGULAR.md, at contact the slope $D_*$ of $Yz^2-H$ satisfies
\[
 D_*/|z|\le \sqrt{1+2tF(B')^2/(L^2 A)}
 <1+.84t .
\]
The strict bound follows by squaring. For $0\le t\le t_c$, the concave function $(.84+.3528t)(1-t^2)$ exceeds $1.057^2/1.8$ at both endpoints. After $t_c$, $F$ is constant. The case $Q\ge1$ has $D_*/|z|=|z|$. Since $t>0$, the normalized deficit exceeds $1/1000$. The implicit graph is positive and continuous for $z<0$ and becomes inactive near $z=0$, exactly as for the angular comparison.

## Differential inequalities

At fixed $j$, let $D'$ be the derivative in $t$, including $Q_t=2tFQ$ before the cap and zero beyond it. Thus $D'=\mathbf 1_{t<1/2}D_w+\mathbf 1_{t<t_c,Q<1}2tFQ D_Q$. For $t<t_c$ use the uncapped formula for $g$ in ANGULAR.md with $K_t=0$ at $t>1/2$. Apply both incident tests whenever formulas meet. Relative to the constant-padding expression, the drift gains $-2\kappa t$ and the term $2ta uD'$. The zero-throttle test follows from
\[
 -2A-2\kappa t+a u[(1-t/y)D+2tD']\le -2\epsilon_0-4\kappa t ,
\]
using the bounds on $D,D_w,D_Q$ and omitting the nonpositive angular term. On the mass tail before $1/2$, the unit-throttle test follows from the polynomial checks of the angular comparison with $T=b/n\le A-\epsilon$, $a=0$, $\epsilon'=\kappa$.

For $1\le n\le1+h$ and $0\le Q\le1$ put
\[
 Y=y(A+U),\quad T=b/n,\quad Z=(3y-t)D+2tyD',\quad
 C=\frac bc\sqrt{2L/Y},\quad
 J=\frac{2Ty(B')^2}{Y(1+\sqrt{1+Py(B')^2/Y})}.
\]
Here $Y$ is an auxiliary factor in the contact proof only. The main HJB test uses the letter for squared speed. Subtract the radial target from the full-throttle rate and multiply by the positive $y/u$. Rationalization of the steering square root gives the upper bound
\[
 \mathcal R=a Z+\frac{2FQu}{L^2}(J-g)
     -y C\left[\frac b{n^2}-\frac mh uD\right].
\]
Indeed $2T-2A=2a uD-2\epsilon$, and the steering increment is $P J$. For $Q\ge1$ use $Q_0=1$, $U=0$, and omit the entire term with $J-g$. The clipped angular derivative vanishes and the remaining gravity term is nonpositive.

## Reduction to two mass endpoints

For $t\le1/2$, consider either affine amplitude piece with left endpoint $d_i$ and $n_i=1+hd_i$. The factor $Y$ decreases with $d$, so $C$ increases. Also $B'$ is positive and nonincreasing. The quotient $Ty/Y$ is nonincreasing because its reciprocal has derivative $[h(\epsilon+U)+(mn-ha)uD]/b\ge0$. At fixed $Y$, the expression $s^2/(1+\sqrt{1+\gamma s^2/Y})$ increases for $s>0$ and $\gamma\ge0$. At fixed $s$ it is nondecreasing in $Y$. Thus $J$ is nonincreasing. The bracket in the last term of $\mathcal R$ is positive by $A_d<0$. Replacing $J$ and $C$ by their left endpoint values and $b/n^2$ by its lower tangent at $d_i$ yields
\[
 \mathcal R(d)\le\mathcal R(d_i)+(d-d_i)
 \left[\frac{2bh y C_i}{n_i^3}-m Z\right].
\]
It suffices to check the two negative quantities on the right at both left endpoints $0$ and $d_*$.

## Angular transition and constant tail

For $1/2\le t\le t_c$ and $0\le Q\le1$, put $\bar T=b/\min(n,1+h)$ and $Z_0=2y+V/L^2$. For both mass layers $1.8<\bar T<2$, $T\le\bar T$ and
\[
 Z_0\ge Y\ge(119/120)(y\bar T+V/L^2).
\]
Indeed $a uD\le.0171(1.75)/2<.015$. Hence
\[
 J\le\frac{4y(B+.0045)^2}
 {(119/120) Z_0 (1+\sqrt{1+Py B^2/Z_0})}.
\]
The bound uses $\bar T/(y\bar T+V/L^2)\le2/Z_0$ and $B'\ge B$. The routine transition in shape.cpp checks that $g$ exceeds this expression on $128^2$ closed boxes. For $t\ge t_c$, the ratio $(1-yF)/(t y^3 F^2)$ is increasing since $t y^3$ is decreasing. At the join it equals $(1+t_c)/(1-t_c)>3$. The uncancelled angular correction has coefficient $2/F\le1.5$. Hence we may use $g=3-1.5(1-Q)K$ here, and $J\le 2(1.057)^2/1.8<3-1.5(.78)\le g$. On the constant-mass layer this suffices since the amplitude and mass derivative vanish and $T\le\bar T$.

On the varying mass layer use $C\ge (b/c)\sqrt{2L^3/(2-Q_0)}$, $u\le1/2$, $b/n^2\ge b(1-2hd)$ and the bound on $g-J$. It suffices to check
\[
 (b/c)\sqrt{2L^3/(2-Q_0)}\,[b(1-2hd)-mD/(2h)]-a\,H_0>0 .
\]
On the transition take $H_0=(3-t/y)D+4t^2F Q_0 D_Q$. This upper bound remains valid for $Q\ge1$ because the extra derivative term is nonnegative. Beyond the cap use $H_0=2D$. Both tests are affine in $d$ on both pieces and evaluated at the four incident endpoints, on the same transition boxes or on 128 angular intervals, respectively.

## Interval proof

For the first part, shape.cpp sets $t=v^2/2$, $u=v\sqrt{y/2}$ with $0\le v\le1$. This removes the square-root derivative at the origin. It checks $\mathcal R(d_i)$ and the slope of its upper affine bound by direct intervals and a first-order Taylor enclosure with interval derivatives over each closed box. There are 64 initial rectangles and eight intervals for the clipped expression at $Q_0=1$. At an undecided box both children are required to pass. The updated rational inequalities on the high-mass tail are checked separately by angularproof.py. The stationary comparison is used only for the incoming half. The initial section, outward terminal trace and all raw contact inequalities in DUAL.md remain unchanged.

At the C08 weights the previous contact proof remains a feasible initializer. The new $K$ is at least the previous value on the clip interval, the new $F$ never decreases, and $U$ is nonincreasing with $Q$ by positivity of $B$. The subtraction involving $D$ is nondecreasing with $Q_0$. These changes can only reduce $H$ and thus restrict the raw contact set. This statement concerns the same weights across two comparisons. Training an updated network requires a fresh proof.
