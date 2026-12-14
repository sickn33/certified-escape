# Time-dependent certificate in four independent variables

## Physical interpretation

The departure and objective are those of Case 319. Put $p=\dot x$ and let $t_*$ be the last zero of $p$ before the prescribed strictly outward exit at $t_f$. It exists by continuity, circular departure and strict positivity at exit. A zero need not be a strict local minimum. We require $t_f-t_*\le T$. There is no deadline on earlier motion. The principal example uses $T=1/10$ in time units $R/\sqrt{\mu/R}$, or about 1.63 days. A certificate for this restricted objective does not lower the free-duration ceiling.

Scale the throttle and mass by the final mass (NORMALIZATION.md). This preserves all positions, velocities, times and $t_*$. Let $P=xp$ and $e=v^2-2/x$. In the outward part,
\[
  (x^2/2)'=P,\quad \dot P=e+1/x+x a_r,
  \quad \dot e=2(p a_r+w a_t)
\]
with $w$ signed transverse speed. The mass rate is $-b\lambda/c$ and acceleration is bounded by $b\lambda/n$, where $0\le\lambda\le1$, $b<2$, $c>62.5$. The reference grid, including its initial section for all scaled masses, is a premise. The file radius.py bounds its entire outward trace by $U=7.1$ via tensor Bernstein coefficients of both layers over every outward cell. Here the trace is on the full outward half, not only the exit sphere.

## The scalar bound used as a control

Any last leg starting at or below $1/8$ needs at least
\[
 \int_{1/8}^1\frac{dx}{\sqrt{U+2/x}}
\]
time units. A rational left-endpoint sum with upward square roots excludes this case. Suppose $x_*=x(t_*)\ge a$, initially $a=1/8$. The inequalities in SUPPORT.md and HISTORY.md bound energy at the last zero by $E_0(a)$, the smaller of $U$ and the computed angular estimate. If the speed vanishes this bound is automatic. Since $p>0$ thereafter, $x\ge a$ and $G=\max(3,1/a+2a)$ bounds $1/x+2x$. Choose $K\ge\sqrt{E_0+2/a}$. For $\tau=t-t_*$, the inequality $\dot e\le4\sqrt{e+2/a}$ yields
\[
 e(t)\le E(\tau)=E_0+4K\tau+4\tau^2 .
\]
At a zero of the square root use $\sqrt{e+2/a+\delta}$ and let $\delta$ decrease to zero. Since $P(t_*)=0$, twice integrating $\dot P\le G+\min(U,E(\tau))$ yields
\[
 1-x_*^2\le C T^2,\quad
 C=\min(U+G,E_0+G+4KT/3+2T^2/3).
\]
All integrands used to bound the duration are positive. Iterate the update $a\leftarrow\max(a,\lfloor\sqrt{1-CT^2}\rfloor_{10^{-8}})$ until stationary, recomputing $E_0,K,G,C$. For $T=0.1$ the returned lower radius is $0.97592070$, and the scalar ceiling $E(T)$ gives $994.352$ m/s (rounded up). No network is needed for this comparison.

## A bounded clock domain

Write $L=(1-a^2)/2$, $M=T(E_0+G+2KT+4T^2/3)$ and $S=16T/(25+16T)$. The program permits the specified rational upward rounding of $M$. Measure clock $q=1-(t_f-t)/T$, so $t-t_*\le Tq$ and $q(t_f)=1$. This coordinate may depend on the unknown exit time because the proof is an a posteriori inequality for each flight. It never supplies feedback to the spacecraft.

If $e_f\le E_{\rm cut}=1+4T(K+2T)$, the decision is already bounded. Otherwise the entire last leg has $e>1$ by the work rate bound and $v\le K+2T$. Consequently $\dot P\ge e+1-2>0$. Use four graph coordinates
\[
 r=\frac{(1-x^2)/2-T(1-q)P}{L},\qquad
 y=P/M,\qquad u=s/S,\qquad q,\qquad
 s=\frac{n-1}{n-1+1/20}.
\]
In particular $r=L^{-1}\int_t^{t_f}(t_f-v)\dot P(v)\,dv\ge0$. At an initial zero, $r=(1-x_*^2)/(2L)$ and $y=0$. At exit, $r=u=0$.

For all states of such a flight the following enclosure holds,
\[
 0\le r\le(1-q)^2(1+Dq),\qquad
 0\le y\le q,\qquad
 0\le u\le(1-q)(1+Hq).
\]
Here $H=16T/25$ and $D$ is the upward-rounded $(E(T)+G)T^2/(2L)-1$. Indeed the first integral for $r$ is at most $(T^2/2L)(1-q)^2$ times the average
\[
  G+E_0+4KT(q+(1-q)/3)
     +4T^2(q^2+2q(1-q)/3+(1-q)^2/6).
\]
This is a convex quadratic of $q$. Its scaled values at 0 and 1 are bounded by 1 and $1+D$ as checked in sections.py, so the secant suffices. Integrating $\dot P\le G+E(Tq)$ from $t_*$ proves the second claim. The rescaled mass obeys $n-1\le2T(1-q)/62.5$, giving $u\le (1-q)(1+H)/(1+H(1-q))\le (1-q)(1+Hq)$. The three upper factors are monotone on the unit interval because $0<D,H<1$. Verification covers every point by the map from the unit cube given by multiplication by these factors. It permits combinations which will never occur on a physical trajectory.

## Four-dimensional neural comparison

Let $B(r,y,u,q)$ majorize energy. Set $x^2=1-2Lr-2T(1-q)My$, $s=Su$, $n^{-1}=(1-s)/(1-19s/20)$ and $Y=B+2/x$. Let
\[
 d=\frac{T}{M}B_y-\frac{T^2}{L}(1-q)B_r .
\]
Since $dr/dq=-T^2(1-q)\dot P/L$ and $dy/dq=T\dot P/M$, the two contact rates, normalized by $T\sqrt Y$, are
\[
\begin{split}
 R_0 &=\frac{-B_q-d(B+1/x)}{T\sqrt Y},\\
 R_1 &=R_0+\frac{b}{T\sqrt Y}
 \left[
 \frac{\sqrt{4T^2Y-4TPd+x^2d^2}}{n}
 +\frac{20T(1-s)^2}{cS}B_u
 \right].
\end{split}
\]
Indeed the radial and transverse acceleration coefficients are $2Tp-xd$ and $2Tw$. Direction maximization gives the displayed norm. Affinity in throttle leaves only these two endpoint tests. The clock uses a fixed $t_f$ along each flight. The test encloses $x^2>0$, $B>0$, $Y-P^2/x^2>0$, $B_q>0$, $R_0,R_1<-1/1000$ on each image box. At $q=0$, $y=0$, the inlet is tested on 256 closed intervals of $r$ against affine rational majorants of the angular energy profile, including all $0\le u\le1$. For any actual later entrance at $q_0$, the segment from $(r,0,u,0)$ to $(r,0,u,q_0)$ is in the verification domain by monotonicity of the first and third upper factors. Thus $B_q>0$ propagates the strict inlet inequality. At first contact one of the tested rates would have to allow approach from below, which strict negativity excludes. The final energy bound is the larger of $E_{\rm cut}$ and $\max_{0\le y\le1}B(0,y,0,1)$, with the scalar control also available.

The graph is the scalar comparison plus a seed margin $(1+q)/250$ and a 69-parameter tanh residual. The two hidden layers have width eight, with a diagonal second weight matrix and an affine skip. For $p=\tanh(t)$ and $v=\tanh(\gamma p+d)$ the individual derivatives are $h=\gamma(1-p^2)$, $v'=(1-v^2)h$ and $v''=-2v'(vh+p)$. The network evaluator uses these expressions for direct and centered interval enclosures. The HJB derivatives are taken in physical graph coordinates. The rectangular covering maps are used only for subdivision. At the terminal section there is no shell relaxation. Each live node in the final maximization has a certified upper bound even at a budget stop. The HJB and inlet loops, in contrast, must accept every box before reporting a pass.
