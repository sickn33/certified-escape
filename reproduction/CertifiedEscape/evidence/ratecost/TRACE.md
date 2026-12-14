# A floor imposed by a uniform contact margin

A strict margin has a consequence even with unlimited representation capacity. This result concerns the output of the certificate at the full dry trace. The test trajectory in strict.json is artificial. It supplies **no physical lower bound** on the escape speed.

Use the assumptions of the contact lemma in the paper with both normalized rates bounded above by $-1/1000$ on every active piece, including the comparison wherever it is active. The proof only needs positivity of the squared speed graph, continuity with the stated incident regularity, coverage at the start of the test arc and those inequalities there and along the test arc. There is no assumption on mass interpolation. Then
\[
  \mathcal T(F)>1730.022421\ {\rm m/s}.
\]
In particular, measured from the reported physical witness of $1729.775385$ m/s, no graph checked under this uniform margin can report a width smaller than $0.247036$ m/s. This number depends on the specified witness and proof convention. It is not a bound on the difference between the true physical optimum and the graph.

## Proof

Choose $\epsilon=999999/10^9$ and consider the original acceleration augmented, on an auxiliary curve only, by $(\epsilon/2)\mathbf v/\|\mathbf v\|$. Keep the original mass dynamics. The added acceleration changes neither the direction of velocity nor the instantaneous position derivative. Hence, at contact, the derivative of the angular variable $z=p/\|\mathbf v\|$ is unchanged. The additional term in $\dot e/v$ is exactly $\epsilon$. All active normalized contact rates therefore remain strictly negative. The first-contact argument applies to this artificial arc from a physically reachable start. If coverage rather than strict separation is assumed at the join, the same strict inequality gives separation just after the join. The dry speed on this arc must be strictly below the full graph trace.

Let $x,p,w$ denote radius, radial speed and transverse speed. The arc has 4096 pieces with the same Hermite convention as the physical witness. Write $V=p^2+w^2$, $A=x^2\dot p+1-x w^2$, $D=x^2\dot w+x p w$, $N=Ap+Dw$. The portion of acceleration to be supplied by the physical command is
\[
 \mathbf a=(A,D)/x^2-\frac{\epsilon}{2\sqrt V}(p,w).
\]
With $M=1.0000001+b(T-t)/62.58262$, a sufficient condition for $\|\mathbf a\|<b/M$ is the exact inequality
\[
 H+\epsilon M^2 x^2 N/\sqrt V>0,\quad
 H=b^2x^4-M^2(A^2+D^2+\epsilon^2x^4/4).
\]
Integrate $\dot n/n=-\|\mathbf a\|/c$ backwards from $n(T)=1$. This gives $1\le n(t)<M(t)$ by comparing the logarithmic derivatives. The command with throttle $n\|\mathbf a\|/b$ realizes the prescribed auxiliary curve. Its initial mass is below $1.04$, so the fixed-radius hold of the physical approach in witness/README.md sets that mass exactly. As in that proof the transverse speed at the start lies in $(0.53,0.54)$ and the initial radius is $0.99999999$. The approach uses only physical commands.

Program check.py builds power polynomials with integer numerators and checks every Hermite join. It proves $w,N>0$ and uses $1/\sqrt V\ge 2t_0/(t_0^2+V)$ for any rational $t_0>0$. A local $t_0$ is selected separately on each segment. Program independent.py constructs Bernstein ordinates directly. With $Y=\epsilon M^2x^2N$, on the first piece it uses $\sqrt V<0.54$ and $Y+0.54H>0$. On all other pieces it checks $Y^2-H^2V>0$. These conditions imply the claimed inequality whether $H$ is negative or nonnegative. Both programs also check radial clearance and the final strictly outward crossing. Both compute the same speed truncated to nanometres per second, 1730022421727. The displayed decimal floor is strictly below this value.

## Reproduction

Keep the neighboring directory witness/ and run the following in ratecost/ with assertions enabled.

    python check.py
    python independent.py
    python negative.py

The third command must reject ten mutations, including a much smaller artificial acceleration. Optional design.py uses a two-parameter shooting solve and dense interpolation to propose the data. Run that exploratory step in a separate copy. Only the exact checks enter the proof.

