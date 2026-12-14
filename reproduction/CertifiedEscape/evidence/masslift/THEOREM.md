# Using the strict residual at an increased mass

## Proposition

Let $W$ stand for one of the C graphs with both incoming comparisons, certified on all masses $\nu\ge1$ including both incident derivatives at the hinge. Use the same nonnegative piecewise affine correction $Q$ as in localgain/THEOREM.md. Its support is entirely on the outward side. Suppose the primary strict residual, incoming inequalities, local face checks and the tests below all pass. For $\epsilon=k/10^6$ the physical spacecraft satisfies
\[
 e(t)\le (W-Q)(x(t),z(t),n(t)+\epsilon)
\]
whenever the speed is positive. As always an incoming comparison is dropped on moving through its inner cutoff toward smaller radii. This is a deduction from an existing strict certificate. There is no assumption of a stricter rate for the translated graph than the sign actually verified.

## Change of the contact inequality

Write $\nu=n+\epsilon$, so that $\dot\nu=\dot n$. At a fixed argument $\nu$ of the graph, switching from the nominal thrust disk $b/\nu$ to the physical disk $b/(\nu-\epsilon)$ only increases the powered right-hand side. On the smooth grid plus neural part this increase is
\[
 D=\frac{b\epsilon\,\nu^{-2}}{1-\epsilon/\nu}
       \sqrt{4+(1-z^2)(W_z/Y)^2},\qquad Y=W+2/x .
\]
The two mass layers and all angular and radial faces are included. Coast is unchanged. Check every powered box for either exclusion by an incoming surface, $D<10^{-3}$, or $r_1(W)<-\sup D$. The second test uses the strict primary proof as a premise. The third uses the same raw comparison and implication code as the primary proof with the outward bound on $D$ **frozen on the entire box** before the center is evaluated. Centered derivative bounds are only applied to the original residual. The powered shift test covers $\nu\ge1$, even though only $\nu\ge1+\epsilon$ is needed.

For $Q>0$ independently repeat the contact proof on each potentially active affine face, replacing the denominator $\nu$ in the thrust term with $\nu-\epsilon$ in interval values and gradients. The mass derivative uses the same $-b/c$ as before. Both coast and powered rates are tested at strict sign. The face at $Q=0$ is covered from both sides. The initial test covers every starting mass, and $Q$ vanishes there. These properties still apply at the hinge and at both mass compactification endpoints.

For the first incoming comparison, at a contact $p^2=H$ the increase in $\dot\psi/|p|$ is at most
\[
 \frac{2b\epsilon}{n\nu}S_1,\qquad
 S_1=\sqrt{1+\frac{x^2H_j^2}{4H}}.
\]
On the clipped side $S_1=1$. Otherwise $H_j=-4(L-x)F_c j B_c/(L^2 x)$, $j^2\le L/F_c$, and $H\ge 2(L-x)A_c$. Hence $S_1^2\le 1+2t F_c B_c^2/(L^2 A_c)$. The primary proof gives $B_c\le1.057$ and $A_c>1.8$. On $[0,16/25]$ check the two endpoints of the concave function $(0.84+0.3528t)(1-t^2)$ against $1.057^2/1.8$. Beyond that interval the factor $F_c$ is constant. Thus $S_1<1+0.84t$. The original bound is $-0.001(1+0.84t)$, uniformly for the nominal command disk. For the second comparison $S_2^2=1+x^2H_{2,j}^2/(4H_2)$ equals the expression of COMPACT.md before angular clipping and equals one after clipping. Its original bound is $-0.001 S_2$. In both cases $2b\epsilon<0.001$ suffices for strict negativity. At a simultaneous contact, each applicable incident test holds. The first-contact proof therefore applies. The shifted graph is positive in squared speed by the original tests and the local face checks.

## Exit and time

For any exit mass $N\ge1+\delta$, rescale the entire physical mass and throttle by $(1+\delta)/N$. This changes neither the flight nor its time and places the exit at physical mass $1+\delta$. The graph argument for this exit is $1+\delta+\epsilon$. Test the complete outward section at $\delta=0$ for the speed ceiling. For a strict time lower bound choose $\delta>0$ giving a verified ceiling strictly below the speed target. Then $N<1+\delta$ and $T>(n_i-1-\delta)c/b$. In particular the excess used in this fuel calculation is the **physical** excess $\delta$, with the offset already subtracted.

On the exact radius use the constant part of the local correction from angular knot 13 to the midpoint of knots 15 and 16 and the raw trace elsewhere. The two terminal queues use the same section at this setting, retained as a check of the discrete angular logic. There are 1,920 queue nodes in total and 960 distinct tests per section. The 108-bit integer implementation independently bounds the maxima. The earlier outward displacement and the translated mass are separate deductions. The two gains must not be added.

## Replay

The top-level dispatcher assembles an isolated directory and selects the exact primary dual.cpp for each run. In an isolated copy with that file and the indicated input data, run

    python derive.py
    sh build.sh lift
    sh build.sh shift_tent
    sh build.sh section
    python proof.py c15 246 172
    python negative.py c15

Use the matching tag, offset_ppm and excess_ppm of results/TAG.json. These integers are checked, not fitted by the proof. This additional procedure starts at C15. No sign-only reference is used as a strict input.
