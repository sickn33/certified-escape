# Quantitative clearance from a strict contact margin

## Statement

Let $W$ denote a verified composite graph, equal to the raw grid plus neural network on $z\ge0$. Require a strict contact test below $-10^{-3}$ at both throttle endpoints for every incident formula of $W$. This premise is indispensable. The sign-only reference does not qualify. Its numerical value is reported separately.

For $z\ge0$ use
\[
 f(z)=\min(27z/25,\ 1/10+9z/10),\qquad \kappa=998/10^6 .
\]
Under the derivative tests below every admissible trajectory satisfies the stronger bound $e\le W-\kappa x f(z)$ on the outward half. The graph is unchanged on incoming arcs. Its two pieces agree at $z=5/9$ and the correction vanishes at $z=0$, including at the circular start. The original, learned graph is the object tested at margin $10^{-3}$. Its quantitative consequence uses strict negativity after spending part of that margin. It would be inaccurate to attribute a second margin of $10^{-3}$ to the displaced graph.

## Proof

Write $P=1-z^2$, $Y=W+2/x$ and write $f=a+d z$ for either active piece. Consider a possible deficit $k x f$ with $0\le k\le\kappa$. Set $V=Y-kxf$, $G=W_z-kxd$, $N=dY-fW_z$ and $H=\sqrt{4+P(G/V)^2}$. Let $r_i(k)$ be the two outgoing contact rates on that level. In the unpowered case
\[
 r_0(k)=-z(W_x-kf)-P G(1/x-1/(x^2 V)).
\]
In the powered case add $(b/n)H+bW_n/(c\sqrt{V})$. Since $dV-fG=N$ and $zf+Pd=d+az$, direct differentiation gives
\[
 \partial_k r_0=d+az-\frac{P N}{xV^2},
\qquad
 \partial_k r_1=d+az-\frac{P N}{xV^2}
 \left(1+\frac{b x^2 G}{n V H}\right)+
 \frac{b x f W_n}{2c V^{3/2}}.
\]
Use $n\ge1$ and $H\ge2$. The common upper bound below holds if $V>0$, $N>0$ and $2V+b x^2\min(G,0)>0$:
\[
 R=d+az-\frac{P N}{x V^2}\left(1+\frac{b x^2\min(G,0)}{2V}\right)
   +\frac{b x f (W_n)_+}{2c V^{3/2}}.
\]
At every state the C++ test encloses $R$ simultaneously for the full interval of $k$ and proves $\kappa\sup R<10^{-3}$ on each accepted box. Hence $r_i(\kappa)\le r_i(0)+\kappa\sup R<0$. The same first-contact argument as for the original graph applies. All pieces incident at zero and the hinge satisfy a strict sign. Positivity of $V$ precludes a first contact at zero speed. Interior signed flight paths and arbitrary measurable commands are allowed.

## Coverage and terminal test

The program wedge.cpp takes one root per grid cell on the outward half and covers $s\in[0,1]$ in each. It takes both possible mass derivatives at a hinge. For the grid field and its angular derivative, the hull of the two layers and the enclosure via their difference both contain the true interpolant. Their intersection is valid. When an angular box straddles the kink the derivative test uses both closed pieces. Every split covers the parent, and every arithmetic endpoint uses MPFR with directed rounding.

At each outward state the displaced graph is the maximum of the two graphs with the affine formulas extended to the full angular interval. Thus the supremum is the larger of the two separately enclosed suprema. The two terminal queues in exit_bound.cpp use the same normalized dry-mass section and shell $1\pm10^{-6}$ as the original certificate. Each uses 960 boxes. The stand-alone integer implementation checks the two maxima with a different enclosure of the hyperbolic tangent. Its output on the exact surface is diagnostic. The printed upper endpoint uses the full padded shell.

## Replay

Run sh reproduce.sh from the extracted directory. The script first verifies the archive, checks the identity of the grid and network, replays the original strict certificate including its separate feasible trajectory, and then checks the quantitative bound. The original replay is the expensive step. The small clearance test alone does not establish a ceiling. All SHA-256 files protect reproducibility and cannot establish the validity of a differential inequality.
