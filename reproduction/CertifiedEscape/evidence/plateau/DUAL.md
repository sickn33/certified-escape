# Mixed cells and nonnegative multipliers

Write $R$ for one of the raw HJB residuals and $\ell=-1/1000$. Every root is a full cell, mass coordinate and control mode. Every subdivision replaces a closed box by two closed child boxes covering it. The comparison test is used only when the entire box has $z<0$.

Let $f=Y_R z^2-2rA$ and $g=Y_R z^2-H_1$ for the physical comparison in GUARD.md. For the variants using a positive part, $g=Y_R z^2-H$ and $g\le f$ on physical states. If both $f,g$ are strictly positive only the analytical graph can be active. A raw graph contact therefore implies $f\le0$ or $g\le0$. When neither branch can be removed by its direct interval enclosure, the checker proves both implications
\[
 f\le0\ \Longrightarrow\ R<\ell,\qquad
 g\le0\ \Longrightarrow\ R<\ell.
\]
It first tries to prove the unconditional bound on the unmasked raw function, by interval evaluation or a centered Taylor formula. Further tests apply only when the entire box has a strictly positive raw squared speed.

For either $d=f$ or $d=g$, and any nonnegative scalar $\rho$, the set $d\le0$ satisfies $R\le R-\rho d$. With midpoint $m$ and box $B$ an upper enclosure of the latter function is the upper endpoint of
\[
 R(m)-\rho d(m)+\sum_i(B_i-m_i)
          \left([\partial_i R](B)-\rho[\partial_i d](B)\right).
\]
A positive lower enclosure of $d$ also discharges that implication. The ratio of two gradient midpoints proposes $\rho$. The numerical ratio never needs to be accurate, provided that the finite nonnegative binary64 number is used as the same exact constant in the interval calculation. The checker may choose different multipliers for different modes, boxes and implications. A rounded-down negative threshold enforces the required strict margin.

The initial midpoint and gradient evaluations use the raw smooth expression throughout the box. In a clipped comparison expression the slope at a switch is enclosed by the hull of both incident slopes. This bounds increments along a line by integration of the almost-everywhere derivative. If a clip is already constant on the full box its identically zero derivative on that restriction suffices. No sampled sign is propagated to the rest of the box.

The final build dual.cpp uses mp.h for every arithmetic and transcendental endpoint. The fast screening build uses a different arithmetic header and cannot promote a result into the certificate ledger. The DOMINATED diagnostic counts both direct exclusions and boxes closed by the two implications. It is not a count of physical states. A box limit, depth limit, incomplete input, or incomplete set of roots prevents a positive replay.
