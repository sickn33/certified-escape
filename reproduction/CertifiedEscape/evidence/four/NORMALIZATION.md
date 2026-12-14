# The terminal mass may be fixed without excluding flights

Let a feasible path end with normalized mass $N\ge1$. On its entire time interval set $m(t)=n(t)/N$ and $\lambda_*(t)=\lambda(t)/N$ and preserve the thrust direction. Then $m\ge1$, $0\le\lambda_*\le1$ and
\[
 \dot m=-b\lambda_*/c,\qquad
 b\lambda_*/m=b\lambda/n .
\]
This construction preserves position, velocity, flight time and all radial constraints exactly. Its initial mass is in $[1,n_i]$ and its terminal mass equals one. To bound trajectories of the prescribed initial mass from above it is sufficient to prove the barrier for this larger set of circular starts and the terminal section at $n=1$. The argument uses throttle freedom. It does not assert attainability after changing the initial mass.

The verifier normalized.cpp encloses $W_R+1/x$ on $711/100000\le x\le712/100000$, $z=0$, over both grid endpoints and a single enclosing neural interval $0\le s\le1$. Convex interpolation bounds the grid for every mass. The rational check in normalized.py locates the actual circular radius in this interval. The test covers the same outer shell $1\pm10^{-6}$ with every outward $z\in[0,1]$ in the dry-mass section. Every HJB test remains on the entire original grid and both mass branches through infinite mass. The reference grid still gives 1735.461 m/s in this terminal check. An unscaled all-mass bound, when given, is identified separately.
