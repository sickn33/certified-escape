# Why an unrestricted contact test costs accuracy

## Statement

Let $F=W_g+\Delta$ be continuous, with smooth extensions on finitely many closed pieces. Use the fixed tensor table, the exact binary64 span of 0.1 and the full dry exit section of the paper. Impose $r_1\le0$ at every positive-speed contact for every incident formula, including the dry limit. There is no assumption on $r_0$, the initial test, the size of the network, or even the existence of a network. The following two restrictions each concern the correction at just **one** point.

Probe | incoming radial speed | transverse speed | condition at the start | forced trace in m/s
---|---:|---:|---:|---:
near | $-0.0945$ | first knot of near.json | $\Delta\ge-2/3$ | $>1730.797134$
far | $-0.152$ | first knot of far.json | $\Delta\ge-0.0681$ | $>1732.419589$

Both have $x=0.99999999$, $z=p/\sqrt{p^2+w^2}$ and $n=1+bT/c$, with exact decimals for $w,T$ in the respective file. Thus a trace of $1730.775385$ m/s or less requires a correction below $-2/3$ at the near point. A small global amplitude budget is incompatible with that goal under the unrestricted powered test. This restriction does not apply to a graph that imposes a second incoming comparison to exclude these points.

## Proof

Read the 4097 five-tuples as radius, radial speed, radial acceleration, transverse speed and its time derivative. Interpolate the radius by quintics and transverse velocity by cubics with the prescribed endpoint data, on equal subintervals of $[0,T]$. Specify mass **separately** as $n(t)=1+b(T-t)/c$. In the local orthonormal polar frame the prescribed velocity requires
\[
 a_r=\ddot x-w^2/x+1/x^2,\qquad
 a_t=\dot w+\dot xw/x .
\]
Integer Bernstein inequalities on every piece prove $R_E/R<x<1$ before the endpoint, $w>0$ throughout, a strict outward crossing at $x(T)=1$ and
\[
 x^4 b^2-M(t)^2[(x^2a_r)^2+(x^2a_t)^2]>0,\qquad
 M(t)=1.0000001+b(T-t)/62.58262>n(t).
\]
In particular $\|\mathbf a\|<b/n$. A prescribed mass rate $-b/c$ with this interior force is a **comparison curve**, with no assertion of physical attainability. At a putative first contact with $e=F$ the mass term is exactly the one in $r_1$. The coefficient of acceleration in $(\dot e-\dot F)/v$ has norm at least two by orthogonality. The strict disk inclusion therefore gives a strictly negative derivative for every incident formula even with a weak powered test. The first-contact proof in the paper applies up to and including the last point.

For the initial sign, the exact table and certified square root give $W_g+2/x-p^2-w^2>0.672292016$ and $>0.068143272$ respectively. Each exceeds the admissible loss in the statement. In particular the far comparison holds with $-0.0681$ and therefore also with $-1/15$. The sharper amplitude test in `secant/amplitude.py --range` proves that C18 is within the former budget even where the latter fails. Strict comparison then forces the dry trace to exceed the exit speed of the probe. The exit speeds rounded down to nanometres per second are 1730797134873 and 1732419589970. Neither is a lower bound for a flight from the specified orbit. Indeed both starting states violate the first incoming comparison. At these points $p^2>0.0088$ while $H\le 2(L-x)(2+0.001+1/(Lx))<0.00002$, using $K\ge0$, $0\le Q_c\le1$ and the nonnegative loss term.

## Replay

Run the following inside this directory, keeping the sibling witness directory.

    python check.py
    python independent.py
    python negative.py

The first evaluation uses exact rationals, a square-root bracket of width $10^{-20}$, the Bernstein hull of the angular quadratic over its narrow interval at both mass endpoints and power-polynomial products for the force inequality. The second uses a 192-bit Arb evaluation of the tensor at the point, independent Bernstein differentiation and binomially weighted integer convolutions. Both check the reference table digest. The mutation suite checks 21 failures. To regenerate candidates separately, run build_paths.py with NumPy and SciPy in a scratch copy. The boundary-value solve plays no role in the inequalities.
