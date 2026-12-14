# Lower bounds on all graphs using the specified timed inlet

## Question

Fix one horizon, its coordinate transformation and the 256 affine inlet majorants computed from past.json and improved/second.json. Fix a normalized rate tolerance $\eta$ of either zero or $1/1000$. Consider every continuous piecewise smooth graph $B(r,y,u,q)$ obeying the graph test of the article at that tolerance. Require the two rates $R_0,R_1\le-\eta$ at every incident formula, including boundary values, and require $B(r,0,u,0)$ to majorize the selected inlet planes on their closed rectangles. Take the output to be the larger of the cutoff speed and the speed derived from the full terminal maximum at $(0,y,0,1)$ for $0\le y\le1$.

The lower bounds here apply with arbitrary basis functions, network widths or spatial resolution. They need no condition on $B_q$ on its own. Changing the inlet, the domain or the evaluation rule can change these bounds. They are **not** lower bounds on a physically attainable exit speed. A required inlet plane is an upper bound on the physical energy at entry and can include unreachable states.

## Probe curves

The constants, when expressed in SI or kilometre units as in the manuscript, are exact decimals. $b$ and $c$ are the dimensionless thrust and exhaust speed. Take $\gamma=b/62.582621$, $n(t)=1+\gamma(T-t)$ on $0\le t\le T$, and $\lambda=\gamma c/b\in(0,1)$. For the sign-only test put $\delta=0$, and for the strict test put $\delta=49999/10^8$. Prescribe $x(t),w(t)$ with $p=\dot x$, where $w$ is transverse velocity. Use
\[
 A=x^2\dot p+1-x w^2,\quad C=x^2(\dot w-\delta)+xpw,\quad
 n^2(A^2+C^2)<x^4\gamma^2 c^2 .
\]
This allows the artificial acceleration to be written as $\mathbf a+(0,\delta)$ in the polar frame, where $\|\mathbf a\|<b\lambda/n$. The direction need not correspond to a physical full-norm command. Its inner product with an arbitrary vector is bounded by the maximum over a command of norm $b\lambda/n$. This is precisely what the graph inequalities require.

The added transverse acceleration changes neither $\dot P_r$ nor $\dot n$ at a fixed state. The variables $r,y,u,q$ therefore have the same instantaneous derivatives as in the unaugmented test for $\mathbf a$. At a contact the normalized excess rate $\frac{1}{T\sqrt{Y}}d(e-B)/dq$ is at most
\[
 (1-\lambda)R_0+\lambda R_1+2\delta w/\sqrt{Y}\le-\eta+2\delta\le0 .
\]
In fact the first inequality is strict. The coefficient of the transverse component in $d(e-B)/dq$ is $2Tw>0$ and the disk test is strict. The entrance at $q=0$ has $y=0$ and energy strictly below its prescribed plane. Since the curve stays in the test domain, every incident derivative prevents first contact. The terminal graph must report a speed strictly above the probe speed. This argument also applies at $\eta=0$ with non-strict graph inequalities.

## Exact checks

Each file named by horizon and mode has 96 Hermite pieces. Fields are radius, radial speed, radial-speed derivative, transverse speed and transverse-speed derivative. Mode 0 means the sign-only test and mode 1 the strict test. Data are rational strings. In trace.py a power basis with integer numerators gives exact endpoint identities and positive Bernstein signs on the closed pieces. The mass path has $20\gamma T<H_t$, so $u\le(1-q)(1+H_tq)$. Indeed $(1+H_t)/(1+H_t(1-q))\le1+H_t q$. For $P_r=xp$ the power check verifies
\[
  0<\dot P_r<\min(2L_t/T^2,M/T).
\]
Since $P_r(0)=0$ and $x(T)=1$, integration gives $0\le y\le q$ and $0\le r\le(1-q)^2$. This is sufficient for the required domain.

In alternate.py direct Bernstein products computed with FLINT form all three domain inequalities, including the endpoints where several ordinates vanish. They also recompute the thrust, initial and terminal tests with an independent representation. Both implementations recover the same nanometre-per-second truncation. For each horizon the replay additionally rejects ten mutations. The upper endpoint for comparison is rounded up to the nearest millimetre per second. The difference in the last column below is an upper bound, rounded toward positive infinity to six decimal places.

| $T$ | Floor at zero margin | Floor at $10^{-3}$ | R ceiling | Excess above strict floor |
|---:|---:|---:|---:|---:|
| .05 | 816.989488 | 817.014633 | 817.036 | .021367 |
| .08 | 907.608495 | 907.646758 | 907.678 | .031242 |
| .10 | 966.266644 | 966.313184 | 966.334 | .020816 |
| .12 | 1023.901884 | 1023.956424 | 1024.020 | .063576 |

All entries in the last four columns use m/s. These four comparisons exclude any improvement as large as 0.064 m/s from changing only the representation or the training optimizer while retaining the stated test.

## Replay and optional discovery

Run cases.py in the four/ directory as explained in README.md. Selecting a horizon also selects both probes and verifies both routes when that horizon has a second-table checkpoint. The actual probe result is stored in probe-results.json.

For optional discovery, work in a disposable copy of four/ and run python improved/limit/prepare.py. Move seeds.txt to an empty directory together with explore.py and design.py. Run explore.py there with CuPy on a CUDA device, then design.py with NumPy and SciPy. The first fits a constant and a linear adjustment to the acceleration-angle profile using the location of radial rest as a shooting variable. Each of the eight searches considered 96,512 parameter triples before rejection. The second solves for the radius endpoint again and emits the rational knots. Device selection and numerical shooting play no role in the proof. Only the displayed inequalities on the released knots and the exact boundary comparisons enter the result.

