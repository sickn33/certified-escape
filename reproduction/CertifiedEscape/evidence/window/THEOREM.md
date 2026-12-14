# A uniform bound over a continuum of last-leg durations

Use the definitions and units in Sections 10–12 of the manuscript. A bound on the length of the last outward leg only affects the segment after the last zero of radial velocity. Launch can be arbitrarily early.

Let \(S_\tau\) denote the supremum when the length is **at most** \(\tau\), in the nondimensional units of the dynamics. Put \(v=(100\tau-5)/7\) and define
\[
 {\cal P}(\tau)=816.960+215.815v-11.308v^2+2.258v^3 .
\]
For every \(\tau\in[0.05,0.12]\),
\[
 {\cal P}(\tau)<S_\tau\le {\cal P}(\tau)+0.410\quad\mathrm{m/s}.
\]
The same interval holds if the total flight time is prescribed to equal the full burn time and the engine is always on. The derivative of \({\cal P}\) is strictly positive on this interval. At the four individual horizons in the manuscript the separately verified intervals are much narrower.

## Exact last-leg lengths

Consider first a particular length \(t\in[j/400,(j+1)/400]\), for any \(20\le j<48\). For \(j<32\) use the base graph P08, for \(32\le j<40\) use P10 and otherwise use P12. Write \(T\) for the corresponding base horizon, \(s_0=400T\) and \(a_0=1-(j+1)/s_0\). The entrance clock is
\[
 a=1-t/T=a_0+\lambda/s_0,\qquad 0\le\lambda=j+1-400t\le1 .
\]
The symbol \(\lambda\) denotes interpolation only in this note. Full burn is allowed throughout.

Use the same radial localization, mass normalization, clock coordinates and inlet planes as the enclosing horizon. If \(e_f\le 1+4t(K+2T)\) the new exit tests already prove the claim. Otherwise the integrated work bound over the actual length ensures \(e>1\) throughout the leg. The original domain applies, with \(0\le y\le q-a\) in place of \(y\le q\). Indeed, at time \(q\) after entrance the actual elapsed time is \(T(q-a)\). The upper bound on the average of \(\dot P_r\) up to this time is at most \(M/T\), by the same increasing quadratic majorant used in the original derivation. Thus the enlarged parameter-independent domain with
\[
 a_0\le q\le 1,\qquad y\le q-a_0
\]
covers the required domain and is covered by the original base proof. Retain the original upper factors for \(r,u\).

## Continuing the neural comparison

Let \(B\) denote the frozen 69-parameter neural graph including its prescribed background. It has a certified residual margin of \(10^{-3}\) in the normalization of Section 12. For \(i=0,1\) use
\[
 C_i=k_i(q)r+l_i(q)y+m_i(q)u-\delta_i(q),
 \quad h_i=\frac T M l_i-\frac{T^2}{L_t}(1-q)k_i.
\]
Use \(B+C\) with \(C=(1-\lambda)C_0+\lambda C_1\) and take the same mixture for \(h\). The interpolation parameter is constant along each flight. Each coefficient file gives the degree \(d\) followed by two rows of binary64 data, interpreted as dyadic rationals. A row gives three groups of \(d+1\) Bernstein controls in \((q-a_0)/(1-a_0)\), followed by \(j+2\) values of \(\delta_i\) and \(j+1\) right derivatives at the left ends of its time pieces. On piece \(k\), for \(\xi=s_0(q-a_0)-k\) between zero and one, use
\[
 \delta(\xi)=z_k+\xi\left[\frac{w_k}{s_0}+\xi\left(z_{k+1}-z_k-\frac{w_k}{s_0}\right)\right].
\]
This construction is continuous without relying on equality of rounded polynomial coefficients. All pieces are checked closed at both ends.

Inlet tests use \(q=a\) directly with \(y=0\) on each of the 256 certified planes. Both duration and the two free physical coordinates range over intervals. There is no need to propagate the inlet in \(q\) by a monotonicity assumption on the new graph. Exit tests use \(q=1\), \(r=u=0\), \(0\le y\le1-a\) or the enclosing \(1-a_0\). Compare to \(({\cal P}(t)+0.410)^2 R/(10^6\mu)\) and also check the low-energy cutoff. For a shorter leg of length below \(0.05\), P05 with the sign shift gives at most \(817.000\) m/s, less than the proposed upper at \(0.05\). Monotonicity then supplies the upper for every allowed maximum duration.

## Two different proofs of the differential inequality

Write \(d=d_B\), \(X=B+1/x\), \(Y=B+2/x\), \(P=P_r\), \(\gamma=b/n\), \(\kappa=20bT(1-s)^2/(cS_m)\) and define
\[
 N^2=4T^2Y-4TPd+x^2d^2,\qquad
 G=4T^2C+h[x^2(2d+h)-4TP].
\]
Put \(N'=\sqrt{N^2+G}\) and
\[
 A=10^{-3}T\sqrt{Y}+C_q+dC+h(X+C)-\kappa C_u .
\]
The base strict inequality implies the sign inequality on the new graph if
\(\gamma(N'-N)< A\). This is a sufficient condition. It preserves strict sign, without claiming the original quantitative margin for the continuation. In both implementations verify \(B+C>0\), \(V=Y+C-P^2/x^2>0\), and positivity of the additional powered term relative to coast. The latter follows from
\(2T\gamma\sqrt V+\kappa(B_u+C_u)>0\). This quantity is concave as a function of interpolation parameter. It suffices to check endpoint lower bounds. The endpoint thrust cases cover all throttle choices.

**C++17 and MPFR.** The checker in transport.cpp uses the exact quotient \(N'-N=G/(N'+N)\). At fixed state, take a lower bound \(V_*>0\) for both endpoint values of \(V\). For differences \(\Delta C=C_1-C_0\) and \(\Delta h=h_1-h_0\), add the following upper allowance to each endpoint value of \(\gamma(N'-N)-A\),
\[
 \frac14\max\left(0,\Delta C\,\Delta h+\frac{bT(\Delta C)^2}{4V_*^{3/2}}\right).
\]
To see this, write \(N'\) as the Euclidean norm of
\((2TP/x-x(d+h),2T\sqrt{V})\).
The first component is affine. The second lies above its chord by at most
\(\lambda(1-\lambda)T(\Delta C)^2/(4V_*^{3/2})\), by the second derivative of the square root. Apply the triangle inequality and add the exact interpolation error of \(-hC\). Use \(\gamma\le b\). Each endpoint residual is bounded both directly and by its center value plus a first derivative enclosure. The added allowance uses only whole-box bounds. In particular it is never evaluated just at the center. All scalar elementary operations of the interval kernel are rounded outward by MPFR at 53 bits.

**Python and Arb.** The independent square.py uses 112-bit ball arithmetic, different coordinates for splitting, and no chord allowance. First check \(\gamma N+A>0\) via the three quadratic Bernstein controls in \(\lambda\). Now squaring preserves the inequality. The required polynomial is
\[
  2\gamma NA+A^2-\gamma^2 G>0.
\]
Both \(A\) and \(G\) are quadratic in the duration mixture. Their middle Bernstein controls are respectively \((A_0+A_1-\Delta h\,\Delta C)/2\) and \((G_0+G_1-x^2(\Delta h)^2)/2\). The verifier proves positivity of **all five quartic controls** over all spatial and clock boxes, using forward differentiation of the normalized parameterization. It reconstructs the tilts directly by de Casteljau evaluation and never calls the C++ implementation.

The two computations cover 28 tiles. The MPFR run visited 136,372 differential nodes, 33,314 inlet nodes and 892 terminal nodes. The independent Arb run visited 521,220, 48,936 and 1,258 respectively. The base differential proofs are required separately. Node counts are specific to the implementations and include internal subdivisions.

## Flights for every length

In each interval \([j/100,(j+1)/100]\), \(5\le j<12\), interpolate five trajectories at equally spaced values of the parameter. Data for adjacent families share their endpoint trajectory. For each of the two consecutive arcs use 192 pieces with a common local time coordinate \(\theta\in[0,1]\). Interpolate the first arc duration as a polynomial of degree at most four, and use the exact affine duration \(t\) for the final arc. Write \(H\) for the duration of a piece of the given arc. At each parameter node build quintic radius and cubic transverse velocity polynomials \(x,w\) with endpoint data \(x,Hp,H^2\dot p,w,H\dot w\). Then interpolate their coefficients in duration. The physical transverse speed itself is interpolated, with a derivative in normalized time. The zero radial speed at the join and the identical seam data at every interpolation node give exact matching on the full parameter interval.

With primes denoting derivatives in \(\theta\), define
\[
 R_1=x^2x''+H^2(1-xw^2),\qquad R_2=xH(xw)'.
\]
The physical accelerations are \(R_i/(x^2H^2)\). The necessary strict clearance for the prescribed mass law follows from positivity of
\[
 b^2x^4H^4-\overline n^2(R_1^2+R_2^2),\qquad
 \overline n=1.0000001+\frac b{62.58262}(\text{remaining time}).
\]
The two verifiers in lower.py and alternate.py obtain positive Bernstein ordinates for this polynomial in both time and duration. One multiplies weighted Bernstein controls with integer coefficients, the other reconstructs ordinary polynomials from the endpoint conditions, then changes basis by rational matrices. Both use 3,118,080 force ordinates over 2,688 bivariate pieces. They check the radial bounds, \(w>0\), \(x'>0\) on the last arc after its start, the upward exit at \(x=1\) and the strict speed comparison after squaring. At the initial point of the last arc the zero constant ordinate is permitted and the other radial derivative ordinates are strictly positive. On the preceding arc \(x<1\). These are conditions over the continuum, including all interpolation nodes.

The two arcs together last less than \(0.56\) time units. At \(x_a=0.99999999\) the first transverse speed lies in \((1.5,1.667)\). The two verifiers check that the \(3/2\)-unit ramp in mission/THEOREM.md works uniformly over these ranges. Its preceding spiral and waiting phase have the time and thrust clearances already proved there. Apply the finite-interval switching argument of the mission proof. It yields the required full-power flights without changing any radial state or endpoint velocity. The clocks therefore give actual lower bounds, including when total time is prescribed to be the full burn time.

## Reproduction

The dispatcher copies this directory into temporary storage. It regenerates the clock domains and input tables from four/ and checks identity of neural parameters. The evidence assumes the original P05, P08, P10 and P12 checks, and the common waiting, spiral and ramp proof in mission/. For the isolated continuation stage use

    python replay_window.py all 8 ../four

The ledger setting reruns the MPFR proof, both exact lower proofs, and 29 negative controls. It only reconciles the saved second differential proof. The final and all settings also rerun the independent squared proof. Results are in results/continuum.csv.

For numerical discovery, paths.py uses anchors.json obtained from the four path searches and the command "python paths.py 192 0.000018 20 48". Use learn.py with results/approx.txt present for the sequential linear programs. The search compares three time-polynomial degrees on each interval, with the original P models fixed. It is an auxiliary optimization after the GPU training of P, distinct from that training. The proof uses the exported coefficient files and has no dependence on solver determinism.
