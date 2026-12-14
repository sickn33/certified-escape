# Launch-to-exit time and realization at full power

These statements use the planar two-body equations and the scales in Section 2.
In particular, longitude is free at exit and there is no slew, eclipse, duty-cycle,
attitude or minimum-switch-time constraint. They apply to the archived five lower
paths. Only the free-time lower target is used in the necessary-time argument.

## A constructive launch with a finite deadline

Put \(n_i=3228/2028\), \(b=0.001888R^2/(2028\mu)\) and
\(c=41.0898635/\sqrt{\mu/R}\). The longest time for which this spacecraft can
continuously use unit throttle is
\[
  T_B=(n_i-1)c/b,\qquad
  \frac{RT_B}{86400\sqrt{\mu/R}}
   =\frac{1200(41.0898635)}{86400(0.001888)}
   =\frac{82179727}{271872}\ {\rm days}.
\]
Prescribe \(n(t)=1+b(T_B-t)/c\). On a smooth piece with radius \(x>0\),
radial speed \(p=\dot x\) and transverse speed \(w\), the inverse acceleration is
\[
  a_r=\ddot x-w^2/x+1/x^2,\qquad a_t=\dot w+pw/x.
\]
We first construct a reference pair \((x,w)\) with the desired endpoint data and
\(\|(a_r,a_t)\|<b/n(t)\). At this stage the reference pair is only kinematic.
We subsequently impose the exact force magnitude and mass law together.

* Keep the initial circular reference orbit until the remaining time is the sum
  of the three durations below. This waiting time is positive in all five cases.
* Set \(x_a=0.99999999\), \(q_i=x_i^{-1/2}\), \(q_a=x_a^{-1/2}\),
  \(D=q_i-q_a\), \(k=11/10\). For local time \(0\le t\le\pi D/(2k)\) take
  \(\theta=2kt/D,\ q=(q_i+q_a+D\cos\theta)/2,\ x=q^{-2},\ w=q\).
  The radius increases with zero radial speed at each end. The thrust components are
  \[
     a_r=\ddot x=6k^2\sin^2\theta/q^4+4k^2\cos\theta/(Dq^3),
     \qquad a_t=-\dot q .
  \]
  Indeed \(\sin^2\theta\le4(q-q_a)/D\le4(q-1)/D\), and
  \((q-1)/q^4\le27/256\) for \(q\ge1\). On the half with positive cosine
  we also have \(q>6\). On the other half the two radial terms have opposite
  signs. With \(D>10.84\) this gives \(|a_r|<0.45\) and
  \(a_r^2+a_t^2<0.45^2+k^2<(b/n_i)^2\).
* Over a duration of \(3/2\) at \(x_a\), linearly interpolate \(w\) from
  \(q_a\) to the initial speed of the archived path. The radial acceleration is
  monotone from zero, the transverse acceleration is constant and the mass is
  at most \(1+b(3/2+D_f)/62.58262\). Here \(D_f\) is the total duration
  of the final path, including its incoming segment. The exact endpoint checks
  in `full_power.py` suffice for this entire ramp.
* Follow the 4,096 Hermite pieces in `witness/improved.json` or the two
  sets of 384 pieces in one of `four/path/results/arc*.json`. The proof scripts
  for these paths enclose the required thrust strictly below the available
  thrust with a mass upper envelope
  \(M(t)=1.0000001+b(D_f-t)/62.58262\) in local time. At every instant
  \(n(t)\le M(t)\). The same polynomial tests certify the radial constraints,
  matching positions and velocities, and positive radial speed at exit.

## Exact realization with a finite number of direction switches

Consider one of the compact smooth pieces above. Keep the radius exactly as
prescribed, writing \(w_*(t)\) for its reference transverse speed. Define
\[
  A(t,w)=\ddot x-w^2/x+1/x^2,\qquad
  g_\pm(t,w)=-pw/x\ \pm\sqrt{(b/n(t))^2-A(t,w)^2}.
\]
At \(w=w_*(t)\) the radicand is strictly positive and
\(g_-<\dot w_*<g_+\). By compactness the radicand stays positive and the strict
inequalities hold on a uniform tube \(|w-w_*(t)|\le\eta\), for some \(\eta>0\).
Both fields are continuous and uniformly Lipschitz in \(w\) there. One-sided
endpoint derivatives of the reference pieces suffice.

Partition the piece into finitely many intervals of length less than
\(\eta/(1+\max_{t,w,\pm}|g_\pm-\dot w_*|)\) using the tube maximum.
Starting at the reference speed at the left endpoint, either field, or any
single switch between the two, stays in that tube. The constant minus and
constant plus choices end strictly below and strictly above the reference,
respectively. Use the plus field up to a switch time and the minus field
thereafter. The right speed is continuous as a function of the switch time
by continuous dependence for Lipschitz ordinary differential equations.
The intermediate value theorem therefore supplies a switch giving **exactly**
the reference right speed. Repeat at each interval and across all pieces.

With \(a_r=A(t,w)\) and \(a_t=\dot w+pw/x\), the resulting acceleration has
norm exactly \(b/n(t)\) almost everywhere. Integrating \(\dot\theta=w/x\)
recovers the longitude. The control is admissible at unit throttle, the mass
is precisely the prescribed mass, and every radius and radial speed as well as
each seam and final transverse speed is preserved. This establishes existence
with finitely many switches. The argument does not bound the number needed
in a spacecraft implementation. No approximation or closure of a reachable
set is needed. The last outward durations of the four restricted paths are
unchanged.

Consequently **each** reported speed interval also contains the supremum for
that same problem with the additional full-mission deadline \(t_f\le T_B\),
and for the further restriction to unit throttle and \(t_f=T_B\). Each
additional restriction preserves the lower witness and cannot increase the
supremum. The upper proof itself still allows arbitrary admissible throttle.

## A necessary total time from one mass slice

Let \(V_*=1729.775385\) m/s. Fix an integer \(j>0\), set
\(\delta=j/10^6\) and suppose a successful exit has mass
\(N\ge1+\delta\). Scaling both mass and throttle by
\(\alpha=(1+\delta)/N\le1\) preserves the entire trajectory and duration.
The scaled initial mass lies in \([1,n_i]\), and the terminal mass equals
\(1+\delta\). All constraints in the comparison proof are still met. Thus
a strict ceiling below \(V_*\) on just this mass slice excludes all such
exits. It is unnecessary to assume any monotonicity of the learned graph
in mass. Bisection is used only to propose the integer.

For the accepted shifted graph the MPFR program `fixed.cpp` bounds the two
angular terminal expressions at precisely \(x=1,n=1+\delta\), on all
\(0\le z\le1\). A second proof in `integer_mass.py` uses dyadic interval
arithmetic and exponential enclosures with a Taylor remainder. They must
agree on the integer nanometre-per-second bracket. Only a strictly subtarget
upper endpoint passes. The necessary flight time in days follows by
integrating \(\lambda\le1\) in the mass law,
\[
   t_{\rm days}>
    \frac{(1200-2028\delta)\,41.0898635}{0.001888(86400)}.
\]
The reported lower time is rounded down and the upper time up. Their
difference bounds the uncertainty in the infimum of possible flight times
to reach \(V_*\). This does not impose a common time on all free-time exits.

## Audit dependencies

The mass-slice test presupposes verification of the **same weights**, initial
box, contact inequality, inward comparisons and shift. The full-power argument
presupposes the five independent path proofs. The package checks these
dependencies in the complete run. The separate mission stage compares the
path hashes and weights, recomputes the bridge with rational inequalities
and with Arb on 256 cosine and 160 ramp intervals, and checks nine negative
controls. The latter include too little thrust margin, too long a spiral,
a short ramp, three bad seam values, the preceding mass integer, zero excess
and an invalid mass layer.
