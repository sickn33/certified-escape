# Benchmark and provenance

The physical case is the last row, numbered 319 from zero, in Niccolò Lucioli,
[Computer-Assisted Barrier Certificates for Certified Non-Reachability in
Low-Thrust Orbital Escape](https://github.com/sickn33/first-exit-reachability-barriers/releases/tag/v1.0.0),
version 1.0.0 (2026), [Zenodo deposit](https://doi.org/10.5281/zenodo.24650146).
The reference target was 1.738 km/s. The archived table uses 8 NEXT-C units,
1.888 N total nominal thrust, 4190 s specific impulse, 3228 kg initial mass
and 2028 kg dry mass. The present paper takes the supremum of the excess
speed for that vehicle under the equations stated in Section 2. It also
examines explicit restrictions on the last outgoing leg and on the entire
flight. No earlier flight classification is a premise of any new bound.

The public 12 by 14 certificate reports 1736.935 m/s. The primary numerical
control in the present experiment is the finer 18 by 20 fixed grid supplied
to the authors, reproduced here in evidence/plain8/best.json. It reports
1735.461 m/s in the zero-readout experiment. The SHA-256 digest of this file
is `3ee48af8a2be0b887d118162129c6c21f06d72299cb1989dcdcfd2d15eb24aa9`.
The finer grid is held fixed across the autonomous tests. Its synthesis
is outside this comparison. Both initial inclusion and terminal bounds
are recomputed. The public 12 by 14 ceiling is background and is not
presented as a new calculation in this package.

The original reproduction artifact identifies its executable sources as
MIT licensed and its data and manuscript as
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original
author is credited above. The original software notice is included in
License-original-MIT.txt for the verification code on which the grid
evaluation and contact checking are based. Changes here include neural
values and derivative enclosures, MPFR primitives, extra analytic
comparisons, the finite-time domain, terminal postprocessing,
independent checkers and new certificates. This credit describes the
earlier material and does not assign a license to this new manuscript
or its new results. External libraries retain their own terms.
