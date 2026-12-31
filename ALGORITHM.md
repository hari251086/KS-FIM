# ALGORITHM.md

## 1. Overview

KS-FIM investigates a specific claim: that observability of a resident
space object (RSO), measured via the determinant of a Fisher Information
Matrix (FIM) built from range measurements, is "stronger" when computed in
Kustaanheimo-Stiefel (KS) regularized coordinates than in Cartesian
coordinates. The claim originates from a 2021 COSPAR presentation,
"Regularized Orbit Observability for Resident Space Objects" (PEDAS.1-0023
-21, H. Sellamuthu, `<research-library>\Conferences\c2021 - COSPAR\`), which
reports raw 4×4 KS-space FIM determinants many orders of magnitude larger
than the corresponding 3×3 Cartesian determinants for the same tracking
scenario. This repo builds both FIMs independently, using KSROP's own
tested `car2ks`/`ks2car` transformation as ground truth, to check whether
that comparison is methodologically sound.

Independent of every other repo under `GitHub\` except for its one real
dependency, KSROP (reused for the KS transformation and orbital-element
conversion — same reuse pattern as KS-Pc and OREM).

## 2. Problem Statement

A Fisher Information Matrix for `n` range measurements of a physical
position `r` is `F = Σᵢ (1/σᵢ²) (∂hᵢ/∂r)(∂hᵢ/∂r)ᵀ`, with `hᵢ(r) = |r - Rᵢ|`
the range to station `i`. In Cartesian coordinates, `r` is a genuine
3-dimensional state and `F` is 3×3.

The KS transformation maps the same physical position to a 4-dimensional
state `u = (u₁,u₂,u₃,u₄)` via `r = (x,y,z,0) = L(u)u`, where `L(u)` is the
4×4 Levi-Civita/KS matrix. This is the well-known **Hopf-fibration
redundancy** of KS space: `r` depends on only 3 true degrees of freedom,
and `u` carries one extra "gauge" (phase) direction that leaves `r`
unchanged. The presentation's own methodology works around this
redundancy at the *transformation* level (a `u₃=0` or `u₄=0` gauge-fixing
condition, per its "Alternate KS transformation" slide) but does not
address it at the *FIM comparison* level: it builds a genuine 4×4 `F` in
`u`-space and compares its raw determinant directly against the 3×3
Cartesian determinant for the same scenario.

**The question this repo answers**: is that comparison valid, or does it
conflate a coordinate-representation artifact (the redundant 4th
dimension, and/or unnormalized magnitude scaling between differently-
dimensioned/differently-scaled coordinate systems) with genuine gain in
observability?

## 3. Inputs

- Satellite osculating Keplerian elements `(a, e, i, RAAN, AOP, M)` — km,
  dimensionless, degrees — converted to Cartesian state via KSROP's
  `oe2car`.
- Observing-station positions, either directly in the same inertial frame
  as the satellite state (test suite) or geodetic lat/lon/altitude on a
  spherical Earth (`app/ksfim_case_study.F`, transcribed directly from the
  COSPAR presentation's own station table — Kwajalein, Ascension Island,
  SHAR, Tenerife).
- Per-station range-measurement standard deviation `σᵢ` (km).

## 4. Core Algorithm

1. **State conversion** — `oe2car` (KSROP) for the satellite's Cartesian
   state; `car2ks` (KSROP) for its KS state `u`, at the oscillator
   frequency `w = sqrt(-0.5·μ/a)`.
2. **Cartesian FIM** — `fim_build_cartesian` (`src/fim.F`): for each
   station, the range gradient is the exact analytical unit line-of-sight
   vector `(r - Rᵢ)/|r - Rᵢ|`. `F = Σᵢ (1/σᵢ²) grad·gradᵀ`, 3×3.
3. **KS-space FIM** — `fim_build_ks` (`src/fim.F`): for each station, the
   range gradient w.r.t. `u` is computed by **central finite difference**
   through KSROP's own `ks2car` forward map — `h(u) = |r(u) - Rᵢ|`,
   perturbing each of the 4 components of `u` independently. Deliberately
   numerical rather than the presentation's analytical `∂u/∂r = L(u)⁻¹/2`
   chain rule, so this doesn't silently inherit any error in that
   derivation — it re-derives the same gradient independently from
   already-tested transformation code. `F = Σᵢ (1/σᵢ²) grad·gradᵀ`, 4×4.
   **Phase 2 (issue #4)**: `fim_build_ks_analytical`/
   `range_grad_ks_analytical` provide a second, independent build via the
   textbook `dr=2·L(u)·du` differential identity — agrees with the
   finite-difference result to full displayed precision (§8), so this
   isn't just a numerical-differencing artifact.
4. **Eigendecomposition** — `jacobi_eig` (`src/linalg.F`, classic cyclic
   Jacobi rotation method, since `F` is always real symmetric
   positive-semidefinite by construction). Used instead of a raw
   determinant because a determinant can be a deceptively small-but-
   nonzero float even when an eigenvalue is genuinely zero to numerical
   precision — the actual question ("is this matrix rank-deficient") is
   an eigenvalue question, not a determinant question.
5. **Rank-corrected comparison** — `fim_reduced_det_ks` /
   `fim_reduced_det_cartesian` (`src/fim.F`): count eigenvalues above a
   relative threshold (`10⁻⁸` × largest) to get an empirical rank, then
   take the product of only those eigenvalues (not always top-3/top-3 —
   with fewer than 3 independent range directions, e.g. 2 stations, even
   the Cartesian FIM is rank-deficient, and comparing at mismatched ranks
   produces meaningless results, confirmed as a real failure mode during
   this repo's own test development — see `test/test_fim_reduced_
   consistency.F`'s header).

## 5. Key Equations / Physics

**Why the 4×4 KS-space FIM should be rank ≤ 3, not 4**: since
`grad_ks = Jᵀ · grad_cartesian` where `J = ∂r/∂u` (3×4, because `r` has
only 3 independent components), the full KS-space FIM is
`F_ks = Jᵀ F_cartesian J`. A matrix formed this way can never have rank
exceeding `rank(F_cartesian) ≤ 3`, regardless of how many stations
contribute or their geometry — this is a structural property of the
transformation, not an empirical coincidence.

**Why the "advantage" should be a predictable scale factor, not new
information**: the KS matrix satisfies the standard identity
`L(u)ᵀL(u) = |u|² I₄` — the KS map is *conformal* (a uniformly-scaled
orthogonal transformation) at any fixed `u`. Consequently, for a fixed
satellite position, the ratio `(reduced det F_ks) / (reduced det
F_cartesian)`, when both are reduced to their *matching* true rank, should
be a constant depending only on the satellite's position (via `|u|²=r`),
independent of which stations are used or how many — **not** a genuine
improvement in how well the position is determined.

**Exact closed form (Phase 4, issue #2)**: the scale factor above isn't
just constant — it has an exact, derivable value. `L(u)` being
`|u|`-uniformly-scaled orthogonal means its 3-row physical submatrix
`L₃(u)` satisfies `L₃(u)L₃(u)ᵀ = |u|² I₃`, i.e. all 3 singular values of
`L₃(u)` equal `|u|` exactly. Since `F_ks = Jᵀ F_cartesian J` with
`J = ∂r/∂u = 2·L₃(u)` (the `dr=2L(u)du` identity from issue #4's
analytical gradient), `F_ks`'s nonzero eigenvalues equal
`4|u|² · (eigenvalues of F_cartesian)` exactly. Combined with the KS
regularizing identity `|u|² = r`:

```
reduced_det_ks / det_cartesian = (4·|u|²)³ = 64·r³
```

exactly — independent of station geometry, count, or σ, a single number
determined entirely by the satellite's instantaneous distance from the
primary. Verified to `~1e-8`–`1e-10` relative precision across 10 varied
orbits/station geometries (`test_fim_ratio_formula`) and at all 144 sample
points across 2 full revolutions of a real case-study object
(`ksfim_timeseries`, §6, §8).

## 6. Outputs

`app/ksfim_case_study.F` prints, per case-study object: the 4 KS
eigenvalues (descending), the empirical rank, `det(F_cartesian)`, the raw
4×4 `det(F_ks)` (the quantity the original presentation reported), the
rank-corrected reduced `det(F_ks)`, and both the raw and corrected
KS/Cartesian ratios — so the inflated raw number and the corrected one are
visible side by side rather than the corrected analysis replacing the
original silently.

`app/ksfim_timeseries.F` (Phase 4, issue #2) tracks object 35497 (Ariane 5
ESC-A) across 2 full orbital revolutions (144 sample points, mean-anomaly-
stepped Keplerian propagation via `oe2car`), printing at each step `r`,
`rank_c`/`rank_ks`, the raw and rank-corrected determinants, the actual
`reduced_det_ks/det_cartesian` ratio, and the closed-form-predicted
`64·r³`, plus the max relative difference between them over the whole
series — both to `stdout` (summary) and `output/ksfim_timeseries_35497.csv`
(full series, one row per sample).

`app/ksfim_ekf_study.F` (Phase 6, issue #5) runs the sequential EKF-style
study described in §5's Phase 6 writeup, printing a summary (max
condition-number relative difference excluding the step-0 numerical
outlier, count of rank mismatches, and an explicit INCONCLUSIVE verdict
with the jagged-vs-smooth diagnostic) plus the full per-step series to
`output/ksfim_ekf_study_35497.csv` (`r`, `rank_cart`/`rank_ks`,
`cond_cart`/`cond_ks`, relative difference).

## 7. Complexity & Performance

Trivial — small dense linear algebra (3×3/4×4/6×6/8×8 matrices), no
optimization loop; the EKF study (Phase 6) does 144 sequential
finite-difference STM evaluations plus small Gauss-Jordan inverses, still
well under a second. Single-threaded; the 4-core cap (`GitHub\CLAUDE.md`
§1) is not a binding constraint here.

## 8. Validation & Accuracy

3/3 (`test_fim_cartesian`, hand-computable orthogonal-LOS geometry),
24/24 (`test_fim_ks_rank`, 3 orbital regimes × 4 station counts each,
checking both rank and eigenvalue-gap magnitude), 1/1
(`test_fim_reduced_consistency`), 9/9 (`test_fim_analytical_vs_fd`,
Phase 2, issue #4), 4/4 (`test_timeconv`, Phase 2, issue #3), 4/4
(`test_fim_geo_edge`, Phase 3, issue #1), 20/20
(`test_fim_ratio_formula`, Phase 4, issue #2), 10/10
(`test_fim_condition_number`, Phase 5, issue #5), 12/12
(`test_dynamics`, Phase 6, issue #5 — exact-flow round-trip, energy
conservation, and the `2·L3(u)·(du/dr)=I3` right-inverse identity), 3/3
(`test_kalman`, Phase 6 — scalar Kalman update vs. a hand-computable 1D
case, trace/symmetry sanity), 2/2 (`test_mat_inverse`, Phase 6 —
Gauss-Jordan inverse vs. `A·A⁻¹=I` for 3×3/4×4) — **92/92 passing**.

**Empirical findings** (this repo's own runs, not carried over from the
presentation):
- `test_fim_ks_rank`: across LEO/GTO/high-eccentricity test cases and 2-5
  station counts, `rank(F_ks)` is *exactly* `min(nstat, 3)` in every case
  — never 4. Where a 4th eigenvalue exists numerically, it is 8-18 orders
  of magnitude smaller than the largest (e.g. `3.7×10⁸` vs `-7.1×10⁻⁹`) —
  consistent with floating-point noise around a true zero, not a genuine
  information direction.
- `test_fim_reduced_consistency`: for one fixed satellite position, the
  rank-corrected ratio `reduced_det_ks / reduced_det_cartesian` across 5
  station configurations spanning 3-4 stations, very different geometries
  and σ values, was **`3.7257368×10¹⁴` in every case, agreeing to 7-8
  significant figures** (max relative deviation `5.2×10⁻⁸`). This is a
  quantitative confirmation that the KS/Cartesian ratio is a fixed
  function of satellite position, not of the tracking geometry — exactly
  what a coordinate-scaling artifact predicts, and not what a genuine
  observability improvement from station geometry would look like.
- `ksfim_case_study`: reproducing the presentation's own 4 HEO objects
  (35497, 37151, 39615, 42928) with its own published orbital elements,
  station table, **and (Phase 2, issue #3) each object's own real
  observation epoch, with stations placed via genuine GMST rotation**
  (`src/timeconv.F`) instead of the earlier fixed-offset simplification —
  `rank_est = 3` in all 4 cases, with the 4th eigenvalue `10⁻⁸` to
  `10⁻¹⁰` relative to the largest. The rank-corrected KS/Cartesian ratio
  differs *between* objects (`9.6×10¹³` to `2.4×10¹³`, roughly a 4×
  spread) — consistent with the ratio depending on each object's own
  position/`|u|`, exactly as predicted, rather than being universal.

**Phase 2 (issues #3, #4) strengthens the finding further, not just
extends it**:
- **Analytical cross-check (issue #4)**: `range_grad_ks_analytical`
  (`src/fim.F`), using the textbook KS differential identity `dr =
  2·L(u)·du`, reproduces the finite-difference gradient's reduced
  determinant to the full precision shown (identical to all displayed
  digits, both in the synthetic test suite and for all 4 real case-study
  objects). Phase 1's findings are not an artifact of the numerical
  differencing method — an independently-derived analytical result gives
  the same answer.
- **GMST accuracy (issue #3) reveals something additional**: adding real
  per-object epoch/GMST station placement left the **rank-corrected**
  ratio *bit-for-bit unchanged* from the earlier simplified placement, for
  every object — exactly as predicted, since that ratio depends only on
  satellite position, never on station geometry. The **raw** ratio, by
  contrast, changed substantially under the same station-geometry change
  — for object 42928 it flipped sign entirely (`+1.50×10³` before →
  `−2.05×10⁴` after). A negative "observability" is physically
  nonsensical for any legitimate information metric — this is a second,
  independent, concrete demonstration (beyond the magnitude argument) of
  why the raw 4×4 determinant is not a sound observability measure: it is
  numerically unstable around the near-zero 4th eigenvalue's sign, not
  just its magnitude.
- **GEO case + station-count edge test (issue #1)**: extended
  `ksfim_case_study` with the presentation's own GEO object (28868, ANIK
  F1R — no orbital elements published for this case in the source, so a
  representative near-GEO state is used, documented in the app's header)
  and its 1-/2-station sub-cases (Kermit; Kermit+Fairbanks), plus a
  dedicated regression test (`test_fim_geo_edge`, 4/4) at the same
  regime. Confirms `rank(F_ks) = rank(F_cartesian) = nstat` exactly down
  to the extreme edge case of a **single station** (rank 1) — the
  smallest possible test of the rank formula. The raw 4×4 determinant is
  numerically zero (`~1e-57` to `~1e-27`) at both 1 and 2 stations, since
  true rank is 1 or 2, never touching 4 — which directly **generalizes**
  a caveat the source presentation itself noted only for near-degenerate
  close station pairs ("if two stations are very near, the observability
  index can go to zero, misconstrued as a single observing station"):
  the raw metric collapses to zero whenever station count is low, not
  only when stations happen to be nearly coincident.
- **Sigma correction**: `ksfim_case_study`'s station measurement-noise
  σ was found (while adding the GEO case, which uses the same slide's
  settings box) to have been mistakenly set to the station *altitude*
  values (0.01–2.39 km) rather than the slide's actual published
  `σ = 10 km`. Fixed. Purely a magnitude-normalization correction — σ
  enters both FIMs identically per station, so it cannot change rank, and
  (confirmed empirically) does not change the rank-corrected ratio at all
  (both reduced determinants scale by the same power of σ when compared
  at matching rank) — only the raw ratio's absolute magnitude, which
  changed by the expected `~1/σ²` factor.

**Phase 4 (issue #2) closes the analytical picture with an exact formula,
then confirms it holds across time, not just at isolated snapshots**:
- **`test_fim_ratio_formula`**: derived and verified `reduced_det_ks /
  det_cartesian = 64·r³` exactly (§5) across 10 varied orbits (different
  `a,e,i,RAAN,AOP,M`) and station geometries evaluated together, plus a
  direct check of the `|u|²=r` regularizing identity itself — 20/20
  passing, reldiff `~1e-8`–`1e-10` in every case. This is a strictly
  stronger result than Phase 1/2's "constant across station geometry"
  finding (`test_fim_reduced_consistency`): the ratio isn't merely
  constant, its exact numerical value is predictable from `r` alone.
- **`ksfim_timeseries`**: tracked object 35497 across 2 full revolutions
  (144 samples, `r` ranging 6635.62–26894.78 km from perigee to apogee),
  checking the closed-form prediction at every point rather than only at
  isolated snapshots — max relative difference between the actual and
  `64·r³`-predicted ratio was `1.474×10⁻⁹` across the entire series. This
  also directly addresses the time-series limitation noted below: the
  reason observability changes over a revolution is fully explained by
  `r`'s own variation along the orbit, not by any independent KS-space
  effect.

**Phase 5 (issue #5, first cut): condition-number invariance.** Issue #5
asks whether ANY correctly-normalized, rank-matched comparison shows a
real KS advantage rather than just the trivial `64r³` scale factor. The
natural next candidate for a nonlinear-filtering context is the FIM's
*condition number* (ratio of largest to smallest nonzero eigenvalue) — it
is dimensionless by construction (unlike the raw determinant) and reflects
how well-conditioned the information ellipsoid is, independent of its
absolute size. The Phase 4 result already implies the answer analytically:
since *every* nonzero eigenvalue of `F_ks` equals the *same* scalar
(`4·|u|²`) times its corresponding `F_cartesian` eigenvalue, their ratios
to each other are invariant — `condition_number(F_ks) =
condition_number(F_cartesian)` **exactly**, not approximately.
`test_fim_condition_number` confirms this across the same 10 orbits/station
geometries used in `test_fim_ratio_formula`: identical condition numbers
to `~1e-8`–`1e-11` relative (limited only by eigensolver precision). **KS
coordinates offer no conditioning advantage in the linear/FIM sense
either.** This narrows, but does not close, issue #5: the deeper question
of whether actual nonlinear filter behavior (EKF/UKF linearization-point
sensitivity across a real estimation timeline, not a single-instant
linear FIM) shows a representation-dependent effect remains open and
out of scope here — it would require a filter-simulation study, a
different kind of investigation than this repo's FIM-snapshot analysis.

**Phase 6 (issue #5, full EKF study): inconclusive, and says something
important about the limits of what this repo's own methodology can
decide.** Phase 6 built the actual filter-simulation study Phase 5 said
was needed: a full covariance-form EKF (`app/ksfim_ekf_study.F`,
`src/dynamics.F`, `src/kalman.F`) tracking object 35497 sequentially over
144 steps / 2 revolutions, in both a 6-dim Cartesian `(r,v)` state and an
8-dim KS `(u,us)` state, using:
- an EXACT two-body Kepler flow map (`kepler_flow_cartesian`, via
  `car2oe`→mean-anomaly advance→`oe2car`, no numerical integration — so
  any effect found is a linearization/filtering effect, never a
  propagator-accuracy one, which is a separate, undisputed KS advantage,
  §9),
- finite-difference state-transition matrices (`stm_cartesian`,
  `stm_ks`) through that exact flow, following this repo's established
  finite-difference philosophy (`range_grad_ks`),
- a standard covariance Kalman recursion (predict `P←ΦPΦᵀ`, Q=0;
  sequential scalar range updates, `src/kalman.F`, reusing the exact
  `range_grad_cartesian`/`range_grad_ks_analytical` rows already
  validated in Phases 1-4),
- a physically-matched initial condition (`P0_cart` a diffuse 1 km/1 m/s
  prior, `P0_ks` = `P0_cart` mapped through `car2ks_jacobian`, a
  finite-difference Jacobian of `car2ks` itself, not an independently
  guessed prior).

**A real, previously-latent bug was caught building this**: every prior
use of `w = dsqrt(-0.5d0*(amue/a_kep(1)))` (Phases 1-5, in
`ksfim_case_study.F`, `ksfim_timeseries.F`, and 8 test files) computes
`sqrt` of a negative number — `NaN` — because both the sign and the
coefficient are wrong versus KSROP's own convention
(`driver_KS.F`/`test_subrouts.F` compute `w = sqrt(0.5·(μ/r − v²/2))` =
`sqrt(−E/2)`, which in terms of `a` is `w = sqrt(0.25·μ/a)`, not
`sqrt(−0.5·μ/a)`). This NEVER affected any Phase 1-5 finding: `w` only
enters the KS *velocity* (`us`) via `ks2car`/`car2ks`, and every
Phase 1-5 computation depends only on *position* (`u`, via `ks2car`'s `x`
output, which is `w`-independent) — Phase 6 is the first computation in
this repo to actually use KS velocity, which is what exposed it. Fixed
repo-wide (all 11 occurrences, `dsqrt(0.25d0*(amue/a_kep(1)))`); the full
92-test suite (up from 75) still passes 100% after the fix, confirming it
was genuinely inert everywhere else.

**The result itself is inconclusive, not a confirmed finding.** Naively
comparing the condition number of the *full* 6×6/8×8 state covariance
turned out not to be the fair comparison Phase 5 established for the FIM
case — it conflates position with velocity (different units in each
representation) and KS's `u`-block carries a structural gauge redundancy
Cartesian's `r`-block doesn't. The direct sequential analog of Phase 5's
actual metric is a **Schur complement**: marginalize velocity out of each
covariance (`P_pos = P_pp − P_pv·P_vv⁻¹·P_vp`, via a new
`mat_inverse` Gauss-Jordan routine, `src/linalg.F`) to get a position-only
covariance in each representation, then compare condition number and rank
of *those* (3×3 Cartesian, 4×4 KS, same rank-matching threshold as
`fim_reduced_det_ks`). Even after this fix, the result is:
- `rank(P_pos_ks) ≠ rank(P_pos_cart)` at 71 of 143 steps (KS drops to
  rank 2 while Cartesian stays at rank 3), and the condition-number ratio
  varies wildly (from `~0.1` to `~7.9×10⁴`) rather than settling near a
  constant.
- Critically, the divergence is **jagged, not smooth**: `cond_cart`
  varies gently step to step while `cond_ks` spikes by 2-3 orders of
  magnitude between *adjacent* steps (e.g. steps 57→58→59:
  `1.6×10³→5.0×10⁷→1.9×10³`) — physically implausible for a real
  effect tracking a smoothly-varying orbital geometry, and instead the
  signature of numerical sensitivity compounding through 58+ sequential
  finite-difference-STM/Schur-inverse operations.

**Disposition**: Phase 6 does NOT confirm a representation-dependent
nonlinear-filtering effect. It also does not confirm the absence of one
the way Phase 5's exact, reproducible-to-1e-11 result did — the
finite-difference-STM approach used here isn't precise enough to
distinguish a genuine effect from numerical noise at this scale. A
decisive answer would need an analytically-derived (not
finite-differenced) KS state-transition matrix, a materially larger
investigation left as unstarted future work, not attempted here. Reported
honestly as inconclusive rather than forced into either a clean
confirmation or rejection — consistent with this repo's standard of only
publishing findings that are clean and reproducible (contrast the
Retracted Finding 1 in the related OREM GA/RSM review, memory
`project_orem_ga_rsm_review`).

**Conclusion**: the original presentation's raw-4×4-determinant comparison
is not methodologically sound. The 4×4 KS-space FIM is empirically
confirmed rank-deficient (rank 3, structurally, in every tested case), and
once correctly rank-matched against the Cartesian FIM, the resulting ratio
behaves exactly as a coordinate/Jacobian scaling artifact would — constant
across station geometry, varying only with satellite position. This
doesn't necessarily mean representation-dependent observability is never a
real effect for nonlinear systems in general (a legitimate research
question), but this specific presentation's evidence for a genuine "KS
gives better observability" effect does not survive a rank-correct,
same-basis comparison.

## Phase 7 (issue #5): analytical KS STM finds a real, confirmed effect

Started the "analytically-derived KS state-transition matrix" Phase 6 called
for. The user's own thesis (Chapter 2, section 2.3.2, eq 2.57/2.58/2.63)
already gives it in closed form: unperturbed KS motion is an exact 4D
harmonic oscillator in the generalized eccentric anomaly `E` (which coincides
with the classical eccentric anomaly here, since this is unperturbed motion
-- thesis section 2.3.3, condition (i)),

```
u(E)  =  u0*cos(dE/2) + 2*us0*sin(dE/2)
us(E) = -0.5*u0*sin(dE/2) +  us0*cos(dE/2)
```

with `w`, and the thesis's `alpha`/`beta` vectors, all constant for
unperturbed motion. `dE` comes from `car2oe`'s own eccentric anomaly output
(`a_kep(7)`) and KSROP's existing `akesolve` Kepler-equation solver at the
time-advanced mean anomaly -- no new numerics anywhere in that chain.
Implemented as `kepler_delta_E`/`stm_ks_analytical` (`src/dynamics.F`).
**Verified correct independently in Python** (not yet a Fortran test): for
20 random orbits, `ks2car` of this closed form's predicted `(u1,us1)`
reproduces the *exact* two-body `(r1,v1)` to `~1e-8` relative error (Kepler
solver tolerance, not a structural error).

**It does not, however, numerically match `stm_ks` (the existing FD STM)
component-for-component** -- checked directly (`test_dynamics.F`'s Z_d
scratch check, not kept as a committed test since it isn't a pass/fail
check yet, see below). The discrepancy is large (`~1.0`, not a rounding-
level mismatch) and traces to a real, structural cause: `car2ks`'s inverse
transform (Table 2.2) fixes ONE of the 4 `u`-components to exactly zero
based on the sign of `x` at that instant -- a discontinuous gauge choice,
flagged as a known shortcoming by the thesis itself (section 2.3.4, "An
alternate inverse KS-transformation"). `stm_ks` finite-differences straight
through a FRESH `car2ks` call at `t1`, so its `(u1,us1)` is whichever gauge
representative that branch picks at the propagated instant -- not the same
point on the KS fiber as the smoothly-evolved harmonic-oscillator state my
closed form tracks. Both map to the identical physical `(r,v)` (confirmed),
they just disagree as 4-vectors in `u`-space.

**This may also explain Phase 6's "jagged, not smooth" condition-number
spikes** (section 8 above), previously attributed to finite-difference/
Schur-inverse noise compounding over 144 sequential steps: a branch
re-selection at a handful of those steps would produce exactly that
signature (a discontinuous jump, not a smoothly growing numerical error) --
not confirmed yet, but a concrete, testable alternative explanation this
phase surfaced.

**Composing `J_car2ks @ J_ks2car @ Phi_harmonic` to match `stm_ks`'s own
gauge convention was tried and abandoned** -- it chases the wrong target.
`stm_ks` differentiates the composite `car2ks . kepler_flow_cartesian .
ks2car`, which means it re-derives the KS state via `car2ks`'s
branch-fixing gauge at **every single step**, not occasionally. That isn't
how a KS-space filter should work in the first place: a real one propagates
`(u,us)` continuously through their own dynamics, touching `car2ks`/
`ks2car` only once, at the initial-condition boundary. So the fix isn't a
better Jacobian chain -- it's rerunning the EKF study itself that way.

**Done: `ksfim_ekf_study.F` rewritten to propagate the KS MEAN STATE (not
just its covariance) via `stm_ks_analytical`'s closed form every step,
calling `car2ks` exactly ONCE (at `istep=0`)** -- previously it called
`car2ks(r_now,v_now)` fresh at every one of the 144 steps, re-fixing the
branch-dependent gauge from scratch each time.

**Result: the "jagged, not smooth" symptom is gone, and what's left is a
clean, reproducible, CONFIRMED effect, not FD noise.** `cond_ks` and
`cond_cart` now both vary gradually step to step within any stretch of
constant rank (checked directly in `output/ksfim_ekf_study_35497.csv`) --
the only large, discontinuous jumps happen exactly AT a rank transition
(an expected property of an eigenvalue-ratio metric when the denominator
eigenvalue changes identity, not numerical sensitivity). Over this orbit
(Ariane 5 ESC-A, `e=0.6049`), `rank(P_pos_ks)` drops to 2 (vs Cartesian's
steady 3) for long stretches near apogee (`r` roughly 7,000-27,000 km),
recovering to 3 only near perigee -- **a real, systematic, representation-
dependent loss of a dimension in the KS Schur-complement covariance that
Cartesian's doesn't show, confirmed rather than inconclusive.** This is
the first genuinely new finding of this repo (every earlier phase found
either no effect, or an effect that didn't survive methodological
scrutiny). Not yet investigated: WHY rank drops specifically near apogee
in `u`-space (a geometric/structural question about the Schur complement
of the KS covariance along this specific orbit, not attempted here) and
whether it holds for other eccentricities/orbit geometries -- both left as
open follow-on work, not this phase's scope.

## Issue #7, Phase A: thesis section 2.3.4, the alternate inverse KS map (2026-12-28)

Thesis section 2.3.4 proposes `T2∘T1`: (x, y, z) → (Ra, El, √r) → u, with
`u = √r (cos(El/2)cos(Ra/2), cos(El/2)sin(Ra/2), sin(El/2)cos(Ra/2), sin(El/2)sin(Ra/2))`
(eq 2.71). Its claims:
- **C1.** Table 2.2 (u4 = 0 if x ≥ 0, u3 = 0 if x < 0) "tends to singularity".
- **C2.** Eq 2.73 is an inverse.
- **C3.** Eq 2.73 is better than Table 2.2 (Figs 2.4/2.5).
- **C4.** It is useful across orbital work.

Phase A checks them with exact symbolic identities in
`notebooks/inverse_ks_2_3_4.nb`. 78 input cells; every check prints `True`
or the stated closed form.

- **Fibre and gauge.** For any inverse u(x), `2 L3(u) du/dx = I`. The rows
  of L3 and `Ju = (-u4, u3, -u2, u1)` are orthogonal, each of length √r, so
  `du/dx = L3^T/(2r) + Ju v^T`. This gives `r |du/dx|_F^2 = 3/4 + τ^2` with
  `τ = r|v|`. The 3/4 is common to every inverse; only τ, the rate at which
  the inverse turns along the fibre, depends on the choice.
- **C2 holds, with two conditions.**
  - Ra must be in the right quadrant. As printed, eq 2.72's `tan^-1(y/x)`
    returns (-x, -y, z) for x < 0.
  - Psi must be 0. Eq 2.71 is Ikeda & Miyachi (1970) eq 3.3 with ψ = 0. The
    thesis says ψ "can be chosen freely", but under eq 2.37 the
    z-component becomes `r sin(El) cos ψ`, so only ψ = 0 (mod 2π) gives an
    inverse. The free angle of the fibre is the rotation
    `R(φ)u = cos φ u + sin φ Ju`, the same rotation the 2018 notebook
    `KS-Space-.nb` used.
- **C1 fails for Table 2.2 itself.**
  - `τ_A^2 = (r - x)/(4(r + x)) <= 1/4` on x ≥ 0, and likewise τ_B on
    x < 0. So `√r |du/dx|_F <= 1` everywhere, against √3/2 = 0.866 for the
    best possible.
  - Its real defect is the branch switch at x = 0, a fibre turn by
    `atan2(z, y)` with `|Δu|^2 = 2(r - y)`. Roa et al. (2016, eqs 23-25;
    2017, §3.2.4) use the same two branches precisely to avoid the
    r + x → 0 singularity.
  - Table 2.2 relations without the zero assignment describe the whole
    fibre (Roa's angle θ). Any u is turned into the Table 2.2 point of its
    own fibre by an explicit rotation.
  - The printed x < 0 row has a slip: "u3 = (z u2 - y u3)/(r - x)" should
    read u4.
- **C3 fails on conditioning.**
  - For eq 2.73, `v = (sin El/2) ∇Ra` and `τ^2 = tan^2(El)/4`, so
    `√r |du/dx|_F` is unbounded near both poles. It is 3.67 at El = 82°
    (sun-synchronous), where Table 2.2 stays at or below 1.
  - Its half angles flip u to -u, the largest possible jump, where Ra
    wraps.
  - Choosing ψ = 0 is the worst case: turning eq 2.71 by -Ra/2 removes the
    cut and the north-pole singularity, giving `τ^2 = (1 - sin El)/(4(1 + sin El))`.
- **No inverse is smooth everywhere.**
  - Changing the inverse changes v by a gradient, so `curl v` is the same
    for all four inverses checked: `-(x, y, z)/(2r^3)`.
  - That is the field of a point source with flux -2π through any sphere,
    one full turn of the fibre angle. So no inverse can be continuous
    everywhere (the Hopf bundle has no global section).
  - Loop integrals show where each inverse puts the turn:
    - one Table 2.2 branch: a full turn round the -x half-axis;
    - eq 2.71 turned by -Ra/2: a full turn round -z;
    - eq 2.73: a half turn round each pole, which is u → -u and is why it
      needs the Ra cut.
- **C4: the starting inverse does not matter for propagation.**
  - u' = L^T(u) ẋ/2 satisfies the bilinear relation for every u.
  - A constant fibre rotation commutes with the KS equations of motion:
    `L(Ru)^T p = R L(u)^T p`, and dot products and B(u, v) are unchanged.
  - So any inverse used at the start gives the same x(t), ẋ(t) and t.
    The choice matters only where u is recomputed from x along a path, and
    there continuity is what is needed. That is the same fix this repo
    applied in Phase 7: propagate u, don't re-invert.
- **Observation partials (O5).**
  - `dh/du = (dh/dx) 2 L3(u)` is polynomial and regular for any u; no
    inverse is involved.
  - The 2018 notebook `FIM.nb` set `du_i/dx_k = 1/(dx_k/du_i)` term by
    term, e.g. `Du4x = 1/(2 u4)`. That table gives 4 on the diagonal of
    `(dx/du)(du/dx)`, and it is infinite wherever a component is 0, which
    Table 2.2 always makes one. This is a likely source of the "tends to
    singularity" claim.

### Issue #7, Phase B: the inverses along real orbits (2026-12-28)

`src/ksinverse.F` implements four inverses:
- iopt 1, Table 2.2 (identical to the position part of `car2ks`, 1e-16);
- iopt 2, its x ≥ 0 branch everywhere;
- iopt 3, eq 2.73;
- iopt 4, eq 2.71 turned by -Ra/2.

It also has the fibre rotation and fibre angle, a path-continuous inverse
(`ksinv_cont`: the point of the new fibre closest to the previous u), and
a finite-difference Jacobian that evaluates on the centre point's branch.

`test/test_ks_inverse.F` has 31 checks; all pass.
- **Numerical confirmation of Phase A.** Finite-difference τ matches the
  notebook's closed forms for all four inverses to 1e-10, and
  `r|du/dx|_F^2 = 3/4 + τ^2` holds. Table 2.2's maximum over 246 points
  is 1.0000.
- **No KS-FIM result depends on the inverse.** KS FIM eigenvalues, rank
  and reduced determinant from eq 2.73's u equal those from `car2ks`'s
  to 1e-13.
- **Propagation is unchanged.** Propagating the KS closed form (thesis
  eqs 2.57/2.63) from either inverse gives the same x(t), ẋ(t) (3e-16),
  and the two u(t) differ by the starting fibre turn.
- **The path-continuous inverse is the KS flow.** It equals the
  KS-propagated u over one Molniya revolution to 2e-12, and both return
  to -u0. Discrete closeness is the bilinear relation B(u,u') = 0.
- **Eq 2.72 as printed loses digits near the poles.** El = asin(z/r) has
  a round-trip error of 4e-10 at 2.2e-7 rad from the pole. The code uses
  El = atan2(z, √(x²+y²)), exact to 2e-16.
- **The reciprocal-table gradient is invalid (O5).** The range gradient
  of the 2018-2020 notebooks (`DRux = Σ D[R,ui]·Duix`,
  `Duix = 1/(∂x/∂ui)`) differs by 8.5, on a unit vector, between two valid
  inverses of the same point. The regular form `Σ (∂R/∂ui) L(k,i)/(2r)`
  is ∂R/∂x for both (2e-16).
  - This table is used in `FIM.nb`, `FIM_New.nb` (2018) and the 2020
    `FIM_New` notebooks.
  - One 2020 notebook kept `Power::infy` (1/0) messages in its saved
    output.
  - The 2020 notebooks obtain u by the spherical route (eq 2.73), which
    keeps every component non-zero.
  - Whether specific COSPAR-slide numbers came from these rows was not
    traced; that would need re-running the 2020 notebooks on their inputs.

`app/ksfim_inverse_orbits.F` runs nine orbits, one revolution each at
3600 samples. Columns: jumps per revolution, largest jump (fibre turn,
degrees), and largest √r|du/dx|_F (0.866 is the least possible).

| Orbit | Table 2.2 | one branch | eq 2.73 | eq 2.71 turned | continuous: \|u_N + u_0\|/√r |
|---|---|---|---|---|---|
| LEO i=51.6° | 2, 132°, 1.000 | 0, 2.60 | 1, 180°, 1.071 | 0, 1.68 | 4e-15 |
| SSO i=98.2° | 2, 102°, 1.000 | 0, 1.50 | 1, 180°, 3.576 | 0, 7.03 | 2e-15 |
| Polar, plane x-z | 2, 90°, 1.000 | 0, 574 | 1, 180°, 1963 | 0, 3927 | 1e-16 |
| GEO i=0.05° | 2, 180°, 1.000 | 0, 2199 | 1, 180°, 0.866 | 0, 1.00 | 1e-15 |
| Molniya i=63.4° | 2, 125°, 1.000 | 0, 1.65 | 1, 180°, 1.322 | 0, 2.29 | 7e-15 |
| HEO 35497 (i=5.8°) | 2, 174°, 1.000 | 0, 41.4 | 1, 180°, 0.868 | 0, 1.03 | 5e-15 |
| HEO 37151 (i=24.9°) | 2, 157°, 1.000 | 0, 5.85 | 1, 180°, 0.896 | 0, 1.17 | 5e-15 |
| HEO 39615 (i=48.5°) | 2, 151°, 1.000 | 0, 1.60 | 1, 180°, 1.034 | 0, 1.58 | 3e-15 |
| HEO 42928 (i=19.1°) | 2, 166°, 1.000 | 0, 4.37 | 1, 180°, 0.883 | 0, 1.12 | 4e-15 |

**Reading the table:**
- **Table 2.2** jumps twice per revolution (once at each x = 0
  crossing, by atan2(z, y)) and stays at or below 1.
- **Eq 2.73** jumps once (u → -u). Its worst conditioning is
  `sqrt(3/4 + tan^2(i)/4)`, which is below Table 2.2's 1.000 exactly when
  i ≤ 45° (or ≥ 135°).
- **One branch** has no jumps but blows up near the -x half-axis, so near
  any orbit whose plane contains it (GEO, polar x-z).
- **Eq 2.71 turned** has no jumps but blows up near the south pole.
- **The path-continuous inverse** has no jumps and no conditioning issue
  (it is not a function of x alone), and it returns -u0 after one
  revolution, as KS propagation does.

**C3 against its pre-registered criterion** (fewer jumps AND conditioning
no worse than Table 2.2):
- holds for the four orbits with i < 45°: GEO and HEO 35497, 37151, 42928;
- fails for LEO 51.6°, HEO 39615, Molniya, SSO and polar.

### Issue #7, Phase C: the data behind Figs 2.4/2.5 (2026-12-28)

**The 2018-07-30 figure data still exist**, so no catalogue had to be
fetched. They are the author's dissertation files `KS_Full.out` (eq 2.73)
and `KSO_Full.out` (Table 2.2), which the 2018 Scilab script `Sort_KS.sce`
plots as Figs 2.5 and 2.4. They hold 16,978 objects, each with u and u'.
`tools/catalog_ks_maps.py` reads them, plus a full Space-Track catalogue of
2018-12-09 (17,703 TLEs). It propagates that catalogue with SGP4 to each
TLE's own epoch and to 2018-12-09 13:00 UTC.

**The 2018 computation was right.**
- Both files give the same positions (3e-11) and velocities (4e-11), and
  both satisfy the bilinear relation (2e-11). The files keep 9 decimals,
  which limits all of these.
- `KS_Full.out` is eq 2.73 with Ra in [0°, 360°) and El the declination
  (7e-11). `KSO_Full.out` is Table 2.2 (2e-11).
- With Ra in [0°, 360°), sin(Ra/2) ≥ 0. So u2 ≥ 0 for every object (Fig
  2.5's (u2,u1) panel has no lower half), and the sign of u4 is the sign of
  El.

**O6 holds.**
- **Fig 2.4's (u4,u3) panel is the zero assignment.** Every point has
  u3 = 0 (51.5%, x < 0) or u4 = 0 (48.5%, x ≥ 0), which puts every point
  on an axis.
- **The rings are already in Fig 2.4.** Its (u2,u1) panel shows the LEO
  band near 85 and the GEO arc at √42164 = 205. The arc spans fibre angles
  -45° to 135°: Table 2.2 keeps u1 ≥ 0.707√r on x ≥ 0 and u2 ≥ 0.707√r on
  x < 0, so the third quadrant is empty.
- **Fig 2.5 is a spherical-coordinate plot.** By the gauge
  u1u4 = u2u3, its two panels are polar plots at the same angle Ra/2:
  (u1,u2) has radius √r cos(El/2), and (u3,u4) has radius √r sin(El/2).
  Nothing in it goes beyond (r, Ra, El).
- **The two inverses agree for objects at a node.** For the 53% of states
  at a node, eq 2.73 gives the same u as Table 2.2 (36%) or -u (15%).

**The empty lower half of Fig 2.5's (u4,u3) panel comes from the TLE
epochs, not the map.** Counts are above (u4 > 1) and below (u4 < -1) the
axis:

| Data | at a node (\|El\| < 0.01°) | north, off the nodes | u4 > 1 | u4 < -1 |
|---|---|---|---|---|
| 2018-07-30 figure data | 53.0% | 87.7% | 6,452 | 467 |
| 2018-12-09 catalogue, each at its epoch | 54.4% | 89.3% | 6,540 | 465 |
| 2018-12-09 catalogue, all at one instant | 0.6% | 49.7% | 7,969 | 8,022 |

- The 2018 states are at each TLE's own epoch. About half the TLE epochs
  sit at a node, and 99.6% of those at the ascending node, so their u3 and
  u4 are near 0.
- Of the rest, nearly 9 in 10 are north. That includes about 2,350 LEO
  objects at El ≈ 27°N (99% north), which form the ring of radius 20 in
  Fig 2.5. The cause of that cluster was not traced.
- The same skew appears in a catalogue from four months later, so it is
  not specific to the 2018-07-30 date. Propagated to one instant, the
  catalogue splits evenly.
- The Ra range only decides which half-plane each hemisphere lands in. It
  is not the cause.

`figures/issue7_catalog_ks_maps.png` shows (a) Table 2.2's (u2,u1) panel
from the 2018 data, then the (u4,u3) panel of eq 2.73 for (b) the 2018
data, (c) the 2018-12-09 catalogue at each epoch and (d) the same
catalogue at one instant. Points are coloured by hemisphere.

### Issue #7, Phase D: verdict (2026-12-28)

The criteria were fixed in the issue before any run.

| Claim | Verdict | Evidence |
|---|---|---|
| C1: Table 2.2 "tends to singularity"; an alternate inverse is necessary | **Does not hold** | √r‖du/dx‖ ≤ 1 everywhere (A, exact; B, 1.000 on nine orbits). Correctly built partials need no inverse. The infinities came from the reciprocal partials (`Duix = 1/(∂x/∂ui)`), which are infinite whenever a component is 0. |
| C2: eq 2.73 is an inverse KS map | **Holds with correction** | Ra must come from atan2, not tan⁻¹(y/x). Psi must be 0, not free. The 2018 data used the correct quadrant. |
| C3: eq 2.73 is better than Table 2.2 (Figs 2.4/2.5) | **Does not hold** | It jumps once per revolution against twice, but its conditioning is worse whenever i > 45°, and unbounded at the poles (polar orbit 1963, Table 2.2 1.000). It holds only on low-inclination orbits (4 of 9). The figures show the zero assignment, a spherical plot and TLE epoch sampling (C), and visual structure was ruled out as evidence in advance. |
| C4: useful in a number of orbital applications | **Holds with correction** | It is usable wherever an inverse is needed, but no more effective than Table 2.2: propagation and every KS-FIM result are the same under either (B). Orbit determination and filtering need a path-continuous inverse, which neither pointwise map gives (A, B). |

**Erratum to thesis §2.3.4.** The thesis itself is unchanged; this lists
what a corrected version would say.
1. Eq 2.72: Ra = atan2(y, x), not tan⁻¹(y/x); the latter returns
   (-x, -y, z) for x < 0. El = atan2(z, √(x²+y²)) is the same as
   sin⁻¹(z/r) but keeps full precision near the poles.
2. "Psi can be chosen freely": under eq 2.37, only ψ = 0 gives an inverse.
   The free angle is the fibre rotation `R(φ)u = cos φ u + sin φ Ju`.
3. Table 2.2, x < 0 row: the left side "u3 = (z u2 - y u3)/(r - x)"
   should read u4, as in Stiefel & Scheifele (1971) (9,62) and (9,70).
4. "Meyachi" should read Miyachi.
5. Table 2.2 does not tend to singularity: √r‖du/dx‖ ≤ 1. Its defect is a
   fibre jump at x = 0. Eq 2.73 trades it for a -u jump at the Ra cut and
   an unbounded Jacobian at the poles. No pointwise inverse avoids jumps
   (Hopf bundle); a path-continuous one does.
6. Figs 2.4/2.5: the rings are visible in both. Fig 2.4's (u4,u3) cross is
   the zero assignment, and Fig 2.5's half-empty (u4,u3) panel reflects
   TLE epochs at the nodes and a north-heavy remainder. Neither figure
   shows that one map is better than the other.
7. Eq 2.48 (§2.3.1, used by §2.3.4): u3′ is printed as a copy of u1′. It
   should be ½(−u3ẋ − u4ẏ + u1ż), the third row of Lᵀ(u)(ẋ, 0)/2, as
   printed in Stiefel & Scheifele (1971) (9,71). Found in issue #8.

### Issue #8: proof of §2.3.4 (2026-12-29)

The proof `proof_2_3_4.pdf` (kept locally, not in the repo) proves the main result of §2.3.4 and replaces each
false statement with a proved one. Every identity is checked in
`notebooks/proof_2_3_4.nb`, under the same numbering.
- **Main result (Theorems 1-3).**
  - Eqs 2.71-2.73 give an inverse of the KS map when Ra satisfies
    x = ρ cos Ra and y = ρ sin Ra, that is Ra = atan2(y, x).
  - The eq 2.48 velocity satisfies B(u, u′) = 0.
  - Under eqs 2.45-2.47 with any smooth U(x, t) and P(x, ẋ, t), a
    constant fibre rotation maps solutions to solutions. So every inverse
    gives the same x(t), ẋ(t), t, and the KS elements turn with u.
- **Psi (Proposition 1).** Under eq 2.37, the Ikeda & Miyachi form with
  angle ψ maps to a point whose z-component is r sin El cos ψ, so only
  ψ ≡ 0 gives an inverse.
- **No continuous inverse on a sphere (Theorem 4).** For any inverse s,
  η(s(x)) is a unit tangent field on the sphere (Lemma 3). Here η(u) is
  L3(u)c2(u)/r, with c2 the second column of L(u). By Poincaré–Brouwer
  that field cannot be continuous. Since η(−u) = η(u), this holds even
  if s may change sign from point to point. The π2(S³) = 0 argument
  stays as Remark 4. The common curl of the fibre-turning field, with
  flux −2π through a sphere and −π through a hemisphere, is the
  quantitative form (Remark 5).
- **Replacements for the false statements.**
  - Table 2.2: √r‖Du‖ ≤ 1 (Lemma 5, Theorem 5).
  - The path-continuous inverse is the unique solution of
    u̇ = Lᵀ(u)(ẋ, 0)/(2|u|²), the KS flow itself (Proposition 4).
  - Unperturbed motion: u(s + π/ω) = −u(s) while x goes once round
    the orbit (Proposition 5). So no pointwise inverse matches the
    propagated u over a whole revolution.
  - Jumps per revolution: two for Table 2.2, one for eq 2.73, for any
    orbit plane not containing the z-axis. Eq 2.73's conditioning is no
    worse only for i ≤ 45° (Theorem 6, Proposition 6).
- **Revision 2: checked against Stiefel & Scheifele (1971).** Table 2 of
  the PDF maps each thesis formula to the book's (section, equation)
  number.
  - The book already contains, in order of where it is cited:
    - Table 2.2 = (9,69)–(9,70). The book switches branch on the sign
      of x so the denominators vanish only at r = 0 (p. 33).
    - The fibre = (43,9).
    - Velocity = (9,37), (9,71).
    - Equations of motion 2.45–2.47 = (9,53).
    - Independence of the inverse: p. 26 and §9 Theorem 8.
    - The path-continuous inverse = (43,13), whose proof the book
      leaves to the reader.
    - The conformal factor 1/(2√r) behind Lemma 5's bound = §43
      Theorem 3.
  - New from the book's §44 picture (a KS point as a position plus a
    unit tangent direction η):
    - eq 2.73 attaches the local east vector, with η = (−sin Ra,
      cos Ra, 0);
    - up to sign, eq 2.73 is continuous off the z-axis (Corollary 4);
    - the book's parallel-transport law ω̇ = −sin El·Ṙa (44,39) gives
      Theorem 6's v = ½ sin El ∇Ra independently.

## 9. Known Limitations

- ~~No GMST/epoch-accurate station placement.~~ **Resolved, Phase 2
  (issue #3).** `src/timeconv.F` (`gmst_deg`, IAU-1982 formula, verified
  against the published J2000.0 reference value to `1e-4` deg;
  `geodetic_to_eci`) now rotates each case-study object's stations by its
  own real observation epoch's GMST. Confirmed this doesn't change the
  rank-corrected finding (bit-for-bit identical ratio) while substantially
  changing — even sign-flipping — the raw one (§8).
- ~~Numerical (not analytical) KS-space gradient.~~ **Resolved, Phase 2
  (issue #4).** `range_grad_ks_analytical` (`src/fim.F`) adds an
  independent analytical gradient via the textbook `dr=2L(u)du` identity;
  agrees with the finite-difference gradient to the full precision shown
  in every test and case-study object (§8).
- ~~No time-series / multi-revolution observability tracking.~~
  **Resolved, Phase 4 (issue #2).** `app/ksfim_timeseries.F` tracks object
  35497 across 2 full revolutions (144 samples); the exact closed form
  `reduced_det_ks/det_cartesian = 64·r³` (§5, `test_fim_ratio_formula`)
  holds at every sampled point to `~1e-9` relative precision, showing that
  the observability variation the presentation's own plots show over a
  revolution is fully explained by `r`'s own variation along the orbit.
- ~~Not yet extended to the presentation's GEO case (object 28868).~~
  **Resolved, Phase 3 (issue #1).** Added, with the caveat that this
  case's orbital elements weren't published in the source and a
  representative near-GEO state is used instead (documented in the app's
  header comment) — the 1-/2-station structure and station data are the
  presentation's own.
- **Whether nonlinear filter behavior (not a single-instant linear FIM)
  shows a representation-dependent effect remains genuinely
  unresolved.** This repo falsifies one specific presentation's specific
  comparison and (Phase 5) also rules out a FIM-condition-number-based
  reading of "any correctly-normalized comparison" —
  `condition_number(F_ks) = condition_number(F_cartesian)` exactly, so KS
  offers no conditioning advantage in the linear/FIM sense either. Phase 6
  built an actual sequential EKF-style study to test the deeper nonlinear
  question directly, but the result was **inconclusive** — a jagged,
  non-smooth divergence pattern consistent with numerical sensitivity in
  the finite-difference STM chain, not a confirmed physical effect (§5,
  §8). A decisive answer would need an analytically-derived KS state
  transition matrix (not finite-differenced) — a real, currently
  unstarted piece of future work, not attempted here.

## 10. Dependencies

- **KSROP** (`git+https://github.com/hari251086/KSROP`, tag `v2.2.0`) —
  `car2ks`/`ks2car` (the KS transformation itself, `src/Subrouts.F`),
  `oe2car` (Keplerian-to-Cartesian conversion), `init_constants`
  (physical constants incl. `R_Earth`, `amue`, read from
  `input/const_new.dat`, copied from KSROP's own `input/` at repo setup
  time — same pattern as KS-Pc/OREM), `cal2jd` (calendar-to-Julian-date,
  used by `src/timeconv.F`'s `gmst_deg`).
- **Source material**: "Regularized Orbit Observability for Resident
  Space Objects," H. Sellamuthu, 43rd COSPAR Scientific Assembly,
  PEDAS.1-0023-21 (2021) — the presentation this repo evaluates. Located
  at `<research-library>\Conferences\c2021 - COSPAR\Paper and Presentation\
  DROPBOX-31122020\` (not part of this repo; a local research-archive
  file, referenced for orbital elements/station data only).
