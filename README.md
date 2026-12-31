# KS-FIM

Rank-correct Fisher Information Matrix observability comparison, Cartesian vs. Kustaanheimo-Stiefel coordinates

Copyright (c) 2014–2026 Harishkumar Sellamuthu, released under the MIT License

## 1. Overview

KS-FIM checks a specific claim from a 2021 COSPAR presentation
("Regularized Orbit Observability for Resident Space Objects,"
PEDAS.1-0023-21): that satellite-tracking observability, measured as the
determinant of a Fisher Information Matrix (FIM) built from range
measurements, is "stronger" when computed in Kustaanheimo-Stiefel (KS)
regularized coordinates than in Cartesian coordinates.

The claim is methodologically suspect on its face: KS coordinates are
4-dimensional (`u₁..u₄`) while physical position is only 3-dimensional —
the extra dimension is a well-known redundant "gauge" direction (the KS
map's Hopf-fibration structure). A 4×4 FIM built from range measurements,
which only ever depend on the true 3-DOF position, should therefore be
structurally rank-deficient — and comparing its raw determinant directly
against a 3×3 Cartesian determinant, without correcting for that
dimensional mismatch, is not a like-for-like comparison. This repo builds
both FIMs independently (using KSROP's own tested KS-transformation code
as ground truth) and checks empirically whether that's actually what's
going on.

**Status: Phase 1-6 complete (92 tests; 123/123 with issue #7).** The rank-deficiency
hypothesis is confirmed in every tested case, including a direct
reproduction of the presentation's own 4 HEO case-study objects plus its
GEO case, and the rank-corrected KS/Cartesian ratio behaves exactly as a
coordinate-scaling artifact would — constant across very different
station geometries for a fixed satellite position, not evidence of
genuine new information from using KS coordinates. Phase 2 (issues #3,
#4) added an independent analytical-gradient cross-check (agrees with the
numerical one to full displayed precision) and GMST-accurate per-epoch
station placement — which left the rank-corrected ratio bit-for-bit
unchanged while the *raw* ratio changed substantially, even flipping sign
for one object. Phase 3 (issue #1) added the GEO case and an extreme
1-station edge test — confirming `rank(F_ks)=rank(F_cartesian)` down to
rank 1, and generalizing a caveat the source presentation only noted for
near-degenerate station pairs (raw determinant → 0) into "true at any low
station count." Phase 4 (issue #2) derived and verified an exact closed
form, `reduced_det_ks/det_cartesian = 64·r³`, and confirmed it holds to
`~1e-9` relative precision at every point across 2 full orbital
revolutions of a real case-study object — the ratio isn't just constant
across station geometry, its exact value is predictable from the
satellite's instantaneous radius alone. Phase 5 (issue #5) took the next
step toward "any correctly-normalized comparison": since every nonzero
`F_ks` eigenvalue scales by the *same* factor relative to `F_cartesian`,
their ratios are invariant too — `condition_number(F_ks) =
condition_number(F_cartesian)` exactly, so KS offers no conditioning
advantage in the linear/FIM sense either. Phase 6 (issue #5) then built
the actual EKF-style sequential-filtering study that question calls
for — a full covariance Kalman filter tracking a real satellite over 144
steps/2 revolutions, in both representations — and along the way caught a
real, previously-latent bug (a wrong sign/coefficient in the `w` formula,
`NaN` in every prior phase but harmless there since nothing used KS
velocity until now; fixed repo-wide). The EKF result itself is
**inconclusive**: after fixing the comparison to a properly rank-matched,
position-marginalized metric, the divergence between representations is
jagged rather than smooth — the signature of finite-difference-STM
numerical sensitivity, not a confirmed physical effect. Issue #5 stays
open; a decisive answer needs an analytical (not finite-differenced) KS
state transition matrix, unstarted future work. See `ALGORITHM.md` §5, §8
for full findings, or issue #6 for the same writeup as the durable GitHub
record of the finding.

**Issue #7 (done 2026-12-28)** checks section 2.3.4 of the author's PhD thesis,
"An alternate inverse KS-transformation" (eqs 2.71-2.73, Table 2.2,
Figs 2.4-2.5). Phase A, the exact algebra (`notebooks/inverse_ks_2_3_4.nb`,
2026-12-28), finds:
- The alternate map is an inverse (claim C2) only with Ra taken in the
  right quadrant and Psi = 0. Under eq 2.37, Psi is not a free angle.
- Table 2.2 is never singular (claim C1 fails): `sqrt(r)·|du/dx| <= 1`,
  against 0.866 for the best possible. Its defect is a jump at x = 0.
- The alternate map has the worse Jacobian (C3 fails on that criterion):
  unbounded near both poles, plus a jump to `-u` once per revolution.
- No inverse can be smooth everywhere. The KS fibre angle behaves like a
  point source of flux 2π: every inverse needs a bad set, at least one
  half-axis.
- A propagation started from any inverse gives the same physical results.
- Observation partials in KS need no inverse at all.

Phase B, in Fortran (`src/ksinverse.F`, `app/ksfim_inverse_orbits.F`,
`test/test_ks_inverse.F`, 31 checks), confirms these along nine real
orbits, one revolution each:
- **Jumps.** Table 2.2 jumps twice per revolution (fibre turns of
  90-180°). Eq 2.73 jumps once, always from u to -u.
- **Conditioning.** Table 2.2 never exceeds 1.000. Eq 2.73 peaks at
  `sqrt(3/4 + tan^2(i)/4)`, which beats Table 2.2 only for inclinations
  of 45° or less: 0.866 at GEO, 3.58 sun-synchronous, 1963 polar.
- **A path-continuous inverse has no jumps.** It reproduces the
  KS-propagated u to 2e-12 and returns -u0 after one revolution.
- **No KS-FIM result depends on the inverse.** FIM eigenvalues, rank and
  determinant match to 1e-13.
- **Eq 2.72 as printed loses digits near the poles.** El = asin(z/r)
  gives a 4e-10 round-trip error at 2e-7 rad; the code uses atan2.
- **The reciprocal-table range gradient is wrong.** The 2018-2020
  notebooks' gradient (`DRux = sum D[R,ui] Duix`, `Duix = 1/(dx/dui)`)
  changes with the inverse by 8.5 on a unit vector, and it is infinite
  under Table 2.2.

Phase C (`tools/catalog_ks_maps.py`, `figures/issue7_catalog_ks_maps.png`)
re-reads the original 2018-07-30 data behind Figs 2.4/2.5 (16,978
objects, kept outside the repo). It also checks a 2018-12-09 Space-Track
catalogue (17,703 TLEs, SGP4):
- **The 2018 computation was right.** The figure data are eq 2.73 (Ra in
  [0°, 360°)) and Table 2.2 applied to the same states, to the 9 decimals
  the files keep.
- **Fig 2.4's (u4,u3) cross is Table 2.2's zero assignment.** Every point
  has u3 = 0 or u4 = 0.
- **The GEO and LEO rings are already in Fig 2.4.** |u| = √r under any
  inverse.
- **Fig 2.5's empty lower half comes from the TLE epochs, not the map.**
  Each position is at its own TLE's epoch: 53% sit at a node, and 88% of
  the rest are north. The 2018-12-09 catalogue at its epochs gives the
  same split (54%, 89%). Propagated to one common instant, it splits
  evenly: 7,969 objects above the axis, 8,022 below.

Phase D, the verdict, against the criteria fixed before any run:

| Claim | Verdict | Reason |
|---|---|---|
| C1: Table 2.2 "tends to singularity" | Does not hold | √r·‖du/dx‖ ≤ 1 everywhere; the defect is a jump at x = 0. The infinities came from the reciprocal partials. |
| C2: eq 2.73 is an inverse KS map | Holds with correction | Ra must come from atan2, not tan⁻¹(y/x); Psi must be 0, it is not free. |
| C3: eq 2.73 is better than Table 2.2 | Does not hold | It jumps once per revolution instead of twice, but its conditioning is worse whenever i > 45° (polar: 1963 against 1.000). The figures show TLE sampling and the zero assignment, not a property of either map. |
| C4: useful in orbital applications | Holds with correction | It is usable wherever an inverse is needed, but no propagation or FIM result changes with the inverse. Orbit determination and filtering need a path-continuous inverse, which neither map gives. |

`ALGORITHM.md` lists the printed slips in §2.3.4 as an erratum.

**Issue #8 (done 2026-12-29)** turns this into a proof,
`proof_2_3_4.pdf` (10 pages, kept locally, not in the repo), checked step by step in
`notebooks/proof_2_3_4.nb`. It proves the section's main result:
- eqs 2.71-2.73 give an inverse of the KS map, with Ra by atan2 and
  Psi = 0;
- the eq 2.48 velocity satisfies the bilinear relation;
- a propagation started from it gives the same trajectory as one started
  from Table 2.2, under the full perturbed equations of motion
  (2.45-2.47).

For the three statements that do not hold, it proves what is true
instead:
- Table 2.2 is regular: √r·‖du/dx‖ ≤ 1.
- No inverse is continuous on a whole sphere, even if its sign may
  change from point to point (Poincaré–Brouwer). The path-continuous
  inverse is the KS flow itself, and one Kepler revolution takes it from
  u to −u, so no pointwise inverse matches it over a revolution.
- Eq 2.73 jumps once per revolution against twice, but is worse
  conditioned above 45° latitude.

It also found one more slip, in eq 2.48: u3′ is printed as a copy of
u1′; it should be ½(−u3ẋ − u4ẏ + u1ż).

The proof is revised against Stiefel & Scheifele (1971), cited by their
(section, equation) numbers:
- Table 2.2 is their (9,69)–(9,70), and their p. 33 says its
  denominators vanish only at r = 0.
- The fibre is their (43,9), and the velocity rule is (9,37) and (9,71).
  (9,71) also confirms the corrected u3′.
- Their §9 Theorem 8 already implies that the trajectory does not depend
  on the inverse.

Eqs 2.71–2.73 are not in the book. In its picture of a KS point as a
position with a tangent direction (§44), eq 2.73 attaches the local east
direction to each position.

Independent of every other repo under `GitHub\` except KSROP (reused for
the KS transformation, same pattern as KS-Pc/OREM).

## 2. Project Structure

```
KS-FIM/
├── src/
│   ├── linalg.F       Jacobi eigenvalue solver, small determinant/
│   │                    matrix-inverse/covariance-sandwich helpers
│   ├── fim.F           FIM builders (Cartesian analytical gradient, KS
│   │                    finite-difference AND analytical gradient),
│   │                    rank-corrected reduced-determinant helpers
│   ├── timeconv.F       GMST (IAU-1982) + geodetic-to-ECI conversion
│   ├── dynamics.F        exact two-body Kepler flow map + finite-
│   │                      difference STMs, Cartesian and KS (Phase 6)
│   ├── kalman.F          sequential scalar Kalman covariance update
│   │                      (Phase 6)
│   └── ksinverse.F       inverse KS maps of thesis section 2.3.4
│                          (Table 2.2, eq 2.73, variants), fibre
│                          rotation, path-continuous inverse (issue #7)
├── app/
│   ├── ksfim_case_study.F   reproduces the COSPAR presentation's own
│   │                          4 HEO case-study objects (GMST-accurate)
│   │                          plus its GEO case (issue #1)
│   ├── ksfim_timeseries.F   multi-revolution closed-form-ratio check,
│   │                          144 samples over 2 revs of object 35497
│   │                          (issue #2)
│   ├── ksfim_ekf_study.F    sequential EKF-style study, issue #5
│   │                          Phase 6 (inconclusive result)
│   └── ksfim_inverse_orbits.F  inverse KS maps along 9 orbits:
│                              jumps and conditioning (issue #7)
├── test/
│   ├── test_fim_cartesian.F            hand-computable sanity check
│   ├── test_fim_ks_rank.F              core rank-deficiency test
│   ├── test_fim_reduced_consistency.F  Jacobian-scaling-artifact test
│   ├── test_fim_analytical_vs_fd.F     analytical-vs-numerical gradient
│   │                                    cross-check (issue #4)
│   ├── test_timeconv.F                 GMST/geodetic-to-ECI checks
│   │                                    (issue #3)
│   ├── test_fim_geo_edge.F             1-/2-station rank-tracking edge
│   │                                    case (issue #1)
│   ├── test_fim_ratio_formula.F        exact ratio=64*r^3 closed-form
│   │                                    check (issue #2)
│   ├── test_fim_condition_number.F     condition-number invariance check
│   │                                    (issue #5)
│   ├── test_dynamics.F                 exact-flow/STM validation
│   │                                    (Phase 6)
│   ├── test_kalman.F                   Kalman update validation
│   │                                    (Phase 6)
│   ├── test_mat_inverse.F              Gauss-Jordan inverse validation
│   │                                    (Phase 6)
│   └── test_ks_inverse.F               inverse KS maps against each
│                                        other, car2ks and the closed
│                                        forms of the notebook (issue #7)
├── notebooks/
│   ├── inverse_ks_2_3_4.nb   issue #7 Phase A: exact algebra of thesis
│   │                         section 2.3.4 (Mathematica, with outputs)
│   └── proof_2_3_4.nb        issue #8: exact checks of every identity
│                             in the issue #8 proof (proof_2_3_4.pdf)
├── figures/
│   └── issue7_catalog_ks_maps.png  issue #7 Phase C: data of thesis
│                                   Figs 2.4/2.5 against a TLE catalogue
├── tools/
│   ├── catalog_ks_maps.py    issue #7 Phase C: checks and statistics of
│                             the Figs 2.4/2.5 data, draws that figure
│   ├── gen_nb_inverse.py     writes inverse_ks_2_3_4.nb's input cells
│   ├── gen_nb_proof.py       writes proof_2_3_4.nb's input cells
│   ├── nbcells.py            cell helpers  } copied unchanged from
│   └── run_notebook.wls      headless run  } KS-Obl tools/
├── input/
│   └── const_new.dat   physical constants (from KSROP)
├── fpm.toml
└── ALGORITHM.md         full methodology + findings writeup
```

## 3. Quick Start

```bash
fpm build --compiler ifx
fpm test --compiler ifx
fpm run ksfim_case_study --compiler ifx
fpm run ksfim_timeseries --compiler ifx
fpm run ksfim_ekf_study --compiler ifx
fpm run ksfim_inverse_orbits --compiler ifx
```

Expect 123/123 tests passing and, for each of the 4 HEO case-study objects
plus the GEO case, a printed comparison of the raw (presentation-style)
and rank-corrected KS/Cartesian determinant ratios (both finite-difference
and analytical). `ksfim_timeseries` prints the max relative deviation from
the exact closed-form ratio `64·r³` across 2 full revolutions (expect
`~1e-9`). `ksfim_ekf_study` prints an explicit INCONCLUSIVE verdict for
the sequential-filtering question (issue #5) — see §8.

## 4. Building / Setup

Fortran, `fpm`-based, fixed-form source with implicit typing (matches
KSROP/OREM/KS-Pc convention). Verified with Intel `ifx` 2025.0 on Windows
via the Visual Studio + Intel oneAPI environment (`vcvars64.bat` +
Intel Fortran `vars.bat`, both required in the same shell session before
invoking `fpm`). Not yet verified with `gfortran`.

## 5. Running

- `fpm run ksfim_case_study --compiler ifx` — prints the 4-object
  case-study comparison described in Quick Start.
- `fpm run ksfim_timeseries --compiler ifx` — prints and writes
  `output/ksfim_timeseries_35497.csv`, the 144-sample multi-revolution
  closed-form-ratio check described in Quick Start.
- `fpm run ksfim_ekf_study --compiler ifx` — prints and writes
  `output/ksfim_ekf_study_35497.csv`, the Phase 6 sequential EKF-style
  study (issue #5) — see `ALGORITHM.md` §5 for why the result is reported
  as inconclusive rather than a confirmed finding.
- No CLI arguments or config files — all inputs (orbital elements, station
  coordinates) are hardcoded from the source presentation's own published
  tables, directly in the `app/*.F` files.
- Issue #7 notebook (Mathematica 10.0 or later, no front end needed): from
  the repo root, `py -3 tools/gen_nb_inverse.py <input.nb>` writes the input
  cells; then set `NB_IN=<input.nb>` and `NB_OUT=notebooks/inverse_ks_2_3_4.nb`
  and run `math -noprompt -run '<<"tools/run_notebook.wls"; Exit[]'`. It
  evaluates every cell in order (about 1 s) and saves the notebook with its
  outputs. Every check prints `True` or the stated closed form.
  `nbcells.py` and `run_notebook.wls` are copies of KS-Obl's `tools/` files;
  change them there first.
- Issue #8 proof: `notebooks/proof_2_3_4.nb` is built the same way from
  `tools/gen_nb_proof.py` (88 input cells, about 1 s).
- Issue #7 Phase C (Python with numpy, matplotlib and sgp4; about 1 min):
  `py -3 -I tools/catalog_ks_maps.py <dir> <catalogue.tle> 2018-12-09T13:00 <out_dir>`.
  `<dir>` holds the 2018 figure data `KS_Full.out` and `KSO_Full.out`, and
  `<catalogue.tle>` is a full two-line catalogue. Neither is in the repo
  (Space-Track terms). It prints the checks and statistics as JSON, writes
  them to `<out_dir>/catalog_ks_stats.json`, and draws
  `<out_dir>/issue7_catalog_ks_maps.png`.

## 6. Testing

`fpm test --compiler ifx` — **123/123 tests passing** (2026-12-28; 92
before issue #7):
- `test_ks_inverse`: 31/31 (issue #7). Covers:
  - round trips of the four inverses, and iopt 1 against `car2ks`;
  - eq 2.73's gauge, its -u at the Ra cut and its lack of a limit at the
    pole;
  - the precision loss of the printed asin form;
  - finite-difference τ against the notebook's closed forms, and Table
    2.2's bound of 1;
  - KS FIM invariance;
  - the bilinear relation;
  - propagation from either inverse;
  - path-continuous inverse against the KS flow;
  - the reciprocal-table gradient.
- `test_fim_cartesian`: 3/3 — Cartesian FIM builder matches a
  hand-computable orthogonal-line-of-sight geometry exactly.
- `test_fim_ks_rank`: 24/24 — `rank(F_ks) = min(nstat, 3)` across 3
  orbital regimes (LEO/GTO/high-e) × 4 station counts (2-5), never rank 4.
- `test_fim_reduced_consistency`: 1/1 — the rank-corrected KS/Cartesian
  ratio is constant to 7-8 significant figures across 5 very different
  station configurations at a fixed satellite position.
- `test_fim_analytical_vs_fd`: 9/9 (issue #4) — the analytical KS-space
  gradient agrees with the finite-difference one to ~`1e-10` relative,
  including matching rank and reduced determinant.
- `test_timeconv`: 4/4 (issue #3) — `gmst_deg` matches the published
  J2000.0 reference value to `1e-4` deg; `geodetic_to_eci` sanity checks.
- `test_fim_geo_edge`: 4/4 (issue #1) — `rank(F_ks)=rank(F_cartesian)`
  holds down to the extreme edge case of a single observing station.
- `test_fim_ratio_formula`: 20/20 (issue #2) — the exact closed form
  `reduced_det_ks/det_cartesian = 64·r³` holds to `~1e-8`–`1e-10` relative
  precision across 10 varied orbits/station geometries.
- `test_fim_condition_number`: 10/10 (issue #5) — `condition_number(F_ks)
  = condition_number(F_cartesian)` exactly across the same 10 orbits/
  station geometries — no conditioning advantage in the linear/FIM sense.
- `test_dynamics`: 12/12 (Phase 6) — exact-Kepler-flow round-trip,
  energy conservation, and the `2·L3(u)·(du/dr)=I3` right-inverse
  identity for `car2ks_jacobian`.
- `test_kalman`: 3/3 (Phase 6) — scalar Kalman update vs. a
  hand-computable 1D case; trace/symmetry sanity in 3D.
- `test_mat_inverse`: 2/2 (Phase 6) — Gauss-Jordan inverse vs.
  `A·A⁻¹=I` for 3×3/4×4.

## 7. Inputs & Outputs

**Inputs** (see `ALGORITHM.md` §3): Keplerian elements, station geodetic
coordinates, per-station range-measurement σ — all hardcoded per case
study, transcribed directly from the source presentation's own tables (not
re-derived).

**Outputs**: `ksfim_case_study` is console output only. `ksfim_timeseries`
prints a summary and writes `output/ksfim_timeseries_35497.csv` (per-step
`r`, rank, raw/reduced determinants, actual vs. predicted ratio, reldiff).
`ksfim_ekf_study` prints a summary (with explicit INCONCLUSIVE verdict)
and writes `output/ksfim_ekf_study_35497.csv` (per-step `r`, rank and
condition number of each representation's position-marginal covariance).
`ksfim_inverse_orbits` prints a table and writes
`output/ksfim_inverse_orbits.csv`: for each of 9 orbits and each inverse,
jumps per revolution, largest jump and smooth fibre turn (degrees),
largest `sqrt(r)|du/dx|_F` and the declination where it occurs, and for
the path-continuous inverse `|u_N + u_0|/sqrt(r)` after one revolution.
`tools/catalog_ks_maps.py` writes `catalog_ks_stats.json` and the figure
committed as `figures/issue7_catalog_ks_maps.png`. The figure has four
panels: (a) Table 2.2 u2 against u1, from the 2018 data; (b) eq 2.73 u4
against u3, from the same data; (c) the same for the 2018-12-09
catalogue at each TLE epoch; (d) the same catalogue at one instant.
Points are coloured by hemisphere.

## 8. Known Issues / Limitations

See `ALGORITHM.md` §9 for the full technical detail. Issue #5 remains
open: Phase 5 ruled out any linear-FIM-based reading (condition number is
exactly representation-invariant too); Phase 6 built the actual
sequential EKF-style study the deeper nonlinear question calls for, but
the result is **inconclusive** — a jagged, numerically-noisy divergence
pattern rather than a confirmed effect, most likely an artifact of the
finite-difference STM chain rather than real physics. A decisive answer
would need an analytical (not finite-differenced) KS state transition
matrix — unstarted future work. #1 (GEO case) resolved in Phase 3; #2
(multi-revolution time series) resolved in Phase 4; #3 (GMST-accurate
station placement) and #4 (analytical-gradient cross-check) resolved in
Phase 2.

## 9. Version History

- **2026-12-28** — Issue #7 opened (validate thesis section 2.3.4, the
  alternate inverse KS transformation). Phase A, the exact algebra, is in
  `notebooks/inverse_ks_2_3_4.nb`, with generator and runner in `tools/`;
  results are summarised in §1 and in `ALGORITHM.md`. Phase B adds
  `src/ksinverse.F`, `app/ksfim_inverse_orbits.F` and
  `test/test_ks_inverse.F` (31 checks; 123/123 tests). Phase C adds
  `tools/catalog_ks_maps.py` and `figures/issue7_catalog_ks_maps.png`
  (the 2018 data of Figs 2.4/2.5, and a 2018-12-09 catalogue). Phase D
  gives the verdict per claim (§1) and an erratum to §2.3.4 in
  `ALGORITHM.md`; issue #7 is done.
- **2026-12-29** — Issue #8: `docs/proof_2_3_4.tex`/`.pdf`, a proof of
  the main result of thesis §2.3.4 with the corrections it needs, and of
  the true statements that replace the three false ones. Every identity is
  checked in `notebooks/proof_2_3_4.nb` (`tools/gen_nb_proof.py`). New
  slip found: eq 2.48's u3′.
- **2026-12-29** — Issue #8, revision 2: the proof is checked against
  Stiefel & Scheifele (1971). Every step that the book contains now cites
  it (thesis-to-book equation table in §1). New results:
  - eq 2.73 is the book's "position plus east direction" (§44);
  - Theorem 4 is now proved via Poincaré–Brouwer, and it now holds even
    for inverses that may change sign;
  - the book's holonomy (§44 Theorem 8) is set beside the curl result;
  - one Kepler revolution reverses u (Proposition 5);
  - the book gives an independent derivation of Theorem 6.

  The notebook grows to 88 input cells, all `True`.

- **2026-12-31** — The issue #8 proof (`proof_2_3_4.tex`/`.pdf`) is no
  longer in the repo; it is kept locally. `notebooks/proof_2_3_4.nb` and
  its generator still name it by file. No change to any check. The same
  day the two files were removed from the git history: the commits since
  2026-12-29 have new hashes, so older clones must be re-cloned.
- **2026-08-05** — Initial implementation. `src/linalg.F` (Jacobi
  eigenvalue solver), `src/fim.F` (Cartesian + KS FIM builders,
  rank-corrected reduced-determinant helpers), full test suite (28/28
  passing), and `app/ksfim_case_study.F` reproducing the source
  presentation's 4 HEO case-study objects. Core finding: the presentation's
  raw 4×4-vs-3×3 determinant comparison is not methodologically sound —
  the KS-space FIM is structurally rank-deficient (confirmed empirically
  in every tested case), and the rank-corrected KS/Cartesian ratio behaves
  as a predictable coordinate-scaling artifact, not genuine new
  observability information. See `ALGORITHM.md` §8.
- **2026-08-05 (Phase 2)** — Issues #3 and #4 resolved same day.
  `src/timeconv.F` (`gmst_deg`, `geodetic_to_eci`) adds real per-object
  GMST-accurate station placement to the case study; `range_grad_ks_
  analytical`/`fim_build_ks_analytical` (`src/fim.F`) add an independent
  analytical gradient (textbook `dr=2L(u)du` identity) alongside the
  original finite-difference one. Both strengthen the finding rather than
  just extending it: the analytical gradient agrees with the numerical one
  to full displayed precision (not just a numerical-differencing
  artifact), and the GMST fix left the rank-corrected KS/Cartesian ratio
  bit-for-bit unchanged (depends only on satellite position, exactly as
  predicted) while the *raw* ratio changed substantially under the same
  station-geometry change — even flipping sign for object 42928, which is
  physically nonsensical for a real information metric. 41/41 tests
  passing. See `ALGORITHM.md` §8.
- **2026-08-05 (Phase 3)** — Issue #1 resolved. Added the source
  presentation's GEO case (object 28868, ANIK F1R — a representative
  near-GEO state is used since the source doesn't publish exact orbital
  elements for this case) with its own 1-/2-station sub-cases, plus a
  dedicated regression test (`test_fim_geo_edge`) at the same regime.
  Confirms `rank(F_ks)=rank(F_cartesian)` down to the extreme edge case of
  a single station (rank 1), and generalizes a caveat the source
  presentation only noted for near-degenerate close station pairs (raw
  determinant → 0) into "true at any low station count." Also caught and
  fixed a units mistake found while adding this case: station σ had been
  set to the station *altitude* values instead of the slide's published
  `σ=10 km` — a magnitude-only correction, confirmed not to affect any
  rank or ratio-based finding. 45/45 tests passing. See `ALGORITHM.md` §8.
- **2026-08-05 (Phase 4)** — Issue #2 resolved, plus a bonus exact
  derivation. Derived and verified the closed form
  `reduced_det_ks/det_cartesian = 64·r³` (`test_fim_ratio_formula`, 20/20,
  10 varied orbits/station geometries), then added
  `app/ksfim_timeseries.F` tracking object 35497 across 2 full revolutions
  (144 samples) — the closed-form prediction holds at every sampled point,
  max relative deviation `1.474×10⁻⁹`. This subsumes and strengthens the
  earlier "constant across station geometry" finding (Phase 1) into an
  exact, position-only-dependent formula, and shows the observability
  variation the source presentation's own plots show over a revolution is
  fully explained by `r`'s own variation along the orbit. 65/65 tests
  passing. See `ALGORITHM.md` §5, §8.
- **2026-08-05 (Phase 5)** — Issue #5 narrowed (not closed). Since Phase
  4's exact formula means every nonzero `F_ks` eigenvalue scales by the
  same factor relative to `F_cartesian`, their eigenvalue *ratios* are
  invariant too — `test_fim_condition_number` (10/10) confirms
  `condition_number(F_ks) = condition_number(F_cartesian)` exactly across
  10 orbits/station geometries. KS coordinates offer no conditioning
  advantage in the linear/FIM sense, closing that reading of issue #5.
  What remains open and out of scope here is whether actual *nonlinear*
  filter behavior (EKF/UKF linearization-point sensitivity over a real
  tracking timeline) shows a representation-dependent effect — a
  different, larger investigation than this repo's FIM-snapshot analysis.
  75/75 tests passing. See `ALGORITHM.md` §8.
- **2026-08-05 (Phase 6)** — Issue #5's deeper question tackled directly:
  a full sequential EKF-style study (`app/ksfim_ekf_study.F`,
  `src/dynamics.F` exact-flow-map + finite-difference STMs, `src/kalman.F`
  scalar covariance updates) tracking object 35497 over 144 steps/2
  revolutions in both representations. Caught and fixed a real,
  previously-latent bug along the way: the `w` (KS oscillator frequency)
  formula used since Phase 1 had the wrong sign/coefficient (`NaN` in
  every prior phase, harmless there since nothing used KS velocity until
  now) — fixed repo-wide (11 occurrences). The naive full-state
  condition-number comparison also wasn't fair (conflates position/
  velocity units and KS's gauge redundancy); fixed via Schur-complement
  position marginalization (new `mat_inverse`, `src/linalg.F`). Even
  after both fixes, the result is **inconclusive**: `rank(P_pos_ks) !=
  rank(P_pos_cart)` at half the steps and condition numbers diverge, but
  jaggedly (2-3 orders of magnitude between adjacent steps) rather than
  smoothly — the signature of finite-difference-STM numerical
  sensitivity, not a confirmed physical effect. Issue #5 stays open;
  reported honestly as inconclusive rather than forced into a clean
  verdict. 92/92 tests passing. See `ALGORITHM.md` §5, §8.

## 10. Dependencies / References

- **KSROP** (`git+https://github.com/hari251086/KSROP`, tag `v2.2.0`) —
  KS transformation (`car2ks`/`ks2car`), Keplerian-Cartesian conversion
  (`oe2car`), physical constants.
- **Thesis section 2.3.4 (issue #7)**: the author's PhD thesis, Ch. 2,
  pp. 45-48. Cited sources checked there: Ikeda & Miyachi, Mathematica
  Japonicae 15 (1970) 127-142, eq 3.3; Roa, Urrutxua & Peláez, MNRAS 459
  (2016) 2444-2454, eqs 23-25; Roa, *Regularization in Orbital Mechanics*
  (De Gruyter, 2017), §3.2.4. Data for Phase C, not in the repo: the
  2018-07-30 Figs 2.4/2.5 data (`KS_Full.out`, `KSO_Full.out`, from the
  author's dissertation files, plotted by `Sort_KS.sce`) and a full
  Space-Track TLE catalogue of 2018-12-09. SGP4 is the `sgp4` Python
  package (Vallado's implementation).
- **Source material under evaluation**: "Regularized Orbit Observability
  for Resident Space Objects," H. Sellamuthu, 43rd COSPAR Scientific
  Assembly, PEDAS.1-0023-21 (2021). Local copy at `<research-library>\
  Conferences\c2021 - COSPAR\Paper and Presentation\DROPBOX-31122020\`
  (not part of this repo).
- Related, same-author KS-regularization lineage cited by the source
  presentation: Sellamuthu & Sharma, "Orbit theory with lunar perturbation
  in terms of Kustaanheimo–Stiefel regular elements," J. Guid. Control
  Dyn. 40 (2017) 1272-1277; "Hybrid orbit propagator for small spacecraft
  using Kustaanheimo–Stiefel elements," J. Spacecraft Rockets 55 (2018)
  1282-1288. See also this workspace's `reference_wider_reentry_materials
  _survey` memory for the fuller personal-research lineage this work sits
  in.
