"""Writes the input form of notebooks/inverse_ks_2_3_4.nb (text and code cells,
no outputs): issue #7, Phase A, the exact algebra behind thesis section 2.3.4
("An alternate inverse KS-transformation", eqs 2.71-2.73, Table 2.2).

Usage, from the repo root (the output path is yours to choose):
    py -3 tools/gen_nb_inverse.py nb_input.nb
Then evaluate it and save it with its outputs using tools/run_notebook.wls
(README section 5). The committed notebook is that runner's output."""
import sys

from nbcells import code, section, text, title, write

title("Thesis section 2.3.4: the alternate inverse KS transformation (issue #7, Phase A)")
text("Exact checks of the claims of thesis section 2.3.4 (Ch. 2, pp. 45-48). C1: the inverse of Table 2.2 "
     "\"tends to singularity\" for uses other than starting a propagation. C2: eq 2.73 (T2 o T1, through right "
     "ascension Ra, declination El and Sqrt[r]) is an inverse KS map. C3: eq 2.73 is better than Table 2.2. "
     "C4: eq 2.73 is useful across orbital work. Each check prints True when the identity holds exactly; zq[e] "
     "is True when FullSimplify reduces every entry of e to 0. Nothing is evaluated in floating point. Evaluate "
     "top to bottom in a fresh kernel.")

section("0. The KS map, its fibre and the fibre rotation")
text("L(u) is the KS matrix of eq 2.36, ksx[u] the position of eq 2.37 (the first three components of L(u) u). "
     "Jv[u] = (-u4, u3, -u2, u1) is the direction along the fibre, Rot[ph, u] = cos(ph) u + sin(ph) Jv[u] the "
     "rotation by ph along it.")
code('ClearAll["Global`*"]')
code("Lm[u_] := {{u[[1]], -u[[2]], -u[[3]], u[[4]]}, {u[[2]], u[[1]], -u[[4]], -u[[3]]}, "
     "{u[[3]], u[[4]], u[[1]], u[[2]]}, {u[[4]], -u[[3]], u[[2]], -u[[1]]}}")
code("ksx[u_] := Most[Lm[u] . u]")
code("Jv[u_] := {-u[[4]], u[[3]], -u[[2]], u[[1]]}")
code("Rot[ph_, u_] := Cos[ph] u + Sin[ph] Jv[u]")
code("us = {u1, u2, u3, u4};")
code("zq[e_, a_: True] := Union[Flatten[{FullSimplify[e, a]}]] === {0}")
text("Checks, each True: L L^T = |u|^2 I; the fourth component of L(u) u is 0; the three rows of L3 (the first "
     "three rows of L) are orthogonal to Jv[u], and the fourth row of L is -Jv[u]; ksx is constant along the "
     "fibre; Rot keeps Jv, composes by adding angles, and Rot[Pi, u] = -u.")
code("{zq[Lm[us] . Transpose[Lm[us]] - (us . us) IdentityMatrix[4]], zq[Last[Lm[us] . us]], "
     "zq[Most[Lm[us]] . Jv[us]], zq[Last[Lm[us]] + Jv[us]], zq[ksx[Rot[ph, us]] - ksx[us]]}")
code("{zq[Jv[Rot[ph, us]] - Rot[ph, Jv[us]]], zq[Rot[a, Rot[b, us]] - Rot[a + b, us]], zq[Rot[Pi, us] + us]}")
text("The 2018 notebook KS-Space-.nb rotated u along the fibre with the matrix Rmat below. It is the same rotation. "
     "Expected True.")
code("Rmat = {{Cos[ph], 0, 0, -Sin[ph]}, {0, Cos[ph], Sin[ph], 0}, {0, -Sin[ph], Cos[ph], 0}, "
     "{Sin[ph], 0, 0, Cos[ph]}};")
code("zq[Rmat . us - Rot[ph, us]]")

section("1. Eq 2.71-2.73 is an inverse KS map (claim C2)")
text("T2 of eq 2.71, with r in place of u^2 = r: u = Sqrt[r] (cos(El/2) cos(Ra/2), cos(El/2) sin(Ra/2), "
     "sin(El/2) cos(Ra/2), sin(El/2) sin(Ra/2)). First, ksx of it is the point with spherical coordinates "
     "(r, Ra, El). Expected True.")
code("T2[ra_, el_, rr_] := Sqrt[rr] {Cos[el/2] Cos[ra/2], Cos[el/2] Sin[ra/2], Sin[el/2] Cos[ra/2], "
     "Sin[el/2] Sin[ra/2]}")
code("xs0 = rr {Cos[el] Cos[ra], Cos[el] Sin[ra], Sin[el]};")
code("zq[TrigReduce[ksx[T2[ra, el, rr]]] - xs0, rr > 0]")
text("With T1 of eq 2.72 taking Ra in the right quadrant (ArcTan[x, y], as the 2018 notebook "
     "Tra_Car_KS_via_sph.nb did), T2 o T1 returns (x, y, z) for every point off the z-axis. Expected True.")
code("R = Sqrt[x^2 + y^2 + z^2];")
code("asm = Element[{x, y, z}, Reals] && x^2 + y^2 > 0;")
code("zq[TrigReduce[ksx[T2[ArcTan[x, y], ArcSin[z/R], R]]] - {x, y, z}, asm]")
text("As printed, eq 2.72 has Ra = tan^-1(y/x). For x < 0 that returns (-x, -y, z), the wrong point. Expected "
     "{-x, -y, z}.")
code("FullSimplify[TrigReduce[ksx[T2[ArcTan[y/x], ArcSin[z/R], R]]], asm && x < 0]")
text("Gauge: every u from eq 2.71 has u1 u4 = u2 u3. Expected True.")
code("zq[T2[ra, el, rr][[1]] T2[ra, el, rr][[4]] - T2[ra, el, rr][[2]] T2[ra, el, rr][[3]]]")
text("Half angles: a full turn in Ra turns u into -u, so T2 o T1 jumps to -u (the largest jump possible, "
     "|du| = 2 Sqrt[r]) where Ra wraps: once per revolution for almost every orbit. Expected True.")
code("zq[T2[ra + 2 Pi, el, rr] + T2[ra, el, rr]]")
text("At the pole El = Pi/2, Ra is undefined, and u still depends on it: the position does not change with Ra "
     "(True), but u does (|du/dRa|^2 = r/4, not 0). So T2 o T1 has no limit on the z-axis.")
code("{zq[D[ksx[T2[ra, Pi/2, rr]], ra]], FullSimplify[D[T2[ra, Pi/2, rr], ra] . D[T2[ra, Pi/2, rr], ra], rr > 0]}")

text("Source check. Eq 2.71 is eq 3.3 of Ikeda & Miyachi (1970), their \"analogue of Eulerian parameters\" "
     "for the spherical rotator, with psi = 0, theta -> El and phi -> Ra (there theta is the Euler nutation "
     "angle, from 0 to Pi; the thesis puts the declination in its place). The thesis says Psi \"can be chosen "
     "freely\". Under the KS map of eq 2.37 it cannot: for general psi, ksx of eq 3.3 is not the point "
     "(r, Ra, El); its z-component is r sin(El) cos(psi). Only psi = 0 (mod 2 Pi) gives an inverse. The free "
     "parameter of the fibre is the angle of Rot (section 0). Expected False, then the z-component.")
code("IM[th_, fi_, ps_, rr_] := Sqrt[rr] {Cos[th/2] Cos[(fi + ps)/2], Cos[th/2] Sin[(fi + ps)/2], "
     "Sin[th/2] Cos[(fi - ps)/2], Sin[th/2] Sin[(fi - ps)/2]}")
code("{zq[TrigReduce[ksx[IM[el, ra, ps, rr]]] - xs0, rr > 0], FullSimplify[TrigReduce[ksx[IM[el, ra, ps, rr]][[3]]]]}")
text("With psi = 0 it is eq 2.71 (True).")
code("zq[IM[el, ra, 0, rr] - T2[ra, el, rr]]")

section("2. Table 2.2 picks other points of the same fibres (claim C1, part 1)")
text("Table 2.2 with its zero assignments: TA for x >= 0 (u4 = 0), TB for x < 0 (u3 = 0). Both are inverses "
     "wherever y^2 + z^2 > 0. Expected {True, True}.")
code("TA[x_, y_, z_] := With[{r = Sqrt[x^2 + y^2 + z^2]}, {Sqrt[(r + x)/2], y/Sqrt[2 (r + x)], "
     "z/Sqrt[2 (r + x)], 0}]")
code("TB[x_, y_, z_] := With[{r = Sqrt[x^2 + y^2 + z^2]}, {y/Sqrt[2 (r - x)], Sqrt[(r - x)/2], 0, "
     "z/Sqrt[2 (r - x)]}]")
code("asmA = Element[{x, y, z}, Reals] && y^2 + z^2 > 0;")
code("{zq[ksx[TA[x, y, z]] - {x, y, z}, asmA], zq[ksx[TB[x, y, z]] - {x, y, z}, asmA]}")
text("Never singular: the denominators are r + x on x >= 0 and r - x on x < 0, both at least r. A slip in the "
     "printed table: the last relation of the x < 0 row reads \"u3 = (z u2 - y u3)/(r - x)\", but u3 = 0 there; "
     "it is u4 that equals (z u2 - y u3)/(r - x). Expected True.")
code("zq[TB[x, y, z][[4]] - (z TB[x, y, z][[2]] - y TB[x, y, z][[3]])/(R - x), asmA]")
text("Without the zero assignment, the relations of the x >= 0 row (u1^2 + u4^2 = (r + x)/2, u2 = (y u1 + z u4)/"
     "(r + x), u3 = (z u1 - y u4)/(r + x)) hold for every point Rot[th, TA] of the fibre. This is the angular "
     "parameter of Roa, Urrutxua & Pelaez (2016, eq 23). Expected True.")
code("With[{w = Rot[th, TA[x, y, z]]}, zq[{w[[1]]^2 + w[[4]]^2 - (R + x)/2, w[[2]] - (y w[[1]] + z w[[4]])/(R + x), "
     "w[[3]] - (z w[[1]] - y w[[4]])/(R + x)}, asmA && Element[th, Reals]]]")
text("Any u, from eq 2.73 or anywhere else, is turned into the Table 2.2 point of its own fibre by a rotation: "
     "by the angle with cos = u1/rho, sin = -u4/rho, rho = Sqrt[u1^2 + u4^2], for TA, and with cos = u2/rhoB, "
     "sin = u3/rhoB for TB. So the two inverses differ only in the gauge. Expected {True, True}.")
code("asmU = Element[us, Reals] && u1^2 + u4^2 > 0 && u2^2 + u3^2 > 0;")
code("{With[{rho = Sqrt[u1^2 + u4^2]}, zq[(u1/rho) us - (u4/rho) Jv[us] - TA @@ ksx[us], asmU]], "
     "With[{rho = Sqrt[u2^2 + u3^2]}, zq[(u2/rho) us + (u3/rho) Jv[us] - TB @@ ksx[us], asmU]]}")
text("The jump at x = 0. There TB = Rot[ArcTan[y, z], TA]: the branch switch turns u along the fibre by the "
     "angle of (y, z) about the x-axis, and |TA - TB|^2 = 2 (r - y). Only the point on the +y axis has no jump; "
     "on the -y axis u turns into -u. Expected True, then 2 (Sqrt[y^2 + z^2] - y).")
code("asm0 = Element[{y, z}, Reals] && y^2 + z^2 > 0;")
code("zq[TB[0, y, z] - Rot[ArcTan[y, z], TA[0, y, z]], asm0]")
code("FullSimplify[(TA[0, y, z] - TB[0, y, z]) . (TA[0, y, z] - TB[0, y, z]), asm0]")

section("3. The Jacobian of an inverse, and why none is smooth everywhere (claim C1 part 2, C3)")
text("For any inverse u(x), ksx[u(x)] = x gives 2 L3 du/dx = I. The rows of L3 and Jv[u] are orthogonal, each of "
     "length Sqrt[r], so du/dx = L3^T/(2 r) + Jv[u] v^T with v = (du/dx)^T Jv[u]/r. Hence "
     "r |du/dx|_F^2 = 3/4 + tau^2, tau = r |v|. The 3/4 is the same for every inverse; only tau, the rate at which "
     "the inverse turns along the fibre as x moves, depends on the choice. tau does not change with r.")
code("jac[f_] := D[f, {{x, y, z}}]")
code("vfield[f_] := Transpose[jac[f]] . Jv[f]/(f . f)")
text("Table 2.2. vA and vB, the decomposition for TA (True), then tau_A^2 = (r - x)/(4 (r + x)) and tau_B^2 = "
     "(r + x)/(4 (r - x)) (True, True).")
code("vA = FullSimplify[vfield[TA[x, y, z]], asmA]")
code("vB = FullSimplify[vfield[TB[x, y, z]], asmA]")
code("zq[jac[TA[x, y, z]] - (Transpose[Most[Lm[TA[x, y, z]]]]/(2 R) + Outer[Times, Jv[TA[x, y, z]], vA]), asmA]")
code("{zq[R^2 vA . vA - (R - x)/(4 (R + x)), asmA], zq[R^2 vB . vB - (R + x)/(4 (R - x)), asmA]}")
text("tau_A^2 = (r - x)/(4 (r + x)) is at most 1/4 on x >= 0, and tau_B^2 = (r + x)/(4 (r - x)) at most 1/4 on "
     "x < 0. So Table 2.2 as printed (two branches) has Sqrt[r] |du/dx|_F <= 1 everywhere, against Sqrt[3]/2 = "
     "0.866 for the best possible: no singularity, within 16% of the minimum. It pays for this with the jump at "
     "x = 0. One branch used everywhere has no jump, and tau_A grows without bound only near the -x half-axis.")
text("Eq 2.73, worked in (Ra, El, r). gradS holds the gradients of Ra, El and r; first a check that it inverts the "
     "Jacobian of x(Ra, El, r) (True).")
code("xs = rr {Cos[el] Cos[ra], Cos[el] Sin[ra], Sin[el]};")
code("gradS = {{-Sin[ra], Cos[ra], 0}/(rr Cos[el]), {-Sin[el] Cos[ra], -Sin[el] Sin[ra], Cos[el]}/rr, "
     "{Cos[el] Cos[ra], Cos[el] Sin[ra], Sin[el]}};")
code("asmS = rr > 0 && Cos[el] > 0;")
code("zq[gradS . D[xs, {{ra, el, rr}}] - IdentityMatrix[3], asmS]")
code("jacS[f_] := D[f, {{ra, el, rr}}] . gradS")
code("vS[f_] := Transpose[jacS[f]] . Jv[f]/(f . f)")
code("u2s = T2[ra, el, rr];")
text("v for eq 2.73 is (sin El/2) grad Ra (True); the decomposition holds (True); tau^2 = tan^2(El)/4.")
code("v2 = FullSimplify[vS[u2s], asmS];")
code("zq[v2 - Sin[el]/2 gradS[[1]], asmS]")
code("zq[TrigReduce[jacS[u2s] - (Transpose[Most[Lm[u2s]]]/(2 rr) + Outer[Times, Jv[u2s], v2])], asmS]")
code("FullSimplify[rr^2 v2 . v2, asmS]")
text("So Sqrt[r] |du/dx|_F = Sqrt[3/4 + tan^2(El)/4] for eq 2.73: unbounded near both poles, where Table 2.2 stays "
     "below 1. An orbit of inclination i reaches |El| = i (or 180 deg - i): at El = 82 deg (sun-synchronous) this "
     "is 3.67, at 89 deg 28.7.")
text("The choice Psi = 0 is not forced. Turning eq 2.71 along the fibre by -Ra/2 gives u2n. It is still an "
     "inverse (True), takes the same value at Ra and Ra + 2 Pi (True: no cut), has one value at the north pole "
     "(no Ra left), and its v is (sin El - 1)/2 grad Ra, so tau^2 = (1 - sin El)/(4 (1 + sin El)): bounded "
     "except near the south pole.")
code("u2n = Rot[-ra/2, u2s];")
code("{zq[TrigReduce[ksx[u2n] - xs]], zq[TrigReduce[(u2n /. ra -> ra + 2 Pi) - u2n]]}")
code("FullSimplify[u2n /. el -> Pi/2, rr > 0]")
code("{zq[FullSimplify[vS[u2n], asmS] - (Sin[el] - 1)/2 gradS[[1]], asmS], "
     "zq[rr^2 (vS[u2n] . vS[u2n]) - (1 - Sin[el])/(4 (1 + Sin[el])), asmS]}")
text("Why no inverse is smooth everywhere. v changes with the choice of inverse only by a gradient (a fibre "
     "rotation by an angle f(x) adds grad f), so its curl is the same for every inverse. In Cartesian form "
     "v for eq 2.73 is z (-y, x, 0)/(2 r (x^2 + y^2)), and for u2n (z - r)(-y, x, 0)/(2 r (x^2 + y^2)). All four "
     "curls agree and equal -(x, y, z)/(2 r^3), the field of a point source at the origin whose flux through any "
     "sphere is -2 Pi: one full turn of the fibre angle. A smooth v on a whole sphere would have zero flux, so "
     "every inverse must have a bad set somewhere (no global section of the Hopf bundle). Expected True, then "
     "the common curl.")
code("v2c = z {-y, x, 0}/(2 R (x^2 + y^2));")
code("v2nc = (z - R) {-y, x, 0}/(2 R (x^2 + y^2));")
code("curls = FullSimplify[{Curl[vA, {x, y, z}], Curl[vB, {x, y, z}], Curl[v2c, {x, y, z}], "
     "Curl[v2nc, {x, y, z}]}, Element[{x, y, z}, Reals] && x^2 + y^2 > 0 && y^2 + z^2 > 0];")
code("zq[curls - Table[curls[[1]], {4}]]")
code("curls[[1]]")
text("Where each inverse puts the turn: v integrated around a small loop about each half-axis (radius eps -> 0, "
     "at distance 1 from the origin, anticlockwise about +x or +z). Expected {{-2 Pi, 0}, {Pi, -Pi}, {0, -2 Pi}}. "
     "TA: a full turn round the -x half-axis, none round +x. Eq 2.73: half turns round +z and -z; a half turn of "
     "the fibre angle is u -> -u, which is why it needs the Ra cut. u2n: none round +z, a full turn round -z. "
     "One branch of Table 2.2, and u2n, keep the whole turn on one half-axis; eq 2.73 splits it between the two "
     "poles and adds a cut.")
code("loopx[v_, s_] := Limit[Integrate[(v /. {x -> s, y -> eps Cos[t], z -> eps Sin[t]}) . "
     "{0, -eps Sin[t], eps Cos[t]}, {t, 0, 2 Pi}], eps -> 0, Assumptions -> eps > 0]")
code("loopz[v_, s_] := Limit[Integrate[(v /. {x -> eps Cos[t], y -> eps Sin[t], z -> s}) . "
     "{-eps Sin[t], eps Cos[t], 0}, {t, 0, 2 Pi}], eps -> 0, Assumptions -> eps > 0]")
code("{{loopx[vA, -1], loopx[vA, 1]}, {loopz[v2c, 1], loopz[v2c, -1]}, {loopz[v2nc, 1], loopz[v2nc, -1]}}")

section("4. Velocity, elements and propagation do not depend on the inverse (claim C4)")
text("Eq 2.48 is u' = L(u)^T (xdot, 0)/2. For every u, from any inverse: the bilinear relation B(u, u') = 0 "
     "(eq 2.40) holds, and (2/r) L3(u) u' returns xdot. Expected {True, True}.")
code("xd = {xd1, xd2, xd3};")
code("up[u_] := Transpose[Lm[u]] . Append[xd, 0]/2")
code("Bl[a_, b_] := a[[4]] b[[1]] - a[[3]] b[[2]] + a[[2]] b[[3]] - a[[1]] b[[4]]")
code("{zq[Bl[us, up[us]]], zq[2 Most[Lm[us] . up[us]]/(us . us) - xd]}")
text("A constant fibre rotation commutes with everything in the KS equations of motion (2.41-2.47): "
     "L(R u)^T p = R L(u)^T p for p = (p1, p2, p3, 0), which covers L^T P and dU/du = 2 L^T grad U; dot products "
     "and B are unchanged. So starting from R(u0, u0') gives R(u(s), u'(s)) and the same x(t), xdot(t) and t, and "
     "the elements alpha0 = u0, beta0 = 2 u0* (eq 2.63) turn with it while w and tau do not change. Expected "
     "{True, True, True}.")
code("p4 = {p1, p2, p3, 0};")
code("ws = {w1, w2, w3, w4};")
code("{zq[Transpose[Lm[Rot[ph, us]]] . p4 - Rot[ph, Transpose[Lm[us]] . p4]], "
     "zq[Rot[ph, us] . Rot[ph, ws] - us . ws], zq[Bl[Rot[ph, us], Rot[ph, ws]] - Bl[us, ws]]}")
text("So the choice of inverse when starting a propagation changes no physical result. It matters only where u "
     "is computed afresh from x along a trajectory, and there what is needed is continuity along the path.")

section("5. Observation partials need no inverse; the reciprocal partials of FIM.nb (O5)")
text("For any measurement h(x), dh/du = (dh/dx) 2 L3(u): a polynomial in u, regular for every u, whichever "
     "inverse produced u. Range from a station at (xB, yB, zB) as the example. Expected True.")
code("hr = Sqrt[(ksx[us] - {xB, yB, zB}) . (ksx[us] - {xB, yB, zB})];")
code("zq[D[hr, {us}] - 2 ((ksx[us] - {xB, yB, zB})/hr) . Most[Lm[us]]]")
text("FIM.nb (2018) set du_i/dx_k = 1/(dx_k/du_i) term by term (Du1x = 1/(2 u1), Du4x = 1/(2 u4), ...). "
     "Drec builds that table from ksx; it equals the one in FIM.nb (True).")
code("Drec = Table[1/D[ksx[us][[k]], us[[i]]], {i, 4}, {k, 3}];")
code("fimnb = {{1/(2 u1), 1/(2 u2), 1/(2 u3)}, {-1/(2 u2), 1/(2 u1), 1/(2 u4)}, "
     "{-1/(2 u3), -1/(2 u4), 1/(2 u1)}, {1/(2 u4), -1/(2 u3), 1/(2 u2)}};")
code("zq[Drec - fimnb]")
text("A Jacobian of an inverse must satisfy (dx/du)(du/dx) = I. The table gives 4 on the diagonal and nonzero "
     "terms off it, and it is infinite wherever a component of u is 0, which Table 2.2 always makes one. The "
     "correct, regular form is L3^T/(2 r) (plus any multiple of Jv[u]). Expected: the product matrix, then True.")
code("FullSimplify[2 Most[Lm[us]] . fimnb]")
code("zq[2 Most[Lm[us]] . (Transpose[Most[Lm[us]]]/(2 us . us)) - IdentityMatrix[3]]")

section("6. Summary of Phase A")
text("C2 holds, with Ra taken in the right quadrant (eq 2.72 prints tan^-1(y/x)), and only with Psi = 0: under "
     "eq 2.37 Psi is not a free angle. C1 does not hold for Table 2.2 "
     "itself: it is never singular (Sqrt[r] |du/dx|_F <= 1, minimum 0.866); its defect is the jump at x = 0. "
     "Measurement partials in KS need no inverse; the infinite partials of FIM.nb come from inverting term by "
     "term. On conditioning, C3 fails: eq 2.73 is unbounded near both poles and jumps to -u at the Ra cut. No "
     "inverse can be smooth everywhere; the smallest bad set is one half-axis (Table 2.2 with one branch, or "
     "eq 2.71 turned by -Ra/2). C4: a propagation started from any inverse gives the same physical results. "
     "Phases B and C test these on orbits and on the TLE catalogue.")

write(sys.argv[1])
