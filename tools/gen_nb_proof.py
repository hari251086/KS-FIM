"""Writes the input form of notebooks/proof_2_3_4.nb: the exact checks behind
docs/proof_2_3_4.pdf (issue #8), one cell group per numbered statement of the
proof (Lemma 1, Theorem 1, ...), so each step can be checked on its own.

Usage, from the repo root (the output path is yours to choose):
    py -3 tools/gen_nb_proof.py nb_input.nb
Then evaluate it and save it with its outputs using tools/run_notebook.wls
(README section 5). The committed notebook is that runner's output."""
import sys

from nbcells import code, section, text, title, write

title("Proof checks for thesis section 2.3.4 (docs/proof_2_3_4.pdf)")
text("Every algebraic identity used in docs/proof_2_3_4.pdf, checked exactly. Each heading names the statement "
     "of the proof it belongs to. zq[e] is True when FullSimplify reduces every entry of e to 0. Nothing is "
     "evaluated in floating point. Evaluate top to bottom in a fresh kernel. The arguments that are not "
     "algebra (Lemma 2's converse, Lemma 3(d), Theorem 3's uniqueness step, Theorem 4, Proposition 6) are "
     "proved in the document itself. S&S (9,27) means Stiefel & Scheifele (1971), section 9, equation 27.")

section("Definitions")
text("L(u) of eq 2.36; L3 its first three rows; ksx[u] = L3(u) u, the KS map of eq 2.37; Jv[u] = (-u4, u3, "
     "-u2, u1); Rot[ph, u] = cos(ph) u + sin(ph) Jv[u]; Bl the bilinear form of eq 2.40.")
code('ClearAll["Global`*"]')
code("Lm[u_] := {{u[[1]], -u[[2]], -u[[3]], u[[4]]}, {u[[2]], u[[1]], -u[[4]], -u[[3]]}, "
     "{u[[3]], u[[4]], u[[1]], u[[2]]}, {u[[4]], -u[[3]], u[[2]], -u[[1]]}}")
code("L3[u_] := Most[Lm[u]]")
code("ksx[u_] := L3[u] . u")
code("Jv[u_] := {-u[[4]], u[[3]], -u[[2]], u[[1]]}")
code("Rot[ph_, u_] := Cos[ph] u + Sin[ph] Jv[u]")
code("Bl[a_, b_] := a[[4]] b[[1]] - a[[3]] b[[2]] + a[[2]] b[[3]] - a[[1]] b[[4]]")
code("us = {u1, u2, u3, u4}; ws = {w1, w2, w3, w4}; p4 = {p1, p2, p3, 0};")
code("zq[e_, a_: True] := Union[Flatten[{FullSimplify[e, a]}]] === {0}")

section("Lemma 1: the KS matrix")
text("(a) L^T L = L L^T = |u|^2 I. (b) The fourth component of L(u) u is 0. (c) |K(u)| = |u|^2. "
     "(d) L3(u) w = L3(w) u. (e) The fourth row of L(u) is -Jv[u], and B(a, b) = -Jv[a].b. Expected all True.")
code("{zq[Transpose[Lm[us]] . Lm[us] - (us . us) IdentityMatrix[4]], "
     "zq[Lm[us] . Transpose[Lm[us]] - (us . us) IdentityMatrix[4]], zq[Last[Lm[us] . us]], "
     "zq[ksx[us] . ksx[us] - (us . us)^2], zq[L3[us] . ws - L3[ws] . us], zq[Last[Lm[us]] + Jv[us]], "
     "zq[Bl[us, ws] + Jv[us] . ws]}")

section("Lemma 2: complex form, fibre rotation")
text("With alpha = u1 + i u4 and beta = u2 + i u3 (all u real): K(u) = (|alpha|^2 - |beta|^2, 2 Re(alpha "
     "beta), 2 Im(alpha beta)), and Rot[ph] acts as alpha -> e^(i ph) alpha, beta -> e^(-i ph) beta. "
     "Expected True, True, True.")
code("al = u1 + I u4; be = u2 + I u3;")
code("zq[ksx[us] - ComplexExpand[{al Conjugate[al] - be Conjugate[be], Re[2 al be], Im[2 al be]}]]")
code("With[{w = Rot[ph, us]}, {zq[ComplexExpand[w[[1]] + I w[[4]] - Exp[I ph] al]], "
     "zq[ComplexExpand[w[[2]] + I w[[3]] - Exp[-I ph] be]]}]")
text("Rot[ph] is orthogonal, Rot[a] Rot[b] = Rot[a + b], d/dph Rot[ph] u = Jv[Rot[ph] u], Jv commutes with "
     "Rot, Rot[Pi] u = -u, and K is constant along Rot. Expected all True.")
code("Rm = D[Rot[ph, us], {us}];")
code("{zq[Transpose[Rm] . Rm - IdentityMatrix[4]], zq[Rot[a, Rot[b, us]] - Rot[a + b, us]], "
     "zq[D[Rot[ph, us], ph] - Jv[Rot[ph, us]]], zq[Jv[Rot[ph, us]] - Rot[ph, Jv[us]]], zq[Rot[Pi, us] + us], "
     "zq[ksx[Rot[ph, us]] - ksx[us]]}")
text("S&S (43,9), the fibre as printed there, is Rot[ph] u, and its direction at ph = 0, S&S (43,10), is "
     "Jv[u]. Expected True, True.")
code("ssfib = {u1 Cos[ph] - u4 Sin[ph], u2 Cos[ph] + u3 Sin[ph], -u2 Sin[ph] + u3 Cos[ph], "
     "u1 Sin[ph] + u4 Cos[ph]};")
code("{zq[ssfib - Rot[ph, us]], zq[(D[ssfib, ph] /. ph -> 0) - Jv[us]]}")

section("Lemma 3: S&S's picture, a position and a direction")
text("c2, c3 are the second and third columns of L(u); eta = L3 c2/r, zeta = L3 c3/r (S&S (44,33)). (a) L c2 "
     "and L c3 have fourth component 0; K/r, eta, zeta are orthonormal with (K/r) x eta = zeta. (b) eta(-u) = "
     "eta(u) and eta(lam u) = eta(u), lam > 0. (c) eta(Rot[ph] u) = cos(2 ph) eta + sin(2 ph) zeta (S&S "
     "(44,35)), shown for r eta, r zeta, since r is the same at Rot[ph] u. Expected all True.")
code("c2[u_] := Lm[u][[All, 2]]; c3[u_] := Lm[u][[All, 3]];")
code("eta[u_] := L3[u] . c2[u]/(u . u); zeta[u_] := L3[u] . c3[u]/(u . u);")
code("{zq[Last[Lm[us] . c2[us]]], zq[Last[Lm[us] . c3[us]]], "
     "zq[{ksx[us] . eta[us], ksx[us] . zeta[us], eta[us] . zeta[us], eta[us] . eta[us] - 1, "
     "zeta[us] . zeta[us] - 1}], zq[Cross[ksx[us]/(us . us), eta[us]] - zeta[us]]}")
code("{zq[eta[-us] - eta[us]], zq[eta[lam us] - eta[us], lam > 0]}")
code("zq[TrigReduce[Expand[L3[Rot[ph, us]] . c2[Rot[ph, us]] - "
     "(Cos[2 ph] L3[us] . c2[us] + Sin[2 ph] L3[us] . c3[us])]]]")

section("Theorem 1: eqs 2.71-2.73 give an inverse of the KS map")
text("T2 of eq 2.71 (with u = Sqrt[r]). K(T2) is the point with spherical coordinates (r, Ra, El), and "
     "|T2|^2 = r. Expected True, True.")
code("T2[ra_, el_, rr_] := Sqrt[rr] {Cos[el/2] Cos[ra/2], Cos[el/2] Sin[ra/2], Sin[el/2] Cos[ra/2], "
     "Sin[el/2] Sin[ra/2]}")
code("sph = rr {Cos[el] Cos[ra], Cos[el] Sin[ra], Sin[el]};")
code("{zq[TrigReduce[ksx[T2[ra, el, rr]]] - sph, rr > 0], zq[T2[ra, el, rr] . T2[ra, el, rr] - rr, rr > 0]}")
text("With T1 of eq 2.72 read as Ra = ArcTan[x, y] (the two-argument, quadrant-correct arctangent) and "
     "El = ArcSin[z/r], T2 o T1 returns (x, y, z) off the z-axis; on the z-axis it returns (0, 0, +-r) for "
     "any Ra. Expected True, True, True.")
code("R = Sqrt[x^2 + y^2 + z^2]; asm = Element[{x, y, z}, Reals] && x^2 + y^2 > 0;")
code("{zq[TrigReduce[ksx[T2[ArcTan[x, y], ArcSin[z/R], R]]] - {x, y, z}, asm], "
     "zq[TrigReduce[ksx[T2[ra, Pi/2, rr]]] - {0, 0, rr}, rr > 0], "
     "zq[TrigReduce[ksx[T2[ra, -Pi/2, rr]]] - {0, 0, -rr}, rr > 0]}")

section("Corollary 1: the two values of Ra")
text("Ra and Ra + 2 Pi give u and -u = Rot[Pi] u, two points of the same fibre. Expected True.")
code("zq[T2[ra + 2 Pi, el, rr] - Rot[Pi, T2[ra, el, rr]]]")

section("Remark 1: eq 2.72 as printed")
text("Ra = tan^-1(y/x) returns (-x, -y, z) for x < 0. Counterexample: x = (-1, 0, 0) is mapped to (1, 0, 0). "
     "Expected {-x, -y, z}, then {1, 0, 0}.")
code("FullSimplify[TrigReduce[ksx[T2[ArcTan[y/x], ArcSin[z/R], R]]], asm && x < 0]")
code("ksx[T2[ArcTan[0/(-1)], ArcSin[0], 1]]")

section("Proposition 1: Psi is not free")
text("Ikeda & Miyachi (1970) eq 3.3 with angle psi. Under eq 2.37 its image has z-component r sin(El) cos(psi), "
     "and at El = 0 its x + i y is r e^(i (Ra + psi)). Expected the image, True, True, then True for psi = 0.")
code("IM[th_, fi_, ps_, rr_] := Sqrt[rr] {Cos[th/2] Cos[(fi + ps)/2], Cos[th/2] Sin[(fi + ps)/2], "
     "Sin[th/2] Cos[(fi - ps)/2], Sin[th/2] Sin[(fi - ps)/2]}")
code("kim = FullSimplify[TrigReduce[ksx[IM[el, ra, ps, rr]]]]")
code("{zq[kim[[3]] - rr Sin[el] Cos[ps]], zq[ExpToTrig[(kim[[1]] + I kim[[2]] /. el -> 0) - rr Exp[I (ra + ps)]]]}")
code("zq[IM[el, ra, 0, rr] - T2[ra, el, rr]]")

section("Proposition 2: the points eq 2.73 chooses")
text("u1 u4 = u2 u3; (u3, u4) = tan(El/2) (u1, u2); u1^2 + u2^2 = r cos^2(El/2). Expected True, True, True.")
code("t2 = T2[ra, el, rr];")
code("{zq[t2[[1]] t2[[4]] - t2[[2]] t2[[3]]], zq[{t2[[3]], t2[[4]]} - Tan[el/2] {t2[[1]], t2[[2]]}, "
     "rr > 0 && Cos[el/2] > 0], zq[t2[[1]]^2 + t2[[2]]^2 - rr Cos[el/2]^2, rr > 0]}")
text("(b) eta of eq 2.71 is the east vector a = (-sin Ra, cos Ra, 0) and zeta the north vector b = "
     "(-sin El cos Ra, -sin El sin Ra, cos El), the frame of S&S (44,38). Expected True, True.")
code("{zq[TrigReduce[eta[t2]] - {-Sin[ra], Cos[ra], 0}, rr > 0], "
     "zq[TrigReduce[zeta[t2]] - {-Sin[el] Cos[ra], -Sin[el] Sin[ra], Cos[el]}, rr > 0]}")

section("Theorem 2: the velocity of eq 2.48")
text("u' = L(u)^T (xdot, 0)/2 for any u: B(u, u') = 0 (eq 2.40) and (2/r) L3(u) u' = xdot (eq 2.39). "
     "Expected True, True.")
code("xd = {xd1, xd2, xd3}; up[u_] := Transpose[Lm[u]] . Append[xd, 0]/2")
code("{zq[Bl[us, up[us]]], zq[2 L3[us] . up[us]/(us . us) - xd]}")
text("Remark 2. The printed eq 2.48 repeats u1' as u3'. Its third component differs from L^T (xdot, 0)/2 (the "
     "difference is shown). L^T (xdot, 0)/2 is S&S (9,71) as printed there, with u3' = (-u3 xdot - u4 ydot + "
     "u1 zdot)/2 (True).")
code("pr248 = {u1 xd1 + u2 xd2 + u3 xd3, -u2 xd1 + u1 xd2 + u4 xd3, u1 xd1 + u2 xd2 + u3 xd3, "
     "u4 xd1 - u3 xd2 + u2 xd3}/2;")
code("Simplify[pr248 - up[us]]")
code("ss971 = {u1 xd1 + u2 xd2 + u3 xd3, -u2 xd1 + u1 xd2 + u4 xd3, -u3 xd1 - u4 xd2 + u1 xd3, "
     "u4 xd1 - u3 xd2 + u2 xd3}/2;")
code("zq[up[us] - ss971]")

section("Lemma 4: fibre rotation commutes with the KS quantities")
text("(a) L3(R u) R w = L3(u) w. (b) L(R u)^T p = R L(u)^T p for p = (p1, p2, p3, 0). (c) (R u).(R w) = u.w. "
     "(d) B(R u, R w) = B(u, w). (e) u' of eq 2.48 at R u is R u'. Expected all True.")
code("{zq[L3[Rot[ph, us]] . Rot[ph, ws] - L3[us] . ws], "
     "zq[Transpose[Lm[Rot[ph, us]]] . p4 - Rot[ph, Transpose[Lm[us]] . p4]], "
     "zq[Rot[ph, us] . Rot[ph, ws] - us . ws], zq[Bl[Rot[ph, us], Rot[ph, ws]] - Bl[us, ws]], "
     "zq[up[Rot[ph, us]] - Rot[ph, up[us]]]}")
text("Eq 2.42 = S&S (9,45): for any potential U(x), dU/du = 2 L3(u)^T grad U. Expected True.")
code("gradAt[u_] := Through[{Derivative[1, 0, 0][Uf], Derivative[0, 1, 0][Uf], Derivative[0, 0, 1][Uf]}"
     "[Sequence @@ ksx[u]]]")
code("zq[D[Uf @@ ksx[us], {us}] - 2 Transpose[L3[us]] . gradAt[us]]")

section("Theorem 3: propagation does not depend on the inverse")
text("Eq 2.45 is S&S (9,53): -(1/4) d(r U)/du = -(U/2) u - (r/4) dU/du. Expected True.")
code("zq[-D[(us . us) (Uf @@ ksx[us]), {us}]/4 - (-(Uf @@ ksx[us])/2 us - (us . us)/4 D[Uf @@ ksx[us], {us}])]")
text("The right side of eq 2.45, with U, grad U and P their values at x = K(u) (the same at R u), and with "
     "ener the total energy: rhs(R u, R u') = R rhs(u, u'). The energy rate of eq 2.46 and t' = u.u of eq "
     "2.47 do not change. Expected True, True, True.")
code("rhs[u_] := -(ener/2) u - (U0/2) u - (u . u)/4 (2 Transpose[Lm[u]] . {g1, g2, g3, 0} - "
     "2 Transpose[Lm[u]] . {P1, P2, P3, 0})")
code("{zq[rhs[Rot[ph, us]] - Rot[ph, rhs[us]]], "
     "zq[Rot[ph, ws] . (Transpose[Lm[Rot[ph, us]]] . {P1, P2, P3, 0}) - ws . (Transpose[Lm[us]] . {P1, P2, P3, 0})], "
     "zq[Rot[ph, us] . Rot[ph, us] - us . us]}")
text("The KS elements of eq 2.63 rotate with u: alpha0 = u, beta0 = 2 u* with u* = L^T(u) rdot/(4 w) (eq 2.62); "
     "tau0 = (u . u*)/w does not change. Expected True, True.")
code("ustar[u_] := Transpose[Lm[u]] . Append[xd, 0]/(4 wf)")
code("{zq[ustar[Rot[ph, us]] - Rot[ph, ustar[us]]], zq[Rot[ph, us] . ustar[Rot[ph, us]] - us . ustar[us]]}")

section("Theorem 4 and Remark 5: no inverse is continuous on a whole sphere")
text("The proof (Lemma 3 and the Poincare-Brouwer theorem) is in the document. Remark 5, its quantitative "
     "form: the fibre-turning field v of Table 2.2 has curl -(x, y, z)/(2 r^3), whose flux through the unit "
     "sphere is -2 Pi, and through the upper hemisphere -Pi (half the hemisphere's area, as S&S (44,40) "
     "and Lemma 3(c) predict). Expected True, then -2 Pi, then -Pi.")
code("TA[x_, y_, z_] := With[{r = Sqrt[x^2 + y^2 + z^2]}, {Sqrt[(r + x)/2], y/Sqrt[2 (r + x)], "
     "z/Sqrt[2 (r + x)], 0}]")
code("TB[x_, y_, z_] := With[{r = Sqrt[x^2 + y^2 + z^2]}, {y/Sqrt[2 (r - x)], Sqrt[(r - x)/2], 0, "
     "z/Sqrt[2 (r - x)]}]")
code("asmA = Element[{x, y, z}, Reals] && y^2 + z^2 > 0;")
code("jac[f_] := D[f, {{x, y, z}}]")
code("vfield[f_] := Transpose[jac[f]] . Jv[f]/(f . f)")
code("vA = FullSimplify[vfield[TA[x, y, z]], asmA]; cv = -{x, y, z}/(2 R^3);")
code("zq[Curl[vA, {x, y, z}] - cv, asmA]")
code("Integrate[(cv /. {x -> Sin[t] Cos[p], y -> Sin[t] Sin[p], z -> Cos[t]}) . "
     "{Sin[t] Cos[p], Sin[t] Sin[p], Cos[t]} Sin[t], {t, 0, Pi}, {p, 0, 2 Pi}]")
code("Integrate[(cv /. {x -> Sin[t] Cos[p], y -> Sin[t] Sin[p], z -> Cos[t]}) . "
     "{Sin[t] Cos[p], Sin[t] Sin[p], Cos[t]} Sin[t], {t, 0, Pi/2}, {p, 0, 2 Pi}]")

section("Lemma 5: the Jacobian of any inverse")
text("The rows of L3(u) and Jv[u] are orthogonal, each of length Sqrt[r], so L3^T L3/r + Jv Jv^T/r = I and "
     "du/dx = L3^T/(2 r) + Jv[u] v^T. L3 L3^T = r I, so L3^T/(2 r) multiplies lengths by 1/(2 Sqrt[r]), the "
     "conformal factor of S&S section 43 Theorem 3. Expected True (x4).")
code("{zq[Transpose[L3[us]] . L3[us]/(us . us) + Outer[Times, Jv[us], Jv[us]]/(us . us) - IdentityMatrix[4]], "
     "zq[L3[us] . Jv[us]], zq[Jv[us] . Jv[us] - us . us], zq[L3[us] . Transpose[L3[us]] - (us . us) IdentityMatrix[3]]}")

section("Theorem 5: Table 2.2 is regular; its only defect is the jump at x = 0")
text("TA (x >= 0, u4 = 0) and TB (x < 0, u3 = 0) are inverses. tau_A^2 = (r - x)/(4 (r + x)), tau_B^2 = "
     "(r + x)/(4 (r - x)), and the decomposition of Lemma 5 holds for TA. Expected True (x5).")
code("vB = FullSimplify[vfield[TB[x, y, z]], asmA];")
code("{zq[ksx[TA[x, y, z]] - {x, y, z}, asmA], zq[ksx[TB[x, y, z]] - {x, y, z}, asmA], "
     "zq[R^2 vA . vA - (R - x)/(4 (R + x)), asmA], zq[R^2 vB . vB - (R + x)/(4 (R - x)), asmA], "
     "zq[jac[TA[x, y, z]] - (Transpose[L3[TA[x, y, z]]]/(2 R) + Outer[Times, Jv[TA[x, y, z]], vA]), asmA]}")
text("At x = 0: TB = Rot[ArcTan[y, z]] TA, and |TA - TB|^2 = 2 (r - y). The printed x < 0 row's last relation "
     "holds for u4, not u3. Expected True, 2 (Sqrt[y^2 + z^2] - y), True.")
code("asm0 = Element[{y, z}, Reals] && y^2 + z^2 > 0;")
code("zq[TB[0, y, z] - Rot[ArcTan[y, z], TA[0, y, z]], asm0]")
code("FullSimplify[(TA[0, y, z] - TB[0, y, z]) . (TA[0, y, z] - TB[0, y, z]), asm0]")
code("zq[TB[x, y, z][[4]] - (z TB[x, y, z][[2]] - y TB[x, y, z][[3]])/(R - x), asmA]")
text("S&S (9,69) and (9,70) with their free angle ph are Rot[ph] TA and Rot[-ph] TB; Table 2.2 is ph = 0. "
     "Expected True, True.")
code("SSA[ph_] := With[{a = Sqrt[(R + x)/2]}, {a Cos[ph], (y a Cos[ph] + z a Sin[ph])/(R + x), "
     "(z a Cos[ph] - y a Sin[ph])/(R + x), a Sin[ph]}]")
code("SSB[ph_] := With[{a = Sqrt[(R - x)/2]}, {(y a Cos[ph] + z a Sin[ph])/(R - x), a Cos[ph], a Sin[ph], "
     "(z a Cos[ph] - y a Sin[ph])/(R - x)}]")
code("{zq[SSA[ph] - Rot[ph, TA[x, y, z]], asmA], zq[SSB[ph] - Rot[-ph, TB[x, y, z]], asmA]}")

section("Proposition 3: observation partials")
text("For a measurement h(x), dh/du = 2 (dh/dx) L3(u): range from a station (xB, yB, zB) as the example "
     "(True). The term-by-term reciprocals du_i/dx_k = 1/(dx_k/du_i) of the 2018 FIM.nb are not a Jacobian: "
     "(dx/du) times them has 4 on the diagonal. Expected True, then that matrix.")
code("hr = Sqrt[(ksx[us] - {xB, yB, zB}) . (ksx[us] - {xB, yB, zB})];")
code("zq[D[hr, {us}] - 2 ((ksx[us] - {xB, yB, zB})/hr) . L3[us]]")
code("Drec = Table[1/D[ksx[us][[k]], us[[i]]], {i, 4}, {k, 3}];")
code("FullSimplify[D[ksx[us], {us}] . Drec]")

section("Proposition 4: the path-continuous inverse")
text("For a path ut(t) and u = Rot[phi(t)] ut: B(u, u') = B(ut, ut') - r phi'. Expected True.")
code("ut = {f1[t], f2[t], f3[t], f4[t]};")
code("With[{uu = Rot[phi[t], ut]}, zq[Bl[uu, D[uu, t]] - (Bl[ut, D[ut, t]] - (ut . ut) phi'[t])]]")

section("Proposition 5: one revolution reverses u")
text("With u = u0 cos(th) + q sin(th), th = omega s (S&S (13,20)): K(u) = (K(u0) + K(q))/2 + (K(u0) - K(q))/2 "
     "cos(2 th) + L3(u0) q sin(2 th), and u at th + Pi is -u. Expected True, True.")
code("zq[TrigReduce[Expand[ksx[us Cos[th] + ws Sin[th]] - ((ksx[us] + ksx[ws])/2 + (ksx[us] - ksx[ws])/2 Cos[2 th] "
     "+ L3[us] . ws Sin[2 th])]]]")
code("zq[(us Cos[th + Pi] + ws Sin[th + Pi]) + (us Cos[th] + ws Sin[th])]")

section("Theorem 6: the conditioning of eq 2.73")
text("Worked in (Ra, El, r). gradS inverts the Jacobian of x(Ra, El, r) (True). For eq 2.73, v = "
     "(sin El/2) grad Ra (True), and tau^2 = tan^2(El)/4. Then tan^2(El)/4 <= 1/4 exactly for |El| <= Pi/4. "
     "Finally S&S (44,39): for the east and north vectors a, b along a path, -(a', b) = -sin(El) Ra' (True).")
code("gradS = {{-Sin[ra], Cos[ra], 0}/(rr Cos[el]), {-Sin[el] Cos[ra], -Sin[el] Sin[ra], Cos[el]}/rr, "
     "{Cos[el] Cos[ra], Cos[el] Sin[ra], Sin[el]}};")
code("asmS = rr > 0 && Cos[el] > 0;")
code("zq[gradS . D[sph, {{ra, el, rr}}] - IdentityMatrix[3], asmS]")
code("jacS[f_] := D[f, {{ra, el, rr}}] . gradS")
code("v2 = FullSimplify[Transpose[jacS[t2]] . Jv[t2]/(t2 . t2), asmS];")
code("zq[v2 - Sin[el]/2 gradS[[1]], asmS]")
code("FullSimplify[rr^2 v2 . v2, asmS]")
code("Reduce[Tan[el]^2/4 <= 1/4 && -Pi/2 < el < Pi/2, el]")
code("aE = {-Sin[ra[t]], Cos[ra[t]], 0}; bN = {-Sin[el[t]] Cos[ra[t]], -Sin[el[t]] Sin[ra[t]], Cos[el[t]]};")
code("zq[-D[aE, t] . bN + Sin[el[t]] ra'[t]]")

write(sys.argv[1])
