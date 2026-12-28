"""Issue #7, Phase C: the data behind thesis Figs 2.4 and 2.5.

Two inputs, neither part of the repo (Space-Track data):
  * the original 2018 figure data, KS_Full.out (eq 2.73) and
    KSO_Full.out (Table 2.2), 8 columns u1..u4, u1'..u4' per object, as
    plotted by the 2018 Scilab script Sort_KS.sce;
  * a full TLE catalogue (two-line format), propagated with SGP4 to each
    TLE's own epoch and to one common instant.
For each it checks which inverse produced the u's, prints the statistics
that bear on the figures (JSON), and draws the comparison figure.

Usage (numpy, matplotlib, sgp4):
    py -3 -I tools/catalog_ks_maps.py <dir with KS_Full.out, KSO_Full.out>
        <catalogue.tle> <instant YYYY-MM-DDTHH:MM UTC> <out_dir>
"""
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
from sgp4.api import Satrec, jday

sys.stdout.reconfigure(encoding="utf-8")


def read_tles(path):
    """Two-line elements; name lines (three-line format) are skipped."""
    sats, l1 = [], None
    with open(path, encoding="ascii", errors="replace") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith("1 ") and len(line) >= 69:
                l1 = line
            elif line.startswith("2 ") and l1 is not None and len(line) >= 69:
                sats.append(Satrec.twoline2rv(l1, line))
                l1 = None
    return sats


def positions(sats, jd=None, fr=None):
    """TEME positions [km]: at each TLE's epoch if jd is None."""
    out = []
    for s in sats:
        if jd is None:
            e, r, _ = s.sgp4_tsince(0.0)
        else:
            e, r, _ = s.sgp4(jd, fr)
        if e == 0 and np.all(np.isfinite(r)):
            out.append(r)
    return np.array(out)


def table22(x):
    """Table 2.2: u4 = 0 for x >= 0, u3 = 0 for x < 0 (KSROP car2ks)."""
    r = np.linalg.norm(x, axis=1)
    u = np.zeros((len(x), 4))
    a = x[:, 0] >= 0
    rpx = r[a] + x[a, 0]
    u[a, 0] = np.sqrt(0.5 * rpx)
    u[a, 1] = x[a, 1] * u[a, 0] / rpx
    u[a, 2] = x[a, 2] * u[a, 0] / rpx
    b = ~a
    rmx = r[b] - x[b, 0]
    u[b, 1] = np.sqrt(0.5 * rmx)
    u[b, 0] = x[b, 1] * u[b, 1] / rmx
    u[b, 3] = x[b, 2] * u[b, 1] / rmx
    return u


def eq273(x, ra_0_360):
    """Eqs 2.71-2.73; El = atan2(z, rho) (= asin(z/r) without its loss of
    digits near the poles), Ra in (-pi, pi] or [0, 2 pi)."""
    r = np.linalg.norm(x, axis=1)
    ra = np.arctan2(x[:, 1], x[:, 0])
    if ra_0_360:
        ra = np.mod(ra, 2 * np.pi)
    el = np.arctan2(x[:, 2], np.hypot(x[:, 0], x[:, 1]))
    sr, ce, se = np.sqrt(r), np.cos(el / 2), np.sin(el / 2)
    ca, sa = np.cos(ra / 2), np.sin(ra / 2)
    return np.column_stack([sr * ce * ca, sr * ce * sa, sr * se * ca, sr * se * sa])


def ksx(u):
    """KS map, thesis eq 2.37."""
    return np.column_stack([u[:, 0]**2 - u[:, 1]**2 - u[:, 2]**2 + u[:, 3]**2,
                            2 * (u[:, 0] * u[:, 1] - u[:, 2] * u[:, 3]),
                            2 * (u[:, 0] * u[:, 2] + u[:, 1] * u[:, 3])])


def ksv(u, w):
    """Cartesian velocity direction 2 L(u) u' (first three rows)."""
    u1, u2, u3, u4 = u.T
    w1, w2, w3, w4 = w.T
    return 2 * np.column_stack([u1 * w1 - u2 * w2 - u3 * w3 + u4 * w4,
                                u2 * w1 + u1 * w2 - u4 * w3 - u3 * w4,
                                u3 * w1 + u4 * w2 + u1 * w3 + u2 * w4])


def elev(x):
    return np.degrees(np.arctan2(x[:, 2], np.hypot(x[:, 0], x[:, 1])))


def stats(x, maps):
    r = np.linalg.norm(x, axis=1)
    el = elev(x)
    off = np.abs(el) >= 0.01
    u = maps["eq273_ra360"]
    rho34 = np.hypot(u[:, 2], u[:, 3])
    ring = (rho34 > 17) & (rho34 < 23)
    s = {"n": int(len(x)),
         "north_fraction": float(np.mean(el > 0)),
         "at_node_fraction_absEl_lt_0.01deg": float(np.mean(~off)),
         "north_fraction_off_node": float(np.mean(el[off] > 0)),
         "eq273_u4_gt_1": int(np.sum(u[:, 3] > 1)),
         "eq273_u4_lt_minus1": int(np.sum(u[:, 3] < -1)),
         "ring_rho34_17_23": {"n": int(ring.sum()),
                              "leo_n_r_lt_8400": int(np.sum(ring & (r < 8400))),
                              "absEl_median_deg": float(np.median(np.abs(el[ring]))),
                              "north_fraction": float(np.mean(el[ring] > 0))}}
    for name, uu in maps.items():
        err = np.max(np.linalg.norm(ksx(uu) - x, axis=1) / r)
        assert err < 1e-9, (name, err)
        s[name] = {"u2_neg_fraction": float(np.mean(uu[:, 1] < 0)),
                   "u4_neg_fraction": float(np.mean(uu[:, 3] < 0)),
                   "u3_or_u4_exactly_zero_fraction":
                       float(np.mean((uu[:, 2] == 0) | (uu[:, 3] == 0))),
                   "round_trip_max": float(err)}
    a, b = maps["eq273_ra360"], maps["table22"]
    sq = np.sqrt(r)
    same = np.linalg.norm(a - b, axis=1) / sq < 1e-6
    flip = np.linalg.norm(a + b, axis=1) / sq < 1e-6
    s["eq273_vs_table22"] = {"equal_fraction": float(np.mean(same)),
                             "negated_fraction": float(np.mean(flip)),
                             "other_fibre_point_fraction": float(np.mean(~same & ~flip))}
    return s


def original_2018(d):
    """The 2018 figure data: checks and the same statistics."""
    ks = np.loadtxt(os.path.join(d, "KS_Full.out"))
    kso = np.loadtxt(os.path.join(d, "KSO_Full.out"))
    x = ksx(ks[:, :4])
    r = np.linalg.norm(x, axis=1)
    sq = np.sqrt(r)
    chk = {
        "position_KS_vs_KSO_rel": float(np.max(np.linalg.norm(ksx(kso[:, :4]) - x, axis=1) / r)),
        "velocity_KS_vs_KSO_rel": float(np.max(
            np.linalg.norm(ksv(ks[:, :4], ks[:, 4:]) - ksv(kso[:, :4], kso[:, 4:]), axis=1)
            / np.linalg.norm(ksv(ks[:, :4], ks[:, 4:]), axis=1)))}
    for nm, m in (("KS", ks), ("KSO", kso)):
        u, w = m[:, :4], m[:, 4:]
        bil = u[:, 3] * w[:, 0] - u[:, 2] * w[:, 1] + u[:, 1] * w[:, 2] - u[:, 0] * w[:, 3]
        chk["bilinear_" + nm + "_rel"] = float(np.max(
            np.abs(bil) / (np.linalg.norm(u, axis=1) * np.linalg.norm(w, axis=1))))
    chk["KS_is_eq273_ra360"] = float(np.max(np.linalg.norm(eq273(x, True) - ks[:, :4], axis=1) / sq))
    chk["KSO_is_table22"] = float(np.max(np.linalg.norm(table22(x) - kso[:, :4], axis=1) / sq))
    maps = {"table22": kso[:, :4], "eq273_ra360": ks[:, :4]}
    s = stats(x, maps)
    s["checks"] = chk
    return x, maps, s


def main():
    d2018, tle, instant, out_dir = sys.argv[1:5]
    os.makedirs(out_dir, exist_ok=True)
    report, data = {}, {}
    x, maps, report["original_2018_07_30"] = original_2018(d2018)
    data["orig"] = (x, maps)
    sats = read_tles(tle)
    yy, mo, dd = (int(v) for v in instant[:10].split("-"))
    hh, mi = (int(v) for v in instant[11:16].split(":"))
    jd, fr = jday(yy, mo, dd, hh, mi, 0.0)
    report["tle_catalogue_n"] = len(sats)
    report["instant_utc"] = instant
    for case, x in (("tle_at_epoch", positions(sats)),
                    ("tle_at_instant", positions(sats, jd, fr))):
        maps = {"table22": table22(x), "eq273_ra360": eq273(x, True),
                "eq273_ra180": eq273(x, False)}
        report[case] = stats(x, maps)
        data[case] = (x, maps)
    with open(os.path.join(out_dir, "catalog_ks_stats.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps(report, indent=1))
    plot(data, report, out_dir, instant)


def plot(data, report, out_dir, instant):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink, ink2, grid, axis = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    north, south = "#257de0", "#f47230"     # validated default slots 1, 2
    panels = [("orig", "table22", 0, 1, 330,
               "(a) Table 2.2, u2 vs u1: 2018-07-30 data of Fig 2.4"),
              ("orig", "eq273_ra360", 2, 3, 100,
               "(b) Eq 2.73, u4 vs u3: 2018-07-30 data of Fig 2.5"),
              ("tle_at_epoch", "eq273_ra360", 2, 3, 100,
               "(c) Eq 2.73, u4 vs u3: 2018-12-09 TLEs, each at its epoch"),
              ("tle_at_instant", "eq273_ra360", 2, 3, 100,
               "(d) Eq 2.73, u4 vs u3: same TLEs, all at " + instant + " UTC")]
    keys = {"orig": "original_2018_07_30", "tle_at_epoch": "tle_at_epoch",
            "tle_at_instant": "tle_at_instant"}
    fig, axes = plt.subplots(2, 2, figsize=(10.4, 10.8), dpi=150)
    for ax, (case, key, h, v, lim, title) in zip(axes.flat, panels):
        x, maps = data[case]
        u = maps[key]
        nrt = x[:, 2] > 0
        order = np.random.default_rng(7).permutation(len(u))   # no hemisphere on top
        ax.scatter(u[order, h], u[order, v], s=0.8, linewidths=0, alpha=0.6,
                   c=np.where(nrt[order], north, south), rasterized=True)
        for col, lab in ((north, "north (El > 0)"), (south, "south (El < 0)")):
            ax.scatter([], [], s=0.8, c=col, label=lab)
        out = int(np.sum((np.abs(u[:, h]) > lim) | (np.abs(u[:, v]) > lim)))
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")
        ax.set_xlabel(f"u{h + 1}  [km$^{{1/2}}$]", color=ink2, fontsize=9)
        ax.set_ylabel(f"u{v + 1}  [km$^{{1/2}}$]", color=ink2, fontsize=9)
        ax.grid(True, color=grid, linewidth=0.6)
        ax.set_axisbelow(True)
        for sp in ax.spines.values():
            sp.set_color(axis)
        ax.tick_params(colors=ink2, labelsize=8)
        ax.set_title(title, color=ink, fontsize=9.5, loc="left")
        s = report[keys[case]]
        if key == "eq273_ra360":
            ax.text(0.03, 0.97, f"u4 > 1: {s['eq273_u4_gt_1']:,}", transform=ax.transAxes,
                    color=ink, fontsize=8.5, va="top")
            ax.text(0.03, 0.03, f"u4 < -1: {s['eq273_u4_lt_minus1']:,}", transform=ax.transAxes,
                    color=ink, fontsize=8.5, va="bottom")
        else:
            ax.text(0.03, 0.97, "rings: LEO near 85, GEO at 205", transform=ax.transAxes,
                    color=ink, fontsize=8.5, va="top")
        ax.text(0.97, 0.03, f"n = {s['n']:,}" + (f"; {out} off-panel" if out else ""),
                transform=ax.transAxes, color=ink2, fontsize=8, va="bottom", ha="right")
    leg = axes[0, 0].legend(loc="lower left", fontsize=8, markerscale=10, frameon=False,
                            bbox_to_anchor=(0.0, 0.06))
    for t in leg.get_texts():
        t.set_color(ink)
    fig.tight_layout(h_pad=2.0)
    name = os.path.join(out_dir, "issue7_catalog_ks_maps.png")
    fig.savefig(name)
    print("wrote", name)


if __name__ == "__main__":
    main()
