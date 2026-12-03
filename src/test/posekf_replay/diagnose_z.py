"""Why does the vertical coast drift (H = 4 s)?  Regress the z drift of every coast on
  du     mean throttle over the coast minus the mean over the 1 s before t0 (the offset model's error scales with it:
         dz = 1/2 H^2 dk du),
  vz0    the estimate's vz error at t0 (dz = H vz0),
  age    time since the last throttle step (|u(t) - u(t - 0.2 s)| > 0.03), capped at 30 s.
usage: python -I diagnose_z.py RUN_TAG [--H 4] [--lag corrected] [--group real_all|hil_score]  (run tag of replay.py)"""
import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TMP = Path("/Users/user/.claude/jobs/db3036aa/tmp/fc-ekf/replay")
REC = np.dtype([("type", "i4"), ("tag", "i4"), ("t", "f8"), ("f", "f4", 64)])


def r2(X, y):
    X1 = np.column_stack([np.ones(len(y)), X])
    beta = np.linalg.lstsq(X1, y, rcond=None)[0]
    res = y - X1 @ beta
    return 1 - res.var() / y.var() if y.var() > 0 else float("nan"), beta


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("tag")
    ap.add_argument("--H", type=float, default=4.0)
    ap.add_argument("--lag", default="corrected")
    ap.add_argument("--sessions", default="")
    a = ap.parse_args()
    run = TMP / "runs" / a.tag
    names = a.sessions.split(",") if a.sessions else sorted(p.name[:-4] for p in run.glob("*.rec"))
    rows = []
    for name in names:
        mp = TMP / "ev" / f"{name}.{a.lag}.meta.npz"
        if not mp.exists() or not (run / f"{name}.rec").exists():
            continue
        m = np.load(mp)
        rec = np.fromfile(run / f"{name}.rec", REC)
        steps = rec[rec["type"] == 1]
        co = rec[(rec["type"] == 3) & (np.abs(rec["f"][:, 0] - a.H) < 1e-3)]
        t1, tm = m["t1"], m["tm"]
        thr = np.nan_to_num(m["thr"])
        # throttle steps
        d02 = np.abs(thr[5:] - thr[:-5]) > 0.03
        t_step = tm[5:][d02]
        for r in co:
            i0 = int(r["tag"])
            f = r["f"]
            te = t1[i0] + a.H
            zl_e = np.interp(te, tm, m["lab_p"][:, 2])
            zl_0 = np.interp(t1[i0], tm, m["lab_p"][:, 2])
            vl = m["lab_v_w"][i0, 2]
            win0 = (tm > t1[i0] - 1.0) & (tm <= t1[i0])
            win1 = (tm > t1[i0]) & (tm <= te)
            if win0.sum() < 5 or win1.sum() < 5:
                continue
            du = thr[win1].mean() - thr[win0].mean()
            prev = t_step[t_step <= t1[i0]]
            age = min(30.0, t1[i0] - prev[-1]) if len(prev) else 30.0
            for e, (po, so, vo) in (("kf", (2, 14, 5)), ("ekf", (8, 20, 35))):
                z_end = f[po + 0] if False else f[(2 if e == "kf" else 8) + 2 - 2 + 0]
            # layout: rec[2:5]=KF p end, rec[5:8]=KF v end; rec[8:11]=EKF p end; rec[14:17]=KF start p; rec[20:23]=EKF start p
            kf_drift = (f[4] - f[16]) - (zl_e - zl_0)
            ekf_drift = (f[10] - f[22]) - (zl_e - zl_0)
            kf_vz0 = steps["f"][i0, 5] - vl
            ekf_vz0 = steps["f"][i0, 35] - vl
            u0 = thr[win0].mean()
            ok_l = (tm >= t1[i0]) & (tm <= te) & m["lab_valid"]
            zz = m["lab_p"][ok_l, 2]
            az = np.diff(m["lab_v_w"][ok_l, 2]) / np.maximum(np.diff(tm[ok_l]), 1e-3) if ok_l.sum() > 3 else np.zeros(1)
            R22 = steps["f"][i0, 11 + 8]
            sp_xy = float(np.linalg.norm(m["lab_v_w"][i0, :2]))
            rows.append((name, kf_drift, ekf_drift, kf_vz0, ekf_vz0, du, age, u0, np.degrees(np.arccos(np.clip(R22, -1, 1))),
                         sp_xy, abs(vl), float(zz.max() - zz.min()) if len(zz) else 0.0, float(np.sqrt(np.mean(az ** 2)))))
    names_a = np.array([r[0] for r in rows])
    A = np.array([r[1:] for r in rows], float)
    # estimator blow-ups (a diverged state at t0) are a different problem: keep sane starts, report how many dropped
    sane = (np.abs(A[:, 2]) < 1.5) & (np.abs(A[:, 3]) < 1.5) & (np.abs(A[:, 0]) < 5) & (np.abs(A[:, 1]) < 5)
    print(f"dropped {int((~sane).sum())} coasts with a diverged start (|vz0| > 1.5 m/s or |drift| > 5 m)")
    names_a, A = names_a[sane], A[sane]
    print(f"{len(rows)} coasts, H={a.H}")
    for ei, e in enumerate(("kf", "ekf")):
        y = A[:, ei]
        vz0, du, age = A[:, 2 + ei], A[:, 4], A[:, 5]
        print(f"\n## {e}: z drift p50/p90 of |.| = {100*np.percentile(np.abs(y),50):.0f}/{100*np.percentile(np.abs(y),90):.0f} cm, "
              f"mean {100*y.mean():+.0f} cm")
        for nm, X in (("du", du[:, None]), ("vz0", vz0[:, None]), ("age", np.minimum(age, 10)[:, None]),
                      ("du+vz0", np.column_stack([du, vz0])), ("du+vz0+age", np.column_stack([du, vz0, np.minimum(age, 10)]))):
            R2, b = r2(X, y)
            extra = ""
            if nm == "du":
                extra = f" slope {b[1]:+.2f} m per unit throttle => dk = {2*b[1]/a.H**2:+.2f} m/s2 per unit"
            if nm == "vz0":
                extra = f" slope {b[1]:+.2f} s (ideal {a.H:.0f})"
            print(f"  R2[{nm}] = {R2:.2f}{extra}")
        feats = {"u0 (mean throttle before)": A[:, 6], "tilt at t0": A[:, 7], "|v_xy| at t0": A[:, 8],
                 "|label vz| at t0": A[:, 9], "label z range over coast": A[:, 10], "label az rms over coast": A[:, 11]}
        print("  R2 of the signed drift / of |drift| on single features:",
              {k: (round(r2(v[:, None], y)[0], 2), round(r2(v[:, None], np.abs(y))[0], 2)) for k, v in feats.items()})
        res = y - a.H * vz0
        R2r, br = r2(np.column_stack([du, np.minimum(age, 10)]), res)
        print(f"  residual after H*vz0 removed: p50/p90 |.| {100*np.percentile(np.abs(res),50):.0f}/{100*np.percentile(np.abs(res),90):.0f} cm; "
              f"R2[du+age] = {R2r:.2f}, du slope {br[1]:+.2f} m/unit => dk {2*br[1]/a.H**2:+.2f} m/s2 per unit, age slope {br[2]:+.3f} m/s")
        print(f"  vz0 error p50/p90 |.| = {np.percentile(np.abs(vz0),50):.2f}/{np.percentile(np.abs(vz0),90):.2f} m/s")
        # |drift| against |factors|
        top = np.abs(y) >= np.percentile(np.abs(y), 90)
        print("  p90 tail (|drift| >= p90) by session:", {k: int((names_a[top] == k).sum()) for k in sorted(set(names_a[top]))})
        print("  mean du / vz0 / age in the tail vs all:",
              f"du {du[top].mean():+.3f} vs {du.mean():+.3f}; |vz0| {np.abs(vz0[top]).mean():.2f} vs {np.abs(vz0).mean():.2f}; "
              f"age {age[top].mean():.1f} vs {age.mean():.1f}")
        per = {}
        for k in sorted(set(names_a)):
            s = names_a == k
            per[k] = (int(s.sum()), 100 * np.percentile(np.abs(y[s]), 50), 100 * np.percentile(np.abs(y[s]), 90))
        print("  per session n, |z drift| p50/p90 cm:", {k[:15]: (v[0], round(v[1]), round(v[2])) for k, v in per.items()})


if __name__ == "__main__":
    main()
