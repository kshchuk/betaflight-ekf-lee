"""2 kHz blackbox against the 10 ms packet replay: the same fixes, throttle and flags, the IMU from the blackbox (gyroADC deg/s,
accSmooth counts at acc_1G = 2048; the axis map to FLU is fitted against the packets) at 250 Hz steps (4 ms) against the
packets' 10 ms sub-steps (the lossy telemetry, gaps filled).  Both runs start cold at the blackbox log's start.

  ~/projects/nav/whoop-ml/.venv/bin/python -I bb_fidelity.py [--set key=val ...] [--drag-dir DIR]
Session/log map (drag agent's matching): 030345 guards logs 2, 3; 030646 guards 4, 5; 201850 safety 10, 11;
013808 real_001 logs 1-4; 015608 real_002 logs 1, 2, 3, 6.  Prints per session/log the EKF and KF difference between the
two runs (p, v rms / p90 / max) and each run's error against the label (p xy p90, p z p90, over valid samples)."""
import argparse
import importlib.util
import itertools
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("replay", HERE / "replay.py")
rp = importlib.util.module_from_spec(spec)
sys.modules["replay"] = rp
spec.loader.exec_module(rp)
prep = rp.prep
DRAG = Path("/Users/user/.claude/jobs/db3036aa/tmp/fc-ekf/drag/bbl")
MAP = {"20261203_030345_fly": ["guards_001_2", "guards_001_3"], "20261203_030646_fly": ["guards_001_4", "guards_001_5"],
       "20261203_201850_fly": ["safety_001_10", "safety_001_11"], "20261203_013808_fly": [f"real_001_{i}" for i in (1, 2, 3, 4)],
       "20261203_015608_fly": [f"real_002_{i}" for i in (1, 2, 3, 6)]}
STEP = 0.004
ACC_K = 9.80665 / 2048.0
REC = rp.REC


def fit_axes(t, g, a, m):
    """Signed permutation bb -> FLU maximising the correlation of the per-packet means with the packets' w and f."""
    idx = np.searchsorted(t, np.concatenate([m["t0"], m["t1"][-1:]]))
    ok = (idx[1:] > idx[:-1] + 3) & (m["t0"] > t[0]) & (m["t1"] < t[-1])
    cs = lambda x: np.vstack([np.zeros((1, 3)), np.cumsum(x, 0)])    # noqa: E731
    cg, ca = cs(g), cs(a)
    n = np.maximum(idx[1:] - idx[:-1], 1)[:, None]
    gm, am = (cg[idx[1:]] - cg[idx[:-1]]) / n, (ca[idx[1:]] - ca[idx[:-1]]) / n
    best = None
    for perm in itertools.permutations(range(3)):
        for sg in itertools.product((1, -1), repeat=3):
            sc = 0.0
            for i in range(3):
                sc += np.corrcoef(sg[i] * gm[ok][:, perm[i]], m["w"][ok][:, i])[0, 1] if m["w"][ok][:, i].std() > 1e-3 else 0
                sc += np.corrcoef(sg[i] * am[ok][:, perm[i]], m["f"][ok][:, i])[0, 1]
            if best is None or sc > best[0]:
                best = (sc, perm, sg)
    return best


def build(name: str, key: str, bb: np.ndarray, names: list, m: dict, ev: np.ndarray, perm, sg):
    c = {n: i for i, n in enumerate(names)}
    t = bb[:, c["time"]] * 1e-6
    g = np.deg2rad(bb[:, [c["gyroADC[0]"], c["gyroADC[1]"], c["gyroADC[2]"]]])
    a = bb[:, [c["accSmooth[0]"], c["accSmooth[1]"], c["accSmooth[2]"]]] * ACC_K
    g = np.stack([sg[i] * g[:, perm[i]] for i in range(3)], 1)
    a = np.stack([sg[i] * a[:, perm[i]] for i in range(3)], 1)
    dt = np.diff(t, prepend=t[0] - 0.0005)
    edges = np.arange(np.ceil(t[0] / STEP) * STEP, t[-1], STEP)
    idx = np.searchsorted(t, edges, side="right")
    cs = lambda x: np.vstack([np.zeros((1, 3)), np.cumsum(x, 0)])    # noqa: E731
    cg, ca = cs(g * dt[:, None]), cs(a)
    dth = cg[idx[1:]] - cg[idx[:-1]]
    n = np.maximum(idx[1:] - idx[:-1], 1)[:, None]
    dv = (ca[idx[1:]] - ca[idx[:-1]]) / n * STEP
    good = (idx[1:] - idx[:-1]) >= 2
    te = edges[1:]
    imu = np.zeros(len(te), ev.dtype)
    imu["type"] = 0
    imu["t"] = te
    imu["us"] = prep.us(te)
    imu["dt"] = STEP
    imu["a"], imu["b"] = dth, dv
    k = np.clip(np.searchsorted(m["tm"], te) - 1, 0, len(m["tm"]) - 1)
    imu["flags"] = m["flags"][k] & np.uint8(255 - prep.F_PKEND)
    imu["thr"] = m["thr"][k]
    imu["flags"][np.arange(len(te)) % 4 == 3] |= prep.F_PKEND
    imu["nsub"] = 1
    imu = imu[good]
    # fixes: arrival inside the span
    fx = ev[ev["type"] == 1]
    fx = fx[(fx["t"] > te[0]) & (fx["t"] < te[-1])]
    allev = np.concatenate([imu, fx])
    pos = np.searchsorted(imu["t"], fx["t"], side="right")
    key_ = np.concatenate([np.arange(len(imu), dtype=float), pos - 1 + 0.5])
    return allev[np.argsort(key_, kind="stable")], (te[0], te[-1])


def run(driver, evf, out, extra):
    subprocess.run(["nice", "-n", "15", str(driver), str(evf), str(out), "--est", "kf,ekf", *extra], check=True)
    return np.fromfile(out, REC)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", nargs="*", default=[])
    ap.add_argument("--sessions", default=",".join(MAP))
    a = ap.parse_args()
    extra = [t for x in a.set for t in x.split()]
    tmpd = prep.TMP / "bbfid"
    tmpd.mkdir(exist_ok=True)
    for name in a.sessions.split(","):
        rp.ensure_events(name, "corrected", False)
        evp = prep.TMP / "ev" / f"{name}.corrected.ev"
        m = dict(np.load(evp.with_suffix(".meta.npz")))
        ev = np.fromfile(evp, prep.EV_DTYPE)
        for key in MAP[name]:
            d = np.load(DRAG / f"{key}.npz", allow_pickle=True)
            bb, names = d["a"], list(d["names"])
            if bb[-1, 1] * 1e-6 < m["t0"][0] or bb[0, 1] * 1e-6 > m["t1"][-1]:
                continue
            t = bb[:, 1] * 1e-6
            c = {n: i for i, n in enumerate(names)}
            gg = np.deg2rad(bb[:, [c["gyroADC[0]"], c["gyroADC[1]"], c["gyroADC[2]"]]])
            aa = bb[:, [c["accSmooth[0]"], c["accSmooth[1]"], c["accSmooth[2]"]]] * ACC_K
            sc, perm, sg = fit_axes(t, gg, aa, m)
            evb, (ts, te) = build(name, key, bb, names, m, ev, perm, sg)
            fb, fp = tmpd / f"{name}.{key}.bb.ev", tmpd / f"{name}.{key}.pk.ev"
            evb.tofile(fb)
            pk = ev[((ev["type"] == 1) | (ev["t"] >= ts)) & (ev["t"] <= te)]
            pk = pk[pk["t"] >= ts]
            pk.tofile(fp)
            rb = run(rp.DRIVER, fb, tmpd / f"{name}.{key}.bb.rec", ["drv.sub=1", *extra])
            rk = run(rp.DRIVER, fp, tmpd / f"{name}.{key}.pk.rec", extra)
            sb, sk = rb[rb["type"] == 1], rk[rk["type"] == 1]
            print(f"\n{name} {key}: span {ts:.1f}-{te:.1f} s ({te - ts:.0f} s), axis map perm {perm} sign {sg} (score {sc:.2f}), "
                  f"{len(sb)} bb steps (4 ms), {len(sk)} packet steps")
            sel = sk["t"] > ts + 3.0
            for est, sl in (("kf", slice(0, 6)), ("ekf", slice(30, 36))):
                bi = np.stack([np.interp(sk["t"][sel], sb["t"], sb["f"][:, sl][:, i]) for i in range(6)], 1)
                dd = bi - sk["f"][sel][:, sl]
                dp, dv = np.linalg.norm(dd[:, :3], axis=1), np.linalg.norm(dd[:, 3:], axis=1)
                # error against the label at the packet mids
                valid = np.zeros(len(sk), bool)
                kk = np.clip(np.searchsorted(m["t1"], sk["t"]), 0, len(m["t1"]) - 1)
                valid = m["lab_valid"][kk] & sel
                errs = {}
                for nm, S in (("bb", bi), ("pk", sk["f"][sel][:, sl][:, :6])):
                    full = np.zeros((len(sk), 6))
                    full[sel] = S
                    e = full[valid][:, :3] - m["lab_p"][kk][valid]
                    errs[nm] = (np.percentile(np.linalg.norm(e[:, :2], axis=1), 90), np.percentile(np.abs(e[:, 2]), 90)) if valid.any() else (np.nan, np.nan)
                print(f"  {est}: bb - packet difference p rms/p90/max {100*np.sqrt((dp**2).mean()):.1f}/{100*np.percentile(dp,90):.1f}/"
                      f"{100*dp.max():.1f} cm, v {100*np.sqrt((dv**2).mean()):.1f}/{100*np.percentile(dv,90):.1f}/{100*dv.max():.1f} cm/s | "
                      f"vs label p90 xy/z cm: bb {100*errs['bb'][0]:.1f}/{100*errs['bb'][1]:.1f}, packets {100*errs['pk'][0]:.1f}/{100*errs['pk'][1]:.1f} (n {int(valid.sum())})")


if __name__ == "__main__":
    main()
