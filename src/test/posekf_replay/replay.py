"""Entry point of the offline replay harness: the firmware's position/height KF and the error-state EKF on recorded flights.

    python -I src/test/posekf_replay/replay.py --group real_held --est kf,ekf --set dragK=0.4,0.4 accNoise=0.1
    python -I src/test/posekf_replay/replay.py --sessions 20261203_030646_fly --est kf,ekf --events
    (re-executes itself under whoop-ml's venv: io_data needs whoop; PNGs are drawn with `uv run --with matplotlib`.)

Groups: real_held (015608, 030345, 222211), real_all, hil_held, hil_fcpos, hil_safety, hil_score (fcpos + safety).
--set: EKF parameters (posEkfParams_t field names, bare or ekf.NAME), kf.NAME / kfz.NAME / kfxy.NAME / kfpos.NAME for the
KF, drv.sub / drv.ekfAir / drv.ekfThr for the driver; values a,b,c for arrays.  --preset drag: the drag identification's
starting values.  Runs: <tmp>/runs/<tag>/ {scores.json, tables.md, *.rec, events/*.png}.

Scores: (a) error against truth (HIL sim.jsonl, real: the replay VIO labels) and against board height checkpoints
(board_checkpoints.py); (b) dropout drift per io_bridge_eval's protocol; (c) the bad-fix events.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
VENV_PY = Path.home() / "projects/nav/whoop-ml/.venv/bin/python"
try:
    import whoop.ml.io_data  # noqa: F401
except ImportError:
    os.execv(str(VENV_PY), [str(VENV_PY), "-I", *sys.argv])

import numpy as np  # noqa: E402

spec = importlib.util.spec_from_file_location("prep", HERE / "prep.py")
prep = importlib.util.module_from_spec(spec)
sys.modules["prep"] = prep
spec.loader.exec_module(prep)

TMP = prep.TMP
DRIVER = Path(os.environ.get("POSEKF_REPLAY_DRIVER", HERE / "build" / "replay_main"))
HS = (0.5, 1.0, 2.0, 4.0)
BACK_S = 3.0
REC = np.dtype([("type", "i4"), ("tag", "i4"), ("t", "f8"), ("f", "f4", 64)])
PRESETS = {"drag": "dragK=0.6,0.9 dragOff=-0.08,-0.085 dragSigma=0.40 accNoise=0.10 gyroNoise=0.002 accThrK=4.7 "
                   "accThrKnee=0.29"}
REF = {"ML learned IO 4 s": (10, 31), "plain IMU coast 4 s (label start)": (47, 189)}
EVENTS = [("20261203_030646_fly", 27.5, 30.3, "bad_fix_030646_27.5-30.3s"),
          ("20261203_030345_fly", 123.0, 138.0, "ekf_xy_divergence_030345")]
KF_STEP = dict(p=slice(0, 3), v=slice(3, 6))
EKF_STEP = dict(p=slice(30, 33), v=slice(33, 36))


# ---- protocol copied from scripts/ml/io_bridge_eval.py (start_indices) ----------------------------------------------
def contiguous(t0, t1, gap=0.1):
    c = np.ones(len(t0), bool)
    c[1:] = np.abs(t0[1:] - t1[:-1]) < gap
    c[0] = False
    return c


def start_indices(m: dict, H: float) -> np.ndarray:
    tm = 0.5 * (m["t0"] + m["t1"])
    valid, cont = m["lab_valid"] & m["armed"], contiguous(m["t0"], m["t1"])
    nb_v = np.concatenate([[0], np.cumsum(~valid)])
    nb_c = np.concatenate([[0], np.cumsum(~cont)])
    out, nxt = [], tm[0] + BACK_S
    for i in range(len(tm)):
        if tm[i] < nxt:
            continue
        nxt = tm[i] + 0.25
        a = np.searchsorted(tm, tm[i] - BACK_S)
        b = np.searchsorted(tm, tm[i] + H, side="right") - 1
        if tm[i] + H > tm[-1] or a < 1:
            continue
        if nb_v[b + 1] - nb_v[a] == 0 and nb_c[b + 1] - nb_c[a + 1] == 0 and tm[a] >= tm[i] - BACK_S - 0.1:
            out.append(i)
    return np.array(out, int)


# ---- running -------------------------------------------------------------------------------------------------------
def ensure_events(name: str, lag: str, reprep: bool, order: str = "fc") -> Path:
    key = lag if order == "fc" else f"{lag}-ctrl"
    ev = TMP / "ev" / f"{name}.{key}.ev"
    if reprep or not ev.exists():
        d = prep.packets_and_labels(name)
        fx = prep.make_fixes(name, d, lag)
        tf = prep.throttle_flags(name, d, fx, order)
        allev, meta = prep.build_events(d, tf, fx)
        keep = meta.pop("fix_kept")
        ev.parent.mkdir(parents=True, exist_ok=True)
        allev.tofile(ev)
        np.savez_compressed(
            ev.with_name(f"{name}.{key}.meta.npz"), t0=d["t0"], t1=d["t1"], tm=0.5 * (d["t0"] + d["t1"]),
            t_mac=d["t_mac"], off=d["off"], armed=d["armed"], f=d["f"], w=d["w"], lab_p=d["lab_p"],
            lab_v_w=d["lab_v_w"], lab_R=d["lab_R"], lab_valid=d["lab_valid"], lab_board=d["lab_board"],
            hil=bool(d["hil"]), thr=tf["thr"], thr_src=tf["thr_src"], flags=tf["flags"], alt=tf["alt"],
            fix_cap=fx["cap"][keep], fix_arrival=fx["arrival"][keep], fix_p=fx["p"][keep], fix_yaw=fx["yaw"][keep],
            fix_index=fx["index"][keep], fix_ts=fx["ts"][keep], lag=fx["lag"], logged_lag=fx["logged_lag"],
            clock=fx["clock"])
    return ev


def run_session(name: str, a, sets: list[str], outdir: Path) -> dict:
    ev = ensure_events(name, a.clock_lag, a.reprep, a.thr_src)
    m = dict(np.load(ev.with_suffix(".meta.npz"), allow_pickle=False))
    cl = outdir / f"{name}.coast.txt"
    starts = {}
    if not a.no_coast:
        for H in HS:
            starts[H] = start_indices(m, H)
        union = sorted(set(int(i) for s in starts.values() for i in s))
        cl.write_text("".join(f"{i} {i}\n" for i in union))
    rec = outdir / f"{name}.rec"
    cmd = ["nice", "-n", "15", str(DRIVER), str(ev), str(rec), "--est", a.est]
    if not a.no_coast:
        cmd += ["--coast", str(cl)]
    t = time.time()
    r = subprocess.run(cmd + sets, capture_output=True, text=True)
    wall = time.time() - t
    if r.returncode:
        raise SystemExit(f"{name}: driver failed: {r.stderr.strip()}")
    return {"name": name, "meta": m, "rec": np.fromfile(rec, REC), "starts": starts, "wall": wall}


# ---- scoring -------------------------------------------------------------------------------------------------------
def pct(x, q):
    return float(np.percentile(x, q)) if len(x) else float("nan")


def rms(x):
    return float(np.sqrt(np.mean(np.square(x)))) if len(x) else float("nan")


def stat(e):
    return {"n": int(len(e)), "rms": rms(e), "p50": pct(e, 50), "p90": pct(e, 90)}


def est_mid(steps, sl, key):
    """Estimate at packet mids: mean of the packet's start and end values (the first one: its end)."""
    x = steps["f"][:, sl]
    if key == "p" or key == "v":
        xm = x.copy()
        xm[1:] = 0.5 * (x[1:] + x[:-1])
    return xm


def score_truth(res: dict, ests: list[str]) -> dict:
    m, rec = res["meta"], res["rec"]
    steps = rec[rec["type"] == 1]
    n = min(len(steps), len(m["tm"]))
    steps = steps[:n]
    valid = m["lab_valid"][:n].astype(bool)
    ok = valid.copy()
    ok[1:] &= valid[:-1]
    ok[0] = False
    arr = m["fix_arrival"]
    t_ok = (steps["t"] > (arr[0] + 2.0)) if len(arr) else np.zeros(n, bool)
    ok &= t_ok & m["armed"][:n].astype(bool)
    out = {}
    for e in ests:
        sl = KF_STEP if e == "kf" else EKF_STEP
        p, v = est_mid(steps, sl["p"], "p"), est_mid(steps, sl["v"], "v")
        ep, ev_ = p - m["lab_p"][:n], v - m["lab_v_w"][:n]
        sel = ok
        out[e] = {
            "p_xy": stat(np.linalg.norm(ep[sel, :2], axis=1)), "p_z": stat(np.abs(ep[sel, 2])),
            "p_3d": stat(np.linalg.norm(ep[sel], axis=1)),
            "v_xy": stat(np.linalg.norm(ev_[sel, :2], axis=1)), "v_z": stat(np.abs(ev_[sel, 2])),
            "_raw": {"p_xy": np.linalg.norm(ep[sel, :2], axis=1), "p_z": np.abs(ep[sel, 2]),
                     "v_xy": np.linalg.norm(ev_[sel, :2], axis=1), "v_z": np.abs(ev_[sel, 2])},
        }
    return out


def score_board(res: dict, ests: list[str]) -> dict | None:
    f = TMP / "board" / f"{res['name']}.json"
    if not f.exists():
        return None
    cps = json.loads(f.read_text())["checkpoints"]
    if not cps:
        return None
    rec = res["rec"]
    steps = rec[rec["type"] == 1]
    t = steps["t"]
    out = {}
    for e in ests:
        z = steps["f"][:, 2 if e == "kf" else 32]
        errs = np.array([np.interp(c["t_fc"], t, z) - c["z_body"] for c in cps if t[0] < c["t_fc"] < t[-1]])
        out[e] = {"n": int(len(errs)), "median": float(np.median(errs)) if len(errs) else None,
                  "abs_p90": pct(np.abs(errs), 90), "abs_max": float(np.abs(errs).max()) if len(errs) else None}
    return out


def score_fidelity(res: dict) -> dict | None:
    """The KF replay against the estimate the FC itself logged (fc_pos.jsonl p, v at ~4 Hz, FLY/LAND/TAKEOFF rows)."""
    f = prep.D.SESS / res["name"] / "fc_pos.jsonl"
    if not f.exists():
        return None
    fp = prep.jl(f)
    m, rec = res["meta"], res["rec"]
    st = rec[rec["type"] == 1]
    tf = np.array([r["t"] for r in fp])
    tf = tf - np.interp(tf, m["t_mac"], m["off"])
    ok = np.array([r["alt"] in ("FLY", "LAND", "TAKEOFF") for r in fp]) & (tf > st["t"][0]) & (tf < st["t"][-1])
    if ok.sum() < 5:
        return None
    P, V = np.array([r["p"] for r in fp])[ok], np.array([r["v"] for r in fp])[ok]
    kp = np.stack([np.interp(tf[ok], st["t"], st["f"][:, i]) for i in range(3)], 1)
    kv = np.stack([np.interp(tf[ok], st["t"], st["f"][:, 3 + i]) for i in range(3)], 1)
    e, ev_ = np.abs(kp - P), np.abs(kv - V)
    return {"n": int(ok.sum()), "p_med_cm": (100 * np.median(e, 0)).round(2).tolist(),
            "p_p90_cm": (100 * np.percentile(e, 90, 0)).round(2).tolist(),
            "v_med_cms": (100 * np.median(ev_, 0)).round(2).tolist(),
            "v_p90_cms": (100 * np.percentile(ev_, 90, 0)).round(2).tolist()}


def score_dropout(res: dict, ests: list[str]) -> dict:
    m, rec = res["meta"], res["rec"]
    co = rec[rec["type"] == 3]
    t1, tm = m["t1"], m["tm"]
    rows = {}
    for e in ests:
        off = 2 if e == "kf" else 8
        st = 14 if e == "kf" else 20
        for hi, H in enumerate(HS):
            idx = set(int(i) for i in res["starts"].get(H, []))
            sel = co[np.abs(co["f"][:, 0] - H) < 1e-3]
            for r in sel:
                i0 = int(r["tag"])
                if i0 not in idx:
                    continue
                f = r["f"]
                te = t1[i0] + H
                p_end = f[off:off + 3] + f[off + 3:off + 6] * (H - f[1])
                p_lab_e = np.array([np.interp(te, tm, m["lab_p"][:, k]) for k in range(3)])
                p_lab_0 = np.array([np.interp(t1[i0], tm, m["lab_p"][:, k]) for k in range(3)])
                p0 = f[st:st + 3]
                for kind, err in (("drift", (p_end - p0) - (p_lab_e - p_lab_0)), ("abs", p_end - p_lab_e)):
                    rows.setdefault((e, kind, H), []).append((np.linalg.norm(err[:2]), np.linalg.norm(err)))
    return rows


def vz_accel(m: dict, steps, tau=2.0):
    """The accelerometer's own climb rate (leaky, as the vertical guard's vzImu), with the KF's bias."""
    n = len(steps)
    R2 = steps["f"][:, 17:20]
    f = m["f"][:n]
    bias = steps["f"][:, 8]
    thrl = steps["f"][:, 52]
    off = 4.7 * np.maximum(0, thrl - 0.29)
    a = np.einsum("ni,ni->n", R2, f) - 9.80665 + off - bias
    air = (steps["f"][:, 54].astype(int) & 4) > 0
    dt = m["t1"][:n] - m["t0"][:n]
    v = np.zeros(n)
    for k in range(1, n):
        v[k] = v[k - 1] + (a[k] - v[k - 1] / tau) * dt[k] if air[k] else 0.0
    return v


def event_stats(res: dict, ests: list[str], name: str, ta: float, tb: float, tag: str, outdir: Path) -> dict:
    m, rec = res["meta"], res["rec"]
    steps = rec[rec["type"] == 1]
    fixes = rec[rec["type"] == 2]
    t_ref = m["t0"][0]
    n = min(len(steps), len(m["tm"]))
    steps = steps[:n]
    tr = steps["t"] - t_ref
    w = (tr >= ta) & (tr <= tb)
    fw = (fixes["t"] - t_ref >= ta) & (fixes["t"] - t_ref <= tb)
    out = {"window": [ta, tb], "n_fixes": int(fw.sum())}
    val = m["lab_valid"][:n].astype(bool) & w
    vzi = vz_accel(m, steps)
    out["vz_accel_peak"] = float(np.abs(vzi[w]).max()) if w.any() else None
    for e in ests:
        sl = KF_STEP if e == "kf" else EKF_STEP
        p, v = steps["f"][:, sl["p"]], steps["f"][:, sl["v"]]
        r = {}
        if e == "kf":
            r["xy_fused"] = int(fixes["f"][fw, 6].sum())
            r["z_fused"] = int(fixes["f"][fw, 7].sum())
            r["refused_xy"] = int(fw.sum() - r["xy_fused"])
            r["refused_z"] = int(fw.sum() - r["z_fused"])
        else:
            mk = fixes["f"][fw, 20].astype(int)
            r["xy_fused"] = int(((mk & 1) > 0).sum())
            r["z_fused"] = int(((mk & 2) > 0).sum())
            r["refused_xy"] = int(fw.sum() - r["xy_fused"])
            r["refused_z"] = int(fw.sum() - r["z_fused"])
        if val.any():
            r["max_dp"] = float(np.linalg.norm(p[val] - m["lab_p"][:n][val], axis=1).max())
            r["max_dz"] = float(np.abs(p[val, 2] - m["lab_p"][:n][val, 2]).max())
            r["max_dv"] = float(np.linalg.norm(v[val] - m["lab_v_w"][:n][val], axis=1).max())
        r["max_vz_minus_accel"] = float(np.abs(v[w, 2] - vzi[w]).max()) if w.any() else None
        r["max_speed"] = float(np.linalg.norm(v[w], axis=1).max()) if w.any() else None
        out[e] = r
    ev = outdir / "events"
    ev.mkdir(exist_ok=True)
    npz = ev / f"{name}.{tag}.npz"
    pad = 2.0
    wp = (tr >= ta - pad) & (tr <= tb + pad)
    fp = (fixes["t"] - t_ref >= ta - pad) & (fixes["t"] - t_ref <= tb + pad)
    np.savez_compressed(
        npz, t=tr[wp], kf_p=steps["f"][wp][:, 0:3], kf_v=steps["f"][wp][:, 3:6], ekf_p=steps["f"][wp][:, 30:33],
        ekf_v=steps["f"][wp][:, 33:36], lab_p=np.where(m["lab_valid"][:n][wp, None], m["lab_p"][:n][wp], np.nan),
        lab_v=np.where(m["lab_valid"][:n][wp, None], m["lab_v_w"][:n][wp], np.nan), vz_accel=vzi[wp],
        fix_t=fixes["t"][fp] - t_ref, fix_p=fixes["f"][fp][:, 0:3], kf_xy=fixes["f"][fp][:, 6],
        kf_z=fixes["f"][fp][:, 7], ekf_mask=fixes["f"][fp][:, 20], window=np.array([ta, tb]), title=f"{name} {tag}")
    out["npz"] = str(npz)
    return out


def landing_windows(m: dict) -> list[tuple[float, float]]:
    alt = m["alt"].astype(str)
    t = m["tm"] - m["t0"][0]
    land = alt == "LAND"
    wins, i, n = [], 0, len(land)
    while i < n:
        if land[i]:
            j = i
            while j + 1 < n and land[j + 1]:
                j += 1
            wins.append((max(0.0, t[i] - 1.0), t[j] + 1.0))
            i = j + 1
        else:
            i += 1
    return wins


# ---- tables --------------------------------------------------------------------------------------------------------
def cm(x):
    return "-" if x is None or not np.isfinite(x) else f"{100 * x:.1f}"


def tables(R: dict, ests: list[str]) -> str:
    L = []
    L.append("### (a) error against truth, over flight (cm, cm/s; rms / p50 / p90)\n")
    L.append("| group | est | p xy | p z | v xy | v z | n |\n|---|---|---|---|---|---|---|")
    for g, ss in R["_groups"].items():
        for e in ests:
            agg = {k: np.concatenate([R[s]["truth"][e]["_raw"][k] for s in ss]) for k in ("p_xy", "p_z", "v_xy", "v_z")}
            c = [f"{cm(rms(agg[k]))} / {cm(pct(agg[k], 50))} / {cm(pct(agg[k], 90))}" for k in agg]
            L.append(f"| {g} | {e} | " + " | ".join(c) + f" | {len(agg['p_xy'])} |")
    L.append("\n#### per session p xy / p z / v xy rms, p90 (cm)\n")
    L.append("| session | est | p xy rms/p90 | p z rms/p90 | v xy rms/p90 | n | wall s | throttle source (fc_pos/ctrl/pilot/none %) |\n|---|---|---|---|---|---|---|---|")
    for s in R["_sessions"]:
        for e in ests:
            t = R[s]["truth"][e]
            L.append(f"| {s} | {e} | {cm(t['p_xy']['rms'])}/{cm(t['p_xy']['p90'])} | {cm(t['p_z']['rms'])}/"
                     f"{cm(t['p_z']['p90'])} | {cm(t['v_xy']['rms'])}/{cm(t['v_xy']['p90'])} | {t['p_xy']['n']} | "
                     f"{R[s]['wall']:.2f} | " + "/".join(f"{100 * R[s]['thr_src'][k]:.0f}" for k in ("fc_pos", "ctrl", "pilot", "none")) + " |")
    fs = [s for s in R["_sessions"] if R[s].get("fidelity")]
    if fs:
        L.append("\n### KF replay against the estimate the FC logged (fc_pos.jsonl, 4 Hz; median / p90, x y z)\n")
        L.append("| session | n | p cm | v cm/s |\n|---|---|---|---|")
        for s in fs:
            q = R[s]["fidelity"]
            L.append(f"| {s} | {q['n']} | {q['p_med_cm']} / {q['p_p90_cm']} | {q['v_med_cms']} / {q['v_p90_cms']} |")
    bs = [s for s in R["_sessions"] if R[s].get("board")]
    if bs:
        L.append("\n### (a) height against board checkpoints (cm)\n")
        L.append("| session | est | n | median | abs p90 | abs max |\n|---|---|---|---|---|---|")
        for s in bs:
            for e in ests:
                b = R[s]["board"][e]
                L.append(f"| {s} | {e} | {b['n']} | {cm(b['median'])} | {cm(b['abs_p90'])} | {cm(b['abs_max'])} |")
    if R.get("_dropout"):
        for kind, title in (("drift", "drift = estimated displacement over the dropout minus the label's (comparable to "
                                       "io_bridge_eval, whose estimates start at the label)"),
                            ("abs", "absolute endpoint error (includes the estimate's own error at the start)")):
            L.append(f"\n### (b) dropout, {title}: p50/p90 cm\n")
            L.append("| group | est | metric | " + " | ".join(f"H={H:g}s" for H in HS) + " | n(H=4) |\n|---|---|---|" + "---|" * (len(HS) + 1))
            for g, ss in R["_groups_drop"].items():
                for e in ests:
                    for mi, mn in ((0, "xy"), (1, "3d")):
                        cells, n4 = [], 0
                        for H in HS:
                            v = [x[mi] for s in ss for x in R[s]["dropout"].get((e, kind, H), [])]
                            cells.append("-" if not v else f"{100 * pct(v, 50):.0f}/{100 * pct(v, 90):.0f}")
                            if H == 4.0:
                                n4 = len(v)
                        L.append(f"| {g} | {e} | {mn} | " + " | ".join(cells) + f" | {n4} |")
            if kind == "drift":
                for k, (a, b) in REF.items():
                    L.append(f"| reference | {k} | 3d | - | - | - | {a}/{b} | |")
    if R.get("_events"):
        L.append("\n### (c) bad-fix events\n")
        L.append("| event | est | fixes | xy fused/refused | z fused/refused | max dp / dz (cm) | max dv (cm/s) | "
                 "max |vz - accel vz| (cm/s) | max speed (cm/s) |\n|---|---|---|---|---|---|---|---|---|")
        for k, ev in R["_events"].items():
            for e in ests:
                r = ev[e]
                L.append(f"| {k} | {e} | {ev['n_fixes']} | {r['xy_fused']}/{r['refused_xy']} | {r['z_fused']}/"
                         f"{r['refused_z']} | {cm(r.get('max_dp'))} / {cm(r.get('max_dz'))} | {cm(r.get('max_dv'))} | "
                         f"{cm(r['max_vz_minus_accel'])} | {cm(r['max_speed'])} |")
    return "\n".join(L)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--group", default="", help=", ".join(prep.groups()))
    ap.add_argument("--sessions", default="", help="comma list, in addition to --group")
    ap.add_argument("--est", default="kf,ekf")
    ap.add_argument("--set", nargs="*", default=[], metavar="KEY=VAL")
    ap.add_argument("--preset", default="", help="drag")
    ap.add_argument("--clock-lag", default="corrected", help="corrected | logged | seconds (see prep.py)")
    ap.add_argument("--thr-src", default="fc", choices=["fc", "ctrl"],
                    help="throttle source order: fc_pos thr, else ctrl thr (default) / ctrl first")
    ap.add_argument("--no-coast", action="store_true")
    ap.add_argument("--events", action="store_true", help="(c): the bad-fix events (030646, 201850 landings) with PNGs")
    ap.add_argument("--reprep", action="store_true")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    ests = [e for e in a.est.split(",") if e]
    sets = ([*PRESETS[a.preset].split()] if a.preset else []) + [t for x in a.set for t in x.split()]
    G = prep.groups()
    names = list(G.get(a.group, [])) if a.group else []
    if a.group and a.group not in G:
        raise SystemExit(f"unknown group {a.group}: {list(G)}")
    names += [s for s in a.sessions.split(",") if s]
    if a.events:
        names += [s for s in ["20261203_030646_fly", "20261203_201850_fly"] if s not in names]
        names += [s for s in ["20261203_030345_fly"] if s not in names and a.group != "hil_score"]
    if not names:
        raise SystemExit("no sessions: --group / --sessions / --events")
    if not DRIVER.exists() or subprocess.run(["make", "-q", "-C", str(HERE)]).returncode:
        subprocess.run(["nice", "-n", "15", "make", "-j4", "-C", str(HERE)], check=True, capture_output=True)
    if "ekf" in ests and "HAVE_EKF" not in subprocess.run(["make", "-C", str(HERE), "-n", "-B"], capture_output=True,
                                                         text=True).stdout:
        print("note: pos_ekf_core.c is not in this tree: running the KF only", file=sys.stderr)
        ests = [e for e in ests if e != "ekf"]
    tag = a.tag or hashlib.sha1(json.dumps([a.group, a.sessions, a.est, sets, a.clock_lag]).encode()).hexdigest()[:8]
    outdir = TMP / "runs" / tag
    outdir.mkdir(parents=True, exist_ok=True)
    print(f"run {tag}: {len(names)} sessions, est {ests}, set {sets}, lag {a.clock_lag}", flush=True)
    R: dict = {"_sessions": names, "_args": {"est": ests, "set": sets, "lag": a.clock_lag, "group": a.group}}
    if not a.no_coast:
        pass
    # prep in this process (whoop imports, caches); the driver runs in threads
    for n in names:
        ensure_events(n, a.clock_lag, a.reprep, a.thr_src)
    a.est = ",".join(ests)
    with ThreadPoolExecutor(a.jobs) as ex:
        results = list(ex.map(lambda n: run_session(n, a, sets, outdir), names))
    for res in results:
        n = res["name"]
        R[n] = {"wall": res["wall"], "truth": score_truth(res, ests), "board": score_board(res, ests),
                "fidelity": score_fidelity(res) if "kf" in ests else None,
                "dropout": score_dropout(res, ests) if not a.no_coast else {}}
        R[n]["n_steps"] = int((res["rec"]["type"] == 1).sum())
        bc = np.bincount(res["meta"]["thr_src"], minlength=4) / max(1, len(res["meta"]["thr_src"]))
        R[n]["thr_src"] = {"none": float(bc[0]), "ctrl": float(bc[1]), "fc_pos": float(bc[2]), "pilot": float(bc[3])}
        print(f"  {n}: {res['wall']:.1f} s driver, {R[n]['n_steps']} steps", flush=True)
    held_hil = set(G["hil_held"])
    R["_groups"] = {"all run": names}
    drop = {"all run": names}
    for gname, gs in (("REAL held-out", set(G["real_held"])), ("all REAL", set(G["real_all"])),
                      ("HIL held-out", held_hil), ("HIL all", set(G["hil_score"]) | held_hil)):
        sub = [n for n in names if n in gs]
        if sub and (len(sub) < len(names) or gname != "all REAL"):
            R["_groups"][gname] = sub
            drop[gname] = sub
    R["_groups_drop"] = drop
    R["_dropout"] = not a.no_coast
    if a.events:
        R["_events"] = {}
        by = {r["name"]: r for r in results}
        jobs = list(EVENTS)
        if "20261203_201850_fly" in by:
            jobs += [("20261203_201850_fly", ta, tb, f"landing{i}_{ta:.0f}-{tb:.0f}s")
                     for i, (ta, tb) in enumerate(landing_windows(by["20261203_201850_fly"]["meta"]))]
        for name, ta, tb, ttag in jobs:
            if name in by:
                R["_events"][f"{name} {ttag}"] = event_stats(by[name], ests, name, ta, tb, ttag, outdir)
        evdir = outdir / "events"
        if evdir.exists() and list(evdir.glob("*.npz")):
            subprocess.run(["uv", "run", "--with", "matplotlib", "--with", "numpy", "python", "-I",
                            str(HERE / "plot_events.py"), str(evdir)], check=False)
    txt = tables(R, ests)
    (outdir / "tables.md").write_text(txt)

    def clean(o):
        if isinstance(o, dict):
            return {(" ".join(map(str, k)) if isinstance(k, tuple) else str(k)): clean(v) for k, v in o.items()
                    if k not in ("_raw", "meta", "rec")}
        if isinstance(o, (list, tuple)):
            return [clean(x) for x in o]
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        return o

    # dropout rows -> summary stats per group
    summ = {}
    for g, ss in R["_groups_drop"].items():
        for e in ests:
            for kind in ("drift", "abs"):
                for H in HS:
                    v = [x for s in ss for x in R[s]["dropout"].get((e, kind, H), [])] if R["_dropout"] else []
                    if v:
                        va = np.array(v)
                        summ[f"{g}|{e}|{kind}|{H}"] = {"n": len(v), "xy_p50": pct(va[:, 0], 50), "xy_p90": pct(va[:, 0], 90),
                                                      "3d_p50": pct(va[:, 1], 50), "3d_p90": pct(va[:, 1], 90)}
    out = clean({k: v for k, v in R.items() if not k.startswith("_dropout")})
    for s in names:
        out[s]["dropout"] = {" ".join(map(str, k)): {"n": len(v)} for k, v in R[s]["dropout"].items()} if R["_dropout"] else {}
    out["_dropout_summary"] = summ
    (outdir / "scores.json").write_text(json.dumps(out, indent=1, default=str))
    print(txt)
    print(f"\nwrote {outdir}/scores.json, tables.md")


if __name__ == "__main__":
    main()
