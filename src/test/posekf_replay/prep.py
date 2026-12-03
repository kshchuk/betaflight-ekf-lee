"""Session -> replay inputs: the binary event stream of the C driver (IMU sub-steps and vision fixes on the FC clock)
plus the labels and flags the scoring needs.  Needs whoop-ml's venv (io_data, read-only):

    ~/projects/nav/whoop-ml/.venv/bin/python -I prep.py SESSION [SESSION ...] [--clock-lag corrected|logged|SECONDS]

What the FC saw (see the module docstrings of io_data / fly_alt / fc_alt_link):
* IMU: imu.jsonl packets (t_fc, 4 dtheta sub-steps, 1 dv per ~41 ms) through io_data.load_packets; each dtheta
  sub-step is an IMU step, dv split evenly.  Body axes are FLU already (checked by `check_axes`).  Gaps up to 0.3 s
  between packets are filled by interpolating the neighbours' mean rate and specific force.
* Fixes: pose.jsonl rows (the VIO's camera pose; the FC gets the body point p - R_wb CAM_OFFSET_BODY and the body
  yaw), captured at ts - 0.025 s on the Mac clock, dated on the FC clock like rc.fc_alt_link.FcTime: capture - the
  least-delayed IMU frame's offset (min over frames and replies so far) + lag.  Arrival on the FC clock = capture
  (undated, offset only) + the session's logged lag + fc_pos.jsonl's fix_delay.
* Throttle: ctrl.jsonl thr (the Mac's, the FC flies the same), else fc_pos.jsonl thr while the vertical channel is
  active, else the pilot's.  Flags: armed (imu flags), floor / air from fc_pos.jsonl's alt state, else ctrl's state.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from whoop.ml import io_data as D
from whoop.rc.fc_clock import FcClock

TMP = Path("/Users/user/.claude/jobs/db3036aa/tmp/fc-ekf/replay")
CACHE = TMP / "cache"
CAPTURE_LATENCY_S = 0.025
LAG_COMMIT_LOCAL = "20261203_022320"      # whoop-sil e3acb59: the FC's fixes dated for the radio's lag (0.080)
LAG_REAL, LAG_HIL = 0.080, 0.030          # the corrected dating of the real radio / of HIL's
F_ARMED, F_FLOOR, F_AIR, F_PHYS, F_PKEND = 1, 2, 4, 8, 16
ALL_REAL = D.REAL + ["20261203_201850_fly"]
EV_DTYPE = np.dtype([("type", "u1"), ("flags", "u1"), ("hasYaw", "u1"), ("nsub", "u1"), ("us", "u4"), ("capUs", "u4"),
                     ("t", "f8"), ("dt", "f4"), ("a", "f4", 3), ("b", "f4", 3), ("thr", "f4"), ("yaw", "f4"),
                     ("sigma", "f4"), ("pad", "f4")], align=True)


def is_hil(name: str) -> bool:
    return "_hil_" in name


def groups() -> dict[str, list[str]]:
    hil = D.hil_sessions()
    return {
        "real_held": list(D.HELD_REAL),
        "real_all": ALL_REAL,
        "hil_held": [n for n in hil if D.is_held(n)],
        "hil_fcpos": [n for n in hil if n.startswith("20261203_hil_fcpos_")],
        "hil_safety": [n for n in hil if n.startswith("20261203_hil_safety_")],
        "hil_score": [n for n in hil if n.startswith(("20261203_hil_fcpos_", "20261203_hil_safety_"))],
    }


def jl(path: Path) -> list[dict]:
    return [json.loads(x) for x in path.read_text().splitlines() if x.strip()] if path.exists() else []


# ---- labels and packets ------------------------------------------------------------------------------------------


def fallback_csv(name: str) -> Path:
    """replay-like CSV from pose.jsonl + vo.jsonl for a real flight without a vio_replay (as label_real wants it)."""
    out = CACHE / f"{name}_fallback.csv"
    if out.exists():
        return out
    sd = D.SESS / name
    vo = {r["index"]: r for r in jl(sd / "vo.jsonl")}
    rows = []
    for p in jl(sd / "pose.jsonl"):
        v = vo.get(p["index"], {})
        yaw, pit, rol = p["ypr"]
        R_wb = Rotation.from_euler("ZYX", [yaw, pit, rol]).as_matrix()
        q = Rotation.from_matrix(R_wb @ D.R_CB.T).as_quat()
        good = v.get("state") == "TRACKING" and bool(v.get("metric"))
        rows.append(dict(ts=p["ts"], x=p["p"][0], y=p["p"][1], z=p["p"][2], qx=q[0], qy=q[1], qz=q[2], qw=q[3],
                         vo_state="TRACKING" if good else "x", metric="1" if good else "0", map_id=p.get("map", 0),
                         board_seen="1" if v.get("board") else "0"))
    CACHE.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return out


def packets_and_labels(name: str) -> dict:
    """io_data's per-packet arrays: its cache when there, else built here (its cache stays untouched)."""
    cp = D.session_path(name)
    if cp.exists():
        return dict(np.load(cp, allow_pickle=False))
    mine = CACHE / f"{name}_io.npz"
    if mine.exists():
        return dict(np.load(mine, allow_pickle=False))
    sdir = D.SESS / name
    P = D.load_packets(sdir)
    if is_hil(name):
        lab = D.label_hil(P, sdir)
    else:
        rp = D.REPLAYS / f"{name}_vio.csv"
        lab = D.label_real(P, rp if rp.exists() else fallback_csv(name))
    d = {"t0": P.t0, "t1": P.t1, "t_mac": P.t_mac, "off": P.off, "w": P.w, "f": P.f, "rpy": P.rpy, "armed": P.armed,
         "dv": P.raw["dv"], "hil": np.array(is_hil(name))}
    if P.raw["dtheta"] is not None:
        d["dtheta"] = P.raw["dtheta"]
    d.update({f"lab_{k}": v for k, v in lab.items()})
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(mine, **d)
    return d


# ---- clock, fixes ------------------------------------------------------------------------------------------------


class Offsets:
    """The FC clock's offset as rc.fc_alt_link.FcTime has it: running min of (t_mac - t_fc) over the IMU frames and
    the MSP replies' fc_us, per FC clock run.  Returns None for a session with a restarted FC clock."""

    def __init__(self, sdir: Path):
        imu = [(r["t"], r["t_fc"], r.get("seq")) for r in jl(sdir / "imu.jsonl") if "t_fc" in r]
        rep = [(r["t"], r["fc_us"] * 1e-6, None) for r in jl(sdir / "fc_pos.jsonl") if r.get("fc_us")]
        ev = sorted([(t, tf, s, 0) for t, tf, s in imu] + [(t, tf, s, 1) for t, tf, s in rep])
        ci, cr = FcClock(), FcClock()
        self.restarts = 0
        ts, off = [], []
        for t, tf, s, kind in ev:
            c = ci if kind == 0 else cr
            if c.add(t, tf, s):
                self.restarts += 1
            o = [x.offset for x in (ci, cr) if x.offset is not None]
            ts.append(t)
            off.append(min(o))
        self.t, self.off = np.array(ts), np.array(off)

    def at(self, t_mac: np.ndarray) -> np.ndarray:
        i = np.clip(np.searchsorted(self.t, t_mac, side="right") - 1, 0, len(self.t) - 1)
        return self.off[i]


def session_lags(name: str) -> tuple[float, float]:
    """(lag as logged, lag of the corrected dating) for the session's fixes, s."""
    if is_hil(name):
        try:
            logged = float(json.loads((D.SESS / name / "sim_rt.json").read_text()).get("fc_clock_lag", 0.0) or 0.0)
        except (OSError, ValueError):
            logged = 0.0
        return logged, LAG_HIL
    linked = (D.SESS / name / "fc_pos.jsonl").exists()
    stamp = name[:15]
    return (LAG_REAL if stamp >= LAG_COMMIT_LOCAL else 0.0) if linked else LAG_REAL, LAG_REAL


def pose_rows(name: str) -> list[dict]:
    """pose.jsonl; sessions without one (hover3, hover4: before the pose log) from the replay VIO's tracked rows."""
    sdir = D.SESS / name
    pose = jl(sdir / "pose.jsonl")
    if pose:
        return pose
    rp = D.REPLAYS / f"{name}_vio.csv"
    if not rp.exists():
        return []
    out = []
    for r in csv.DictReader(open(rp)):
        if r["vo_state"] != "TRACKING" or r["metric"] != "1" or r["x"] == "nan":
            continue
        q = [float(r[k]) for k in ("qx", "qy", "qz", "qw")]
        R_wb = Rotation.from_quat(q).as_matrix() @ D.R_CB
        yaw, pit, rol = Rotation.from_matrix(R_wb).as_euler("ZYX")
        out.append({"index": int(r["index"]), "ts": float(r["ts"]), "p": [float(r["x"]), float(r["y"]), float(r["z"])],
                    "ypr": [yaw, pit, rol], "map": int(float(r.get("map_id") or 0))})
    return out


def make_fixes(name: str, d: dict, lag_mode: str) -> dict:
    sdir = D.SESS / name
    pose = pose_rows(name)
    logged, corrected = session_lags(name)
    lag = logged if lag_mode == "logged" else corrected if lag_mode == "corrected" else float(lag_mode)
    offs = Offsets(sdir)
    if not pose:
        e = np.zeros(0)
        return {"cap": e, "arrival": e, "p": np.zeros((0, 3)), "yaw": e, "index": e.astype(int), "lag": lag,
                "logged_lag": logged, "clock": "none", "ts": e, "sigma": e, "map": e.astype(int)}
    fp = jl(sdir / "fc_pos.jsonl")
    delay_t = np.array([r["t"] for r in fp])
    delay_v = np.array([r.get("fix_delay") or 0.0 for r in fp])
    ok = delay_v > 0.05
    ts = np.array([p["ts"] for p in pose])
    t_cap = ts - CAPTURE_LATENCY_S
    if offs.restarts or len(offs.t) == 0:
        off = np.interp(t_cap, d["t_mac"], d["off"])        # io_data's causal 10 s minimum (restart-safe)
        clock = "io_data"
    else:
        off = offs.at(ts)
        clock = "FcTime"
    base = t_cap - off                                       # FC time of the capture, no lag
    if ok.sum() >= 3:
        # median of the logged delays within +-3 s, from the last report; the delay was measured against the logged
        # lag, so the arrival is base + logged lag + delay
        dl = np.array([np.median(delay_v[ok][np.abs(delay_t[ok] - t) <= 3.0]) if np.any(np.abs(delay_t[ok] - t) <= 3.0)
                       else np.median(delay_v[ok]) for t in ts])
        arrival = base + logged + dl
    else:
        arrival = base + 0.185
    arrival = np.maximum(arrival, base + lag + 0.02)
    cap = base + lag
    yaw = np.array([p["ypr"][0] for p in pose])
    pit = np.array([p["ypr"][1] for p in pose])
    rol = np.array([p["ypr"][2] for p in pose])
    pc = np.array([p["p"] for p in pose], float)
    R_wb = Rotation.from_euler("ZYX", np.stack([yaw, pit, rol], 1)).as_matrix()
    pb = pc - np.einsum("nij,j->ni", R_wb, D.CAM_OFFSET_BODY)
    return {"cap": cap, "arrival": arrival, "p": pb, "yaw": yaw, "index": np.array([p["index"] for p in pose]),
            "lag": lag, "logged_lag": logged, "clock": clock, "ts": ts, "sigma": np.zeros(len(pose)),
            "map": np.array([p.get("map", 0) for p in pose])}


# ---- throttle and flags ------------------------------------------------------------------------------------------


def throttle_flags(name: str, d: dict, fx: dict, order: str = "fc") -> dict:
    sdir = D.SESS / name
    tm = 0.5 * (d["t0"] + d["t1"])
    N = len(tm)
    to_fc = lambda tmac: tmac - np.interp(tmac, d["t_mac"], d["off"])    # noqa: E731
    ctrl = jl(sdir / "ctrl.jsonl")
    fp = jl(sdir / "fc_pos.jsonl")
    thr = np.full(N, np.nan)
    src = np.zeros(N, int)           # 0 none, 1 ctrl thr, 2 fc_pos thr, 3 pilot
    m_ctrl, th_ctrl = np.zeros(N, bool), np.full(N, np.nan)
    if ctrl:
        tc = to_fc(np.array([c["t"] for c in ctrl]))
        th = np.array([np.nan if c["thr"] is None else c["thr"] for c in ctrl], float)
        pt = np.array([0.0 if c.get("pilot_thr") is None else c["pilot_thr"] for c in ctrl], float)
        idx = np.clip(np.searchsorted(tc, tm) - 1, 0, len(tc) - 1)
        fresh = (tm - tc[idx]) < 0.1
        m_ctrl = fresh & np.isfinite(th[idx])
        th_ctrl = th[idx]
        thr_p = np.where(fresh, pt[idx], np.nan)
        state_c = np.array([c["state"] for c in ctrl], object)[idx]
    else:
        thr_p, state_c = np.full(N, np.nan), np.full(N, "", object)
    alt = np.full(N, "", object)
    if fp:
        tf = to_fc(np.array([r["t"] for r in fp]))
        idx = np.clip(np.searchsorted(tf, tm) - 1, 0, len(tf) - 1)
        alt = np.array([r["alt"] for r in fp], object)[idx]
        alt[(tm - tf[idx]) > 0.7] = ""
        thf = np.array([r["thr"] for r in fp], float)
        active = np.array([r["alt"] in ("GROUND", "TAKEOFF", "FLY", "LAND") for r in fp])
        tfi = np.interp(tm, tf, thf)
        m_fc = np.isin(alt, ["GROUND", "TAKEOFF", "FLY", "LAND"]) & active[idx]
    else:
        m_fc, tfi = np.zeros(N, bool), np.full(N, np.nan)
    # the FC flies fc_pos's thr while the vertical channel is active (the Mac's ctrl thr is the same command, 50 Hz
    # against 4 Hz); order "fc": fc_pos first, else ctrl; "ctrl": the other way
    first, second = ((m_fc, tfi, 2), (m_ctrl, th_ctrl, 1)) if order == "fc" else ((m_ctrl, th_ctrl, 1), (m_fc, tfi, 2))
    for mk, val, sid in (first, second):
        m = (src == 0) & mk
        thr[m], src[m] = val[m], sid
    m = (src == 0) & np.isfinite(thr_p)
    thr[m], src[m] = thr_p[m], 3          # 3: the pilot's (ctrl pilot_thr)
    armed = d["armed"].astype(bool)
    thr_k = np.where(np.isfinite(thr), thr, 0.0)
    # fixes' height above the floor (the session's first armed second) for sessions without the FC's alt state
    flags = np.zeros(N, np.uint8)
    flags[armed] |= F_ARMED
    floor = ~armed
    air = np.zeros(N, bool)
    phys = np.zeros(N, bool)
    if fp:
        floor |= np.isin(alt, ["GROUND", "TAKEOFF"])
        air = armed & np.isin(alt, ["FLY", "LAND"])
        unk = armed & (alt == "") | (armed & (alt == "OFF"))
        phys_air = unk & (thr_k > 0.12) & ~air
        floor |= unk & ~phys_air
        phys = phys_air
    else:
        # no FC alt state (Mac-flown / older flights): the Mac's own state; TAKEOFF is on the floor until the vision
        # says the quad is 8 cm up
        zf = np.interp(tm, fx["cap"], fx["p"][:, 2]) if len(fx["cap"]) > 1 else np.zeros(N)
        z0 = np.percentile(fx["p"][:, 2][: max(10, len(fx["p"]) // 20)], 20) if len(fx["p"]) else 0.0
        up = zf > z0 + 0.08
        tk = np.isin(state_c, ["TAKEOFF"])
        flying = np.isin(state_c, ["HOLD", "RECOVER", "LOST"]) | (tk & up)
        pil = (state_c == "PILOT") & armed & (np.nan_to_num(thr_p) > 0.3)
        air = armed & flying
        phys = armed & pil & ~air
        floor |= ~(air | phys)
    flags[floor] |= F_FLOOR
    flags[air] |= F_AIR
    flags[phys] |= F_PHYS
    return {"thr": thr, "thr_src": src, "flags": flags, "alt": alt.astype(str)}


# ---- events ------------------------------------------------------------------------------------------------------


def us(t: np.ndarray) -> np.ndarray:
    return (np.round(np.asarray(t) * 1e6).astype(np.int64) & 0xFFFFFFFF).astype(np.uint32)


def build_events(d: dict, tf: dict, fx: dict, fill_gap: float = 0.3) -> tuple[np.ndarray, dict]:
    N = len(d["t0"])
    t0, t1 = d["t0"], d["t1"]
    dth = d.get("dtheta")
    if dth is None:
        dth = np.repeat((d["w"] * (t1 - t0)[:, None])[:, None, :] / 4, 4, axis=1)
    n_sub = dth.shape[1]
    # IMU sub-steps (packet k, sub s): end time, dt, dTheta, dVel
    recs = []
    k_idx = []
    filled = 0
    for k in range(N):
        dt = (t1[k] - t0[k]) / n_sub
        if dt <= 0:
            continue
        if k and 0.002 < t0[k] - t1[k - 1] <= fill_gap:
            # a lost packet or two: bridge with the neighbours' mean rate and specific force
            g = t0[k] - t1[k - 1]
            ns = max(1, int(round(g / dt)))
            gdt = g / ns
            wa = 0.5 * (d["w"][k - 1] + d["w"][k])
            fa = 0.5 * (d["f"][k - 1] + d["f"][k])
            for s in range(ns):
                recs.append((t1[k - 1] + (s + 1) * gdt, gdt, wa * gdt, fa * gdt, -1))
            filled += ns
        for s in range(n_sub):
            recs.append((t0[k] + (s + 1) * dt, dt, dth[k, s], d["dv"][k] / n_sub, k * 16 + s))
    nI = len(recs)
    tt = np.array([r[0] for r in recs])
    # packet flags / throttle at each sub-step
    ev_imu = np.zeros(nI, EV_DTYPE)
    ev_imu["type"] = 0
    ev_imu["t"] = tt
    ev_imu["us"] = us(tt)
    ev_imu["dt"] = [r[1] for r in recs]
    ev_imu["a"] = [r[2] for r in recs]
    ev_imu["b"] = [r[3] for r in recs]
    pk = np.array([r[4] for r in recs])
    kk = np.where(pk >= 0, pk // 16, 0)
    # a filled sub-step takes the flags of the packet before it: searchsorted on packet mid times
    tm = 0.5 * (t0 + t1)
    kk = np.where(pk >= 0, kk, np.clip(np.searchsorted(tm, tt) - 1, 0, N - 1))
    ev_imu["flags"] = tf["flags"][kk]
    ev_imu["thr"] = tf["thr"][kk]
    last = np.array([(r[4] % 16) == n_sub - 1 if r[4] >= 0 else False for r in recs])
    ev_imu["flags"][last] |= F_PKEND
    ev_imu["nsub"] = n_sub
    # fixes
    nF = len(fx["cap"])
    ev_fix = np.zeros(nF, EV_DTYPE)
    ev_fix["type"] = 1
    ev_fix["t"] = fx["arrival"]
    ev_fix["us"] = us(fx["arrival"])
    ev_fix["capUs"] = us(fx["cap"])
    ev_fix["a"] = fx["p"]
    ev_fix["hasYaw"] = 1
    ev_fix["yaw"] = fx["yaw"]
    ev_fix["sigma"] = fx["sigma"]
    # the fixes outside the IMU stream's time span are dropped (before the first packet, after the last)
    keep = (ev_fix["t"] > tt[0]) & (ev_fix["t"] < tt[-1] + 0.5)
    ev_fix = ev_fix[keep]
    kept_idx = np.where(keep)[0]
    # merge by time: a fix goes after the sub-steps that ended at or before its arrival
    pos = np.searchsorted(tt, ev_fix["t"], side="right")
    allev = np.concatenate([ev_imu, ev_fix])
    key = np.concatenate([np.arange(nI, dtype=float), pos - 1 + 0.5])
    allev = allev[np.argsort(key, kind="stable")]
    # packet index of every IMU packet end (the driver counts F_PKEND; filled sub-steps never end a packet)
    meta = {"n_imu": nI, "n_fix": int(len(ev_fix)), "filled": filled, "fix_kept": kept_idx}
    return allev, meta


def check_axes(d: dict) -> dict:
    """FLU check: level hover reads f_z > 0; gyro z against the label's heading rate (real) or truth (HIL)."""
    out = {"fz_median_armed": float(np.median(d["f"][d["armed"].astype(bool), 2])) if d["armed"].any() else float("nan")}
    v = d["lab_valid"].astype(bool)
    if v.sum() > 50:
        R = d["lab_R"]
        tm = 0.5 * (d["t0"] + d["t1"])
        idx = np.where(v)[0]
        idx = idx[(np.diff(np.concatenate([idx, [idx[-1] + 1]])) == 1)]
        if len(idx) > 20:
            i0, i1 = idx[:-1], idx[:-1] + 1
            ok = (i1 < len(tm)) & v[np.minimum(i1, len(tm) - 1)]
            i0, i1 = i0[ok], i1[ok]
            rv = Rotation.from_matrix(np.einsum("nji,njk->nik", R[i0], R[i1])).as_rotvec() / (tm[i1] - tm[i0])[:, None]
            w = d["w"][i0]
            for ax, nm in enumerate("xyz"):
                if rv[:, ax].std() > 0.05:
                    out[f"gyro_{nm}_vs_label_corr"] = float(np.corrcoef(rv[:, ax], w[:, ax])[0, 1])
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("sessions", nargs="+")
    ap.add_argument("--clock-lag", default="corrected", help="corrected (0.08 real / 0.03 HIL), logged, or seconds")
    ap.add_argument("--out", default=str(TMP / "ev"))
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for name in a.sessions:
        d = packets_and_labels(name)
        fx = make_fixes(name, d, a.clock_lag)
        tf = throttle_flags(name, d, fx)
        ev, meta = build_events(d, tf, fx)
        tag = f"{name}.{a.clock_lag}"
        ev.tofile(out / f"{tag}.ev")
        keep = meta.pop("fix_kept")
        np.savez_compressed(out / f"{tag}.meta.npz", t0=d["t0"], t1=d["t1"], tm=0.5 * (d["t0"] + d["t1"]),
                            t_mac=d["t_mac"], off=d["off"], armed=d["armed"], f=d["f"], w=d["w"],
                            lab_p=d["lab_p"], lab_v_w=d["lab_v_w"], lab_R=d["lab_R"], lab_valid=d["lab_valid"],
                            lab_board=d["lab_board"], hil=bool(d["hil"]), thr=tf["thr"], thr_src=tf["thr_src"],
                            flags=tf["flags"], alt=tf["alt"], fix_cap=fx["cap"][keep], fix_arrival=fx["arrival"][keep],
                            fix_p=fx["p"][keep], fix_yaw=fx["yaw"][keep], fix_index=fx["index"][keep],
                            fix_ts=fx["ts"][keep], lag=fx["lag"], logged_lag=fx["logged_lag"], clock=fx["clock"])
        gaps = d["t0"][1:] - d["t1"][:-1]
        print(f"{name}: {len(d['t0'])} packets, {meta['n_fix']} fixes, lag {fx['lag']:.3f} (logged {fx['logged_lag']:.3f}, "
              f"clock {fx['clock']}), filled {meta['filled']} sub-steps, gaps>0.3s {int((gaps > 0.3).sum())}, "
              f"thr src {np.bincount(tf['thr_src'], minlength=4).tolist()}, axes {check_axes(d)}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
