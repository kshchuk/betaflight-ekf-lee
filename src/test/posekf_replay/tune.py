"""Coordinate descent of the EKF parameters on the tuning set (REAL sessions without the held-out ones, hover5 (FC clock
restart) and the label-less ones, plus hil_score); the objective is the mean of ratios to the starting parameters of
  (b) 4 s drift p90, 3D and xy, and (a) p xy / p z / v xy / v z p90 over flight, for REAL and for HIL separately,
mixed 0.8 : 0.2 with the (c) events (030646's max |vz - accel vz| in 27.5-30.3 s, 201850's worst landing max dz).
  ~/projects/nav/whoop-ml/.venv/bin/python -I tune.py [--rounds 2] [--tag NAME] [--start key=val ...]
Writes <tmp>/tune/<tag>.json (every evaluation, the path, the best parameters)."""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("replay", HERE / "replay.py")
rp = importlib.util.module_from_spec(spec)
sys.modules["replay"] = rp
spec.loader.exec_module(rp)
prep = rp.prep

GRIDS = [
    ("accNoise", ["0.05", "0.1", "0.2"]),
    ("accBiasNoise", ["0.003", "0.01", "0.03"]),
    ("accThr", ["accThrK=0 accThrKnee=0.29", "accThrK=4.7 accThrKnee=0.29", "accThrK=5.8 accThrKnee=0.31",
                "accThrK=7.2 accThrKnee=0.31"]),
    ("accThrKSigma", ["0.5", "1.5", "3"]),
    ("dragSigma", ["0.3", "0.4", "0.6"]),
    ("dragK", ["0.6,0.9", "0.75,0.75", "0.45,0.45"]),
    ("gyroNoise", ["0.001", "0.002", "0.005"]),
    ("dragOn", ["0", "1"]),
]
EVENT_FLIGHTS = ("20261203_030646_fly", "20261203_201850_fly")


def tune_sets() -> tuple[list[str], list[str]]:
    G = prep.groups()
    real = [n for n in G["real_all"] if n not in G["real_held"] and n not in ("20261128_190412_hover5",
            "20261201_200850_alt_vo_robust", "20261201_223331_alt_vio_robust_vbatsag0")]
    return real, list(G["hil_score"])


def to_args(spec: dict) -> list[str]:
    out = []
    for k, v in spec.items():
        out += v.split() if k == "accThr" else [f"{k}={v}"]
    return out


class Evaluator:
    def __init__(self, real, hil, lag="corrected"):
        self.real, self.hil = real, hil
        self.a = argparse.Namespace(clock_lag=lag, thr_src="fc", reprep=False, est="ekf", no_coast=False)
        self.cache: dict = {}
        self.tmp = Path(tempfile.mkdtemp(prefix="tune_", dir=prep.TMP))
        for n in real + hil:
            rp.ensure_events(n, lag, False, "fc")

    def run(self, sets: list[str]) -> dict:
        names = self.real + self.hil
        with ThreadPoolExecutor(4) as ex:
            res = list(ex.map(lambda n: rp.run_session(n, self.a, sets, self.tmp), names))
        out = {}
        for grp, ss in (("real", self.real), ("hil", self.hil)):
            raws, rows = [], {}
            for r in res:
                if r["name"] not in ss:
                    continue
                raws.append(rp.score_truth(r, ["ekf"])["ekf"]["_raw"])
                for k, v in rp.score_dropout(r, ["ekf"]).items():
                    rows.setdefault(k, []).extend(v)
            P = lambda key: np.concatenate([x[key] for x in raws])    # noqa: E731
            d = {"pxy": rp.pct(P("p_xy"), 90), "pz": rp.pct(P("p_z"), 90), "vxy": rp.pct(P("v_xy"), 90),
                 "vz": rp.pct(P("v_z"), 90)}
            v4 = np.array(rows.get(("ekf", "drift", 4.0), [(np.nan, np.nan)]))
            d["d4xy"], d["d43d"] = rp.pct(v4[:, 0], 90), rp.pct(v4[:, 1], 90)
            out[grp] = d
        ev = {}
        by = {r["name"]: r for r in res}
        if EVENT_FLIGHTS[0] in by:
            e = rp.event_stats(by[EVENT_FLIGHTS[0]], ["ekf"], EVENT_FLIGHTS[0], 27.5, 30.3, "bad", self.tmp)
            ev["bad_vz"] = e["ekf"]["max_vz_minus_accel"]
            ev["bad_z_fused"] = e["ekf"]["z_fused"]
            ev["bad_xy_fused"] = e["ekf"]["xy_fused"]
        if EVENT_FLIGHTS[1] in by:
            w = rp.landing_windows(by[EVENT_FLIGHTS[1]]["meta"])
            dz = [rp.event_stats(by[EVENT_FLIGHTS[1]], ["ekf"], EVENT_FLIGHTS[1], a, b, f"l{i}", self.tmp)["ekf"].get("max_dz", 0)
                  for i, (a, b) in enumerate(w)]
            ev["land_max_dz"] = float(max(dz)) if dz else 0.0
        out["ev"] = ev
        return out

    def J(self, m: dict, base: dict) -> float:
        terms = [m[g][k] / max(base[g][k], 1e-4) for g in ("real", "hil") for k in ("pxy", "pz", "vxy", "vz", "d4xy", "d43d")]
        ev = [m["ev"]["bad_vz"] / max(base["ev"]["bad_vz"], 1e-3), m["ev"]["land_max_dz"] / max(base["ev"]["land_max_dz"], 1e-3)]
        return 0.8 * float(np.mean(terms)) + 0.2 * float(np.mean(ev))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rounds", type=int, default=2)
    ap.add_argument("--tag", default="tune")
    ap.add_argument("--start", nargs="*", default=[])
    a = ap.parse_args()
    real, hil = tune_sets()
    print(f"tuning set: {len(real)} real, {len(hil)} HIL", flush=True)
    E = Evaluator(real, hil)
    cur: dict = {}
    for kv in a.start:
        k, v = kv.split("=", 1)
        cur[k] = v
    base_m = E.run(to_args(cur))
    base = base_m
    log = [{"sets": dict(cur), "metrics": base_m, "J": 1.0}]
    bestJ = 1.0
    print("baseline", json.dumps(base_m), flush=True)
    for rd in range(a.rounds):
        improved = False
        for key, vals in GRIDS:
            cands = []
            for v in vals:
                trial = dict(cur)
                trial[key] = v
                m = E.run(to_args(trial))
                j = E.J(m, base)
                log.append({"round": rd, "sets": trial, "metrics": m, "J": j})
                cands.append((j, v))
                print(f"round {rd} {key}={v}: J {j:.3f}  real d4 3d/xy {m['real']['d43d']*100:.0f}/{m['real']['d4xy']*100:.0f} "
                      f"hil {m['hil']['d43d']*100:.0f}/{m['hil']['d4xy']*100:.0f} ev vz {m['ev']['bad_vz']*100:.0f} "
                      f"zf {m['ev']['bad_z_fused']} land dz {m['ev']['land_max_dz']*100:.0f}", flush=True)
            j, v = min(cands)
            if j < bestJ - 1e-4:
                bestJ, cur[key] = j, v
                improved = True
                print(f"  -> {key}={v} (J {j:.3f})", flush=True)
        if not improved:
            break
    out = prep.TMP / "tune"
    out.mkdir(exist_ok=True)
    (out / f"{a.tag}.json").write_text(json.dumps({"best": cur, "bestJ": bestJ, "baseline": base_m, "log": log}, indent=1, default=float))
    print("best", json.dumps(cur), "J", bestJ)
    print("args:", " ".join(to_args(cur)))


if __name__ == "__main__":
    main()
