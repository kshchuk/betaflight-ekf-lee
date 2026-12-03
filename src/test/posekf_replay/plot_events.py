"""One PNG per event npz written by replay.py --events:  uv run --with matplotlib --with numpy python -I plot_events.py DIR"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

for f in sorted(Path(sys.argv[1]).glob("*.npz")):
    d = np.load(f, allow_pickle=False)
    t, fx = d["t"], d["fix_t"]
    w = d["window"]
    fig, ax = plt.subplots(5, 1, figsize=(10, 12), sharex=True)
    for a, k, lab in ((ax[0], 2, "z (m)"), (ax[2], 0, "x (m)"), (ax[3], 1, "y (m)")):
        a.plot(t, d["lab_p"][:, k], "k", lw=2, label="VIO label / truth")
        a.plot(t, d["kf_p"][:, k], "C0", label="KF")
        if np.isfinite(d["ekf_p"]).all() and np.abs(d["ekf_p"]).sum() > 0:
            a.plot(t, d["ekf_p"][:, k], "C3", label="EKF")
        ok = d["kf_z"] > 0 if k == 2 else d["kf_xy"] > 0
        a.plot(fx[ok], d["fix_p"][ok, k], ".", color="C2", ms=3, label="fix (KF fused)")
        a.plot(fx[~ok], d["fix_p"][~ok, k], "x", color="C1", ms=5, label="fix (KF refused)")
        a.set_ylabel(lab)
    ax[0].legend(ncol=5, fontsize=8)
    a = ax[1]
    a.plot(t, d["lab_v"][:, 2], "k", lw=2, label="label vz")
    a.plot(t, d["kf_v"][:, 2], "C0", label="KF vz")
    if np.abs(d["ekf_v"]).sum() > 0:
        a.plot(t, d["ekf_v"][:, 2], "C3", label="EKF vz")
    a.plot(t, d["vz_accel"], "C4", ls="--", label="accelerometer climb rate (leaky)")
    a.set_ylabel("vz (m/s)")
    a.legend(ncol=4, fontsize=8)
    a = ax[4]
    a.plot(t, np.linalg.norm(d["kf_v"][:, :2], axis=1), "C0", label="KF |v xy|")
    if np.abs(d["ekf_v"]).sum() > 0:
        a.plot(t, np.linalg.norm(d["ekf_v"][:, :2], axis=1), "C3", label="EKF |v xy|")
    a.plot(t, np.linalg.norm(d["lab_v"][:, :2], axis=1), "k", lw=2, label="label |v xy|")
    a.set_ylabel("m/s")
    a.legend(ncol=3, fontsize=8)
    for a in ax:
        a.axvspan(w[0], w[1], color="y", alpha=0.15)
        a.grid(alpha=0.3)
    ax[-1].set_xlabel("s since the first IMU packet")
    fig.suptitle(str(d["title"]))
    fig.tight_layout()
    fig.savefig(f.with_suffix(".png"), dpi=90)
    plt.close(fig)
    print("wrote", f.with_suffix(".png"))
