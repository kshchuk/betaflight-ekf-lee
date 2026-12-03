"""Absolute height checkpoints of a real flight from the chessboard (as scripts/bench/board_height_check.py, whoop-ml):
every STRIDE-th frame of the session's video is searched for the board (fiducial.ChessboardDetector, reproj < 2 px); its
camera position in the board frame goes into the live pose's world frame by gravity's up in the board frame (events.jsonl
gravity_up_board) plus an offset fitted on the frames the pose logged (pose.jsonl z, the camera point). The checkpoint is
the BODY (IMU) point height: camera height - (R_wb CAM_OFFSET_BODY)_z, R_wb from the pose's ypr, on the FC clock.

  ~/projects/nav/whoop-ml/.venv/bin/python -I board_checkpoints.py SESSION [SESSION ...] [--stride 2]
writes <tmp>/board/SESSION.json {offset_m, offset_spread_m, n_fit, checkpoints: [{index, t_fc, z_cam, z_body}]}.
Without a pose in the frame, it is skipped; the board is only seen near the start and the landings, so this checks
the height there, not in the middle of a flight."""
import argparse
import csv
import json
import sys
from pathlib import Path

import cv2
import numpy as np
import yaml
from scipy.spatial.transform import Rotation

from whoop.camera.models import load_camera
from whoop.io.vrx import WHOOP_ROOT
from whoop.ml import io_data as D
from whoop.perception import fiducial

OUT = Path("/Users/user/.claude/jobs/db3036aa/tmp/fc-ekf/replay/board")


def one(name: str, stride: int) -> None:
    sd = D.SESS / name
    cv2.ocl.setUseOpenCL(False)
    cfg = yaml.safe_load((WHOOP_ROOT / "configs" / "default.yaml").read_text())["anchor"]["chessboard"]
    det = fiducial.ChessboardDetector(tuple(int(v) for v in cfg["inner_corners"]), float(cfg["square_m"]), fast=True)
    cam = load_camera(sd / "camera.yaml")
    up = None
    for line in (sd / "events.jsonl").read_text().splitlines():
        if "gravity_up_board" in line:
            up = np.array(json.loads(line)["gravity_up_board"], float)
    if up is None:
        print(name, "no gravity_up_board: skipped")
        return
    up /= np.linalg.norm(up)
    with open(sd / "frames.csv") as f:
        ts = [float(r["ts"]) for r in csv.DictReader(f)]
    pose = {}
    for line in (sd / "pose.jsonl").read_text().splitlines():
        r = json.loads(line)
        pose[r["index"]] = r
    cap = cv2.VideoCapture(str(sd / "video.mkv"))
    cams = {}
    k = -1
    while True:
        ok, img = cap.read()
        k += 1
        if not ok:
            break
        if k % stride:
            continue
        d = det.detect(cv2.cvtColor(img, cv2.COLOR_BGR2GRAY), cam)
        if d is not None and d.reproj_px < 2.0:
            cams[k] = d.T_marker_cam[:3, 3]
    fit = [pose[k]["p"][2] - up @ p for k, p in cams.items() if k in pose]
    if len(fit) < 5:
        print(name, f"{len(cams)} board frames, {len(fit)} with a pose: no offset")
        return
    c = float(np.median(fit))
    d = D.packets_and_labels if False else None
    npz = np.load(D.session_path(name)) if D.session_path(name).exists() else None
    if npz is None:
        npz = np.load(Path("/Users/user/.claude/jobs/db3036aa/tmp/fc-ekf/replay/cache") / f"{name}_io.npz")
    t_mac, off = npz["t_mac"], npz["off"]
    cps = []
    for k, p in cams.items():
        if k not in pose or k >= len(ts):
            continue
        yaw, pit, rol = pose[k]["ypr"]
        Rwb = Rotation.from_euler("ZYX", [yaw, pit, rol]).as_matrix()
        zc = float(up @ p + c)
        t_fc = ts[k] + D.TIME_OFFSET - float(np.interp(ts[k], t_mac, off))
        cps.append({"index": k, "t_fc": t_fc, "z_cam": zc, "z_body": zc - float((Rwb @ D.CAM_OFFSET_BODY)[2])})
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{name}.json").write_text(json.dumps({"offset_m": c, "offset_spread_m": float(np.std(fit)), "n_fit": len(fit),
                                                  "checkpoints": cps}))
    print(f"{name}: {len(cams)} board frames, offset {c:.3f} m (spread {100 * np.std(fit):.1f} cm), {len(cps)} checkpoints,"
          f" body z p10/p50/p90 " + "/".join(f"{np.percentile([x['z_body'] for x in cps], q):.2f}" for q in (10, 50, 90)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("sessions", nargs="+")
    ap.add_argument("--stride", type=int, default=2)
    a = ap.parse_args()
    for s in a.sessions:
        one(s, a.stride)
