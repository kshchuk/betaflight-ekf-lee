"""Parity of the firmware's HIL model (src/main/hil/hil_sih_model.c, through ctypes) with whoop's Python model
(bf_sitl.QuadModel / RigidQuad of the SIL), on identical motor commands in free flight.

    python3 src/test/hil/parity_quadmodel.py ~/projects/nav/whoop-sil/src/whoop/sim/bf_sitl.py

The C model is set up like QuadModel: an ideal battery (the cell stays at the reference voltage, so the rotor
command is the motor output), no ground effect, no rotor inertia, the same mass, inertia, arm, thrust, torque ratio,
motor lag and drag. Only the attitude update differs (exact exponential in C, first order in Python).
"""

from __future__ import annotations

import ctypes as C
import importlib.util
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MAIN = HERE.parents[1] / "main"
N = 4


class Params(C.Structure):
    _fields_ = [("mass", C.c_float), ("inertia", C.c_float * 3), ("arm", C.c_float), ("thrustMax", C.c_float),
                ("torqueRatio", C.c_float), ("motorTauUp", C.c_float), ("motorTauDown", C.c_float),
                ("dragLin", C.c_float), ("dragRot", C.c_float), ("rotorInertia", C.c_float),
                ("groundEffect", C.c_float), ("propRadius", C.c_float), ("cgHeight", C.c_float),
                ("topHeight", C.c_float), ("canopyHeight", C.c_float), ("contactRadius", C.c_float),
                ("friction", C.c_float), ("kv", C.c_float), ("vRefCell", C.c_float), ("cells", C.c_uint8),
                ("capacity", C.c_float), ("rInternal", C.c_float), ("avionicsCurrent", C.c_float),
                ("motorEfficiency", C.c_float), ("socInit", C.c_float), ("propsOut", C.c_bool)]


class Input(C.Structure):
    _fields_ = [("cmd", C.c_float * N), ("reversed", C.c_bool * N), ("thrustScale", C.c_float * N),
                ("extForce", C.c_float * 3), ("extTorque", C.c_float * 3), ("wind", C.c_float * 3)]


class State(C.Structure):
    _fields_ = [("pos", C.c_float * 3), ("vel", C.c_float * 3), ("q", C.c_float * 4), ("rate", C.c_float * 3),
                ("rateDot", C.c_float * 3), ("specificForce", C.c_float * 3), ("out", C.c_float * N),
                ("thrust", C.c_float * N), ("reversed", C.c_bool * N), ("soc", C.c_float), ("vbat", C.c_float),
                ("ibat", C.c_float), ("drawnAs", C.c_float), ("contacts", C.c_uint8), ("resting", C.c_bool),
                ("faults", C.c_uint32)]


def load_c_model() -> C.CDLL:
    out = Path(tempfile.mkdtemp()) / "libhilsih.so"
    subprocess.run(["cc", "-std=gnu17", "-O2", "-ffast-math", "-shared", "-fPIC", f"-I{MAIN}", "-o", str(out),
                    str(MAIN / "hil" / "hil_sih_model.c"), "-lm"], check=True)
    lib = C.CDLL(str(out))
    lib.hilSihModelDefaults.argtypes = [C.POINTER(Params)]
    lib.hilSihModelInputInit.argtypes = [C.POINTER(Input)]
    lib.hilSihModelReset.argtypes = [C.POINTER(State), C.POINTER(Params), C.c_float * 3, C.c_float, C.c_float,
                                     C.c_float]
    lib.hilSihModelStep.argtypes = [C.POINTER(State), C.POINTER(Params), C.POINTER(Input), C.c_float]
    lib.hilSihModelCellOcv.argtypes = [C.c_float]
    lib.hilSihModelCellOcv.restype = C.c_float
    return lib


def load_py_model(path: Path):
    spec = importlib.util.spec_from_file_location("bf_sitl_readonly", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod                    # dataclasses look the module up
    spec.loader.exec_module(mod)
    return mod


def setup(lib, bf, z0: float):
    p = Params()
    lib.hilSihModelDefaults(C.byref(p))
    p.vRefCell = lib.hilSihModelCellOcv(1.0)
    p.rInternal = p.avionicsCurrent = p.capacity = 0.0
    p.groundEffect = p.rotorInertia = 0.0
    qm = bf.QuadModel(thrust_max_n=p.thrustMax, mass_kg=p.mass, arm_m=p.arm, inertia=tuple(p.inertia),
                      torque_ratio_m=p.torqueRatio, motor_tau_s=p.motorTauUp, drag_lin=p.dragLin,
                      drag_rot=p.dragRot, props_out=p.propsOut)
    quad = bf.RigidQuad(qm, p0=(0.0, 0.0, z0))
    quad.s.landed = False
    u0 = quad.hover_output()
    quad.s.u[:] = u0
    s, inp = State(), Input()
    lib.hilSihModelInputInit(C.byref(inp))
    lib.hilSihModelReset(C.byref(s), C.byref(p), (C.c_float * 3)(0.0, 0.0, z0), 0.0, 0.0, 0.0)
    for i in range(N):
        s.out[i] = u0
    return p, quad, s, inp, u0


def mix(thr: float, roll: float, pitch: float, yaw: float) -> np.ndarray:
    """Betaflight's mixerQuadX with yaw_motors_reversed ON: motors 1 RR, 2 FR, 3 RL, 4 FL; positive yaw speeds up
    2 and 3 (clockwise with props out) and turns the quad counter-clockwise."""
    return np.clip(thr + np.array([-roll + pitch - yaw, -roll - pitch + yaw, roll + pitch + yaw,
                                   roll - pitch - yaw]), 0.0, 1.0)


def controller(state, u0, sp):
    """Attitude PD with a yaw-rate loop and height PD, from one model's own state (the same law for both)."""
    pos, vel, q, w = state
    R = np.array(bf_qmat(q))
    roll, pitch = np.arctan2(R[2, 1], R[2, 2]), -np.arcsin(np.clip(R[2, 0], -1, 1))
    r = 0.6 * (sp[0] - roll) - 0.08 * w[0]
    pt = 0.6 * (sp[1] - pitch) - 0.08 * w[1]
    y = 0.05 * (sp[2] - w[2])
    t = u0 * (1 + 0.3 * (sp[3] - pos[2]) - 0.3 * vel[2])
    return mix(t, 0.05 * r, 0.05 * pt, y)


def bf_qmat(q):
    w, x, y, z = q
    return [[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
            [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
            [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]]


def step_both(lib, p, quad, s, inp, uc, up, dt):
    for i in range(N):
        inp.cmd[i] = float(uc[i])
    lib.hilSihModelStep(C.byref(s), C.byref(p), C.byref(inp), C.c_float(dt))
    quad.step(dt, up)


def open_loop(lib, bf, trials: int = 30, horizon: float = 0.3, dt: float = 0.001, seed: int = 1) -> dict:
    """The same constant command offsets from hover for 0.3 s: short enough that the open-loop flight does not
    tumble (an unstable plant amplifies float rounding)."""
    rng = np.random.default_rng(seed)
    worst = {"pos": 0.0, "vel": 0.0, "q": 0.0, "rate": 0.0, "f_body": 0.0, "u": 0.0}
    scale = {"pos": 0.0, "vel": 0.0, "rate": 0.0}
    for _ in range(trials):
        p, quad, s, inp, u0 = setup(lib, bf, 5.0)
        u = np.clip(u0 * (1 + 0.05 * rng.standard_normal(N)), 0, 1)
        for _k in range(round(horizon / dt)):
            step_both(lib, p, quad, s, inp, u, u, dt)
        b = quad.s
        cq = np.array(s.q[:])
        for key, a, c in (("pos", s.pos, b.p), ("vel", s.vel, b.v), ("rate", s.rate, b.w),
                          ("f_body", s.specificForce, b.f_body), ("u", s.out, b.u)):
            worst[key] = max(worst[key], float(np.abs(np.array(a[:]) - c).max()))
        worst["q"] = max(worst["q"], float(min(np.abs(cq - b.q).max(), np.abs(cq + b.q).max())))
        scale["pos"] = max(scale["pos"], float(np.abs(b.p - [0, 0, 5]).max()))
        scale["vel"] = max(scale["vel"], float(np.abs(b.v).max()))
        scale["rate"] = max(scale["rate"], float(np.abs(b.w).max()))
    return {"max_abs_diff": worst, "motion": scale}


def closed_loop(lib, bf, seconds: float = 20.0, dt: float = 0.001, seed: int = 1) -> dict:
    """Each model flown by its own copy of the same controller through random setpoints: the trajectories stay
    comparable for as long as one likes, so the difference measures the models, not chaos."""
    rng = np.random.default_rng(seed)
    p, quad, s, inp, u0 = setup(lib, bf, 5.0)
    sp = np.array([0.0, 0.0, 0.0, 5.0])
    worst = {"pos": 0.0, "vel": 0.0, "q": 0.0, "rate": 0.0}
    span = np.zeros(3)
    for k in range(round(seconds / dt)):
        if k % 500 == 0:
            sp = np.array([rng.uniform(-0.3, 0.3), rng.uniform(-0.3, 0.3), rng.uniform(-2, 2), rng.uniform(4, 6)])
        uc = controller((np.array(s.pos[:]), np.array(s.vel[:]), np.array(s.q[:]), np.array(s.rate[:])), u0, sp)
        b = quad.s
        up = controller((b.p, b.v, b.q, b.w), u0, sp)
        step_both(lib, p, quad, s, inp, uc, up, dt)
        cq = np.array(s.q[:])
        for key, a, c in (("pos", s.pos, b.p), ("vel", s.vel, b.v), ("rate", s.rate, b.w)):
            worst[key] = max(worst[key], float(np.abs(np.array(a[:]) - c).max()))
        worst["q"] = max(worst["q"], float(min(np.abs(cq - b.q).max(), np.abs(cq + b.q).max())))
        span = np.maximum(span, np.abs(b.p - [0, 0, 5]))
    return {"max_abs_diff": worst, "span_m": span.tolist(), "rate_max": float(np.abs(quad.s.w).max())}


def main() -> int:
    path = Path(sys.argv[1] if len(sys.argv) > 1 else
                Path.home() / "projects/nav/whoop-sil/src/whoop/sim/bf_sitl.py")
    lib, bf = load_c_model(), load_py_model(path)
    o = open_loop(lib, bf)
    e = o["max_abs_diff"]
    print(f"open loop, 30 x 0.3 s, motion up to {o['motion']['pos']:.3f} m, {o['motion']['vel']:.2f} m/s, "
          f"{o['motion']['rate']:.2f} rad/s; max |C - Python|: pos {e['pos']:.1e} m, vel {e['vel']:.1e} m/s, "
          f"q {e['q']:.1e}, rate {e['rate']:.1e} rad/s, specific force {e['f_body']:.1e} m/s2, u {e['u']:.1e}")
    ok = e["pos"] < 1e-3 and e["vel"] < 1e-2 and e["q"] < 1e-3 and e["rate"] < 1e-2 and e["u"] < 1e-5
    for seed in (1, 2):
        c = closed_loop(lib, bf, seed=seed)
        d = c["max_abs_diff"]
        print(f"closed loop seed {seed}, 20 s, span {np.round(c['span_m'], 2).tolist()} m: max |C - Python| "
              f"pos {d['pos']:.1e} m, vel {d['vel']:.1e} m/s, q {d['q']:.1e}, rate {d['rate']:.1e} rad/s")
        ok &= d["pos"] < 0.01 and d["q"] < 1e-2
    print("PARITY OK" if ok else "PARITY FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
