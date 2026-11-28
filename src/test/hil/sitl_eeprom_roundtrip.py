"""Config round trip between the flight build and the HIL build, on their SITL variants: the HIL build adds one
parameter group (PG_HIL_SIH_CONFIG, 560) and must neither reset a config written by the flight build nor leave
anything behind that would reset it on the way back.

    python3 src/test/hil/sitl_eeprom_roundtrip.py <flight SITL elf> <HIL SITL elf> <run dir> [HIL port offset]

flight boot (defaults) -> settings -> save -> diff A
HIL boot with that eeprom -> diff B (= A plus nothing), hil_* at defaults -> set hil_mass_mg -> save
HIL boot -> hil_mass_mg kept
flight boot with the HIL's eeprom -> diff C == A, "Configuration: CONFIGURED"
"""

from __future__ import annotations

import socket
import subprocess
import sys
import time
from pathlib import Path

SETTINGS = ["set motor_pwm_protocol = MULTISHOT", "set min_throttle = 1050", "set small_angle = 180",
            "set acc_calibration = 26,-10,-41,1", "aux 0 0 0 1700 2100 0 0", "aux 1 1 1 900 1300 0 0",
            "set yaw_motors_reversed = ON", "profile 0", "set p_roll = 58", "set thrust_linear = 20"]


def busy(tcp: int, udp: tuple[int, ...]) -> set[int]:
    pids = set()
    for a in [["lsof", "-nP", "-t", f"-iTCP:{tcp}", "-sTCP:LISTEN"]] + [["lsof", "-nP", "-t", f"-iUDP:{u}"]
                                                                         for u in udp]:
        pids |= {int(x) for x in subprocess.run(a, capture_output=True, text=True, check=False).stdout.split()}
    return pids


def boot(elf: Path, run: Path, offset: int, tries: int = 10) -> subprocess.Popen:
    """Start the SITL once its ports are free, and make sure the ports are then really its own (another agent's
    SITL may start in between: then stop, wait and try again)."""
    tcp, udp = 5761 + offset, (9003 + offset, 9004 + offset)
    for _ in range(tries):
        deadline = time.monotonic() + 900
        while (users := busy(tcp, udp)):
            if time.monotonic() > deadline:
                raise RuntimeError(f"SITL ports stay busy ({sorted(users)})")
            time.sleep(5)
        with open(run / "sitl.log", "a") as log:
            proc = subprocess.Popen([str(elf)], cwd=run, stdout=log, stderr=subprocess.STDOUT)
        for _ in range(100):
            try:
                socket.create_connection(("127.0.0.1", tcp), timeout=0.2).close()
                break
            except OSError:
                time.sleep(0.1)
        time.sleep(0.5)
        if (users := busy(tcp, udp)) == {proc.pid}:
            proc.tcp = tcp
            return proc
        print(f"ports held by {sorted(users)}, not only by our SITL {proc.pid}: retrying")
        proc.kill()
        proc.wait()
        time.sleep(10)
    raise RuntimeError("could not get the SITL ports")


def cli(proc: subprocess.Popen, commands: list[str], save: bool = False) -> str:
    """Run CLI commands, then save or exit: both restart the firmware, which ends the SITL process. The output is
    read all along, so a long diff never fills the SITL's transmit buffer."""
    s = socket.create_connection(("127.0.0.1", proc.tcp), timeout=2)
    s.settimeout(0.05)
    out = bytearray()

    def drain(seconds: float) -> None:
        end = time.monotonic() + seconds
        while time.monotonic() < end:
            try:
                d = s.recv(65536)
                if not d:
                    return
                out.extend(d)
            except OSError:
                pass

    s.sendall(b"#")
    drain(0.3)
    for c in commands + (["save"] if save else ["exit"]):
        s.sendall((c + "\n").encode())
        drain(0.3)
    end = time.monotonic() + 20
    while proc.poll() is None and time.monotonic() < end:
        drain(0.1)
    s.close()
    if proc.poll() is None:
        proc.kill()
        raise RuntimeError("the SITL did not restart after the CLI session")
    return out.decode(errors="replace")


def settings_of(diff: str) -> list[str]:
    """The diff's set/aux/feature lines, without comments, the version header and the HIL lines."""
    return [ln.strip() for ln in diff.splitlines()
            if ln.strip() and not ln.startswith("#") and ln.split()[0] in ("set", "aux", "feature", "profile",
                                                                            "rateprofile", "serial", "map")
            and "hil_" not in ln]


def main() -> int:
    flight, hil, run = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    off = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    run.mkdir(parents=True, exist_ok=True)
    (run / "eeprom.bin").unlink(missing_ok=True)
    ok = True

    def check(name, cond, detail=""):
        nonlocal ok
        ok &= bool(cond)
        print(("PASS " if cond else "FAIL ") + name + (f": {detail}" if detail else ""))

    cli(boot(flight, run, 0), [])                              # defaults written
    cli(boot(flight, run, 0), SETTINGS, save=True)
    a = cli(boot(flight, run, 0), ["diff all"])
    sa = settings_of(a)
    check("flight build keeps its settings", all(x in sa for x in ["set motor_pwm_protocol = MULTISHOT",
                                                                    "set p_roll = 58"]), len(sa))

    b = cli(boot(hil, run, off), ["diff all", "get hil_mass_mg", "status"])
    sb = settings_of(b)
    check("HIL build reads the flight config without a reset", sb == sa,
          sorted(set(sa) ^ set(sb))[:6] if sb != sa else f"{len(sb)} lines equal")
    check("HIL settings start at their defaults", "hil_mass_mg = 29000" in b)
    check("HIL banner in diff all", "# HIL-SIH BUILD" in b)
    cli(boot(hil, run, off), ["set hil_mass_mg = 30000"], save=True)
    c = cli(boot(hil, run, off), ["get hil_mass_mg", "diff all"])
    check("HIL setting survives a HIL reboot", "hil_mass_mg = 30000" in c)
    check("HIL save keeps the flight settings", settings_of(c) == sa)

    d = cli(boot(flight, run, 0), ["diff all", "status"])
    check("flight build reads the HIL's eeprom without a reset", settings_of(d) == sa,
          sorted(set(sa) ^ set(settings_of(d)))[:6])
    check("flight build: Configuration CONFIGURED", "Configuration: CONFIGURED" in d)
    check("flight build has no HIL banner", "HIL" not in d)
    print("ROUNDTRIP OK" if ok else "ROUNDTRIP FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
