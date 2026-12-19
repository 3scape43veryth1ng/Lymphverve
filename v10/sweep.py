"""Independent F x P x motion experiment. Subprocesses isolate all simulation state."""

import concurrent.futures
import subprocess
from argparse import ArgumentParser
from pathlib import Path

import psutil


def hardware():
    cpu = psutil.cpu_count(logical=False) or 1
    ram = psutil.virtual_memory().available
    try:
        value, period = Path("/sys/fs/cgroup/cpu.max").read_text().split()
        if value != "max":
            cpu = min(cpu, max(1, int(value) // int(period)))
        limit = Path("/sys/fs/cgroup/memory.max").read_text().strip()
        if limit != "max":
            ram = min(
                ram, int(limit) - int(Path("/sys/fs/cgroup/memory.current").read_text())
            )
    except OSError:
        pass
    try:
        gpu = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader"],
            text=True,
            timeout=5,
        ).strip()
    except (OSError, subprocess.SubprocessError):
        gpu = None
    return {
        "cores": cpu,
        "available_mib": ram // 2**20,
        "gpu": gpu,
        "jobs": max(1, min(cpu, ram // (640 * 2**20))),
    }


if __name__ == "__main__":
    hw = hardware()
    print(hw, flush=True)
    p = ArgumentParser()
    p.add_argument("--jobs", type=int, default=hw["jobs"])
    p.add_argument("--folder", type=Path, default=Path("v10/local"))
    p.add_argument("--minutes", type=int, default=360)
    p.add_argument("--motion", nargs="+", type=int, default=[301, 302, 303])
    p.add_argument("--scenario", choices=["baseline", "explore"], default="baseline")
    p.add_argument("--input", type=Path)
    a = p.parse_args()

    def run(q):
        f, b, m = q
        cmd = [
            "node",
            "v10/experiment.js",
            str(f),
            str(b),
            str(m),
            str(a.minutes),
            str(a.folder),
            a.scenario,
        ]
        if a.input:
            cmd.append(str(a.input))
        subprocess.run(cmd, check=True)

    order = [
        (f, b, m)
        for m in a.motion
        for f, b in ((301, 301), (302, 302), (301, 302), (302, 301))
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as pool:
        list(pool.map(run, order))
