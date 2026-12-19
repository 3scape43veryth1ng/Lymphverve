"""Execute the designs and build the tables. Requires Node 22+ and the scientific Python stack."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess, sys, json

root = Path(__file__).resolve().parent
target = Path(sys.argv[1]).resolve()
workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
plan = json.loads((root / "protocol.json").read_text())
ext = json.loads((root / "extension.json").read_text())


def run(*args):
    subprocess.run([str(x) for x in args], check=True, cwd=root.parent)


def job(spec):
    arm, seed, stop = spec
    run("node", "boundary/trajectory.js", target / "raw", arm, seed, stop)
    run(
        "node",
        "boundary/score.js",
        target / "scores",
        target / "raw" / f"{arm}-{seed}.gz",
    )


experiments = [
    (["v5"], plan["baseline"], 600),
    (["freeze", "blind", "off"], plan["mechanism"], 600),
    (plan["development"], plan["exploration"], 600),
    (plan["secondary"], plan["validation"], 1200),
    (["local"], plan["validation"], 600),
    (plan["sensitivity"], plan["sensitivity_seeds"], 600),
    (ext["arms"], ext["seeds"], ext["end"]),
]
jobs = [(a, s, n) for arms, seeds, n in experiments for s in seeds for a in arms]
assert len(set(jobs)) == len(jobs) == 181
if __name__ == "__main__":
    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(job, jobs))
    run(sys.executable, "boundary/aggregate.py", target)
    run(sys.executable, "boundary/between.py")
    run("node", "boundary/equal.js", target / "raw")
    run("node", "boundary/demo.js", target / "scores")
    run("node", "boundary/demo.js", target / "scores", "402")
    run("node", "build-boundary.js")
